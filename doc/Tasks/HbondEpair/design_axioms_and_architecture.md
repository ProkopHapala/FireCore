# H-bond correction — design axioms and architecture map

User directives 2026-12-03, recorded verbatim-in-spirit and checked against the code.
**This document is the permanent reference — it should never need re-explaining.**

Topic map / cross-implementation audit: [../../topical_audit/hbond_epair_correction.md](../../topical_audit/hbond_epair_correction.md)
Campaign status: [generalization_plan.md](generalization_plan.md)

## A. Design axioms (user's instructions — binding)

1. **Nonbonded and bonded interactions are completely independent.** The H-bond correction
   (epair-SR + H2) is a pure nonbonded term and is deliberately **purely spherical** so that it
   carries no dependence on the intramolecular model. Porting it between UFF and MMFFsp3 requires
   **no re-derivation** — only proper *parameters* (angular/dihedral restraint components) for the
   newly generated epairs and sigma holes in each bonded model.
2. **MMFFsp3 is a simplification of UFF**: pi-orbitals with Ksp (pi-sigma orthogonalization,
   replacing improper dihedrals/plane-inversion) and Kpp (pi-pi alignment, replacing proper
   torsions) remove the costly 4-center interactions. Conceptually they are the same physics;
   the only difference is whether planarity/conjugation is enforced by dihedrals (UFF) or by
   pi-orbital alignment (MMFFsp3).
3. **The conjugation rule (MMFFsp3-specific)**: strictly, hydroxyl/ether -O- and -NH- have no
   pi-orbital. BUT in MMFFsp3, O_3 and N_3 atoms **adjacent to a pi-system** (benzene ring,
   carbonyl, ...) conjugate into it — therefore they **must be assigned pi-orbitals** so the
   pi-pi alignment can keep the system planar. In UFF this is unnecessary because torsions play
   the same role. Consequence: type-table npi for hydroxyl O in carboxylic acids / phenols /
   anilines is a deliberate forcefield-design choice, not a chemistry error — and Paolo's table
   setting O2 npi=0 must be reviewed against this rule. (This rule must also live in the code —
   see section D.)
4. **Type assignment is verbatim**: first-column xyz labels ARE the types and must be preserved
   end-to-end. Topology-based inference is a fallback for unlabeled input only. Scan validation
   uses the frozen per-species `ScanTypeMap.dat` — never runtime inference.
5. **Epairs must be orthogonalized to the pi system** — the carbonyl/hydroxyl lone pairs are not
   free to rotate around the bond axis; they are restrained by the pi-frame (Ksp-type coupling).
   Implemented in the python PN builder 2026-12-03 (D1); C++ parity pending (D5).
6. **Testing vs production execution**: pyOpenCL with python orchestration is fine for testing.
   Production performance requires the C++ driver submitting kernels — python kernel-submission
   overhead is substantial. Migrate only when everything works.

## B. Architecture inventory — what exists where (checked 2026-12-03)

### Forcefield evaluation (the actual physics) — NO duplication

- Canonical OpenCL kernels in `cpp/common_resources/cl/`:
  `relax_multi.cl` (MMFFsp3: bonds, sigma angles, Ksp, Kpp, nonbonded), `UFF.cl` (UFF incl.
  explicit dihedrals), `relax_nonbond_pn.cl` + `relax_epair.cl` + `EpairSR.cl` (PN epair-SR/H2).
  The SAME kernel sources are compiled by both the C++ host (`cpp/common/OpenCL/OCL_MM.h`) and
  pyOpenCL (`pyBall/OCL/MolecularDynamics.py`). **There is no python reimplementation of the
  forcefield evaluation** — the mover (damped step) also runs inside the kernels.
- C++ CPU evaluation: `cpp/common/molecular/MMFFsp3_loc.h` (reference/validation path),
  `cpp/common/molecular/UFF.h`.

### Topology construction (builder) — duplicated in C++ and python; python PN path is the validated reference

(Corrected 2026-12-03 evening — the earlier text claimed epair construction was python-only; WRONG.)

- **C++ builder**: `cpp/common/molecular/MMFFBuilder.h` (`MM::Builder`). Epair construction EXISTS:
  `autoConfEPi` / `addEpairsByPi` / `makeConfGeomPi` / `setPiLoop` (lone pairs, local pi frame,
  pi propagation), `addSigmaHole(s)` (sigma holes, generic `E_h` type `itypSigmaHole`), and a PN
  export `toMMFFsp3_loc_PN` (`sortConfAtomsFirstDummiesTail` + legacy `toMMFFsp3_loc` +
  `setupPNMetadata`). Restraints in `toMMFFsp3_loc`: epair slots of npi>0 hosts DO get Ksp;
  real bonds get `Ksp*Ksp_Scale` (default 3.0) and `Kpp*Ksp_Scale`; `apars.w=sin(Asp)` with the
  old conjugation hook `assignSp3Params` commented out.
  `MMFFsp3_loc.h` is the forcefield *container/evaluator* (PN metadata `epairHost`, `srParams`,
  `validatePNConfig`), not the builder.
- **Python builder port**: `pyBall/OCL/MMFF.py` (predates campaign). `toMMFFsp3_loc_PN` is the
  path validated against Paolo's compiled oracle (6/6 ≤0.001 meV) with typed epairs (E_O4...)
  and typed sigma holes (E_H8...). It therefore serves as the REFERENCE the C++ export must match.
- **Known/suspected C++↔python divergences** (being audited by `tests/tMMFF/epair/test_topology_typed.py`):
  Ksp_Scale=3 (python: none), generic vs typed sigma-hole type, conjugation rule (fixed in python,
  pending in C++), python `npi_list` recomputed from valence (N5/N7 table npi=1 → npi_list=0,
  while the restraint loop uses `max(table,npi_list)`) — two npi notions inside one builder.
- **Consequence**: the debt is PARITY, not a missing port: the C++ export must reproduce the
  python PN topology field-by-field for the typed bundle before the C++ driver is trusted.

### Drivers

- Test/validation: python scripts in `tests/tMMFF/epair/` orchestrating pyOpenCL — correct place
  for them (axiom 6).
- Production intent: `cpp/libs_OCL/MMFFmulti_lib.cpp` + `MolWorld_sp3_multi.h` — PN kernel
  integration exists there; the full epair-aware relaxation driver is partially wired.

### Parameter/type data

- `cpp/common_resources/*.dat` — canonical MMFFsp3/UFF parameter tables (all languages load these).
- `tests/tMMFF/epair/Paolos_Data/` — the H-bond fit bundle: `EpairTypes.dat` (fitted types),
  `AtomTypes.dat` (Paolo's extended table), `mol_xyzs/` (authoritative atom-code key),
  `ScanTypeMap.dat` (frozen scan-label correspondence).

## C. Where to search for what (quick index)

| what | where |
|---|---|
| pi-sigma/pi-pi evaluation (GPU) | `cl/relax_multi.cl` `evalMMFFf4` / `evalPiAling` |
| pi-sigma/pi-pi evaluation (CPU C++) | `cpp/common/molecular/MMFFsp3_loc.h` |
| UFF dihedrals (GPU) | `cl/UFF.cl`; (CPU) `cpp/common/molecular/UFF.h` |
| epair-SR/H2 kernels | `cl/relax_epair.cl`, `cl/relax_nonbond_pn.cl`, `cl/EpairSR.cl` |
| epair construction (lone pairs, sigma holes) | python `pyBall/OCL/MMFF.py::toMMFFsp3_loc_PN` (reference); C++ `MMFFBuilder.h::autoConfEPi/addEpairsByPi/addSigmaHole/toMMFFsp3_loc_PN` |
| restraint parameter assignment (Ksp/Kpp/apars) | python: `MMFF.py::toMMFFsp3_loc` (~line 560-680) + PN epair slots in `toMMFFsp3_loc_PN`; C++: `MMFFBuilder.h::toMMFFsp3_loc` (~line 3690-3790, float variant ~3880) |
| C++↔python PN topology parity | `tests/tMMFF/epair/test_topology_typed.py` (typed bundle), old `test_topology.py` (canonical types) |
| C++ multi-driver host integration | `tests/tMMFF/epair/test_driver.py`, `cpp/libs_OCL/MMFFmulti_lib.cpp`, `MolWorld_sp3_multi.h` |
| relaxation xyz movies | `relax_pair_movie.py` (pairs), `relax_monomer_movie.py` (monomers); outputs `out_relax/movies_xyz/` |
| typed bundle loading/injection | `tests/tMMFF/epair/paolo_sr.py` |
| scan validation | `tests/tMMFF/epair/epair_scan.py`, `eval_scan_pairs.py` |
| oracle parity | `tests/tMMFF/epair/test_oracle_scan_parity.py` |
| converged relaxation probes | `tests/tMMFF/epair/intramolecular_probe.py`, `test_intramolecular_hbond_distortion.py` |
| pair relaxation movies | `tests/tMMFF/epair/relax_pair_movie.py` |

## D. Mandatory fixes/knowledge items (the TODO core)

1. **Ksp for epair slots — DONE (python, commit after 5a52c9a).** `toMMFFsp3_loc_PN` now gives
   epair slots of npi>0 hosts `Ksp=host.Ksp` (the C++ legacy exporter already did this; the PN
   path had dropped it). Verified: carbonyl-site azimuth no longer escapes (pre-fix 350° jump in
   SR channel, post-fix 0°), oracle 6/6, monomers 10/10. npi=0 hosts (water, hydroxyl) keep Ksp=0
   on epairs so the fitted sp3 epair geometry is held only by sigma angles.
2. **Conjugation rule documentation in code** — axiom 3 must be explained at:
   `MMFFsp3_loc.h` (builder pi assignment), `cl/relax_multi.cl` (Kpp evaluation),
   `pyBall/OCL/MMFF.py` (python builder), `UFF.h`/`UFF.cl` (note that UFF needs no such rule —
   torsions cover it). DONE in this commit.
3+4. **Hydroxyl conjugation / HCOOH twist — ROOT CAUSE FOUND AND FIXED (python, commit 2af62561).**
   Mechanism: every node carries a pi-vector DOF; for npi=0 O2 it is held at `Asp=−37.745°` to its
   sigma bonds (sp3 lone-pair-like direction), while `Kpp(C_2–O2)=√(2.0·0.4)=0.894` aligns it with
   the carbonyl-carbon pi. A planar molecule cannot satisfy both → twist to −41.7°.
   Ablation (full L-BFGS minimization, all four channels): O2.Kpp=0 → 0.00°; O2.Asp=0 → 0.00°;
   O4.Kpp=0.9 → no change (−42.2°). Fix = axiom 3 implemented in the builder rather than the
   table: an npi=0 node with a pi sigma-neighbor gets `piC0=0` (true conjugating pi, orthogonal
   to its sigma bonds). Result: planar stays planar, 60°-twisted start relaxes back to 0.1°.
   Type tables (Paolo's and canonical) left unchanged. C++ parity of this rule: pending (item 5).
   Audit of the mol_xyzs set: the only npi=0 node with Kpp to a pi neighbor and Asp≠0 is HCOOH O2
   (N5/N6/N7 already have Asp=0).
5. **C++↔python PN topology parity (reframed — C++ construction already exists).** Make
   `MMFFBuilder::toMMFFsp3_loc_PN` reproduce the python reference field-by-field for the typed
   bundle (neighs, dummy positions/types, bL/bK, Ksp, Kpp, apars, pipos, epairHost, srParams);
   port the conjugation rule and epair-slot Ksp rule; report numeric divergences (Ksp_Scale=3)
   for a forcefield-author decision. Test: `test_topology_typed.py`. IN PROGRESS.
6. **C++ production driver** — after all validation passes: epair-aware relaxation in the C++
   multi-driver; python remains test orchestration only.
7. **UFF port of epair parameters** — per axiom 1, no re-derivation: generate epair/sigma-hole
   restraint parameters for the UFF dihedral/improper representation. Design only when MMFFsp3
   side is validated.

## E. Invariants that must not regress

- Epairs are pure nonbonded spherical sites: zero charge, only SR channel; forces transfer to
  hosts by the spring/frame machinery.
- Construction geometry at build time follows the local pi frame (reference `makeConfGeomPi`):
  terminal carbonyl-type hosts (nb=1, npi=1) use iteratively propagated pi direction,
  `l = normalize(pi_dir × u)`, lone pairs at `−u/2 ± (√3/2)·l`.
- Types never silently inferred when labels exist; the frozen `ScanTypeMap.dat` regeneration
  diff is a reviewable event.
