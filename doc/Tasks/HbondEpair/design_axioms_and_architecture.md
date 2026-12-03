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

## F. Task priorities (user-corrected 2026-12-04)

User rulings incorporated: Ksp_Scale=3 is INTENTIONAL (compensates UFF-MMFFsp3 stiffness
discrepancy — python must adopt it, not the reverse); Kep column is epair bond/angle stiffness,
Ksp stays default; planar-N is OFF the list until the user talks to Paolo — do not raise it;
full scan-matrix run and per-channel/force parity are DEFERRED TO THE END; rebuilds are always
allowed, long tests never (see AGENTS.md runtime-budget rule).

1. **C++↔python PN topology parity (MMFFsp3 path)** — section G.1 items, test `test_topology_typed.py`.
2. **C++ production driver relaxation** through `MMFFmulti_lib`/`MolWorld_sp3_multi`.
3. **Intramolecular exclusion re-examination** — pre-D1 deformation measurements were polluted by
   the azimuth escape valve; re-measure now, then decide whether exclusions stay as-is.
4. **G5 assembly validation** — pose ranking/relaxation of multi-molecule assemblies with the
   validated machinery (cyclic-vs-single HCOOH dimer already gives −0.61 vs −0.23 eV separation).
5. **UFF path** — section G.2 inventory.
6. DEFERRED TO END: full 198-pair scan matrix; per-channel/force parity; bond-transfer permutation
   freezing; performance (GPU context reuse, FIRE integrator).

## G. Implementation inventory — where exactly what goes (2026-12-04)

### G.1 C++ MMFFsp3 path — parity with the oracle-validated python reference

All in `cpp/common/molecular/MMFFBuilder.h` unless noted. Verified by reading; unchecked items
marked (?). Each item lists python reference behavior first.

1. **Donor-H node exemption** — python: types with `ePairType>=0` are nodes even when H
   (`epair_node_exemption` in `initAtomProperties`). C++: all iZ=1 atoms become caps
   (`addCappingTypesByIz(1)`) → typed donor H7/H8 carry no conf → NO sigma hole, no angular terms.
   Fix where capping is assigned; mirror the python ePairType test.
2. **Typed sigma holes** — python: sigma-hole dummy type = host's own `ePairType` (E_H8...).
   C++ `addSigmaHole` (~line 1264): uses generic `itypSigmaHole`/`E_h`. Lone pairs in C++ ARE
   already typed (`capAtom.type = atypes[host].ePairType`).
3. **Dummy distance and bond params** — python: ALL dummies at fixed `Lepair=1.2` Å,
   `bL=1.2, bK=Kepair=10` hardcoded. C++: distance from `atypes[epairType].Ruff` (0.5 in Paolo's
   table) and epair bonds go through `getBondParams` table lookup. Unify to the python semantics
   in the PN path (the fit used 1.2). NOTE: `addAllEpairsByPi` computes `l` from H-bond geometry
   but never passes it — dead code, the default is always used.
4. **Propagated carbonyl pi into export** — python: `pipos`/apos-tail of nb=1,npi=1 hosts
   overwritten with the iteratively propagated `pi_dirs[ia]`. C++: `conf.pi_dir` IS propagated by
   `setPiLoop` but never written into the exported orientation (`hs[3]` = arbitrary getSomeOrtho).
   Fix in `toMMFFsp3_loc` where `ff.pipos[ia]` is assigned (both double ~3700 and float ~3880
   variants) or in `setupPNMetadata`.
5. **Epair-slot Ksp logic** — python (reference): epair slots of npi>0 hosts get `Ksp=host.Ksp`;
   npi=0 hosts get 0. C++ problem: epair bonds inflate `conf.nbond` and go through the real-bond
   path keyed on `(conf.npi>0)||(conf.ne>0)`, but `conf.ne` is ZEROED during construction
   (`autoConfEPi`) → npi=0 epair hosts (water O) get Ksp=0 even on real bonds where python assigns
   it. Fix by keying on the type-table `nepair` (never zeroed) or the pre-construction conf.
6. **Conjugation rule** — python: npi=0 node with a sigma-neighbor with npi>0 gets `apars.w=0`
   instead of sin(Asp). C++: nothing (`assignSp3Params` with the old intent is commented out at
   ~3704/~3893); add where `apars.w` is assigned. `countAtomPiNeighs` must count only
   sigma-bonded neighbors with npi>0 — verify it isn't fooled by epair-inflated nbond (epairs are
   caps, `getAtom_npi` probably 0 — verify (?)).
7. **Ksp_Scale=3 in python** — user ruling: ×3 is intentional production behavior. python
   `MMFF.py` must apply the same scale to Ksp AND Kpp (C++ multiplies both by Ksp_Scale) so test
   and production physics match. Affects movies/minimizations mildly (stiffer planarization);
   oracle parity unaffected (rigid scans). NOTE: the float C++ variant (~line 3929-3946) uses
   `Ksp_default` WITHOUT the scale — inconsistent within C++ itself; needs reconciliation (?).
8. **ctypes exposure for the test** — `MMFF_lib.cpp`/`pyBall/MMFF.py` must expose apars, Ksp, Kpp,
   pipos buffers (`getPNTopology` currently covers only epairHost/excl/srParams/atom2orig).
9. **Bundle loading** — ctypes init must accept Paolo's `AtomTypes.dat` (`sAtomTypes` param exists
   in `pyBall/MMFF.py::init`); canonical ElementTypes/BondTypes stay. Paolo's file should parse
   (19-col format incl. epair column, E_* types defined before use) — verify at runtime.
10. **Parity test** — `tests/tMMFF/epair/test_topology_typed.py`: per-field comparison (neighs,
    positions ≤1e-5 Å, atypes, bL/bK, Ksp, Kpp, apars, pipos sign-insensitive, epairHost,
    srParams) for all 10 mol_xyzs monomers, mapping real atoms by input index and dummies by
    (host, direction). Must run in seconds.

### G.2 UFF path — what the port needs (axiom 1: parameters only, no re-derivation)

Facts established by reading: `UFF.h` (CPU) / `UFF.cl` (GPU) evaluate bonds + angles + proper
dihedrals (torsions) + inversions (impropers) — no pi vectors anywhere. `UFFbuilder.h` is a
bare-bones separate builder (no epair anything); the epair construction machinery lives in the
MMFFsp3-oriented `MMFFBuilder.h`. The PN nonbonded kernels (`relax_epair.cl` etc.) operate on
positions/types only — they are already bonded-model-independent and need NO change.

1. **Construction is a property of the fit, not the bonded model** — lone-pair directions use the
   pi-frame rule even under UFF (that's how Paolo's parameters are defined). The construction code
   must be SHARED: extract/keep it model-independent in the builder layer so both the MMFFsp3 and
   UFF exports consume the same geometry. Design decision needed: extend `UFFbuilder.h` vs add a
   UFF export path to `MM::Builder` (which already has epairs) — RECOMMENDED: latter, one builder.
2. **Restraint generation — the only genuinely model-specific part.** UFF needs, per dummy site:
   host–dummy bond (spring, same Lepair/Kepair), dummy–host–neighbor angle terms (same role as
   sigma angles in MMFFsp3), and **azimuthal fixation via dihedrals/inversions** — for sp2 hosts
   (carbonyl O) the lone pairs must be held in-plane by improper/torsion terms involving the dummy
   (the UFF-native replacement for Ksp-vs-pi). Parameters per axiom 1; stiffness calibration
   against the MMFFsp3 restraint normals is a fitting-free geometric exercise.
3. **Export/layout** — dummies as real DOF particles in the UFF arrays; exclusion logic identical
   to the MMFFsp3 PN path (direct exclusions prebuilt); epairHost/srParams metadata identical.
4. **Host/driver** — `OCL_UFF.h` needs the PN kernel wiring mirroring `OCL_MM.h` (the user is
   actively working in these files). Nonbonded evaluation order: UFF bonded pass + real-only NB
   pass + additive SR gather — same split scheme as MMFFsp3.
5. **Testing** — same oracle parity harness applies unchanged (scan comparison is
   bonded-model-independent for rigid scans — the oracle validates nonbonded only); the UFF-specific
   validation is intramolecular: restraint geometry stability, then relaxation movies.
6. **python test orchestration** — `pyBall/OCL/MMFF.py` has only a partial UFF bond-params path;
   for UFF testing either extend the python builder or drive the C++ builder through ctypes
   (preferred per axiom 6 once C++ parity exists).

### G.3 Open design questions for the user (batch, not urgent)

1. UFF builder route: extend `UFFbuilder.h` vs UFF export from `MM::Builder`? (recommend latter)
2. `Ksp_default` unscaled in the C++ float variant (~3946) vs `Ksp_Scale` in the double variant —
   which is the production one?
3. `Kep` column semantics confirmation (bond vs angle stiffness) when writing the UFF restraints.

## E. Invariants that must not regress

- Epairs are pure nonbonded spherical sites: zero charge, only SR channel; forces transfer to
  hosts by the spring/frame machinery.
- Construction geometry at build time follows the local pi frame (reference `makeConfGeomPi`):
  terminal carbonyl-type hosts (nb=1, npi=1) use iteratively propagated pi direction,
  `l = normalize(pi_dir × u)`, lone pairs at `−u/2 ± (√3/2)·l`.
- Types never silently inferred when labels exist; the frozen `ScanTypeMap.dat` regeneration
  diff is a reviewable event.
