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
   Currently NOT implemented for epair slots — see the gap list, this is a mandatory fix.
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

### Topology construction (builder) — this IS duplicated, deliberately but dangerously

- **C++ builder**: `MMFFsp3_loc.h` (canonical, ~2000 lines). Campaign additions: epair layout
  metadata (`epairHost[]`, `validatePNConfig`, PN exclusion logic). **The epair site
  CONSTRUCTION (lone-pair/sigma-hole geometry) does NOT exist here.**
- **Python builder port**: `pyBall/OCL/MMFF.py` — predates this campaign (used across the test
  suite: surfaces, manipulation, relaxation drivers). It mirrors the C++ builder logic in python.
  The campaign added `toMMFFsp3_loc_PN` here — the **only** implementation of typed epair
  construction (local pi-frame lone pairs, sigma holes, pi propagation).
- **Consequence**: epair construction is currently python-only. For the production C++ driver
  this must either be ported to C++ or the built topology must be passed across the boundary.
  This is the single most important architecture debt.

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
| epair construction (lone pairs, sigma holes) | `pyBall/OCL/MMFF.py::toMMFFsp3_loc_PN` ONLY |
| restraint parameter assignment (Ksp/Kpp/apars) | python: `MMFF.py` ~line 520-650; C++: `MMFFsp3_loc.h` builder |
| typed bundle loading/injection | `tests/tMMFF/epair/paolo_sr.py` |
| scan validation | `tests/tMMFF/epair/epair_scan.py`, `eval_scan_pairs.py` |
| oracle parity | `tests/tMMFF/epair/test_oracle_scan_parity.py` |
| converged relaxation probes | `tests/tMMFF/epair/intramolecular_probe.py`, `test_intramolecular_hbond_distortion.py` |
| pair relaxation movies | `tests/tMMFF/epair/relax_pair_movie.py` |

## D. Mandatory fixes/knowledge items (the TODO core)

1. **Ksp/Kpp for epair slots — MISSING, must implement.** In `MMFF.py` the restraint loop
   `for k in range(nbond)` assigns Ksp only for real-bond slots; epair slots stay 0. Carbonyl
   lone pairs are therefore azimuthally free (measured). Implement pi-coupling for epair slots
   with correct sp2 equilibrium. User directive: "we must correct it!!!!!"
2. **Conjugation rule documentation in code** — axiom 3 must be explained at:
   `MMFFsp3_loc.h` (builder pi assignment), `cl/relax_multi.cl` (Kpp evaluation),
   `pyBall/OCL/MMFF.py` (python builder), `UFF.h`/`UFF.cl` (note that UFF needs no such rule —
   torsions cover it). DONE in this commit.
3. **Hydroxyl npi decision** — Paolo's table: O2 npi=0. Per axiom 3, carboxylic -OH SHOULD
   carry a pi-orbital in MMFFsp3. Forcefield-author decision (user), then implement in
   AtomTypes.dat + verify the HCOOH planar-twist against it.
4. **Baseline HCOOH twist isolation** — planar input relaxes to −41.7° with SR/H2 disabled.
   After (3), re-test; if twist persists, decompose forces by term (ordinary nonbonded vs
   sigma-angle vs pi-sigma vs pi-pi).
5. **C++ epair construction** — port `toMMFFsp3_loc_PN` construction logic into
   `MMFFsp3_loc.h` (or a shared header) so the production driver does not depend on python
   topology building. Include the local-pi-frame rule and pi propagation.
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
