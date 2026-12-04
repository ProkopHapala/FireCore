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
   port the conjugation rule and epair-slot Ksp rule. Test: `test_topology_typed.py`.
   **DONE 2026-12-03 evening — 10/10 mol_xyzs PASS** (G.1.1–G.1.10). Remaining soft WARNs:
   planar-N / CH2NH lone-pair azimuth vs python (deferred per planar-N hold); terminal HCN pipos
   azimuth free about the bond (ortho-to-bond gate passes). CPU `eval_check` under PN **re-enabled**
   (Ass=180 sigma-hole → `evalAngleCosHalf_linearEq`; legacy body untouched)
   (GPU is production eval) — follow-up.
6. **C++ production driver** — after all validation passes: epair-aware relaxation in the C++
   multi-driver; python remains test orchestration only.
   **DONE 2026-12-03** — unlocked SR3 (+SR_MIX_SR3) in `setPNConfig`/`validatePNConfig`/`makeKernels_PN`;
   production Rdamp=0 / alphaMorse=1.6 on the C++ path; smoke `test_cpp_production_relax.py` PASS
   (typed H2O, MMFFmulti split, 20 steps, energy descending).
7. **UFF port of epair parameters** — per axiom 1, no re-derivation: generate epair/sigma-hole
   restraint parameters for the UFF dihedral/improper representation. Design only when MMFFsp3
   side is validated.

## F. Task priorities (user-corrected 2026-12-04)

User rulings incorporated: Ksp_Scale=3 is INTENTIONAL (compensates UFF-MMFFsp3 stiffness
discrepancy — python must adopt it, not the reverse); Kep column is epair bond/angle stiffness,
Ksp stays default; planar-N is OFF the list until the user talks to Paolo — do not raise it;
full scan-matrix run and per-channel/force parity are DEFERRED TO THE END; rebuilds are always
allowed, long tests never (see AGENTS.md runtime-budget rule).

1. **C++↔python PN topology parity (MMFFsp3 path)** — section G.1 items, test `test_topology_typed.py`. **DONE 10/10.**
2. **C++ driver relaxation smoke** through `MMFFmulti_lib`/`MolWorld_sp3_multi`.
   `test_cpp_production_relax.py` records a finite SR3 typed-water run. Frozen total-energy and
   force parity across host entry points remains open (see review below).
3. **Intramolecular exclusion re-examination** — **DONE 2026-12-03** re-measure
   `test_intramolecular_hbond_distortion.py HCOOH`: azimuth 0° all channels, planar dihedral ~0,
   heavy 0.0017 Å / H 0.009 Å (≪ budgets 0.05/0.15). **Decision: keep intramolecular exclusions as-is.**
4. **G5 assembly smoke** — starter `test_g5_hcooh_ranking.py` (cyclic −0.73 vs single −0.45 eV)
   + fuller `test_g5_assemblies.py` (hetero-dimers H2O/HCONH2/CH2O/NH3 + H2O trimer sanity; movies under
   `out_g5/movies/`). Planar-N policy still parked (#30 / Paolo).
5. **UFF construction and smoke** — section G.2. Shared PN construction →
   bonds/angles/Ksp→dihedrals+inversions; CPU `test_uff_pn_build.py` + `test_uff_pn_azimuth.py`
   PASS; GPU `test_uff_pn_gpu_smoke.py` PASS. See the dispatch blockers below before using
   UFF+PN for a nonbonded energy, force, or relaxation calculation.
6. **Deferred-to-end CLOSED 2026-12-03** (except #30): full 198-pair matrix
   (`eval_scan_matrix.py --full` → 160 ok / 38 HF `no_monomer`, 10.7 s with shared MD);
   G4.3/channel+FD+permutation (`test_g43_channel_forces.py` PASS); GPU context reuse via
   `eval_scan_pairs._get_shared_md`.
7. **Phase 6 PBC (#45–#47) CLOSED 2026-12-03;** #48 large scale sweep is **central** (not optional) —
   systems + Paolo typing + PBC status notes in `done/scale_systems_and_pbc_status.md`. Prefer
   diacid PBC H-bond chains, typed CG/AT, typed xylitol. **#30 planar-N deferred** until Paolo talk.
   Charged-cell PBC is not a priority. Full `run_step_PN` under PBC is required (host nPBC reject
   lifted 2026-12-04; was Python-only, not a kernel/C++ issue).

### Production readiness review for Phases 6–7

**Fitted inputs are an isolated release gate.** Python's `epair_system.build_system` loads and
applies `EpairTypes.dat`. The C++ export paths call `MMFFBuilder::loadSRTypeRecord`, whose
default implementation initializes synthetic records and walks parent types. The C++ MMFFsp3
and UFF smoke scripts supply `AtomTypes.dat` and SR3 scalar settings, then check for nonzero SR
rows. That check can pass with synthetic records. Load the same fitted bundle into the C++
setup for both backends and require exact typed labels, preserved input charges and matching
resolved per-atom SR fields/configuration across Python, C++ and packed FP32 device buffers.
Make synthetic parameters explicit fixture inputs. Test missing and malformed data, unknown
and inactive types, and successive in-process initialization. PN builder errors still call
`exit(0)` in `makeSecondNeighsPN*` and `setupPNMetadataUFF`. Require nonzero failures in the
negative tests, including malformed typed input and a deliberately overfull exclusion row.

1. **Close isolated host parity before opening PBC.** In `MolWorld_sp3::eval`, the UFF branch
   binds `nb=ffu`, then the exclusion path dispatches through `ffl.evalPNNonBond_ex2_atom`
   when PN is configured. `MMFF_lib.cpp::_uff_eval_E` reaches this branch from `run_FIRE`.
   The multi API's UFF CPU run modes instead call UFF's legacy LJ routines. On GPU,
   `eval_UFF_ocl` (including `scan` and `solve_multi`) calls bonded `OCL_UFF::eval`, while
   `run_uff_ocl` enqueues PN first. Its `Fconv` is unused and it returns the step budget.
   Give both bonded backends a shared CPU PN nonbond evaluator using the active backend's
   buffers. Reuse an ordered GPU force evaluation for UFF scans and steps, exposing nonbonded
   and bonded totals at the same frozen coordinates. Reject remaining unsupported PN modes.
   Also route C++ OpenCL MMFFsp3 to the PN bonded law selected by Python (`getMMFFf4PN` and
   force assembly), or prove equivalent energies and forces with its own assembly path.
   Validate one displaced multi-molecule fixture with eligible, interacting mixed pairs and
   nonzero H2. Compare isolated channels, all real/dummy forces and MMFF pi tangent forces,
   followed by one step and a fresh force evaluation at the returned geometry. Use two
   distinct replicas and verify disabled-mode behavior. All real–real pairs in a water monomer
   are excluded at 1–2/1–3. A sigma hole and the opposite H are four atoms apart along the
   bond graph and can be eligible for SR, but a nonzero total force in the smoke test can
   come entirely from bonded terms. Assert the nonzero PN increment independently.

2. **Repair the shared periodic exclusion contract (#45–#47).** Fresh on GTX 1650,
   `python3 -B -u test_pbc_oracle.py chain_1_3` initially failed in
   `MolecularDynamics._pn_pack_preflight` (encoded keys checked as bare atom IDs).
   **Fixed 2026-12-03:** preflight decodes `((ipbc+1)<<24)|atom`; `chain_1_3` PASS
   (|dE|~5e-9). Remaining work: pack/validate one canonical representation at setup.
   Compose integer lattice offsets along the two bonds, deduplicate `(atom, image)` pairs,
   preserve multiple images of the same atom, and sort atom-major then image-minor for the
   GPU merge walk. Test reciprocal image signs, unrelated images retained, triclinic cells,
   and image/count limits. The CPU evaluator currently treats all negative keys as a row
   terminator, so the existing signed encoding requires a range bound or consistent unsigned
   decoding/comparison before enabling larger windows. Verify both bonded and nonbonded
   paths at real entry points. Specify wrapping/reimaging together with the finite Coulomb
   image window. Check exact common-translation invariance, short-range image equivalence,
   against the *same* finite sum when needed. **Charged-cell convergence is deprioritized** —
   prefer neutral/charge-balanced cells; do not block production on charged-cell studies
   (see `done/scale_systems_and_pbc_status.md`).

3. **Strengthen scientific gates (#25, #27–#29, #42).** The archived matrix has 160 evaluated
   rows (80 fragment-order mirror pairs equal at CSV precision) and 38 HF skips. The current
   gate checks only finite model energies and discovers its expected set from files present.
   Require a frozen expected site/slice manifest, finite reference energies, strictly increasing
   unique separations, valid fragment bounds, and an explicit permitted-skip list. Remove the
   unconditional HF skip when typed data and a mapping are supplied. Include site and orientation
   in per-curve output keys. Preserve rigid-translation and typing checks. Attribute the DFT
   residual to the fit case by case via FitREQH, starting with HCOOH-A2/NH3 (81.15 meV RMS,
   273.06 meV max). **Checked 2026-12-03:** GPU↔FitREQH RMS 0.0002 meV on that pair → DFT
   residual is fit error, not implementation. The G4.3 force check differences float32 GPU energy at one `h` and tests
   real atoms only. Add independent float64 frozen-force comparison on real and dummy sites,
   a step-size sweep, absolute plus relative gates, and force and torque balance in isolated
   systems. For UFF, test angular equilibrium, curvature and forces across out-of-plane
   displacements. The current azimuth term repeats full stiffness `Ksp*3` per real wing;
   validate the resulting collective curvature as coordination varies. UFF's `K(1+cos θ)`
   and MMFFsp3's `k(1−sin(θ/2))` have quadratic coefficients `K/2` and `k/8`, respectively.
   Equal numeric stiffness is therefore not equal small-angle response. G5 subtracts unrelaxed
   monomer energies. The water trimer ended at −0.0454 eV on this definition with a maximum
   force component of 3.31 eV/Å. For HCOOH, use matched objectives and record interaction
   energy at frozen fragment geometries, monomer deformation relative to separately converged
   monomers, and final binding energy. Verify both H-bond distances, O–C–O–H torsion and the
   same force stopping rule for cyclic and single poses. Retain the isolated HCOOH remeasurement
   in F.3 as evidence for keeping the current exclusion policy.

4. **Profile the production path after parity (#48–#50).** The isolated fused/split test passes
   freshly on GTX 1650 (largest force-component difference `5.96e-8 eV/Å`, reported energy
   difference zero). Retain coalesced float4 tile reads, uniform workgroup barriers, and one
   gather writer per destination using FP32 and no force atomics. Do an isolated benchmark
   before #45–#47 close, then add periodic rows once those gates pass. Measure cold build,
   setup, steady-state enqueue, device event time by pass, transfers/checkpoints and wall time
   to an equivalent force threshold. `evaluate_pair` currently repeats `pack_system` for every
   scan frame, including static topology and PN parameters. The UFF `run` wrapper likewise
   repacks every replica and transfers parameters on each call. Cache compiled variants and
   kernel objects by actual computation contract, validate and upload static data on setup or
   change, and batch frames/steps with resident buffers. Compare identical inputs and stopping
   criteria at matched precision. Record dummy fraction, candidate/accepted pair counts,
   image-window size, memory budgets and launch/tile shapes. For larger assemblies, measure a
   cutoff-aware source list for finite-range SR against dense tiles. Treat real–real Coulomb
   as a separate scaling problem. On CPU, remove the per-candidate initialization of a
   512-element exclusion mask from the all-pairs path by walking sorted exclusions.

The review used current source, archived matrix/assembly artifacts and short existing tests.
`test_pbc_oracle.py selftest` passed on CPU. The periodic host failure above is reproducible
with the current source. Several scripts cited in the task ledger and `done/task_master.md`
were untracked in this checkout. Include the relevant scripts, input revisions and acceptance
commands with the implementation so the evidence can be reproduced from a clean checkout.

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

Facts: `UFF.h`/`UFF.cl` = bonds+angles+dihedrals+inversions (no pi). PN nonbond kernels stay
bonded-model-independent. **Route chosen:** shared `MM::Builder` construction (epairs + sort
dummies-tail) → `UFFBuilder::assignUFFparams_PN` + `toUFF` + `setupPNMetadataUFF` (not a separate
UFF construction stack).

1. **Construction SHARED** — **DONE starter**: `makeMMFFs` `bUFF&&bPNLayout` → sort +
   `assignUFFparams_PN` + `toUFF` + PN metadata on `ffu`. Verbatim Paolo types (no `assignUFFtypes_*`).
2. **Restraint generation** — **DONE**: bonds+Ass angles + **Ksp→UFF azimuth** (2026-12-03):
   `assignUFFparams_azimuth_PN` (E–host–R–W planar n=2,d=−1, k=Ksp×Ksp_Scale=3) for type.npi>0
   hosts; `assignUFFparams_inversions_PN` for real nbond==3 + npi>0. npi=0 hosts (water) get
   none. Caveat fixed earlier: Bond.order≥1 before calcrij.
3. **Export/layout** — **DONE starter**: dummies as UFF DOFs; excl/epairHost/srParams on `ffu`.
4. **Host/driver** — **DONE GPU smoke 2026-12-03:** `OCL_UFF::makeKernels_PN` + split/fused setup;
   `validatePNActiveForEval` allows UFF (subtract flags via `ffu`); `run_uff_ocl` force order is
   clear → PN (overwrite) → bonded ADD (UFF.cl bonds `+=`); multi init no longer overwrites PN
   `Rdamp`/`α`; `iParalel=3` → `run_uff_ocl`.
5. **Testing** — **DONE** `test_uff_pn_build.py`, `test_uff_pn_azimuth.py`, `test_uff_pn_gpu_smoke.py`.
   Oracle scan parity / full matrix still deferred (F.6 / #27).
6. **python orchestration** — ctypes/`bUFF` path used; no python UFF builder needed for starter.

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
