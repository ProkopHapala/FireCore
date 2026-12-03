---
type: TaskMaster
title: H-bond epair corrections — campaign inventory (done/open)
description: Living ledger of all HbondEpair workstreams — original multi-agent waves plus production, generalization, C++ parity, UFF
tags: [FitREQ_PN, epair, orchestration, task-master, inventory]
timestamp: 2026-12-03
contract_version: 4
status: inventory-live-v1-open-pbc-prod-and-scale-perf
---

# HbondEpair — task master (inventory)

Living done/open ledger for the whole H-bond / FitREQ_PN campaign. Original multi-agent packets and contracts (C1–C5) remain below as the frozen v1 record. Checkboxes use `[*]` = done / closed, `[ ]` = open. Cross-refs: [production_completion_plan.md](production_completion_plan.md), [generalization_plan.md](../generalization_plan.md), [design_axioms_and_architecture.md](../design_axioms_and_architecture.md).

## Campaign inventory (2026-12-03)

### Phase 0 — Gate / contracts

0. [*] Gate 0 C1 decisions frozen (SR4 initially; later production = SR3+H2+Rdamp=0+α=1.6). Contract v4.

### Phase 1 — Multi-agent v1 waves (isolated PN, synthetic coeffs) — ALL CLOSED 2026-12-01

1. [*] A1 CPU radial evaluators (`agent01_sr_evaluators_cpu.md`)
2. [*] A2 OpenCL radial evaluators (`agent02_sr_evaluators_ocl.md`)
3. [*] A3 Topology / layout (`agent03_topology.md`) — clone excl deep-copy fixed; v1 sigma-holes deferred then restored in production phase
4. [*] A4 Reference goldens (`agent04_goldens.md`)
5. [*] A5 OpenCL baseline + real-only pass (`agent05_gpu_baseline.md`)
6. [*] A6 CPU integration (`agent06_cpu_integration.md`) — D5 REQ.y mixing fix
7. [*] A7 Fused OpenCL (`agent07_gpu_fused.md`)
8. [*] A8 Split OpenCL (`agent08_gpu_split.md`) — fused↔split device PASS
9. [*] A9 C++/Python OpenCL host integration (`agent09_python_driver.md`) — 13/13 driver tests
10. [*] A10 End-to-end parity (`agent10_validation_parity.md`)
11. [*] A11 Benchmarks (`agent11_benchmarks.md`) — split preferred above ~40 atoms/sys
12. [*] Final v1 integration + supported-scope record
13. [*] PBC follow-up (`pbc_followup_design.md`) — image-aware excl keys; oracle matrix PASS

### Phase 2 — Production completion (Paolo SR3+H2+sigma holes) — [production_completion_plan.md](production_completion_plan.md)

14. [*] S1 SR3 kernel mixing oracle-validated (~5e-6)
15. [*] S2 Native typed+charged xyz pipeline (Paolo AtomTypes / mol_xyzs)
16. [*] S3 Sigma holes via typed donor-H nodes; 180° angle singularity fix; ndum=8 water dimer
17. [*] S4 H2 isotropic Morse attractive-branch correction (GPU + oracle)
18. [*] S5 CPU SR3+H2 / production config unlock — closed by later C++ work (F.2): `setPNConfig`/`validatePNConfig`/`makeKernels_PN` SR3+SR_MIX_SR3; Rdamp=0 α=1.6; `test_cpp_production_relax.py` PASS
19. [*] S6 Water dimer scan acceptance vs wb97m (−0.1914 vs −0.1927 eV @ 2.00 Å)

### Phase 3 — Generalization (any-molecule / scans) — [generalization_plan.md](../generalization_plan.md)

20. [*] G1 Parameter bundle `EpairTypes.dat` + strict loader (`paolo_sr.py`)
21. [*] G2 Generic builder/driver (`epair_system.py`, `test_build_monomers.py` 10/10); typed donor-H exemption; carbonyl local-frame fix
22. [*] G3 Intramolecular policy characterization — HCOOH monomer ablation; **decision keep 1–2/1–3 excl as-is** (`test_intramolecular_hbond_distortion.py`)
23. [*] G4.1 Scan harness + type map (`ScanTypeMap.dat`, charge-fingerprint → frozen map)
24. [*] G4.2 Fitref-oracle starter — 4/4 then 6/6 pair oracle PASS @ ≤0.001 meV
25. [*] G4.3 Float64 oracle tolerances / channel-level force decomposition — `test_g43_channel_forces.py` PASS (water RMS 0.0002 meV ≤0.02; H_N collision pair ≤0.5; channel additivity + FD plateau; 3 seeded perm freezes)
26. [*] G4.4 Partial scan matrix (selected pairs + angular slices); HCOOH cyclic anomaly closed by carbonyl frame fix
27. [*] G4.4 Full 198-pair wb97m-split matrix — `eval_scan_matrix.py --full`: **160 evaluated ok** / **38 skipped** (`no_monomer`, mostly HF — not physics-validated), 0 hard fail, **10.7 s**; CSV `out_scan/matrix_summary_full198.csv`. Gate = finite eval only; GPU↔DFT rms informational (fit-dominated; worst RMS ~81 meV / max ~273 meV on HCOOH-A2/NH3)
28. [*] G5 starter assembly ranking — cyclic vs single HCOOH dimer (`test_g5_hcooh_ranking.py` −0.73 vs −0.45 eV)
29. [*] G5 fuller assemblies — `test_g5_assemblies.py` PASS (hetero H2O↔HCONH2, CH2O–H2O, NH3–H2O + H2O trimer; movies `out_g5/movies/`); planar-N still #30
30. [ ] Planar conjugated-N epair policy — PARKED until Paolo discussion

### Phase 4 — C++ MMFFsp3 parity + production driver — [design_axioms_and_architecture.md](../design_axioms_and_architecture.md) F/G.1

31. [*] G.1.1–G.1.10 C++↔python topology parity — `test_topology_typed.py` **10/10 PASS**
32. [*] F.2 C++ production driver SR3 unlock + smoke (`test_cpp_production_relax.py`)
33. [*] F.3 Intramolecular exclusion re-measure (HCOOH) — keep excl
34. [*] F.4 G5 ranking starter (same as #28)
35. [*] CPU `eval_check` NaN under bPNLayout — root cause: Ass=180 sigma-hole → `evalAngleCosHalf` `fr/=4*c*s` at θ=180; fixed via `evalAngleCosHalf_linearEq` + `_dispatch` (legacy body untouched); `ffl.eval_check()` re-enabled; H2O/HCOOH/… + topology 10/10 PASS
36. [*] Per-channel/force parity + bond-transfer permutation freeze — covered by `test_g43_channel_forces.py` (additivity/FD + 3 perms; |dE|~1e-8 eV)
37. [*] Perf: GPU context reuse — `eval_scan_pairs._get_shared_md` (matrix 160 pairs / 10.7 s); FIRE polish — CPU UFF must use `run_FIRE` (`run(dt=-1)` pre-existing-unstable cdamp=2); GPU UFF uses damped `run_uff_ocl`

### Phase 5 — UFF path (axiom 1: shared construction, UFF-native restraints) — F.5 / G.2

38. [*] UFF+PN shared construction — `assignUFFparams_PN` / `setupPNMetadataUFF` / dummies-tail sort
39. [*] Epair bond+Ass-angle restraints (Lepair/Kepair; Ass≈180 → linear cosine); Bond.order≥1 before calcrij
40. [*] CPU UFF+PN smoke — `test_uff_pn_build.py` PASS (FIRE; typed H2O ndum=4)
41. [*] **GPU PN under UFF** — `OCL_UFF::makeKernels_PN` + `run_uff_ocl` (clear→PN→bonded ADD); validatePN allows UFF; Rdamp/α preserved; `test_uff_pn_gpu_smoke.py` PASS (Fmax finite nonzero)
42. [*] UFF sp2 azimuth dihedrals/inversions — `assignUFFparams_azimuth_PN` (E–host–R–W, n=2,d=−1, k=Ksp×3) + `assignUFFparams_inversions_PN` (type.npi>0, nbond==3); `test_uff_pn_azimuth.py` PASS (H2O 0 dih; CH2O/HCOOH 4 dih + 6 inv)
43. [*] PN xyz movies batch — `make_all_xyz_movies.py` → `out_relax/movies_xyz/` (monomers + pairs + UFF+PN H2O); G5 extras in `out_g5/movies/`
44. [*] Deferred-end package closed 2026-12-03 except Paolo #30 — see #25/#27/#29/#36/#37

### Phase 5b — Isolated release blockers (BEFORE Phase 6/7) — from production readiness review

Order: **fitted inputs + isolated host parity first**, then qualify PBC, then benchmark verified paths.
Full acceptance text: [design_axioms_and_architecture.md §Production readiness](../design_axioms_and_architecture.md).

54. [ ] **C++ fitted-bundle loader** — Python loads `EpairTypes.dat`; C++ `loadSRTypeRecord` still defaults to synthetic table + parent walk. Smoke tests checking nonzero SR rows can PASS on synthetic data. Require same fitted bundle, resolved atom types, input charges, and per-atom SR coeffs across Python/C++/FP32 device buffers. Synthetic params only as explicit fixtures. Negative tests: missing/malformed/unknown/inactive types; successive in-process init.
55. [ ] **Shared PN evaluation contract (MMFF + UFF)** — UFF CPU FIRE currently hits MMFF PN nonbond from a UFF calc; multi UFF CPU run modes use legacy LJ; GPU `eval_UFF_ocl`/scan is bonded-only while `run_uff_ocl` adds PN and ignores `Fconv`. One shared PN evaluator on active-backend buffers; ordered GPU force eval exposing nonbond+bonded totals at identical frozen coords; C++ MMFFsp3 bonded dispatch vs Python `getMMFFf4PN`. Gate: displaced multi-molecule fixture with mixed pairs + nonzero H2 — channel energies and **every** force component (real+dummy; MMFF pi tangents); assert PN increment ≠ bonded-only. Two replicas + disabled-mode check.
56. [ ] **Scientific acceptance gates** — frozen site/slice manifest; FitREQH-attribute DFT residuals case-by-case (HCOOH-A2/NH3 done: GPU↔FitREQH 0.0002 meV → 81 meV DFT residual is **fit**, not impl); continue for other high-RMS pairs; float64 frozen-force + step-size sweep + torque balance; HCOOH deformation = relaxed-dimer fragment vs separately converged monomer under same objective; G5 soft Fmax/bind gates are smoke only until then. UFF azimuth collective curvature vs coordination.

### Phase 6 — Production PBC + epair (MMFFsp3 and UFF) — NEW 2026-12-03

v1 item #13 closed **kernel/oracle** PBC under synthetic fixtures — not production periodic assembly.
Builder still does not auto-compose boundary-crossing 1–3 excl keys.

45. [ ] **PBC production MMFFsp3+PN** — SR3+H2+sigma-holes under nonzero `nPBC` on C++ MMFFsp3 driver. Image-aware 1–2/1–3 (+ dummy) excl composition; neighCell reciprocity. Lift or document pyOpenCL `_pn_preflight_step` PBC reject for `run_step_PN`. Gate: CPU↔GPU↔explicit-image oracle; wrap equivalence; excl overflow / image OOB fail-loud.
46. [ ] **PBC production UFF+PN** — same under UFF + `run_uff_ocl`. Parity vs MMFFsp3 on identical PN nonbond state (not smoke Fmax).
47. [ ] **PBC topology contract + scenarios** — one canonical pack/validate for reciprocal image offsets, composed 1–3, row ordering, key limits; charged-cell parity on the *same* finite image window (convergence separate). Scenarios: water box/ice, hetero across face, straddling 1–3 chain. `chain_1_3` host preflight fixed 2026-12-03 (image-key decode); keep as regression.

### Phase 7 — Scale performance (C++ OpenCL driver primary) — NEW 2026-12-03

Prerequisite: #54–#55 closed (and isolated fused/split already agrees ~6e-8 eV/Å). Keep tiled FP32 gather, coalesced reads, no force atomics.

48. [ ] **C++ OpenCL scale benchmark harness** — 50–1000 atoms/replica × 100–5000 replicas; split/fused; nPBC=0 + one small nPBC. Report cold build, setup, steady enqueue, **device event time by pass**, transfers, wall-to-force-threshold. `out_bench/`.
49. [ ] **Performance optimization** — measure repeated host packing/upload of **static** data (Python `evaluate_pair` re-packs every frame; UFF `run` re-packs replicas) separately from device time. Cache programs/kernel objects; upload static on setup/change; resident buffers. Then act on measured bottlenecks only.
50. [ ] **pyOpenCL overhead check** — same workload vs C++; do not block C++ opts.

### Hygiene from reviews (2026-12-03)

51. [*] PN-path `exit(0)` → `exit(1)`: `OCL_UFF`, `MolWorld_sp3_multi` PN, `Forces.h` linearEq, `MMFFBuilder` `makeSecondNeighsPN*` / `setupPNMetadata*`. Broader MolWorld/UFF `exit(0)` debt remains (#53).
52. [*] Clarified `parse_pair_name` = frag0/frag1 species.
53. [ ] Audit remaining ERROR→`exit(0)`; tighten G5 when references exist.
57. [*] `_pn_pack_preflight` accepts image-encoded excl keys — `test_pbc_oracle.py chain_1_3` PASS on GTX 1650 after fix.

### Active next

→ **First:** #54 fitted C++ bundle, #55 shared PN eval contract, #56 scientific gates.
→ **Then:** #45–#47 production PBC; **then** #48–#50 scale perf.
→ Parked: **#30** planar-N (Paolo).

---

## Agent dispatch checklist — original waves (historical; all accepted)

Packets remain under `done/` for provenance. Do not re-dispatch closed waves.

### Gate 0 — user approval

0. [*] Coordinator records approved C1 values, parameter/fixture provenance and baseline before dispatching implementation. — APPROVED by USER 2026-12-01, values and the exponential-repulsion clarification are recorded in C1 (contract v4).

### Wave 1 — independent component work

1. [*] Agent_1, execute [CPU radial evaluators](agent01_sr_evaluators_cpu.md).
2. [*] Agent_2, execute [OpenCL radial evaluators](agent02_sr_evaluators_ocl.md).
3. [*] Agent_3, execute [Topology and layout](agent03_topology.md).
4. [*] Agent_4, execute [Reference goldens](agent04_goldens.md).
5. [*] Agent_5, execute [OpenCL baseline and real-only pass](agent05_gpu_baseline.md).

### Wave 2 — independent backend work on accepted inputs

6. [*] Agent_6, execute [CPU integration](agent06_cpu_integration.md).
7. [*] Agent_7, execute [Fused OpenCL](agent07_gpu_fused.md).
8. [*] Agent_8, execute [Split OpenCL](agent08_gpu_split.md).

### Wave 3 — host integration

9. [*] Agent_9, execute [C++ and Python OpenCL host integration](agent09_python_driver.md).

### Wave 4 — independent correctness verdict

10. [*] Agent_10, execute [End-to-end parity](agent10_validation_parity.md).

### Wave 5 — performance after parity

11. [*] Agent_11, execute [Benchmarks](agent11_benchmarks.md).

### Final integration

12. [*] Coordinator final integration + PBC follow-up. v1 CLOSED 2026-12-01; PBC COMPLETE 2026-12-01.

Dependency graph (historical): `A1+A3+A4 → A6`, `A2+A3+A5 → A7|A8`, `A6+A7+A8 → A9 → A10 → A11 → final → PBC`.

## C1. Decisions approved at Gate 0 (USER, 2026-12-01 — frozen)

| Decision | APPROVED value |
|---|---|
| D1. Model and fitted parameter bundle | SR4 with `m=n=2`, cutoff 1.5 Å for first production integration. Explicit SR1–SR9 evaluators retained for isolated tests. **Develop with arbitrary/synthetic test coefficients** — Paolo's fitted bundle will be supplied later and dropped into the same type-keyed loader; do NOT block development on real parameters. When the real bundle arrives record its hash, type mapping, scales, units and fitted lever arm. |
| D2. Radial specialization | One radial law per invocation, compile-time direct evaluator. Production v1 exposes only SR4. Other evaluators in isolated tests only. |
| D3. Intramolecular SR | **ALLOWED** — epairs interact intramolecularly exactly like ordinary nonbonded pairs, using the SAME exclusion mechanism as normal pairwise nonbonded (`_ex2` exclusion rows: directly bonded 1–2 and 1–3 neighbors excluded). No whole-molecule exclusion. Standard rows exclude the dummy–host bond and atoms two bonds from the dummy, including hydrogens directly bonded to its host. Other nearby contacts can still be eligible. If an identified contact needs protection, add explicit reciprocal entries to the same PN exclusion rows during setup and test them. Use graph distance and explicit keys rather than a blanket hydrogen or distance rule. ABI consequence: `moleculeId`/`includeIntraSR` are dropped from all kernel arguments and transport. |
| D4. Dummy electrostatics | **Dummies carry exactly zero charge — no charge transfer, host charges unchanged.** Intentional deviation from FitREQH (which can fit dummy charges): the model is purely short-range by user decision. Golden generation (A4) must configure the reference with zero dummy charges / disabled charge transfer to match. |
| D5. Real–real baseline | **Exponential repulsion in the new PN real–real path.** Use the common Morse plus damped Coulomb implementation specified in C2 for v1. Morse is the implementation choice for this plan and uses synthetic parameters initially. Exclude both the LJ r⁻¹² repulsion and the separate legacy H correction from the PN path. Dummy–real remains SR only. Legacy evaluators and dispatch stay intact. |
| D6. Attachment | **Spring-capped dummies — normal bonded terms, both radial and angular, stiffness values similar to other atoms** (not extra-stiff). No rigid reconstruction, no Jacobian redistribution. Frozen reference fixtures still use exact reconstructed coordinates. |
| D7. Pair classes and comparison | Under PN, mixed pairs get only SR, dummy–dummy is exactly zero, real–real uses D5. A7 and A8 must enumerate the same allowed pairs and evaluate the same D5 term. |
| D8. Supported entry points and PBC | **v1: isolated nonperiodic MMFF**, CPU and C++/Python OpenCL, without surface/GridFF. **PBC is approved fast-follow scope immediately after** — kernels must be designed PBC-ready (ABI keeps `nPBC`/`lvecs`; no design decision may preclude periodic images). The periodic image oracle and exclusion-key questions belong to the PBC follow-up task, not v1 validation. Reject unsupported PN modes at setup. |
| D9. Layout | Stable opt-in `[nodes][physical caps][dummies]` order with typed dummy identity and explicit permutations. H nodes stay in the node prefix. Source filtering uses fitted real weights, including active heavy atoms. |

## C2. Radial contract

**FitREQH is the physics oracle.** A4 may use `fillTempArrays()` once to capture reference positions and effective charges, then calls the energy evaluator directly for perturbed fixtures. MD uses its own state and evaluates the analytical energy and Cartesian force. Keep fitting samples, parameter derivatives, fragment-energy loops, scratch reconstruction and component scans in the reference harness. For approved spring caps, initialize coordinates once and advance the sites in the normal bonded/integration path. If rigid sites are approved instead, plan device-side geometry and Jacobian gather separately.

[Review §1.3](../../DevNotes/Hbond_epair_implementation_review.md#13-explicit-cartesian-forces-for-sr1sr9) defines the laws, reference clipping constants, domains and overlap limits. With `dp=rj-ri`, output `F_i=dp*(dE/dr)/r`. SR4 forms `A=sEpairs*eAmplitude0*realWeight` and `B=sEpairs*eAmplitude1*realWeight`. Scale once. For the other laws use the mixed amplitude and dummy-only radial scale. Fold the SR5/8 inverse normalization into the mixed amplitude at setup or load it as an already-computed per-type factor. Keep one energy definition per evaluator. For v1 SR4, C++ takes `(dp,f,A,B,SRcut)` and returns energy. OpenCL takes `(float3 dp,float A,float B,float iSRcut2)` and returns `(F_i.xyz,E)`. At and beyond the cutoff return exact zeros. Host setup validates finite parameters and model domains. Cusp overlap rejection for the other models needs explicit error evidence in validation. SR4 overlap is finite and has zero force.

### D5 real–real energy and force

Use the same expression in separate CPU and OpenCL PN evaluators. With `dp=rj-ri`, `r=abs(dp)>0`, `Rij=Ri+Rj`, `epsij=sqrt(eps_i)*sqrt(eps_j)`, `Qij=Qi*Qj`, and `u=exp(-alpha*(r-Rij))`, compute

```text
Ec    = COULOMB_CONST*Qij/sqrt(r²+Rdamp²)
E     = epsij*(u*u-2*u) + Ec
F_i   = dp*(-2*alpha*epsij*u*(u-1)/r - Ec/(r²+Rdamp²))
F_j   = -F_i
```

Use a finite positive `alpha` in Å⁻¹ and the same configured damping and units on both backends. Pass the positive exponent magnitude explicitly. In the new PN kernel entries use a dedicated parameter value in the existing argument slot `GFFParams`, with x=`Rdamp`, y=`alpha`, z=w=0. Keep the separately bound legacy arguments untouched. Validate energy and force for compression, at the Morse minimum with charges off, in the attractive region, and for charge-only cases. Differentiate the production expression independently. Reject an undefined exact-overlap direction explicitly in validation. FitREQH's serial point-Coulomb and H2 terms are separate reference options.

## C3. Topology and transport ABI

- `natoms`, `nnode`, `nvec=natoms+nnode` and `idum0` define the ranges. `ndum=natoms-idum0`. Keep dummy→host and inverse atom permutations available to the owning topology and bindings. Validate each intentional rebuild, copy and replica. C++ and standalone Python share the exported representation.
- Use separate atom-stride SR records with xyz = `(eAmplitude0,eAmplitude1,realWeight)` for the integrated SR4 variant. The unused components of each role are zero. The fourth lane is zero. Use `Quat4d`/float64 on CPU and aligned `float4` on GPU. Keep legacy REQH, including its type-specific charge and H meanings, independent of SR fields. Per approved D4, dummy charges remain exactly zero and no charge transfer is ever applied. Initialize coefficient buffers from the type-keyed mapping (synthetic test table until the real bundle arrives per D1) and reject missing active type data. A9 packs per system from that system's state.
- Keep atom-stride nonperiodic exclusion rows at 16 sorted unique atom IDs padded by `-1`. Build both directions from the graph after permutation and add any explicit D3 entries at setup. Fail on overflow. Per approved D3, these exclusions are the ENTIRE eligibility policy — intramolecular SR beyond them is allowed; there are no molecule IDs anywhere in the transport or kernel ABI.
- C++ and Python use the same validated homogeneous rectangle for `natoms,nnode,idum0` per batch. Roles, parameters and exclusions use atom stride. Positions and forces use vector stride. Preserve original order and behavior in disabled mode. Keep builder-indexed consumers on a consistent permutation for positions, REQ export, charges, constraints, groups, torsions, displays and fragment ranges.

## C4. Acceptance and fixture contract

1. **Independent reference.** Frozen water dimer and an available halide/organic geometry with documented provenance, plus synthetic pair/graph cases. Use shared synthetic coefficients and charges for the initial numerical parity gates. Geometry provenance and coefficient provenance are separate. Fixtures contain exact positions (including reconstructed dummies), roles, hosts, types, effective charges, scales and component energies. Per approved D4 the reference must be configured with zero dummy charges / disabled charge transfer. Verify the SR/Hcorr channels with single-term reference runs. Finite-difference the reference at fixed independent atom coordinates for the SR force oracle. A4’s archived full FitREQH totals use point Coulomb and H2. Use the archived SR component and SR forces as the cross-fragment reference. Match the pair set and map reference types and host/site IDs explicitly. For combined production parity, use an independent v4 Morse+damped-Coulomb+SR oracle on the PN pair set, and compare CPU/OpenCL on the same buffers.
2. **Production parity.** Compare SR on/off at identical states with the PN topology fixed and only the SR scale changed. Enabled topology at zero scale still excludes dummy LJ/Coulomb. Separately test legacy feature-off through the real routes. Compare SR energy on frozen reference coordinates at matched synthetic coefficients, then CPU/GPU D5 and SR component forces and energies on identical inputs. Assert structural equalities and exact zeros exactly. Use `atol + rtol*abs(reference)`, with provisional isolated-pair limits of `1e-6 eV` and `1e-5 eV/Å` absolute plus `1e-5` relative for float32. Report per-component system thresholds calibrated against accumulation and float64 before using them to accept results. For float64 frozen SR energy start at `1e-9 eV` absolute. Record FD error versus step size and test the convergence plateau. Avoid relative-only tolerances near zeros.
3. **Runtime and physics.** Validate two endpoints, directed energy counting, total force/torque, output reuse, odd workgroup lengths, final replica, actual supported dispatch and unsupported-mode errors. Test the differentiable fixed-state production energy before integration, holding independent spring-cap coordinates fixed unless they are the perturbed DOF. Validate spring-cap radial and angular displacements, effective transverse stiffness and timestep sensitivity separately. Reuse the production bonded network for this check, since the isolated reference fit uses fixed dummy vectors. Once Paolo’s fitted bundle arrives, test geometry, angular/distance scans and binding depths on at least one held-out dimer against a pinned reference. Synthetic coefficients support software and numerical parity, with physical transfer deferred until the fitted bundle arrives. Run NVE only through a supported conservative integrator with clipping and nonconservative controls disabled, and only if reporting genuine MD stability.

## C5. OpenCL ABI and pass ownership

- Keep existing C++ evaluator and kernel names, signatures, bodies and default dispatch intact for this feature. Add a dedicated PN CPU evaluator (for example `evalPNNonBond_ex2_atom`), opt-in setup/dispatch helpers, and separately named OpenCL kernels. Select the PN entry point outside pair loops. Reuse existing math or bonded/integration functions when their contracts match. If PN requires different bonded flags, use a separate PN setup or kernel path.
- A5 supplies `getNonBondSafe_ex2`, a separately named corrected comparator with legacy physics and energy convention. A5 also supplies `getNonBondReal_ex2` with the legacy eight inputs plus dedicated `const int idum0`. Its i launch covers all atom slots and initializes a dummy destination to zero. Its j loop ends at `idum0`. Use the D5 real–real evaluator. The comparator and the real-only pass use the corrected traversal in a small PN source. They leave the shipped legacy sources untouched. Check the same real-subset pair counts and compare each real–real law against its own force and energy oracle.
- A7 exposes `getNonBondPN_ex2`. A8 exposes `addEpairPN_ex2`. For both use the same ordered arguments `(nDOFs, apos, aforce, REQs, excl, lvecs, nPBC, GFFParams, idum0, srParams, iSRcut2, sEpairs)` — contract v4: `moleculeId`/`includeIntraSR` REMOVED per approved D3 (exclusions are the whole eligibility policy). Legacy arguments retain their types. New arguments are `int, __global const float4*, float, float`. SR-only accepts the common ABI and reads only the inputs it needs. Reserve shared vector lanes for existing uses.
- A2 provides the inline source `EpairSR.cl` and a compiler macro mapping `SR_EVAL` to the selected evaluator. Use the same source and `-D` options in both hosts. Reuse shared OpenCL loading/build facilities and resolve includes or explicit source composition from repository paths, independent of process cwd. Validate actual build on both hosts. Keep complete source, dependency hashes, options and build logs. Guard PN-only entry points in shared sources so compiling the legacy program without `SR_EVAL` still succeeds. In-memory program handles are context-scoped. Cache keys also include device/driver, complete source and build options, model/exponents and tile constants. Runtime numeric updates do not rebuild unless a value is a specialization constant.
- Fused overwrites atom force/energy once. Split runs real-only initialization, then adds a single SR contribution per destination, with command ordering or events, before bonded/recoil and integration. Each SR endpoint is gathered, and directed-pair energy contributes half per visit in the new PN outputs. Full forces on each endpoint. Keep the unhalved directed energy convention in the legacy kernel. Compare against PN half-share output only after normalizing the totals. Validate initialization of consumed pi/recoil slots in the bonded path. No atomic writes or cross-group read/modify/write.
- Use local y=1 and x=32 initially for current 32-entry tiles. Keep the two tile barriers workgroup-uniform. For a split tile width `L`, launch x as `round_up(idum0,L) + round_up(natoms-idum0,L)` and y as `nSystems`. Map the first padded span to real destinations and the second to dummy destinations, guarding each span before forming any i-side address. Each group has one source range. Skip a zero-sized dispatch on the host. Padded lanes guard i reads/stores and still cooperate in loads and fences. Compare direct/cache-backed SR reads as a performance variant when supported.

### MD working set and performance comparisons

- Topology, exclusions and type-to-coefficient mapping are setup data. Precompute squared-cutoff constants and SR5/8 normalization when inputs change. Preallocate resident buffers. Build, reorder and pack the PN arrays during preparation/setup, before entering MD. Rebuild the layout only at an explicit setup boundary for a new topology or parameter configuration. Integrate and read current positions directly in the chosen resident layout, with no per-step repacking, duplicating live position arrays, host copies, parameter upload, or compilation. Run validation readbacks outside steady-state timing.
- The initial atom-stride ABI is a testable baseline. Keep official atom IDs and offsets stable across steps. Contiguous physical cap/H ranges can help where topology permits, but source eligibility comes from the fitted weights. For dense gather compare contiguous streams and staging only the positions and parameters needed by that tile. A short SR span may favor direct cached reads. Setup-time compact amplitude/weight arrays and active-real source index lists are allowed. For active-real sources, use a contiguous span in the setup layout where possible, or store stable indices into the live position buffer. Measure the tradeoff between contiguous access and indexed gather without introducing a position-copy step. Compare by source span, cutoff hit rate and batch occupancy.
- Dense split and fused traverse the mixed candidates with directed gather. For large systems, test an SR cell/Verlet gather only if measured candidate rejections dominate. Reuse existing resident neighbor infrastructure where its cutoff and topology semantics match. Account for any candidate-list rebuild and dummy motion, and validate exact pair sets. Treat candidate-list maintenance as separate from atom layout; keep the atom arrays in their setup layout. Keep owner-written counts/fills/partial reductions and atomic-free force outputs. A separate dense real–real pass can still dominate total time.

### Approved PBC follow-up

Start after A10 accepts isolated CPU/OpenCL parity. The coordinator assigns the PN topology, kernel and host files after the isolated handoffs. A11 can use the accepted isolated snapshot, with GPU sessions serialized. The fitted parameter delivery is independent of this work.

1. Define the supported image/cutoff and real-charge electrostatics convention before enabling periodic PN. Keep the v1 isolated kernels separately named or independently specialized. Share D5/SR evaluators with the PBC variants.
2. Enumerate lattice images from the actual cell and requested extents. Define the zero/self-image policy. Use signed, image-aware exclusion keys, compose both bond translations for 1–3, and validate reciprocal `(i,j,T) ↔ (j,i,-T)` entries. Preserve multiple valid image keys for one partner. The legacy fixed 3×3 loop and atom-ID-only exclusion lookup are reference context for this work.
3. Before enabling periodic dispatch, compare exact pair/image sets, energies and forces with an independent explicit-image oracle. Include a boundary-crossing 1–3 chain, additional D3 exclusions if used, wrap/translation equivalence, a nonzero z extent, and CPU/OpenCL fused/split parity. Preserve setup-only atom packing and owner-written force gathers.

## Coordination and evidence

The coordinator owns contract changes, dispatch state and acceptance. Workers send reproducible evidence, task-local artifacts under `tests/tMMFF/epair/out_a<N>/`, and unresolved issues. If a contract discrepancy changes producer/consumer behavior, record it before launching dependent work. Keep production writes inside packet ownership. No worker merges, resets or reverts another worker's work. Pin accepted snapshots before a shared file transfers. Fixture outputs belong to A4, all generated kernel evidence to the creating worker's artifact directory. Device access and timing sessions are scheduled exclusively per device.

## Coordinator ledger

| Gate | State | Evidence |
|---|---|---|
| 0 — decisions | DONE 2026-12-01 | User decisions in C1, corrected exponential D5 in contract v4, and exclusions-only eligibility |
| 1 — components | Partial evidence reviewed | A1 CPU rerun passed. A2 and A5 archived GPU results match current source hashes. A4 SR archive independently cross-checked. A3 handoff pending. |
| 2 — backends | COMPLETE 2026-12-01 | A6 corrected and retested; A7/A8 accepted; fused-vs-split same-buffer device run PASS on GTX 1650 |
| 3 — hosts | COMPLETE 2026-12-01 | A9 accepted, 13/13 driver tests, both hosts oracle-exact |
| 4 — parity | COMPLETE 2026-12-01 | A10 verdict PASS both python variants, C++ transitive closure |
| 5 — benchmark | COMPLETE 2026-12-01 | A11 sweep 44/44; split wins at scale; kernel decomposition |
| Final | v1 CLOSED; PBC follow-up COMPLETE 2026-12-01 | PBC validation matrix all PASS — see pbc_followup_design.md §5 |

## Agent reports

The coordinator records each handoff with changed files, exact commands, test outcomes, artifact paths, blockers and requested contract changes.

### Wave 1 review

- A1 radial correctness passed a fresh isolated CPU build against the pinned FitREQH header. A2 device radial parity is supported by the archived scan and composition recipe. Under C3/C5 the MD kernels mix per-site records and apply `sEpairs` once. The A2 scan recipe’s pre-mixed inputs apply to the standalone test kernel.
- A4’s five frozen archives passed independent SR4 pair-energy, total and zero-dummy-charge checks. Use the numerical SR force fields at the same frozen coordinates and pair mask. Paolo’s supplied bundle remains a later physical validation input.
- A5’s 23 archived device rows validate the corrected isolated comparator and Morse real-only pass at width 32, including half-share energy and explicit dummy clearing. The 0.837 ms at 2,000 atoms is the legacy-physics **LJ comparator** kernel-only smoke measurement on GTX 1650. Qualified end-to-end performance remains A11 work. The three older harness failures occur before useful parity. A9 needs clean real-entry-point build/dispatch smoke checks in both hosts. This review environment could not enumerate an OpenCL platform for a fresh device rerun.
- A3 has partial layout evidence for water, methanol, methane and standalone CO. The layout report explicitly leaves C++ sigma-hole construction open. Before accepting A3, verify replica clones preserve or rebuild PN exclusion rows as well as SR records and maps. The current `MMFFsp3_loc::clone` copies the PN records/maps but has no exclusion-row copy. The current world still invokes legacy charge transfer during initialization, so A6 must close D4 before force parity. The layout report does not verify charges.

### Coordinator resolution of the A3 open issues (2026-12-01)

- **Clone exclusions FIXED.** `MMFFsp3_loc::clone()` now deep-copies `excl` rows (`natoms*EXCL_MAX`) when present in the source. Verified by `/tmp/clone_probe` compile+run: exact copy, mutation-isolated (deep), `natoms=6` PASS. Rationale: `initMultiCPU` clones `ffl` per replica; without this, multi-replica CPU and any clone-based GPU packing evaluate nonbonded with null/stale exclusions.
- **Production sigma holes DEFERRED, decision recorded.** Root cause of the A3 NaN identified: `evalAngleCosHalf` computes `fr /= 4*c*s` with `c=cos(theta/2)`; an exactly-linear host-neighbor-sigma-hole angle gives `c=0` hence 0/0. Analysis: for exactly-linear equilibrium (`cs0.x=0`) the singularity cancels analytically — the derivative factor rewrites as `-(k/4)(s0/s - c0/c)`, fully regular when `c0=0`. BUT `evalAngleCosHalf` is legacy production code used by all existing MMFF evaluation and must stay bitwise untouched. Therefore: (1) v1 production does NOT auto-insert sigma holes (A3's revert stands) — no v1 golden or Wave-2 validation fixture needs them (water/methanol/CH2O-HF epairs are multi-neighbor, non-linear); (2) when sigma holes are enabled (fast-follow), the numerically-safe linear-angle evaluation must live in the PN-specific evaluator as a separately named function, never by editing legacy `evalAngleCosHalf`; (3) the standalone PN export path remains available for sigma-hole topology validation meanwhile.
- **Charge-transfer hazard confirmed real.** World init still invokes the legacy charge-transfer routine; A6 packet step 3 already mandates D4 enforcement (dummy `REQ.z` exactly zero, bitwise-stable reinit, `chargeToEpairs` inactive). No packet change needed; the reviewer's evidence elevates it from precaution to required test.
- **A3 acceptance: ACCEPTED** with the clone fix applied by coordinator and the sigma-hole limitation recorded above.

### Wave 2 review

- **A6 D5 parity blocker.** Production `MMFFparams::assignREs(..., true, ...)` stores `sqrt(EvdW)` in `REQ.y`. `MMFFsp3_loc::getMorseQ_PN` takes its square root again, while the OpenCL real-only and fused paths multiply the two stored values. A compiled probe with stored `.y=0.2,0.3`, zero charge, and `r=Ri+Rj` returned CPU `-0.244948974278 eV` against v4/OpenCL `-0.060000000000 eV`. Fix the CPU mixing and the two A6 oracles that repeat it. Include a D5-only pair test with unequal known root-well-depth inputs and pinned energy/force expectations, then rerun the production force checks. The archived frozen SR comparisons use an explicit cross-fragment mask in the C++ fixture harness and support the SR implementation. The production finite differences establish internal consistency with the implemented CPU energy.
- **A6 dispatch and handoff.** The subtraction guard rejects simultaneous PN direct exclusions and bonded nonbond subtraction. Mode-rejection logs demonstrate diagnostic and early termination, but the new error paths call `exit(0)`. Require an unsuccessful exit/explicit error in rejection tests and check the isolated no-surface contract before force work. The current mode validator does not test `bSurfAtoms` even though relaxation paths can add surface forces. Exercise active-to-disabled reinitialization in one process: the Python init default `sr_model=None` currently leaves the previous global PN setting in place. A9 must bind PN damping and exponent from the same configuration as CPU and verify distinct per-replica REQ/SR/exclusion data. Replica clone now copies exclusion rows.
- **A7 and A8 isolated GPU component evidence accepted.** Their archived cases cover 35 fused rows and 14 split rows. Source hashes match and the current composed OpenCL programs passed offline Clang syntax checking. A8’s tiled/direct result is specific to its test workload. A7’s timing against the legacy LJ comparator changes the physical law. Keep both as kernel measurements for A11 context.
- **Direct comparison added.** `python3 -u tests/tMMFF/epair/test_gpu_fused_vs_split.py` executes the fused and ordered split pipeline on the same buffers and common parameters, covering mixed padded replicas, source-range exclusion seek, zero dummies and zero SR scale. The test stopped at `PLATFORM_NOT_FOUND_KHR` here. Run it on the validation device before accepting cross-variant output parity. A10 still checks parity through both real host dispatch paths.

### A6 correction and rerun

- CPU D5 now multiplies the stored `REQ.y` values directly, as the OpenCL evaluator does. Both CPU test oracles use the same storage convention. The new analytical pair check verifies a minimum of −0.060000 eV and a compressed force of −0.166355323334 eV/Å using unequal stored root well depths.
- Python default initialization clears the prior PN model. The same-process active-to-default regression reproduces disabled energy, forces and REQs bitwise. Active PN rejects surface/GridFF and the other tested unsupported modes with status 1. The two CPU dispatch paths use an absolute energy tolerance of `1e-12 eV` for their different accumulation orders.
- Rebuilt `MMFF_lib` and ran `tests/tMMFF/epair/run_cpu_parity.py` with the ASan-enabled library. It passed all five frozen fixtures, methanol and close-water-dimer production finite differences, charge and disabled-mode checks, and five rejection cases.

### Fused-vs-split device run (coordinator, 2026-12-01)

- `python3 -u tests/tMMFF/epair/test_gpu_fused_vs_split.py` executed on the validation device (NVIDIA GeForce GTX 1650): **FUSED/SPLIT PARITY PASS**. All fixtures (mixed padded boundaries × 2 replicas, source-range exclusion seek, zero dummies), both execution orders (fused/split and split/fused), SR scales 0.0 and 0.7. Energies bit-identical (`max_abs_energy = 0.0` in every row); worst force ratio ≈ 4.4e-3, ~250× inside tolerance. The fused and split GPU paths are cross-validated on identical buffers; A10 must still confirm parity through both real host dispatch paths.
- **Wave 2 verdict: COMPLETE.** All three backends validated — CPU at machine-precision golden parity with corrected D5 mixing, fused and split GPU at component level and mutually on-device.

### Host-integration pitfalls reference (coordinator, A9)
- Force-cleaning/ordering contract, useArg mechanics, buffer layout, topology-preparation and validation-decomposition pitfalls are documented in `doc/DevNotes/GPU_nonbonded_host_pitfalls.md`. A9/A10/A11 must read it before dispatch work.

### Wave 3+4+5 execution record (coordinator, 2026-12-01)

- **A9 ACCEPTED** (commit 57c9bc84): both hosts integrated and validated, 13/13 driver tests. Python-builder epair permutation bug found+fixed (atom_types_mmff unpermuted). Pitfalls documented in doc/DevNotes/GPU_nonbonded_host_pitfalls.md — mandatory reading for any future GPU host work.
- **A10 verdict** (commits 6e9f5192, 83a75eea): PyOpenCL fused+split PASS (SR energies 0-3e-7 eV vs goldens, SR forces 0-2.3e-6 eV/A vs golden FD, FD plateau textbook at 4.1e-5, widths 31-65 bit-identical). C++ PASS by transitive closure — direct fixture injection impossible through public routes (testability limitation, follow-up: direct-injection test API). GPU hosts cannot represent nnode=0 systems (documented). Spring-cap characterization deferred as informational non-gate item.
- **A11 interim** (bench_kernels.py, 44/44 timing workers pass): split wins at scale (+29% vs fused +52% overhead at 625 atoms/sys dense water); crossover near 40 atoms/sys; SR arithmetic free (v3=v1 everywhere) — overhead is structural not arithmetic. Preliminary recommendation: split as production default above ~40 atoms. REMAINING: per-kernel event decomposition, plots, cold-build table, dummy-fraction/odd-size sweeps.

### FINAL INTEGRATION RECORD — v1 isolated PN/epair (coordinator, 2026-12-01)

**Supported scope (validated, production-usable):**
- Isolated nonperiodic MMFF with PN/epair short-range H-bond physics, SR4 model (m=n=2),
  cutoff 1.5 Å, synthetic coefficients (Paolo's fitted bundle drops into the same type-keyed
  loader later — D1). CPU and OpenCL (C++ multi-world + PyOpenCL) entry points, no surface/GridFF.
- Spring-capped dummies as independent DOFs (D6); dummy charges exactly zero, no charge
  transfer (D4); intramolecular SR via standard exclusion rows (D3); Morse+damped-Coulomb
  real-real baseline (D5); dummy-dummy exactly zero, mixed pairs SR-only (D7).
- Unsupported modes reject at setup with nonzero exit: PBC, surface/GridFF, UFF, wrong
  sr_model, missing exclusions, legacy subtraction flags combined with direct exclusions,
  heterogeneous replicas (python host).

**Measured correctness (A6/A10):**
- CPU float64 golden parity 1e-15 eV (A6, machine precision, frozen fixtures).
- GPU through real host dispatch: SR energies vs independent FitREQH goldens 0-3e-7 eV;
  SR forces vs golden FD oracle 0-2.3e-6 eV/Å; FD force plateau textbook (4.1e-5 eV/Å at
  h=1e-3); fused-vs-split bit-identical energies both hosts; widths 31-65 bit-identical;
  per-replica independence bit-exact; net force exactly zero on isolated systems.

**Measured performance (A11, GTX 1650, end-to-end production step):**
- Production default: SPLIT pipeline above ~40 atoms/system. Dense dummy-rich overhead
  +29% (split) vs +52% (fused) vs legacy at 625 atoms/sys; dummy-free +22%/+40%.
- SR arithmetic free (v3=v1 everywhere); cost is the structural epair pair space.
- GPU kernel time at 625 atoms/sys: split nonbond 0.276ms vs legacy 0.192ms (+44%);
  full step ~0.34ms vs ~0.27ms legacy.

**Legacy maintenance items (tracked separately, not v1 scope):**
1. +36% machinery gap: corrected comparator in ex2 tile machinery slower than incumbent
   legacy kernel for identical LJ physics — optimizing the tile path benefits all PN
   variants proportionally; highest-leverage future performance work.
2. Pre-existing GPU harness brokenness (A5-documented) and legacy disabled-mode nonbonded
   zeros in the multi-world path.
3. Pipeline warmup readback lag (~2 steps) — documented behavior, validation harnesses
   must warm up.
4. nnode divergence multi-world(6) vs single-world(2) builders — must be understood before
   whole-system CPU/GPU cross-validation beyond the nonbonded channel.

**v1 workstream status: CLOSED** — all waves accepted, evidence in out_a1..out_a11,

**PBC follow-up status: COMPLETE (2026-12-01)** — all acceptance items validated, commits after v1 closeout.
Kernels generalized to true 3D image enumeration (legacy fixed 3x3 xy-only traversal replaced; even legacy
never iterated z). +1-encoded image-aware exclusion keys ((ipbc+1)<<24)|atom across kernels/hosts/oracle —
plain encoding collided corner image with bare atom ids. Merge-walk cursor preserves multiple image keys
per partner. CPU evaluator generalized identically. Validation matrix (test_pbc_oracle.py, out_a12/):
kernel fused+split vs explicit-image oracle 5.2e-6/3.3e-6 under nPBC=(1,1,1); asymmetric (2,1,0) PASS;
triclinic PASS; translation equivalence PASS; cross-boundary exclusion reciprocity 1.3e-13; multi-image
keys 9.3e-10; boundary-crossing 1-3 chain composed keys 5.3e-9; CPU-vs-oracle float64 exact 1.7e-9;
non-PBC regressions unchanged (15/15 e2e + full CPU suite). Documented limitations: no builder composes
boundary-crossing 1-3 keys automatically yet (mechanics validated with synthetic keys); charged-system
lattice sums window-dependent (neutrality convention); image indices up to 127 signed-safe.
Full evidence and deviation rationale in doc/Tasks/HbondEpair/pbc_followup_design.md section 5.
pitfalls documented in doc/DevNotes/GPU_nonbonded_host_pitfalls.md.
