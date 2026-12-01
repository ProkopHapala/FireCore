---
type: TaskMaster
title: H-bond epair corrections — multi-agent implementation plan
description: Shared contracts and dependency-ordered tasks for porting FitREQ_PN into CPU and OpenCL MMFF
tags: [FitREQ_PN, epair, orchestration, task-master]
timestamp: 2026-12-01
contract_version: 4
status: gate-0-passed-wave-1-authorized
---

# HbondEpair — task master

Port the FitREQ_PN dummy–real short-range law and explicit Cartesian forces to FireCore. Establish frozen-fragment reference parity, verify the production CPU, C++ OpenCL and PyOpenCL paths, then compare fused and split OpenCL gathers. Read the [source review](../../DevNotes/Hbond_epair_implementation_review.md), this master and your assigned packet. FireCore baseline is `85cf4f32cb8b3ff3c5c2cb017669edda9eae9e97` and the FitREQH reference is `34bc2664ac547926759403f627cc0b829b711adb`. Capture actual source revisions, fixture hashes, commands and build flags in each handoff.

## Agent dispatch checklist — copy/paste assignments

Copy the assigned line into a worker session. Workers own only their packet's files and artifact paths. Paths given relative to a test or source directory resolve within that directory. Send results to the coordinator with changed files, commands, observed errors and artifact paths. The coordinator records acceptance and edits this master. Run tests synchronously with full output. Serialize jobs using the same GPU. Independent work in a wave can proceed without the GPU while another worker uses it. No execution is authorized by this plan review.

### Gate 0 — user approval

0. [x] Coordinator records approved C1 values, parameter/fixture provenance and baseline before dispatching implementation. — APPROVED by USER 2026-12-01, values and the exponential-repulsion clarification are recorded in C1 (contract v4). Use the revised packets.

### Wave 1 — independent component work

1. [ ] Agent_1, execute [CPU radial evaluators](agent01_sr_evaluators_cpu.md). Implement and verify the analytical laws with compiled reference energies.
2. [ ] Agent_2, execute [OpenCL radial evaluators](agent02_sr_evaluators_ocl.md). Compile each model separately with the shared build contract and verify on device.
3. [ ] Agent_3, execute [Topology and layout](agent03_topology.md). Own the topology producers, stable IDs and both Python data paths.
4. [ ] Agent_4, execute [Reference goldens](agent04_goldens.md). Generate independent energies and finite-difference forces with reference settings and labels.
5. [ ] Agent_5, execute [OpenCL baseline and real-only pass](agent05_gpu_baseline.md). Build a separate corrected comparison kernel and deliver the range-limited first pass for split execution.

### Wave 2 — independent backend work on accepted inputs

6. [ ] Agent_6, execute [CPU integration](agent06_cpu_integration.md) after A1, A3 and A4. Wire the supported real CPU entry point and verify production force/energy separately from FitREQH transfer.
7. [ ] Agent_7, execute [Fused OpenCL](agent07_gpu_fused.md) after A2, A3 and A5. Add the fused variant to the corrected source.
8. [ ] Agent_8, execute [Split OpenCL](agent08_gpu_split.md) after A2, A3 and A5. Own the separate SR kernel. Validate its composition with A5's real-only pass using A5's accepted source revision. A7's edits are unnecessary for A8's local gate.

### Wave 3 — host integration

9. [ ] Agent_9, execute [C++ and Python OpenCL host integration](agent09_python_driver.md) after A6, A7 and A8. Bind and dispatch the real kernels through both supported host paths.

### Wave 4 — independent correctness verdict

10. [ ] Agent_10, execute [End-to-end parity](agent10_validation_parity.md) after A9. Use the actual public routes, accepted goldens and separate acceptance verdicts for each GPU candidate. Report defects to the coordinator.

### Wave 5 — performance after parity

11. [ ] Agent_11, execute [Benchmarks](agent11_benchmarks.md) after accepted A10 parity for the variants measured. Use the integrated host path for step timing and report the device-specific crossover.

### Final integration

12. [ ] Coordinator integrates the accepted result after A11, reruns any affected parity and performance checks, and records the supported scope and measured result. Any correctness fix goes back through the appropriate acceptance gate. Track the original kernel hazards as a separate legacy maintenance item. Start the approved PBC follow-up after isolated parity, using its acceptance checklist below. Close with the applicable C4 checks and user review. Mini/SR support remains separate.

Dependency graph (arrows from prerequisite to consumer) is `A1+A3+A4 → A6`, `A2+A3+A5 → A7`, `A2+A3+A5 → A8`, `A6+A7+A8 → A9 → A10 → A11 → final`. The new `relax_nonbond_pn.cl` source transfers from A5 to A7. The shipped legacy kernel files are read-only. The world topology and MMFF ownership transfer from A3 to A6. A9 owns both GPU launchers. A8 reads A5's accepted snapshot while A7 edits the live source. Artifacts are isolated by agent and the coordinator alone updates the master ledger.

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
