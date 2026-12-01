---
type: TaskMaster
title: H-bond epair corrections — multi-agent implementation plan
description: Shared contracts and dependency-ordered tasks for porting FitREQ_PN into CPU and OpenCL MMFF
tags: [FitREQ_PN, epair, orchestration, task-master]
timestamp: 2026-12-01
contract_version: 3
status: gate-0-passed-wave-1-authorized
---

# HbondEpair — task master

Port the FitREQ_PN dummy–real short-range law and explicit Cartesian forces to FireCore. Establish frozen-fragment reference parity, verify the production CPU, C++ OpenCL and PyOpenCL paths, then compare fused and split OpenCL gathers. Read the [source review](../../DevNotes/Hbond_epair_implementation_review.md), this master and your assigned packet. FireCore baseline is `85cf4f32cb8b3ff3c5c2cb017669edda9eae9e97` and the FitREQH reference is `34bc2664ac547926759403f627cc0b829b711adb`. Capture actual source revisions, fixture hashes, commands and build flags in each handoff.

## Agent dispatch checklist — copy/paste assignments

Copy the assigned line into a worker session. Workers own only their packet's files and artifact paths. Paths given relative to a test or source directory resolve within that directory. Send results to the coordinator with changed files, commands, observed errors and artifact paths. The coordinator records acceptance and edits this master. Run tests synchronously with full output. Serialize jobs using the same GPU. Independent work in a wave can proceed without the GPU while another worker uses it. No execution is authorized by this plan review.

### Gate 0 — user approval

0. [x] Coordinator records approved C1 values, parameter/fixture provenance and baseline before dispatching implementation. — APPROVED by USER 2026-12-01, values frozen in C1 below (contract v3).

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

12. [ ] Coordinator integrates the accepted result after A11, reruns any affected parity and performance checks, and records the supported scope and measured result. Any correctness fix goes back through the appropriate acceptance gate. Track the original kernel hazards as a separate legacy maintenance item. Add mini/SR or PBC support as separately validated scope if approved. Close with the physical transfer checks in C4 and the user review.

Dependency graph (arrows from prerequisite to consumer) is `A1+A3+A4 → A6`, `A2+A3+A5 → A7`, `A2+A3+A5 → A8`, `A6+A7+A8 → A9 → A10 → A11 → final`. The new `relax_nonbond_pn.cl` source transfers from A5 to A7. The shipped legacy kernel files are read-only. The world topology and MMFF ownership transfer from A3 to A6. A9 owns both GPU launchers. A8 reads A5's accepted snapshot while A7 edits the live source. Artifacts are isolated by agent and the coordinator alone updates the master ledger.

## C1. Decisions approved at Gate 0 (USER, 2026-12-01 — frozen)

| Decision | APPROVED value |
|---|---|
| D1. Model and fitted parameter bundle | SR4 with `m=n=2`, cutoff 1.5 Å for first production integration. Explicit SR1–SR9 evaluators retained for isolated tests. **Develop with arbitrary/synthetic test coefficients** — Paolo's fitted bundle will be supplied later and dropped into the same type-keyed loader; do NOT block development on real parameters. When the real bundle arrives record its hash, type mapping, scales, units and fitted lever arm. |
| D2. Radial specialization | One radial law per invocation, compile-time direct evaluator. Production v1 exposes only SR4. Other evaluators in isolated tests only. |
| D3. Intramolecular SR | **ALLOWED** — epairs interact intramolecularly exactly like ordinary nonbonded pairs, using the SAME exclusion mechanism as normal pairwise nonbonded (`_ex2` exclusion rows: directly bonded 1–2 and 1–3 neighbors excluded). No molecule IDs, no special intra policy — exclusions handle the near-neighbor cutoff. ABI consequence: `moleculeId`/`includeIntraSR` are dropped from all kernel arguments and transport. |
| D4. Dummy electrostatics | **Dummies carry exactly zero charge — no charge transfer, host charges unchanged.** Intentional deviation from FitREQH (which can fit dummy charges): the model is purely short-range by user decision. Golden generation (A4) must configure the reference with zero dummy charges / disabled charge transfer to match. |
| D5. Real–real baseline | **Plain common LJ + Coulomb law exactly as the GPU already computes — NO r⁻¹² H-correction term anywhere in the PN path**, neither for dummies nor for real atoms. Legacy kernels keep their legacy behavior unchanged (separate regression scope). User note recorded: exponential (Morse-style) repulsion is preferred over r⁻¹² long-term — a future forcefield direction, NOT v1 scope. |
| D6. Attachment | **Spring-capped dummies — normal bonded terms, both radial and angular, stiffness values similar to other atoms** (not extra-stiff). No rigid reconstruction, no Jacobian redistribution. Frozen reference fixtures still use exact reconstructed coordinates. |
| D7. Pair classes and comparison | Under PN, mixed pairs get only SR, dummy–dummy is exactly zero, real–real uses D5. A7 and A8 must enumerate the same allowed pairs and evaluate the same D5 term. |
| D8. Supported entry points and PBC | **v1: isolated nonperiodic MMFF**, CPU and C++/Python OpenCL, without surface/GridFF. **PBC is approved fast-follow scope immediately after** — kernels must be designed PBC-ready (ABI keeps `nPBC`/`lvecs`; no design decision may preclude periodic images). The periodic image oracle and exclusion-key questions belong to the PBC follow-up task, not v1 validation. Reject unsupported PN modes at setup. |
| D9. Layout | Stable opt-in `[nodes][physical caps][dummies]` order with typed dummy identity and explicit permutations. H nodes stay in the node prefix. Source filtering uses fitted real weights, including active heavy atoms. |

## C2. Radial contract

**FitREQH is the physics oracle.** A4 may use `fillTempArrays()` once to capture reference positions and effective charges, then calls the energy evaluator directly for perturbed fixtures. MD uses its own state and evaluates the analytical energy and Cartesian force. Keep fitting samples, parameter derivatives, fragment-energy loops, scratch reconstruction and component scans in the reference harness. For approved spring caps, initialize coordinates once and advance the sites in the normal bonded/integration path. If rigid sites are approved instead, plan device-side geometry and Jacobian gather separately.

[Review §1.3](../../DevNotes/Hbond_epair_implementation_review.md#13-explicit-cartesian-forces-for-sr1sr9) defines the laws, reference clipping constants, domains and overlap limits. With `dp=rj-ri`, output `F_i=dp*(dE/dr)/r`. SR4 forms `A=sEpairs*eAmplitude0*realWeight` and `B=sEpairs*eAmplitude1*realWeight`. Scale once. For the other laws use the mixed amplitude and dummy-only radial scale. Fold the SR5/8 inverse normalization into the mixed amplitude at setup or load it as an already-computed per-type factor. Keep one energy definition per evaluator. For v1 SR4, C++ takes `(dp,f,A,B,SRcut)` and returns energy. OpenCL takes `(float3 dp,float A,float B,float iSRcut2)` and returns `(F_i.xyz,E)`. At and beyond the cutoff return exact zeros. Host setup validates finite parameters and model domains. Cusp overlap rejection for the other models needs explicit error evidence in validation. SR4 overlap is finite and has zero force.

## C3. Topology and transport ABI

- `natoms`, `nnode`, `nvec=natoms+nnode` and `idum0` define the ranges. `ndum=natoms-idum0`. Keep dummy→host and inverse atom permutations available to the owning topology and bindings. Validate each intentional rebuild, copy and replica. C++ and standalone Python share the exported representation.
- Use separate atom-stride SR records with xyz = `(eAmplitude0,eAmplitude1,realWeight)` for the integrated SR4 variant. The unused components of each role are zero. The fourth lane is zero. Use `Quat4d`/float64 on CPU and aligned `float4` on GPU. Keep legacy REQH, including its type-specific charge and H meanings, independent of SR fields. Per approved D4, dummy charges remain exactly zero and no charge transfer is ever applied. Initialize coefficient buffers from the type-keyed mapping (synthetic test table until the real bundle arrives per D1) and reject missing active type data. A9 packs per system from that system's state.
- Keep atom-stride nonperiodic exclusion rows at 16 sorted unique atom IDs padded by `-1`. Build both directions from the graph after permutation. Fail on overflow. Per approved D3, these exclusions are the ENTIRE eligibility policy — intramolecular SR beyond them is allowed; there are no molecule IDs anywhere in the transport or kernel ABI.
- C++ and Python use the same validated homogeneous rectangle for `natoms,nnode,idum0` per batch. Roles, parameters and exclusions use atom stride. Positions and forces use vector stride. Preserve original order and behavior in disabled mode. Keep builder-indexed consumers on a consistent permutation for positions, REQ export, charges, constraints, groups, torsions, displays and fragment ranges.

## C4. Acceptance and fixture contract

1. **Independent reference.** Frozen water dimer and an available halide/organic contact with documented provenance, plus synthetic pair/graph cases. Fixtures contain exact positions (including reconstructed dummies), roles, hosts, types, effective charges, scales and component energies. Per approved D4 the reference must be configured with zero dummy charges / disabled charge transfer. Verify the SR/Hcorr channels with single-term reference runs. Finite-difference the reference at fixed independent atom coordinates for the SR force oracle. Reference full-energy comparison requires exact real–real terms, switches and charges.
2. **Production parity.** Compare SR on/off at identical states with the PN topology fixed and only the SR scale changed. Enabled topology at zero scale still excludes dummy LJ/Coulomb. Separately test legacy feature-off through the real routes. Compare fitted SR energy on frozen reference coordinates, then CPU/GPU component forces and energies on identical production inputs as allowed by D5. Assert structural equalities and exact zeros exactly. Use `atol + rtol*abs(reference)`, with provisional isolated-pair limits of `1e-6 eV` and `1e-5 eV/Å` absolute plus `1e-5` relative for float32. Report per-component system thresholds calibrated against accumulation and float64 before using them to accept results. For float64 frozen SR energy start at `1e-9 eV` absolute. Record FD error versus step size and test the convergence plateau. Avoid relative-only tolerances near zeros.
3. **Runtime and physics.** Validate two endpoints, directed energy counting, total force/torque, output reuse, odd workgroup lengths, final replica, actual supported dispatch and unsupported-mode errors. Test the differentiable fixed-state production energy before integration, holding independent spring-cap coordinates fixed unless they are the perturbed DOF. Validate spring-cap radial and angular displacements, effective transverse stiffness and timestep sensitivity separately. Reuse the production bonded network for this check, since the isolated reference fit uses fixed dummy vectors. Test geometry, angular/distance scans and binding depths on at least one held-out dimer against a pinned reference. Run NVE only through a supported conservative integrator with clipping and nonconservative controls disabled, and only if reporting genuine MD stability.

## C5. OpenCL ABI and pass ownership

- Keep existing C++ evaluator and kernel names, signatures, bodies and default dispatch intact for this feature. Add a dedicated PN CPU evaluator (for example `evalPNNonBond_ex2_atom`), opt-in setup/dispatch helpers, and separately named OpenCL kernels. Select the PN entry point outside pair loops. Reuse existing math or bonded/integration functions when their contracts match. If PN requires different bonded flags, use a separate PN setup or kernel path.
- A5 supplies `getNonBondSafe_ex2`, a separately named corrected comparator with legacy physics and energy convention. A5 also supplies `getNonBondReal_ex2` with the legacy eight inputs plus dedicated `const int idum0`. Its i launch covers all atom slots and initializes a dummy destination to zero. Its j loop ends at `idum0`. Use the D5 real–real evaluator. The comparator and the real-only pass use the corrected traversal in a small PN source. They leave the shipped legacy sources untouched. Establish matching baseline-only forces and pair counts on the real subset.
- A7 exposes `getNonBondPN_ex2`. A8 exposes `addEpairPN_ex2`. For both use the same ordered arguments `(nDOFs, apos, aforce, REQs, excl, lvecs, nPBC, GFFParams, idum0, srParams, iSRcut2, sEpairs)` — contract v3: `moleculeId`/`includeIntraSR` REMOVED per approved D3 (exclusions are the whole eligibility policy). Legacy arguments retain their types. New arguments are `int, __global const float4*, float, float`. SR-only accepts the common ABI and reads only the inputs it needs. Reserve shared vector lanes for existing uses.
- A2 provides the inline source `EpairSR.cl` and a compiler macro mapping `SR_EVAL` to the selected evaluator. Use the same source and `-D` options in both hosts. Reuse shared OpenCL loading/build facilities and resolve includes or explicit source composition from repository paths, independent of process cwd. Validate actual build on both hosts. Keep complete source, dependency hashes, options and build logs. Guard PN-only entry points in shared sources so compiling the legacy program without `SR_EVAL` still succeeds. In-memory program handles are context-scoped. Cache keys also include device/driver, complete source and build options, model/exponents and tile constants. Runtime numeric updates do not rebuild unless a value is a specialization constant.
- Fused overwrites atom force/energy once. Split runs real-only initialization, then adds a single SR contribution per destination, with command ordering or events, before bonded/recoil and integration. Each SR endpoint is gathered, and directed-pair energy contributes half per visit in the new PN outputs. Full forces on each endpoint. Keep the unhalved directed energy convention in the legacy kernel. Compare against PN half-share output only after normalizing the totals. Validate initialization of consumed pi/recoil slots in the bonded path. No atomic writes or cross-group read/modify/write.
- Use local y=1 and x=32 initially for current 32-entry tiles. Keep the two tile barriers workgroup-uniform. For a split tile width `L`, launch x as `round_up(idum0,L) + round_up(natoms-idum0,L)` and y as `nSystems`. Map the first padded span to real destinations and the second to dummy destinations, guarding each span before forming any i-side address. Each group has one source range. Skip a zero-sized dispatch on the host. Padded lanes guard i reads/stores and still cooperate in loads and fences. Compare direct/cache-backed SR reads as a performance variant when supported.

### MD working set and performance comparisons

- Topology, exclusions and type-to-coefficient mapping are setup data. Precompute squared-cutoff constants and SR5/8 normalization when inputs change. Preallocate resident buffers. Build, reorder and pack the PN arrays during preparation/setup, before entering MD. Rebuild the layout only at an explicit setup boundary for a new topology or parameter configuration. Integrate and read current positions directly in the chosen resident layout, with no per-step repacking, duplicating live position arrays, host copies, parameter upload, or compilation. Run validation readbacks outside steady-state timing.
- The initial atom-stride ABI is a testable baseline. Keep official atom IDs and offsets stable across steps. Contiguous physical cap/H ranges can help where topology permits, but source eligibility comes from the fitted weights. For dense gather compare contiguous streams and staging only the positions and parameters needed by that tile. A short SR span may favor direct cached reads. Setup-time compact amplitude/weight arrays and active-real source index lists are allowed. For active-real sources, use a contiguous span in the setup layout where possible, or store stable indices into the live position buffer. Measure the tradeoff between contiguous access and indexed gather without introducing a position-copy step. Compare by source span, cutoff hit rate and batch occupancy.
- Dense split and fused traverse the mixed candidates with directed gather. For large systems, test an SR cell/Verlet gather only if measured candidate rejections dominate. Reuse existing resident neighbor infrastructure where its cutoff and topology semantics match. Account for any candidate-list rebuild and dummy motion, and validate exact pair sets. Treat candidate-list maintenance as separate from atom layout; keep the atom arrays in their setup layout. Keep owner-written counts/fills/partial reductions and atomic-free force outputs. A separate dense real–real pass can still dominate total time.

## Coordination and evidence

The coordinator owns contract changes, dispatch state and acceptance. Workers send reproducible evidence, task-local artifacts under `tests/tMMFF/epair/out_a<N>/`, and unresolved issues. If a contract discrepancy changes producer/consumer behavior, record it before launching dependent work. Keep production writes inside packet ownership. No worker merges, resets or reverts another worker's work. Pin accepted snapshots before a shared file transfers. Fixture outputs belong to A4, all generated kernel evidence to the creating worker's artifact directory. Device access and timing sessions are scheduled exclusively per device.

## Coordinator ledger

| Gate | State | Evidence |
|---|---|---|
| 0 — decisions | DONE 2026-12-01 | USER approved D1–D9 in chat; frozen in C1, contract v3; ABI simplified (no moleculeId, exclusions-only eligibility) |
| 1 — components | Pending | A1–A5 handoffs |
| 2 — backends | Pending | A6–A8 handoffs |
| 3 — hosts | Pending | A9 real entry-point smoke checks |
| 4 — parity | Pending | A10 per-variant verdict |
| 5 — benchmark | Pending | A11 parity-qualified timings |
| Final | Pending | Approved support scope and transfer evidence |

## Agent reports

The coordinator records each handoff with changed files, exact commands, test outcomes, artifact paths, blockers and requested contract changes.
