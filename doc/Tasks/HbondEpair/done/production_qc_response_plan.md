---
type: DesignPlan
title: Production QC response plan — addressing the reviewer blockers
description: Point-by-point response and remediation plan for the production quality review (Hbond_epair_production_QC.md) — dispatch correctness, C++ host alignment, input validation, energy/force reporting, scan gates, PBC topology, performance ordering
tags: [FitREQ_PN, epair, QC-response, plan, production]
timestamp: 2026-12-02
status: design-pending-user-review
---

# Production QC response plan — remediation of review blockers

**Status after the R2 follow-up: the isolated water fixture passed on the GTX 1650.**
The first R0/R1/R2/R4 changes added scan gates, explicit PN dispatch, bonded energy export,
and stricter input checks. Review found that the earlier PN mover passed the batch length
as an inter-system neighbor count, and that the convergence gate omitted π forces even
though water has active π–σ terms. The dedicated PN finalizer now shares recoil, restraints,
wall energy and π projection between evaluation and the damped move. The movie tests atom
and π residuals on the saved coordinates. The angle/force probe and fused and split
SR3 water relaxations passed on device. Multi-species qualification, C++ FIRE and
fitted-model alignment, production contact handling, PBC, and the performance campaign
remain open. See the [validation report](../../DevNotes/Hbond_epair_validation_report.md)
for how to interpret the earlier water energies and trajectory.

**Post-review open items surfaced 2026-12-03 (none resolved):**
- **12 meV minimization gap** — tighter CPU minimization reached +0.07258 eV vs the 400-step
  endpoint +0.0843 eV, at Fmax=0.003 eV/Å. Too large for harmonic modes at that residual;
  either very soft intermolecular orientational modes or a residual force/energy inconsistency
  the single-geometry FD test cannot exclude. Resolution path: mode/Hessian analysis or a
  stiff-minimizer comparison on the GPU objective. Until resolved, treat relaxation endpoints
  as approximate minima.
- **Torsions unevaluated GPU-wide** — `relax_multi.cl` contains no torsion evaluation at all
  (only UFF.cl has one); the python side builds torsion topology but no kernel consumes it.
  `_pn_preflight_step` correctly rejects `ntors>0`, but this blocks torsional species
  (HCONH2, C4H3NO2, ...) in the generalization matrix. Open question for Paolo: does the fit
  include torsion penalties? Prerequisite audit item for the generalization plan.
- **Legacy non-PN path still carries the `nDOFs.w` landmine** — host packs `perBatch`, kernel
  reads `nMaxSysNeighs`; benign only because zeroed memory yields zero-stiffness self-coupling.
  The PN path is fixed by `finishForcesPN` dropping the machinery; legacy `updateAtomsMMFFf4`
  is still exposed. Either fix the host packing or gate the coupling loop on a real count.

Responds to [../../DevNotes/Hbond_epair_production_QC.md](../../DevNotes/Hbond_epair_production_QC.md).
The review checked source, host inputs, archived output, and offline compilation. Device
acceptance requires a fresh run of the final code on a supported OpenCL device. The
[generalization plan](generalization_plan.md) shares the bundle and loader with R4, the
scan checks with R0, and the qualified relaxation path with R1/R2/R5.

## R0 — Correct the record [cheap, do first]

- **R0.1** Fix the 0.68 meV headline in `Hbond_epair_validation_report.md` — reviewer's recompute
  from the archived curves gives **0.0077 meV RMS** port residual after matching the frames
  and shifting each curve at 20 Å. Add the DFT-model-error table (GPU vs wb97m 34.8 meV RMS
  on the same window). Record the input files, energy zero and window so both results can be reproduced.
- **R0.2** Fix the toothless scan gate in `eval_scan_H2O.py`: predeclared tolerances
  (water port RMS ≤ 0.02 meV for `x0 < 5 Å` after aligning at 20 Å). Add a predeclared
  per-frame error bound, check finite coordinates and energies, and require a nonempty window
  with exact frame matching. Exit nonzero on any failure. Report DFT residuals separately.
  G4 reuses the checks and establishes tolerances for its larger and repulsive fixtures.
- **R0.3** Note in the report the angular-singularity nuance: the epsilon regularization sits
  applies when the caller reaches the shared angular helper with nonzero stiffness. It
  changes that force denominator for finite angles as well as avoiding the linear NaN.
  The zero-stiffness guard covers the guarded call site only. Require a legacy comparison
  on relevant paths before claiming preservation.
- Gate: docs committed; scan harness fails loudly on a deliberately corrupted input (test).

## R1 — Production dispatch correctness [the central blocker]

**Problem (review blocker 1):** the generic python steppers (`run_MD_py` and friends) still launch
legacy nonbonded kernels after PN setup; only the explicit harnesses exercise PN. So the validated
physics is not what a production user gets through the normal API.

- **R1.1** Add an explicit PN force-evaluation entry point and call it from PN relaxation.
  The sequence is fused nonbonded overwrite or real overwrite then SR add, followed by
  bonded accumulation and recoil gather. Complete supported external terms before the
  force readout or move. Define ownership and initialization for real, dummy and π lanes.
  Legacy entry points stay available and reject PN-configured state if they cannot dispatch
  PN. Reject legacy subtraction and unqualified torsion/surface combinations before launch.
- **R1.2** Exercise the same entry point in the assembly optimizer path, including mode transitions
  (active↔legacy) and resize/repack. Reject silent fallback to legacy physics when PN was configured.
- **R1.3** Compare fixed-input water energies and forces with the explicit harness before
  changing the move. Check fused and split on identical final-SR3 buffers with nonzero H2,
  including a dirty-buffer and padded-lane case. Use R2's physically checked relaxation
  criteria for the production entry point.
- Gate: fixed-geometry water parity through the production dispatch. Misuse and stale-state
  cases raise before submission. End-to-end relaxation clearance also requires R2.

## R2 — Energy, force, and stopping-condition integrity

**Problems (review blocker 3):** bonded energy accumulated-but-discarded; forces reported post-clamp
on post-update positions; Fmax is largest Cartesian component; relaxation passes on any finite energy
after fixed iterations; C++ FIRE consumer reads lanes inconsistent with the producer; π-system
bonded energy would double-count if exported naively.

- **R2.1** Report raw (pre-clamp) forces and the full enabled objective on the same positions,
  after recoil and supported external terms. Include energy for any active restraint or
  explicitly restrict its use. Apply damping and clipping only in the move step. Keep forces
  on dummy DOFs in the residual and project onto allowed motion for constrained DOFs.
- **R2.2** Export bonded energy properly: fix the π-block double-add (`esp` then `epp` again,
  relax_multi.cl ~line 499) FIRST, validate each bonded term and its multiplicity (bonds/angles/pi)
  against python FD oracles on small molecules, THEN write E into a readout channel.
  Water does not exercise the π branch — test on a pi-system molecule (ethene/benzene minimal case).
- **R2.3** Before qualifying C++ relaxation, align FIRE producer/consumer lane semantics
  (`(f²,v²,f²)` vs `(v²,f²,f·v)`). Define the cadence and reset of accumulated FIRE statistics.
  Use the final-coordinate objective to rank structures and final-coordinate forces to declare
  convergence. Test stationary nonzero force and uphill/downhill motion.
- **R2.4** Declare a norm and units, such as maximum per-site projected force norm in eV/Å.
  Re-evaluate the objective and forces at the returned coordinates. Check that the run reaches
  the threshold and that an intentionally unconverged run and a NaN run both fail.
- Gate: validate total energy against independent term sums and forces against FD of that
  energy, with a step-size series and mixed π/bonded/recoil coverage. Establish a converged water
  baseline with the corrected diagnostic. Exact reproduction of the old fixed-step result is
  outside this gate because the old stopping condition and observable differ.

## R3 — C++ host alignment [needed for the C++ rollout; python-only release can precede]

**Problems (review blocker 1b):** C++ world/CPU/compiler restrict PN to SR4; CPU pair law lacks H2
while GPU applies it even in SR4 builds — cross-host numerical inconsistency by construction;
C++ defaults Rdamp=1.0/alpha=1.5 overwrite into GPU params; builder uses parent-type synthetic lookup;
C++ XYZ reader unsafe defaults.

- **R3.1** Add independent SR3+H2 energy and analytic force in the CPU evaluator
  (`MMFFsp3_loc.h`, former S5). Update the C++ config checks, OpenCL compile options and
  dispatch for both PN variants. Bind SR at build time and key cached programs on source
  and options. Freeze H2 selection explicitly for SR3 and SR4. Test mixed-sign and zero/same-sign
  Hb, including the −0.084 vs −0.060 eV pair that exposed the mismatch.
- **R3.2** Align defaults: single source of truth for Rdamp/alphaMorse (0.0/1.6 production),
  same bundle/config feeding both hosts; reject config divergence loudly.
- **R3.3** Typed-input path in C++: same machine-readable bundle (G1), typed xyz loading with
  strict validation replacing the unbounded-scan reader defaults.
- **R3.4** Compare independently packed effective arrays for the same typed XYZ and bundle,
  matching by atom and site identity. Then compare component energies and forces on shared
  frozen inputs across CPU and both GPU variants. Include water and a mixed-type molecule,
  nonzero H2, nontrivial exclusions and inactive generic types. Calibrate precision-aware gates.
- Gate: typed XYZ → C++ CPU and C++ GPU end-to-end parity, and C++ relaxation following R2.3.

## R4 — Input validation and packed-state preflight [partially shared with G1.2]

- **R4.1** Implement the loader contract once under G1. Validate before mutation (finite
  values, exact counts, duplicates, type references). Cover valid inactive generic labels,
  unknown labels and missing active-type coefficients in addition to the malformed inputs.
- **R4.2** Packed-system preflight: shapes/strides, type/role ranges, exact dummy zero charge,
  replica offsets, sorted reciprocal exclusions, per-replica dummy split check (promised by
  init_PN, currently omitted). Check the fixed width-32 local-tile requirement at setup
  (`sz_loc` must be (32,1) for the current kernels). Declare the launch requirement and check
  it before enqueue. Validate every replica prior to upload. Invalidate bindings on resize
  or failed upload so a subsequent run cannot launch with partially updated state.
- **R4.3** C++ replica REQ ownership clarified (pack copies from nbmol — enforce shared semantics
  or per-replica rows explicitly).
- Gate: negative-test suite passes (all malformed inputs rejected before any state mutation).

## R5 — Robustness at physical extremes [assembly-search relevant]

- **R5.1** Keep the fitted point-Coulomb law. Detect exact overlaps and nonfinite energy
  or forces and report replica/atom/image. An invalid starting structure fails; an explicit
  trial-step rejection may retry under an established optimizer policy while retaining the
  last valid state. Test initial/trial geometry handling. Soft core would change the fitted
  model and requires separate approval and validation.
- **R5.2** Linear-angle force law: reviewer suggests differentiating the simplified half-angle
  energy directly for linear equilibria (finite antiparallel limit) rather than epsilon-regularizing
  the general division. For a linear equilibrium and unit bond directions u and v, the
  half-angle energy is `k * (1 - sqrt((1 - dot(u,v))/2))`. Differentiate this form for
  antiparallel and nearby configurations and check the opposite, parallel endpoint separately.
  Compare directional finite differences, recoil, net force and torque on the PN path.
  Regress shared legacy call sites independently.
- **R5.3** Optimizer step-size sweep and tighter-threshold structure check before interpreting
  minima in assembly search.
- Gate: defined documented behavior at contacts; probe results committed.

## R6 — PBC topology correctness [gate periodic use]

**Problem (review blocker 4):** neighCell rows not extended for appended epair neighbors;
exclusions constructed without image awareness then upgraded to zero-image even when bonds cross
the cell — wrong physics for periodic bonded molecules.

- **R6.1** Construct image-aware bonded topology BEFORE site directions/exclusions: real bond
  images, composed 1–3 images; audit `_make_excl_1_2_3` for reuse.
- **R6.2** Extend neighCell for dummy neighbors and validate reciprocal image labels. If
  keeping signed ordering, enforce a representable image range before upload. For unsigned
  ordering, handle the sentinel separately and validate both image and atom-ID bit widths.
- **R6.3** Validate a real wrapped bonded molecule with dummies, including a boundary-crossing
  1–3 path and a triclinic cell. Compare explicit pair/image sets and wrapped/unwrapped
  energies and forces under equivalent image enumeration. Reject singular cells and
  inconsistent tables before upload. Qualify finite-image electrostatics for the intended
  periodic cell and charge classes separately from the exclusion tests.
- Gate: PBC oracle extended to constructed (not prepacked) topology; periodic water box correct.
- Note: non-periodic cluster work (the immediate generalization campaign) is UNAFFECTED — this
  gates only periodic assembly.

## R7 — Performance [after correctness, in this order]

Per the review's performance section — keep the tiled gather architecture (no force atomics).
1. Remove host stalls: cache kernel handles/bindings at setup and rely on in-order queue
   dependencies for ordered passes. Synchronize at diagnostics or batch boundaries.
   Device-reduce diagnostics, batch scan frames as replicas or upload only changed coordinates.
   Keep static type/layout repacking out of every MD iteration.
2. Re-benchmark fused vs split on the final SR3+H2 model with equal physics (A11 numbers
   are SR4). Run same-buffer force/energy parity first. Measure wall and device event times
   across system size, dummy fraction, and replica count, including production-size assemblies.
3. Only then evaluate squared-distance gating, zero-weight skipping, and an SR-only spatial/Verlet
   gather vs the dense path with candidate/in-cutoff counts and occupancy recorded.
   Buffered lists must account for motion of real and dummy sites and be rebuilt by a skin
   criterion. Keep electrostatics and pair coverage identical. Benchmark coalesced tiles and
   workgroup choices with padding and local storage accounted for.
- Gate: benchmark report with matched-physics comparisons; no architecture change without it.

## Priority ordering rationale

R0 starts immediately. Freeze the R4 preflight and G1 bundle contract before wiring fitted
inputs into R1. R1 dispatch and R2 force/move work can proceed once they share the pass and
output contract. R5's contact handling is part of isolated relaxation clearance. Start R3
once G1 and the kernel/config contract are stable, and require R2.3 before qualifying C++
optimization. R6 gates periodic use.

- Frozen scan generalization uses G1/G2 and R0/R4 with the explicit PN evaluator.
- Isolated Python assembly optimization requires R1/R2/R4/R5 and multi-species evidence
  from G3–G5. Measure the parity-qualified baseline on representative sizes before rollout.
- C++ or periodic releases add R3 or R6 as applicable. R7 algorithm work follows matched-physics
  profiling, and the benchmark sets the supported workload envelope.
