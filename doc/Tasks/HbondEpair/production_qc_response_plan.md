---
type: DesignPlan
title: Production QC response plan — addressing the reviewer blockers
description: Point-by-point response and remediation plan for the production quality review (Hbond_epair_production_QC.md) — dispatch correctness, C++ host alignment, input validation, energy/force reporting, scan gates, PBC topology, performance ordering
tags: [FitREQ_PN, epair, QC-response, plan, production]
timestamp: 2026-12-02
status: design-pending-user-review
---

# Production QC response plan — remediation of review blockers

Responds to [../../DevNotes/Hbond_epair_production_QC.md](../../DevNotes/Hbond_epair_production_QC.md)
(the "clever LLM" review). That review is high quality; its evidence is host-only (no OpenCL
platform on the review machine), so device-execution claims remain backed by the validation
campaign here. Items are grouped into remediation tracks ordered by dependency, each with
acceptance gates. The generalization work is a separate plan
([generalization_plan.md](generalization_plan.md)); the two share only the parameter bundle (G1).

## R0 — Correct the record [cheap, do first]

- **R0.1** Fix the 0.68 meV headline in `Hbond_epair_validation_report.md` — reviewer's recompute
  from the archived curves gives **0.0077 meV RMS** port residual (my plot script's shift alignment
  was imprecise; agreement is better than reported). Add the DFT-model-error table
  (GPU vs wb97m 34.8 meV RMS — fit quality, not implementation) with clear separation of the two
  residual classes. Credit the review.
- **R0.2** Fix the toothless scan gate in `eval_scan_H2O.py`: predeclared tolerances
  (port RMS ≤ 0.02 meV vs fitref-aligned curve; report DFT residual separately), nonzero exit on
  FAIL, NaN always fails. Propagate the same gates into the generalized harness (G4 of the
  generalization plan).
- **R0.3** Note in the report the angular-singularity nuance: the epsilon regularization sits
  inside the exact-zero-stiffness guard, so Kss=0 legacy systems are bit-identical; nonzero-stiffness
  exactly-linear systems previously produced NaN — no valid legacy physics is regressed.
- Gate: docs committed; scan harness fails loudly on a deliberately corrupted input (test).

## R1 — Production dispatch correctness [the central blocker]

**Problem (review blocker 1):** the generic python steppers (`run_MD_py` and friends) still launch
legacy nonbonded kernels after PN setup; only the explicit harnesses exercise PN. So the validated
physics is not what a production user gets through the normal API.

- **R1.1** Add an explicit PN evaluation/relaxation entry point that enqueues the complete correct
  sequence (nonbondPN overwrite → [epair SR gather in split mode] → bonded += → update) and loudly
  rejects unsupported combinations (legacy nonbonded active alongside PN, subtraction flags,
  torsion/surface modes not yet qualified). Legacy entry points stay available unchanged.
- **R1.2** Exercise the same entry point in the assembly optimizer path, including mode transitions
  (active↔legacy) and resize/repack. Reject silent fallback to legacy physics when PN was configured.
- **R1.3** Regression: the water relaxation and scan reproduce current validated numbers exactly
  through the new entry point (same physics, correct plumbing).
- Gate: water acceptance through the production entry point; misuse cases raise loudly.

## R2 — Energy, force, and stopping-condition integrity

**Problems (review blocker 3):** bonded energy accumulated-but-discarded; forces reported post-clamp
on post-update positions; Fmax is largest Cartesian component; relaxation passes on any finite energy
after fixed iterations; C++ FIRE consumer reads lanes inconsistent with the producer; π-system
bonded energy would double-count if exported naively.

- **R2.1** Separate force evaluation from the move in the PN path: report raw (pre-clamp) forces
  and full energy on the SAME positions; apply damping/clipping to the step only.
- **R2.2** Export bonded energy properly: fix the π-block double-add (`esp` then `epp` again,
  relax_multi.cl ~line 499) FIRST, validate each bonded term and its multiplicity (bonds/angles/pi)
  against python FD oracles on small molecules, THEN write E into a readout channel.
  Water does not exercise the π branch — test on a pi-system molecule (ethene/benzene minimal case).
- **R2.3** Align the C++ FIRE producer/consumer lane semantics (`(f²,v²,f²)` vs `(v²,f²,f·v)`);
  test stationary-nonzero-force and uphill/downhill cases; stop printing `0.5*fire.vv` as energy.
- **R2.4** Convergence gate: declared force-norm threshold must be satisfied for PASS; an
  intentionally unconverged run and a NaN run must FAIL (negative tests committed).
- Gate: total-energy readout validated vs FD/oracle; convergence semantics demonstrated on positive
  and negative cases; water relaxation numbers unchanged (equilibrium physics invariant).

## R3 — C++ host alignment [needed for the C++ rollout; python-only release can precede]

**Problems (review blocker 1b):** C++ world/CPU/compiler restrict PN to SR4; CPU pair law lacks H2
while GPU applies it even in SR4 builds — cross-host numerical inconsistency by construction;
C++ defaults Rdamp=1.0/alpha=1.5 overwrite into GPU params; builder uses parent-type synthetic lookup;
C++ XYZ reader unsafe defaults.

- **R3.1** SR3+H2 in the CPU evaluator (`MMFFsp3_loc.h`) — this is also plan item S5 from the
  production completion plan; restores the CPU↔GPU parity chain. Freeze the H2 option explicitly
  in both backends and test with nonzero Hb on a mixed-sign pair (reviewer's algebraic example:
  −0.084 eV GPU vs −0.060 eV CPU discrepancy case).
- **R3.2** Align defaults: single source of truth for Rdamp/alphaMorse (0.0/1.6 production),
  same bundle/config feeding both hosts; reject config divergence loudly.
- **R3.3** Typed-input path in C++: same machine-readable bundle (G1), typed xyz loading with
  strict validation replacing the unbounded-scan reader defaults.
- **R3.4** Cross-host parity gate: identical packed buffers → identical energies/forces within
  float32 tolerance, water + one mixed-type molecule.
- Gate: CPU-GPU parity chain restored end-to-end.

## R4 — Input validation and packed-state preflight [partially shared with G1.2]

- **R4.1** Validate-before-mutate in the coefficient/xyz loaders (finite values, exact counts,
  duplicates, type references); malformed-input negative tests from the review become regression tests.
- **R4.2** Packed-system preflight: shapes/strides, type/role ranges, exact dummy zero charge,
  replica offsets, sorted reciprocal exclusions, per-replica dummy split check (promised by
  init_PN, currently omitted). Check the fixed width-32 local-tile requirement at setup
  (`sz_loc` must be (32,1) or kernels must declare/implement otherwise).
- **R4.3** C++ replica REQ ownership clarified (pack copies from nbmol — enforce shared semantics
  or per-replica rows explicitly).
- Gate: negative-test suite passes (all malformed inputs rejected before any state mutation).

## R5 — Robustness at physical extremes [assembly-search relevant]

- **R5.1** Coincident/contact singularities with Rdamp=0: nonfinite GPU results at exact overlap;
  CPU SR4 rejects coincidence explicitly. Define behavior: either soft-core regularization at very
  short range or loud rejection with replica/atom/image identification. Test initial/trial geometry
  handling in the optimizer.
- **R5.2** Linear-angle force law: reviewer suggests differentiating the simplified half-angle
  energy directly for linear equilibria (finite antiparallel limit) rather than epsilon-regularizing
  the general division. Evaluate both on force-only probes at exact/near-linear angles + legacy
  regression; implement if clearly better. Low urgency — current fix is FD-exact at 150–179° and
  equilibrium dynamics is unaffected.
- **R5.3** Optimizer step-size sweep and tighter-threshold structure check before interpreting
  minima in assembly search.
- Gate: defined documented behavior at contacts; probe results committed.

## R6 — PBC topology correctness [gate periodic use]

**Problem (review blocker 4):** neighCell rows not extended for appended epair neighbors;
exclusions constructed without image awareness then upgraded to zero-image even when bonds cross
the cell — wrong physics for periodic bonded molecules.

- **R6.1** Construct image-aware bonded topology BEFORE site directions/exclusions: real bond
  images, composed 1–3 images; audit `_make_excl_1_2_3` for reuse.
- **R6.2** Extend neighCell for dummy neighbors; bound/unsigned ordering for packed keys when
  image byte reaches 128.
- **R6.3** Validation: real wrapped bonded molecule with dummies — wrapped/unwrapped force+energy
  equivalence; reject singular cells/inconsistent tables before upload.
- Gate: PBC oracle extended to constructed (not prepacked) topology; periodic water box correct.
- Note: non-periodic cluster work (the immediate generalization campaign) is UNAFFECTED — this
  gates only periodic assembly.

## R7 — Performance [after correctness, in this order]

Per the review's performance section — keep the tiled gather architecture (no force atomics).
1. Remove host stalls: cache kernel handles/bindings at setup, drop per-pass `finish()`,
   device-reduce diagnostics, batch scan frames as replicas or upload only changed coordinates.
2. Re-benchmark fused vs split on the final SR3+H2 model with equal physics (A11 numbers are SR4).
3. Only then evaluate squared-distance gating, zero-weight skipping, and an SR-only spatial/Verlet
   gather vs the dense path — with candidate/in-cutoff counts and occupancy recorded.
- Gate: benchmark report with matched-physics comparisons; no architecture change without it.

## Priority ordering rationale

R0 (record) → R1/R2 (python production correctness) → R4 (input contract) unlock a trustworthy
**python-only release** sufficient for the generalization campaign. R3 (C++), R5, R6 gate the
assembly-optimizer rollout the reviewer put on hold. R7 last — performance on incorrect or
unvalidated physics is worthless. Cross-plan dependency: G1 bundle feeds R3.3/R4.1.
