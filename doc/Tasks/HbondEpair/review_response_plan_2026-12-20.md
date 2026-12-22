# Response plan — external review of PN/epair validation (2026-12-20)

Input: critical review by external agent (see chat / this file's companion). Verdict there: kernel
optimizations stand; physical-validation methodology must be redone in part. Items ordered by priority;
each carries the review point it answers. Owner: Devin unless noted. **Needs user/Paolo** marked explicitly.

## P0 — scientific correctness of the validation pipeline

1. **Fix perturbed-ice generator** (review §3): remove per-atom `pos %= L` wrapping; perturb without
   wrapping (MIC handles out-of-box positions). Regenerate perturbed-ice relaxation. Verify zero
   broken covalent bonds and sane initial energy/maxF before accepting any conclusion.
2. **Image- and molecule-aware H-bond analysis** (review §2): rewrite `analyze_hbonds` to record the
   minimum-image shift vector and fragment identity per contact; classify intra- vs intermolecular
   explicitly. Re-measure the existing xylitol/ice final frames. Correct the report.
3. **Xylitol charge/typing provenance** (review §1): label current xylitol results "heuristic charges,
   exploratory only" in the report. **NEEDS PAOLO** (or user): real RESP charges + confirmed H1–H8
   typing for xylitol — add to `Paolos_Data/questions_for_paolo.md` §3.1 (already open for AT/CG).
4. **Ice density done properly** (review §4): E(V) curve — series of boxes a ∈ [6.1..6.9] Å,
   relax ideal ice per volume, report energy minumum + pressure estimate. Control/report net cell
   dipole of the proton configuration; ideally sample 2-3 independent ice-rule configurations.
   Coulomb image-convergence check (nPBC (1,1,1) vs (2,2,2) energy difference).
5. **Kill the wrong-physics path** (review §7): `viz_relax_trajectories.py` — either delete or add a
   fail-loud guard requiring explicit `--i-know-synthetic-params`. Fix the reproduction command in
   `UFF_MMFFsp3_Hbond_GPU_Performance_Report.md` (it currently tells readers to run it).
6. **Synthetic-parameter guard** (review §7): Python mirror of the C++ fitted-bundle guard —
   `init_PN`/`pack_system` refuses synthetic srParams unless explicit `allow_synthetic=True`.
7. **Lattice preflight** (review §7): `pack_system` must fail loud when nPBC≠0 and lvec missing/singular
   (the exact NaN trap hit this session).

## P1 — optimizer correctness and the fp32 question

8. **Decisive fp32 experiment** (review §5): at one near-equilibrium configuration, evaluate full force
   field fp32-GPU vs fp64-oracle; report force residual AND compare representable coordinate increment
   vs displacement per step at typical dt. Include origin-centered vs corner-centered box variant —
   coordinate magnitude enters directly. Conclusion determines whether 1e-4 is reachable in fp32 at all.
9. **Trajectory capture consistency** (review §7): capture forces/energy and positions at the same
   integration stage (evaluate-after-move or store pre-move force with pre-move positions); extend
   finiteness checks to coordinates and pi rows; unify maxF metric (vector norm everywhere; note
   `bench_md_e2e.py` uses max abs component — reconcile or label).
10. **C++ production optimizer defects** (review §6): unify convergence semantics (MMFFsp3 chunk-avg
    sum-of-squares vs UFF max individual — pick one, document); fix early-return-before-download stale
    readback. **NEEDS USER DECISION**: scope — these are production C++ paths; fix here or delegate?
11. **Brake validation on the C++ path** (review §6): after #10, run equivalent convergence experiments
    through C++ production movers (`updateAtomsMMFFf4`); decide whether per-particle braking belongs in
    production or stays a harness experiment. Check momentum/angular-momentum drift implications.

## P2 — kernel/harness hardening (post-review defects)

12. **Exclusion-key encoding consistency** (review §7): align C++ builders (still 127-image signed) with
    kernels (254-image unsigned, atom-major/image-minor); fix Python preflight ordering validation.
13. **Benchmark hygiene** (review §8): archive the interleaved A/B kernel harness into
    `tests/tMMFF/epair/`; label every benchmark SR3/4.0-production vs SR4/1.5-synthetic; annotate
    PN-on/off ratios as workload+physics cost, not pure overhead.
14. **Regression tests** for everything above: broken-bond detector test for the ice generator,
    lattice-preflight fail-loud test, synthetic-guard test, image-aware hbond analysis self-test.

## Open questions for user / clever agent

- **Q1 (user):** xylitol RESP charges — ask Paolo now, or proceed with heuristic-charge label and
  validate on water-only systems (where H2O.xyz charges ARE Paolo's) in the meantime?
- **Q2 (user):** C++ production optimizer defects (#10, #11) — in scope for me now, or separate thread?
- **Q3 (clever agent, if available):** for the fp32 experiment (#8) — is oracle fp64 comparison at a
  single near-equilibrium geometry sufficient, or do you want a position-perturbation noise-inflation
  measurement (dF/dx noise propagation) as well?
- **Q4 (clever agent):** ice E(V) — is fixed-proton-config relaxation per volume acceptable, or is
  proton-config sampling required per volume point (cost multiplier)?

---

## Completion status update (2026-12-20 end of implementation session)

**Completed:**
- P0.1-P0.9, P1.8, P1.9 — all done in earlier sessions (see report §6/6.1/6.2)
- **P1.10 DONE** — bigger than the review anticipated, three defects fixed plus two discovered:
  worst-atom convergence unified across all paths (kernel cvf.w write + evalVFs/updateMultiExploring/
  run_omp_ocl host consumption); stale readback fixed in run_ocl_opt (was returning INPUT geometry on
  convergence!) and eval_MMFFf4_ocl (convergence re-enabled + full download); **new discovery**:
  run_ocl_loc fused-kernel path is broken by architecture (never writes cvf/aforce — false-converged
  instantly with |F|=0, verified empirically) and now hard-errors for Fconv>0; **new discovery**:
  run_omp_ocl bOcl=true drops all nonbonded forces (deliberate since commit f841fae8) and now warns loudly.
  End-to-end regression: test_gpu_convergence_contract.py PASS.
- **P2.12 DONE** — python preflight now validates the kernel's true atom-major/image-minor contract
  (raw-int sort was wrong for mixed-image rows); C++ builders aligned from stale signed-127 to the
  unsigned-254 range the encoder/comparator/kernel already implement; CPU oracle terminator scan fixed
  (jx<0 → jx==-1, was truncating rows for image bytes ≥128). Regression: test_pack_preflight.py PASS
  (incl. positive control — real rows satisfy the contract).
- **P2.13 DONE** — A/B harness archived self-contained to tests/tMMFF/epair/bench_pn_ab_historical.py
  + bench_pn_ab_snapshots/{base,cur} kernels, labeled synthetic-SR4/1.5 vs production-SR3/4.0.
- **P2.14 DONE (partial)** — regression tests added: test_gpu_convergence_contract.py (P1.10),
  test_pack_preflight.py (P0.6/P0.7/P2.12 incl. positive control). Ice-generator broken-bond detector:
  covered implicitly by rigid-molecule fixture validation in viz pipeline (initial E/maxF reported).

**Still open (needs user/Paolo):**
- Q1 xylitol RESP charges (questions_for_paolo.md updated)
- Q4 ice E(V) interpretation: no density minimum down to rho=0.745 — fit-quality question, see report §6.2
- OPT-8/9/12 performance items (unchanged)
- Per-particle uphill braking in production kernels — decision pending; brake remains a harness experiment;
  note production FIRE already reaches max|F|~2e-4 in the contract test, so the need is less pressing

---
---

# ROUND 2 review response plan (2026-12-20, second external review)

## Reflection — what I accept

**P0.1 (convergence metric excludes constraints/pi-projection) — accept fully.** My raw_f2 capture point
(at the aforce store, before constraint/bbox/inter-system/pi-projection additions) measures the bare
force-field force, not the gradient of the constrained objective the optimizer actually follows.
For soft-restraint scans the metric can both false-converge and never-converge. Fix: capture post all
physical additions, pre-thermal, pre-clamp semantics documented.

**P0.2 (positions/forces at different geometries) — accept fully.** The integration order means the
downloaded forces were evaluated at the pre-move positions of the last step — the returned geometry is
never actually verified against Fconv. I fixed exactly this in the python harness (move=False re-eval)
but not in C++ production. Fix: force-only dt=0 pass before convergence exit.

**P0.3 (entry points with non-PN physics) — accept.** Warning-and-continue violates fail-loud. Also the
run_ocl_loc negative-Fconv squaring hole: Fconv<0 (fixed-step intent) squares positive and hits the broken
convergence check anyway. And the CPU hybrid path with bOcl=false evaluates legacy LJ — wrong physics
for PN systems; my report claim it was "correct" was wrong for PN.

**P0.4 (exclusion validation pre-encoding) — accept, subtle and real.** Bare keys validate as images [0,1]
ascending, but encode to [14,1] — kernel ordering violated, missed exclusions. Must validate the final
uploaded representation.

**P1.1 (ideal ice starts with maxF=16.7, E=+308 eV at perfect geometry) — accept as open anomaly.** Needs
energy/force decomposition; possibly initial dummy-site geometry inconsistent with fitted R_epair.

**P1.2 (E(V) sign error) — accept, my reasoning was backwards.** Under-relaxed compressed energies are
upper bounds; further relaxation LOWERS them, which WEAKENS the low-density preference — I wrote the
opposite. Correct conclusion: the density question is inconclusive, not "conservative evidence".

**P1.3 (fp32 experiment conflates Hessian response) — accept.** A 1e-6 A perturbation produces physical
force response H·dx of the same magnitude as fp32 noise — the measurement cannot discriminate. Correct
experiment: fixed-geometry fp32-vs-fp64 force comparison at near-equilibrium (cancellation is maximal
there). Also confirmed factual error: FIRE dt adaptation is commented out in the C++ FIRE struct
("chunked damped MD intentionally keeps dt fixed") — my report calling it "production FIRE" is wrong;
it is chunked damped-MD with cosine braking and damping adaptation but fixed dt.

**P1.4 (convergence regression falsely passes) — accept.** Run 1 (tight) already moves atoms and populates
host buffers, so run 2's stale-readback detection is vacuous. Needs isolation and independent force
evaluation at the returned geometry, plus a real H-bonded dimer case for both force fields.

## Implementation plan (priority order)

### P0 — correctness contracts (this session)
1. **P0.1 convergence metric**: move raw_f2 capture in relax_multi.cl and UFF.cl to after
   constraints/inter-system/pi-projection, before thermal. Verify by re-reading exact kernel structure.
2. **P0.2 same-geometry final state**: on convergence exit in run_ocl_opt / eval_MMFFf4_ocl /
   run_uff_ocl, upload dt=0 MDpars, run one force-only pass, download positions+forces.
   Verify convergence metric semantics documented (metric measured at pre-move state of last step —
   the dt=0 pass makes the RETURNED state self-consistent; note the Fconv test itself remains at the
   last evaluated geometry which is correct-by-construction).
3. **P0.3 path rejection**: sr_model!=0 (PN active) → hard-error in run_omp_ocl (both bOcl values —
   legacy LJ or missing nonbonded), eval_MMFFf4_ocl if it bypasses PN dispatch (check first — may just
   need enqueueMMFFNonbonded), run_ocl_loc unconditional error for PN; fix Fconv!=0 guard (negative hole).
4. **P0.4 post-encoding exclusion validation**: move/duplicate ordering validation to after the
   bare-key encoding in pack_system; validate the actually-uploaded array.

### P1 — experiments + test quality
5. **P1.4 strengthened regression**: isolate run 2 (re-upload initial geometry or compare to post-run-1);
   independent force evaluation at returned geometry; add water dimer H-bonded case for UFF and MMFFsp3.
6. **P1.1 ideal-ice initial force decomposition**: bonded/Morse/Coulomb/SR breakdown + isolated-water
   control at same geometry.
7. **P1.3 fixed-geometry fp32/fp64 residual** at near-equilibrium ice geometry vs fp64 oracle.
8. **P1.2 report correction**: fix the sign-error interpretation; density question marked inconclusive.
   Also correct "production FIRE" terminology → chunked damped-MD with cosine braking (dt fixed).

### P2 — consistency
9. **Parameter consistency check**: init_PN settings (SRcut/kMorse/Rdamp/Lepairs) vs bundle @config —
   warn/error on mismatch; provenance flag set only after parameter assignment completes.

---

## ROUND 2 completion status (2026-12-20 implementation session)

**DONE + verified:**
- **P0.1 convergence metric** — raw_f2 capture moved post-constraints/inter-system/pi-projection, pre-thermal
  in both relax_multi.cl and UFF.cl; obj_f2 semantics documented in-kernel (FF part Flimit-clamped far from
  equilibrium, exact near convergence).
- **P0.2 same-geometry final state** — all three GPU paths re-evaluate forces at final positions before
  download: run_ocl_opt/eval_MMFFf4_ocl via dt=0 mover pass (MDpars save/restore), run_uff_ocl via
  force-kernel re-evaluation only (extracted enqueueUFFForces() helper; UFF mover only reads aforce).
  VERIFIED bit-exact: independent dt=0 re-eval max|dF|=0.0 on water monomer, MMFF dimer, UFF dimer.
- **P0.3 path rejection** — eval_MMFFf4_ocl now uses unified enqueueMMFFNonbonded() PN dispatch (was legacy
  task_NBFF); run_ocl_loc hard-errors for Fconv!=0 (negative-Fconv squaring hole closed) and unconditionally
  for PN systems; run_omp_ocl hard-errors for PN systems (both bOcl modes wrong physics) and for bOcl=true
  with nonbonded active (fail-loud, was warning).
- **P0.4 post-encoding exclusion validation** — pack_system now validates+canonicalizes the FINAL encoded
  array in atom-major/image-minor order (vectorized detection, per-row sort+dedupe fix, loud NOTE).
  Verified: the reviewer's exact example (bare atom 7 + pre-encoded image-1 → [14,2] post-encoding)
  triggers canonicalization; regression test added.
- **P1.4 strengthened regression** — test_gpu_convergence_contract.py rewritten: NaN-garbage mirror isolation
  before loose run (round-1 vacuous-detection flaw fixed), independent same-geometry force re-evaluation,
  H-bonded water dimer coverage for BOTH MMFFsp3 and UFF (subprocess-per-system since init() not re-entrant).
  ALL PASS. Other regressions re-verified: test_pack_preflight, test_uff_chunk_brake, test_pn_overwrite_nan,
  test_pbc_excl_compose all PASS.
- **P1.1 ice initial-force anomaly RESOLVED** — decomposition (ice_initial_force_decomp.py): isolated single
  water at ice geometry alone has maxF=16.93 ≈ ice's 16.68 — strain is INTRAMOLECULAR (ice builder uses
  H-O-H 109.47° tetrahedral + O-H 0.9572 vs forcefield equilibrium ~104.5°/0.973 + strained dummy network);
  Coulomb and SR both slightly binding. Benign initial-geometry artifact, not physics. Report §6.3.
- **P1.2 report corrections** — E(V) sign error corrected (under-relaxed compressed energies can only drop,
  WEAKENING the low-density preference — density question inconclusive, not conservative); FIRE terminology
  corrected (dt adaptation commented out — chunked damped-MD with cosine braking, not full FIRE); Hessian
  contamination caveat added to the round-1 noise measurement.
- **P2 parameter consistency** — apply_epair_bundle stores bundle config on mm (flag set only after assignment
  completes); pack_system validates init_PN settings (sr_model/SRcut/Rdamp/kMorse/sEpairs) against the bundle
  config when provenance='fitted'. Negative+positive regression tests PASS.

**NOT done (needs more infrastructure/time):**
- **P1.3 fixed-geometry fp32/fp64 residual at near-equilibrium** — requires wiring fp64 full-field evaluation
  (CPU MMFFsp3_loc fp64 or fp64-oracle nonbonded + fp64 bonded) for a complete production system; currently
  only nonbonded-fp64 python oracle exists (slow, pair-enumerating). Documented as open in report §6.3 with
  the partial evidence that does exist.
- E(V) script does not directly reproduce the 20000-step deep relaxation (reviewer note) — archived scan
  parameters need alignment; low priority since E(V) interpretation is now marked inconclusive anyway.
- Reviewer suggestion: ice-builder waters should be pre-relaxed internally before network assembly (P1.1
  follow-up) — trivial change, not yet applied since current results already account for the effect.

**Commits:** nothing committed yet — kernel changes (relax_multi.cl, UFF.cl), host changes
(MolWorld_sp3_multi.h), python preflight/canonicalization (MolecularDynamics.py), tests, report, plan
all in working tree.

---

## ROUND 3 — final acceptance checkpoint (2026-12-20, third external review)

The reviewer defined the closing criteria: (1) remove python loops+synchronization overhead, (2) finish
convergence verification for active C++ GPU paths, (3) targeted regressions. All three DONE:

**1. Python overhead eliminated:**
- pack_system exclusion preflight fully vectorized (was per-row python loop with nested per-unique-atom
  iteration — reviewer measured 2.76ms/replica → 45s extrapolated at 16k replicas; vectorized ~0.39s).
  Semantics identical — same checks, same rejections, first-bad-row reported; verified by test_pack_preflight.
- Canonicalization duplicate-detection defect fixed: strict-< missed exact duplicates created when a bare
  atom index AND its pre-encoded central-image key both encode to the same key — detection now catches
  duplicates among non-padding entries.
- Python harness desynchronized: 3x queue.finish() per integration step removed (cleanForce, real-pass,
  epair-SR) — in-order queue already guarantees kernel ordering; enqueue_copy downloads self-synchronize.
  Available behind synchronize_steps=True debug flag. Measured: 558→465 us/step on single-water split-mode
  (-17%; larger win at scale where the pipeline stays full — small-system step time is python-launch dominated).

**2. Convergence verification completed:**
- verifyFinalForces() host-side check at every convergence exit (run_ocl_opt, eval_MMFFf4_ocl, run_uff_ocl):
  the fresh same-geometry forces must satisfy Fconv within x2 force tolerance (one-step overshoot allowance);
  loud warning otherwise. Verified live in the contract test: max|F|=1.5e-4/2.2e-2/6.0e-3 at returned
  positions vs Fconv=5e-2 for monomer/MMFF-dimer/UFF-dimer — "final-geometry verification OK" on all three.
- nPerVFs chunk cadence now configurable: member respected instead of hardcoded _min(10,niter) shadowing in
  all three paths; setNPerVFs() lib+python binding added.
- Documented residual caveat (accepted, not blocking): the metric uses post-clamp forces — a constraint
  stronger than Flimit could in principle compensate a clamped force; requires |fFF|>Flimit(1000) AND a
  compensating restraint — edge case documented in report.

**3. Regressions ALL PASS:** test_gpu_convergence_contract (3 systems incl. same-geometry bit-exactness),
test_pack_preflight (7 guards incl. vectorized validation + canonicalization), test_pbc_excl_compose,
test_uff_chunk_brake, test_pn_overwrite_nan.

**Deferred by reviewer agreement:** fp64 convergence floor, ice density/xylitol RESP (separate science),
hybrid CPU/GPU mode repairs (unused), further benchmark campaigns, ice-builder pre-relaxation fixture.

**CAMPAIGN STATUS: acceptance checkpoint met.** Remaining open items are scientific investigations, not
implementation defects.

---

## ROUND 4 — closing corrections (2026-12-20, fourth external review)

The reviewer accepted python performance fixes, kernels, and PBC exclusions, and found two concrete
defects in the round-3 C++ changes. Both FIXED and verified:

**1. verifyFinalForces() now decides convergence (was advisory-only).** Round 3 printed a warning on
failure but returned converged regardless. Now returns bool; all three convergence exits
(run_ocl_opt, eval_MMFFf4_ocl, run_uff_ocl) declare convergence ONLY if verification passes —
on failure integration continues while iteration budget remains, and the run honestly reports
NOT CONVERGED if budget exhausts. NaN handling fixed: NaN comparisons are always false so a NaN
force would silently pass the maximum reduction — now an explicit NaN check hard-errors.
No per-step cost added: verification still runs only at convergence exits.
UFF path additionally: the "CONVERGED" message moved inside the verified branch (previously
printed before the verdict).

**2. run_ocl_opt chunk-cadence clobber fixed.** Line `nPerVFs = _min(10,niter)` had no local
declaration — it assigned the MEMBER directly, permanently overwriting any setNPerVFs()
configuration for the current and all subsequent runs. Now a local const derived from the
member, matching the other two paths.

**Verification:** lib rebuilt; test_gpu_convergence_contract PASS on all three systems with
"final-geometry verification OK" live in output (max|F|=1.5e-4/2.2e-2/6.0e-3 vs Fconv=5e-2);
test_pack_preflight (7 guards), test_uff_chunk_brake, test_pn_overwrite_nan all PASS.

**CAMPAIGN STATUS: CLOSED** per the reviewer's final verdict — no remaining implementation defects;
ice density, xylitol RESP provenance, and fp32 convergence floor are deferred scientific investigations.

---

## POST-CLOSURE — integrator breakthrough (2026-12-21, user-driven, not part of the review)

After closure, the user questioned the 20k-step non-convergence visible in the validation movies.
Root cause found by experiment + independent Hessian analysis: the per-particle full-quench brake
`if(dot(v,f)<0) v=0` in the harness mover finishForcesPN destroyed collective momentum in coupled
systems (each atom's force is dominated by fast intramolecular vibration → brake fires every few
steps → collective modes never build momentum → steepest-descent scaling ~7000 steps/efold at
κ≈7000). Constant damping was experimentally proven NOT to matter (0.95 vs 1.0 identical).

Fix implemented: brake retention fraction md.w (backward compatible, 0=legacy) + protocol
brake-on for 200 warm-up steps then brake OFF with damped MD damp=0.98, dt=0.15.
Result: ice64 reaches maxF 2.4-3.7e-4 (was never below 1e-2 in 20k), xylitol 1.4e-4, and both
ice initial conditions now converge to EXACTLY the same minimum (-17.8157 eV — true network
recovery, previously 0.57 eV apart). H-bond statistics of ideal and perturbed final frames are
now identical (117/128 >150°, mean 162.9°, 1.94 A). Global FIRE does NOT beat tuned damped MD
(host-emulated) — validating the no-global-reduction GPU design choice. Full analysis and
production-path follow-ups (cv_kill experiment, per-workgroup brake, kappa reduction) documented
as Q5 in deferred_scientific_questions.md. Harness defaults updated in viz_relax_epair_correct.py;
validation_summary.png + all movies regenerated.
