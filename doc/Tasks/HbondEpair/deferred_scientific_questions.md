# Deferred scientific questions — PN/epair H-bond correction

**Status: OPEN — do not lose track of these.** Written 2026-12-20 at the close of the external-review
implementation campaign (see `review_response_plan_2026-12-20.md` rounds 1–4). The implementation
itself is **production-ready**: PN kernels, PBC exclusions, convergence contracts, and python/GPU
overhead all passed external review. The questions below are about **force-field quality,
transferability, and numerical accuracy limits** — NOT implementation defects. They do not block
production calculations with the validated parameter sets, but they must be answered before
quantitative scientific claims are made.

Reviewer's summary table (fourth external review, 2026-12-20):

| Question | What remains to investigate |
|---|---|
| Ice equilibrium density | Does Paolo's fitted potential predict realistic ice density and lattice parameters? The current energy–volume curve is insufficiently converged to decide. |
| Xylitol parameters | Obtain confirmed RESP charges and OH atom typing from Paolo, then assess hydrogen-bond geometries and energies quantitatively. |
| FP32 convergence limit | Determine how much numerical precision limits relaxation below 1e-4 eV/Å, independently of the optimizer. |
| (smaller) Dummy-site angular strain | Unexpectedly large initial intramolecular forces in idealized water geometry, particularly the dummy-site angular interactions. |

---

## Q1 — Ice equilibrium density (E(V) has no minimum in range — INCONCLUSIVE)

**Question:** does the fitted SR3+H2 potential reproduce the experimental ice-Ih density
(0.917 g/cm³) and lattice parameters, or does it favor lower/higher densities?

**Evidence so far** (report §6.2 in `doc/Topics/HbondEpair/UFF_MMFFsp3_Hbond_GPU_Performance_Report.md`):
deep-relaxed E(V) scan over ρ = 0.745–1.054 g/cm³ is **monotonically decreasing toward low density**
(−0.2675 → −0.2945 eV/water) with **no minimum anywhere near real ice**. Data table + figure:
`tests/tMMFF/epair/out_viz/validation_summary.png` panel (c), script `ice_ev_curve.py`.

**Why inconclusive — the confounds identified in review:**
1. **Convergence accuracy varies across volumes** (residual max force 8.5e-3 at the compressed end
   vs 1.1e-4 at the expanded end). The truncation bias means compressed energies can only DROP with
   further relaxation — which would *weaken or eliminate* the low-density preference, not strengthen it.
2. Possible reconstruction of the ice lattice during relaxation.
3. Proton-configuration dependence — the scan uses one frozen ice-rules configuration.
4. Electrostatic boundary conditions: the periodic cell has a **nonzero net dipole**; the finite-image
   Coulomb treatment does not account for it.
5. The Coulomb convergence check (4e-5 eV/water) was done at one volume, on the unrelaxed geometry.
6. The archived `ice_ev_curve.py` does not directly reproduce the reported 20,000-step deep relaxation.

**Next steps when picked up:**
- Extend scan to larger volumes / add pressure control (NPT or stress-aware relaxation).
- Converge all volumes to uniform residual force (use the now-verified production paths).
- Disentangle proton-ordering: test multiple ice-rules configurations / average.
- This is squarely a **fit-quality question for Paolo** if it survives proper convergence.

## Q2 — Xylitol RESP charges and OH typing (provenance unresolved)

**Question:** are the xylitol partial charges used in validation actually Paolo's confirmed RESP
charges, and is the OH atom typing correct? Until confirmed, quantitative xylitol H-bond validation
is pending.

**Status:** documented in `tests/tMMFF/epair/Paolos_Data/questions_for_paolo.md` (batched questions
for Paolo). The parameter-consistency guard added in round 2 (bundle config must match `init_PN`
globals at pack time) prevents *silently inconsistent* evaluation, but does not resolve whether the
input charges themselves are the right ones.

**Next steps:** get Paolo's confirmation → rerun xylitol validation → compare H-bond geometries
and energies quantitatively against reference.

## Q3 — FP32 convergence floor below 1e-4 eV/Å

**Question:** how much does single-precision arithmetic limit intermolecular relaxation convergence,
independently of the optimizer?

**Evidence so far:**
- Single-water production C++ relaxation reaches max|F| = 1.8e-4 eV/Å in 300 steps — encouraging,
  but it is NOT an intermolecular H-bonded system.
- The round-1 perturbation experiment (force variation 3.2e-5 eV/Å after 1e-6 Å displacement) does
  NOT isolate numerics — the reviewer correctly noted the physical response ΔF ≈ −H·Δx is convolved
  in that measurement. The 100 Å translation test is a useful complement but does not resolve force
  cancellation or update quantization near equilibrium.
- The harness noise floor (~1e-3..1e-2) is the *integrator*, not fp32 — production chunked
  damped-MD converges well below it.
- **2026-12-21 integrator breakthrough (see Q5 below):** the harness floor was caused by the
  per-particle full-quench brake destroying collective momentum — with the brake off after warm-up,
  ice64 reaches max|F| < 1e-3 in ~1650 steps (never in 20k before). The fp32 question is unchanged
  in principle but now much less practically urgent: the integrator floor no longer masks it.

**What's needed:** a genuine fixed-geometry fp32/fp64 force residual comparison at near-equilibrium
configuration of a hydrogen-bonded system. Requires wiring fp64 full-field evaluation for a
production system — the fp64 nonbonded oracle exists but is pair-enumerating python (minutes for
64 waters) and covers nonbonded only; the CPU fp64 MMFFsp3_loc is not exposed through an accessible
python path for PN systems. **Cleanest route:** expose the C++ fp64 evaluator through MMFF_multi
for single-system evaluation — estimated as a focused half-task. Partial oracle parity evidence
already exists.

## Q4 — Dummy-site angular strain in idealized water (smaller question)

**Question:** an isolated water at the ice-builder's idealized geometry (H-O-H = 109.47° tetrahedral,
O-H = 0.9572 Å vs forcefield equilibrium ~104.5°/0.973 Å) carries +8.7 eV and max|F| = 16.9 eV/Å —
nearly all intramolecular (proven in round 2: force decomposition, `ice_initial_force_decomp.py`).
The reviewer noted a quantitative puzzle: the O–H bond-length deviation alone, at stiffness
24.4 eV/Å², accounts for only ~0.39 eV/Å per bond — **something else generates most of the force**,
most likely the dummy-site angular interactions (the epair network is strained by the covalent
mismatch).

**Why it matters:** if dummy-site angular terms dominate the strain of idealized initial geometries,
then either (a) ice/crystal builders should pre-relax monomer geometry before tiling, or (b) the
dummy angular stiffness deserves a second look in the fit.

**Next steps:** decompose the isolated-water initial force into individual dummy bond and angular
contributions (cheap — single water, few terms). Decide whether builders need a pre-relaxation step.

## Q6 — Langevin thermostat for NVT sampling / ice melting (RESOLVED 2026-12-21)

**Motivation:** melting ice in NVT (fixed density, no barostat needed) and free-energy sampling.
The thermostat existed in the kernels but was never usable — the repair followed an external analysis.

**Defects found and fixed (all in production GPU path):**
1. Noise was a *static* random force field (seed never updated per step) — not noise at all.
2. Noise identical across replicas (no system-index dependence).
3. Wrong variance (8-bit hash + sin ⇒ T_eff ≠ T).
4. Double damping: cv velocity scaling applied *in addition* to Langevin friction.
5. Euler-Maruyama noise-in-force valid only for gamma·dt ≪ 1.
6. **TDrive never wired**: upload lines commented out / zeroed at run entry; no python API existed.
7. **The FIRE relaxation machinery strangled thermal motion**: chunk-level brake (`avel=0` when
   per-system cos<v|f><0) fires constantly under thermal fluctuations. Fixed: thermostatted systems
   (TDrive.y>0) skip FIRE adaptation and are never braked — thermostat and relaxation are mutually
   exclusive per system by design.
8. **The cold sink (scientifically the most interesting)**: after all the above, water measured ~25%
   cold. Cause: pi-orbital rows (lone-pair orientation DOFs — present and coupled even for sp3 O!)
   were un-thermostatted massive DOFs continuously cv-damped — a refrigerator draining the atoms.
   Fixed: pi rows thermostatted with tangent-projected noise (isotropic noise projected to the tangent
   plane of the unit vector has exactly the correct planar variance per direction).
9. `download_uff` silently ignored bVel — velocities never reached host for UFF (fixed).

**Implementation** — exact Ornstein-Uhlenbeck velocity update merged into the mover
(`updateAtomsMMFFf4` in both relax_multi.cl and UFF.cl):
`v ← c1·v + c2·xi` with `c1 = exp(−γ·dt)`, `c2 = sqrt((1−c1²)·kB·T/m)` (unit mass) — exact for the free
particle at ANY gamma·dt; noiseless relaxation is the same code path with the thermostat off.
Noise: counter-based hash (seed, step, iS, iG, component), uniform variance-1 (Gaussian shape
unnecessary — CLT); step counter delivered by one `clSetKernelArg` per step (~0.3 µs host-side,
hidden under GPU execution); deterministic and reproducible. API: `mmff.setTDrive(isys,T,gamma,seed)` /
`setTDriveAll(T,gamma,seed0)`, uploaded once per run() call.

**Validation** (`tests/tMMFF/test_langevin_thermostat.py`, separated-waters kinetic temperature):
- dt-independence (exact OU signature): 286 K @ dt=0.02 vs 297 K @ dt=0.05 (target 300, within statistics)
- gamma-independence: 303 K @ γ=0.02, 304 K @ γ=0.2
- UFF path smoke (water dimer): 291 K
- all regressions pass (convergence contract, pack preflight, PN overwrite, UFF chunk brake, mdpars ABI)
- noise generator statistics verified numerically: mean 0, variance 1.00, no step-to-step correlation

**Caveats / open:**
- Dynamics use unit masses — equilibrium distribution is mass-independent, so canonical sampling of
  positions is correct; kinetic *time* scales are not physical.
- Velocity-autocorrelation validation (e^{−γt}) not done — confounded by intramolecular vibrations.
- Free-energy sampling would additionally need validated ensemble observables (e.g. Boltzmann inversion
  of the H-bond angle distribution) before trusting it quantitatively.

**Refinement round (2026-12-21, second external review — RNG cost benchmark on RTX 3090):**
the benchmarked verdict is that ALL noise-generation variants cost nothing measurable in a move-like kernel
(memory-bandwidth-bound at large N, launch-bound at realistic N), and a local-memory pool of pregenerated
numbers would be the SLOWEST option — counter-based hashing has no memory traffic to optimize away.
Implemented its three recommendations plus the missing pieces:
1. **c1/c2 moved to host** — kernels read GPU-layout TDrive = (c1, c2, bDrive-flag, seed); the canonical
   user-facing (T, gamma, seed) is transformed once per run() call in `uploadTDrives()` (MolWorld_sp3_multi.h),
   after the dt wiring (uses the dt actually in effect; consistent because driven systems skip FIRE adaptation).
   Removes the per-thread per-step exp/sqrt transcendentals — zero measured speed difference, but numerically cleaner.
2. **One hash → three independent 10-bit uniforms** instead of three hash_wang calls (no trig, variance exact
   to ~1e-6 quantization; verified numerically: variance 0.9995, correlations at sampling-noise level).
3. **Nested hash key** `wang(wang(seed^step·A^iS·C) + iG·B)` replaces the linear key sum — the linear sum had
   exact-collision degeneracies for (Δstep, ΔiG) pairs of magnitude ~2^16; collisions now at birthday-paradox
   rate for 30 output bits (2 in 10^5 samples, consistent with a random oracle — no systematic degeneracy).
4. **finishForcesPN thermostat** — the PN/harness mover now has the same exact OU branch (replaces cv-damping
   AND the uphill brake for driven systems), TDrives+step kernel args wired through the harness auto-binder;
   `MolecularDynamics.set_langevin(T, gamma)` does the same host-side c1/c2 conversion in python, and the
   per-step noise counter advances in both harness mover paths. The legacy guard rejecting nonzero TDrives
   with PN active is removed. Validated end-to-end on ice ncell=1 (`tests/tMMFF/epair/test_harness_pn_langevin.py`):
   step counter exact, kinetic T in range, finite dynamics.
5. Harness caveat above **resolved** — harness thermostat now supported on both mover paths.

## Q7 — f32 numerical floor, kernel performance, and remaining accuracy items (2026-12-22, third external analysis)

**Context:** deep performance/accuracy analysis of the production kernels (f64-twin engine, per-kernel
profiling, Ewald reference). Prototypes in the external scratchpad validated large gains; the low-risk
half is now ported to production, the kernel-layout half remains as a validated-prototype follow-up.

### Implemented in production (validated)

1. **BAOA thermostat splitting** — the exact-OU mover ordering (kick, OU, drift) inflates the positional
   variance of harmonic modes by 1/(1−ω²dt²/4): O–H stretch 33% too hot at dt=0.1, 2.2× at dt=0.15 —
   the thermostat was measurably wrong for stiff modes even after the repair. Fixed by splitting the
   drift into two halves around the noise step (BAOA; the closing half-kick of full BAOAB is the next
   step's opening half-kick for free since forces re-evaluate between steps). External harmonic scan:
   positional AND velocity variance exactly 1.0000 at all ω·dt (was up to 2.28×). Cost: one multiply-add.
   In all three movers (production MMFF, UFF, harness finishForcesPN).
2. **Compensated positions in f32** — the maxF~1.7e-4 relaxation plateau was NOT physics: at |x|~10 Å one
   f32 ulp is ~1e-6 Å, times bond stiffness ~100 eV/Å² gives a ~1e-4 eV/Å force floor (same state
   continued in f64 drops to 1e-11). Kahan force sums do NOT help — the cancellation is in the bond
   displacements. Fix: error-free transforms (two_sum/two_diff) for bond vectors + position increments,
   low-order bits packed in the unused apos.w (3×10-bit, quantum 2⁻³⁰ Å, covers |x|<16 Å). Requires
   FP_CONTRACT OFF in relax_multi.cl (inlined transforms must not fuse into FMAs) — measured zero cost.
   **Result: production xylitol now converges to maxF<1e-5 in f32** (1e-4 in 100 steps after 1e-3,
   1e-5 in 700 more; floor between 1e-5 and 1e-6). The f64-emulation literature (ozaki scheme etc.)
   targets matrix products on tensor cores — irrelevant for pair loops; this simpler trick suffices.
3. **f32 literal fixes** (by the analysis agent directly): unsuffixed literals like 1./l silently
   promoted bonded-kernel math to f64 — 0-10% kernel time wasted.

### Validated prototype, NOT yet ported (large kernel-engineering task)

4. **Striped nonbond layout: 16× step-time speedup for PBC systems.** getNonBondReal_ex2 takes 85% of
   the step because 192 atoms × 27 images run on only ~6 busy workgroups. Prototype: one workgroup per
   atom, sources striped over 32 lanes, single final reduction, plus a precomputed fully-multiplicative
   mixing table PB=(exp(αR), √E, q·√KC, Hb). Measured: ice64 778→25 µs real-real, epair SR 131→8 µs,
   ice end-to-end 948→58 µs/step, bit-identical physics vs f64 reference at generic geometry
   (max|dF|~1e-5). NOT ported because: production kernel carries exclusion-cursor logic with image
   indices, subtract-bonded flags, damping variants, multi-system batching — a faithful port is a
   multi-hour correctness-critical rewrite of the kernel that just closed a four-round external review.
   Prototype limits: ≤1024 real atoms/dummies, few excluded images, cell>8 Å for the SR version.
   Prototype files: /tmp/claude-1000/s/314942836298/scratchpad/prec/ (nbfast.cl, srfast.cl, t9/t10.py).
   **This is the single largest pending speedup — should be a dedicated task.**

### Open scientific defects found by the analysis (not fixed)

5. **PBC gauge dependence**: the 27-image Coulomb sum depends on which periodic copy a molecule sits in —
   shifting half the waters by one lattice vector (physically identical system) changes E by 0.056 eV and
   forces by up to 0.07 eV/Å. The production sum centers images on raw positions rather than on the
   molecular fragments. Affects ice-with-PBC energies quantitatively. Needs a design decision
   (fragment-centered image enumeration or minimum-image/DSF).
6. **Damped-shifted Coulomb (DSF) nearest-image** is both 4-7× faster AND closer to Ewald on the ice test
   (rms force error 0.008 vs 0.032 eV/Å for the current 27-image sum) — but changes energies, so it must
   be checked against the parameter fits before adoption. Not applied.
7. FIRE re-test corrected: with the force/velocity synchronization fixed, proper per-step FIRE is on par
   with damped MD for xylitol but still worse for ice; chunked FIRE (K=5-20) is much worse — damped MD
   remains the right choice for the no-reduction GPU architecture.

## Q5 — Integrator design: momentum preservation vs GPU sync avoidance (NEW 2026-12-21)

**What happened:** the horrendous 20k-step non-convergence of ice/xylitol in the harness was root-caused
by two independent analyses (Hessian Lanczos spectrum + brake-retention experiments):

- **Hessian spectrum of ice64:** λmax ≈ 97 (O–H stretch) vs λmin ≈ 0.014 (whole-molecule collective
  modes of the H-bond network) — condition number κ ≈ 7000. Stiff/soft separation is intrinsic physics.
- **The per-particle full quench** `if(dot(v,f)<0) v=0` fired constantly because each atom's force is
  dominated by its fast intramolecular vibration (sign flips every few steps), so the brake zeroed the
  slow collective momentum along with it → steepest-descent scaling ~7000 steps/e-fold. Constant
  damping (0.95 vs 1.0) made NO difference — experimentally verified.
- **Fix implemented in the harness** (`finishForcesPN` kernel, `md.w` = brake retention fraction,
  backward compatible 0=legacy): brake ON (full quench) only for the first ~200 warm-up steps, then
  brake OFF + damped MD with damp tuned near-critical for the soft modes (damp ≈ 1−2·ωmin·dt ≈ 0.97–0.98
  at dt = 0.15). Result on ice64 noise0.25: maxF < 1e-2 in ~250 steps, < 1e-3 in ~1150–1650 steps.
- **Global FIRE does NOT beat tuned damped MD** on this system (host-emulated, all check intervals) —
  its velocity mixing conserves |v|, energy leaves only through quench events, and the global power
  Σv·f is dominated by slow collective motion so the fast O–H vibrations are never damped. Damped MD
  needs NO global reduction — a perfect fit for the GPU no-sync architecture.
- **Residual tail:** below ~3e-4 maxF the energy keeps drifting slowly — total atomic displacement
  ~36 Å over 11k steps — the ice structure is *reorganizing*, not converging. Consistent with Q1 (E(V)
  has no minimum — the structure is not stable in this forcefield at fixed box). Force-evaluation noise
  excluded: double evaluation at the same geometry is bit-identical.

**OPEN follow-ups:**
1. **Production C++ path brake = uniform per-replica full kill** — `applyBrakes` in relax_multi.cl zeroes
   ALL velocities of a replica when the per-system cos<v|f> < 0 (checked once per chunk of nPerVFs steps,
   host-side). Per-system (not per-atom) and per-chunk (not per-step), so much milder than the harness
   defect — this is essentially standard FIRE semantics with chunked decisions. **Audit 2026-12-21
   (production path, xylitol, iParalel=2):** convergence is fast already — max|F| < 1e-3 in 1450 steps
   at dt=0.18 (2100 at dt=0.10), +100–250 further steps to 1e-4, all verified at final geometry;
   ~35–40 µs/step wall for the tiny 1-system case (launch-bound). Whether the full kill still costs
   steps on *collective* systems (ice64 production, needs PBC) remains untested — experiment: partial
   velocity retention instead of `avel=0` measured in steps-to-converge.
   **Defect found+fixed in the same audit:** `run_ocl_opt` didn't even accept dt/damping — `lib.run()`'s
   dt/damping arguments were silently dropped for iParalel=2 (MMFF), probes with different dt/damping
   gave bit-identical step counts. Wired through mirroring `run_uff_ocl` semantics (dt=-1 keeps adaptive
   state, per-system lastNeg/damping never reset across chunked calls). dt scan now demonstrably
   changes convergence (2100→1600→1450 steps for dt 0.10/0.15/0.18). Chunk-sync overhead measured
   negligible: nPerVFs 10 vs 200 differs by <5% in µs/step — host round-trip cost is small vs kernel
   launch cost at these sizes. All 4 regressions pass after the wiring change.
2. **Per-molecule/per-workgroup brake** — if a safety brake is wanted, decide per molecule using Σv·f
   summed within the workgroup (fast intramolecular vibrations largely cancel in that sum) rather than
   per atom. Untested.
3. **κ reduction** — constrain stiff O–H bonds (per-molecule SHAKE-like, workgroup-local) or make
   epair dummies virtual sites following their hosts instead of independent DOFs: λmax 97 → ~8,
   roughly another 3× fewer steps. Bigger design decision — the epair-as-DOF choice is core to the model.
4. **Xylitol not yet tested** with the new protocol — ice64 only in the experiments (regeneration in
   progress covers it).
5. Device-side chunk decisions (thread 0 of reduceClearCVF writes MDparams/brake directly) would
   eliminate the host round trip in the C++ path — the reduction itself is nearly free since kernel
   boundaries already synchronize.

---

## Explicitly closed by the review (do NOT reopen)

- Unused hybrid CPU/GPU execution modes — closed, hard-errors in place, no repair warranted.
- Further benchmark/performance campaigns — not warranted.
- Architectural redesign of chunked damped MD — the design is validated and intentional
  (GPU launch/sync cost motivated); it is NOT full FIRE (dt adaptation is commented out in
  `FIRE::update_params` — terminology corrected in the report).


## Q8 — striped workgroup kernels: IMPLEMENTED 2026-12-22 (production + harness)

`getNonBondRealStripe` (relax_nonbond_pn.cl) and `addEpairPNStripe` (relax_epair.cl) replace the tiled
workgroup layout with one workgroup per destination atom, sources striped across 32 lanes. Same physics/ABI;
legacy kernels kept and runtime-selectable (`setNbStripeMode(0)` fallback, harness `md.pn_use_stripe=False`).
Kernel-level ice64 (ncell=2, 448 atoms, PBC 3x3x3): real-real 842→31 us (27x), SR epair 126→11 us (11.6x).
Validation: force parity at f32-noise level (max|dF| 1.5e-5 eV/A after 5 accumulated steps), production
convergence identical legacy/striped (120 steps, poshash diff 1e-6), all regressions PASS
(contract x3, chunk brake, PN overwrite, pack preflight, harness PN Langevin, thermostat validation).
Tests: tests/tMMFF/epair/test_nbstripe_parity.py, test_sr_stripe_parity.py.
CAVEAT: harness end-to-end step time only improves ~1.4x (912→650 us) because the python-driven per-step
orchestration (~500 us/step: launches, readbacks, event overhead) now dominates — the kernel win materializes
fully in the production C++ loop (iParalel=2) or when the harness loop is slimmed. Remaining bottleneck
candidates: bonded kernel, mover, launch overhead merging (matters most for small systems like xylitol).

## 2026-12-22 (late): Ice ensemble thermalization anomaly — real atoms frozen, dummies at 300 K

**Status: OPEN, potentially important for ice melting. Reproducible measurement, mechanism unknown.**

Ensemble test (128 replicas, ice ncell=1 PBC, harness production path `finishForcesPN`, dt=0.05, gamma=0.1,
300 K target, 3000+ steps equilibration = 15x the velocity decorrelation time):

- REAL atom rows (0:idum0): kinetic T = **2-3 K** (essentially frozen)
- DUMMY rows (idum0:natoms): kinetic T = **296-302 K** (correctly thermostatted)
- xylitol gas-phase by contrast: real-atom kinetic T = 301.8 K — correct
- single-replica ice time-averaged measurements are unreliable (correlated samples): gave 330 +- 30 K once, 305/350 K in dt-scans — do not trust single-replica time averages with 25-step spacing (decorrelation ~200 steps at gamma=0.1, dt=0.05)

Facts constraining the mechanism:
- the integrator is unit-mass; noise amplitude c2 maintains uncoupled rows at exactly kT by construction — dummy rows demonstrate this
- energy equipartition should couple rows through forces; no obvious mechanism freezes real atoms while dummies thermalize. Energy leak candidates: SR cutoff discontinuity, pi-projection, the exactly-180deg linear-angle singularity guard
- the harmonic-spring configurational test passes exactly (299.5-301 K both measures) — the thermostat core is correct for harmonic systems
- does NOT appear to be an equilibration-time artifact (15x decorrelation time; the dt=0.02 ensemble even showed a monotonic COOLING trend 225->185 K over 1000 steps, as if real rows actively lose energy)

Reproduction: the ensemble script fragment is in the chat history of session 2026-12-22 (test harness:
`gen_ice_ic(ncell=1)` + `build_system(nPBC=(1,1,1))` + `replicate_params` + jitter 0.1 A + `set_langevin(300, 0.1)`;
measure `avel` rows split at `idum0`).


**Cold-start discrimination data (same session, 64 replicas, zero initial velocities, 0.1 A position jitter):**
T_dummy starts at 1900 K (jitter potential energy released) and cools correctly toward 300 K over ~1500 steps —
the thermostat works perfectly on dummy rows. T_real starts at 16 K and DROPS to 4-7 K within 500 steps and stays
there: energy flows OUT of real rows and never back in, despite force coupling. This rules out equilibration time
and proves a one-way ratchet in the discrete dynamics. Remaining candidates, in order of suspicion:
1. something in the stiff covalent-network modes of real atoms dissipates energy numerically (the exact-Langevin
   proof covers a SINGLE harmonic mode, not necessarily coupled stiff networks with nonlinear terms)
2. the recoil-gather path (bkNeighs/fneigh) — dummies have no neighbors, reals do; a sign/error there is a
   candidate energy sink
3. SR cutoff discontinuity pumping (weakest suspect — would affect xylitol too, which thermalizes correctly)
4. PBC-specific (xylitol test was gas-phase non-PBC — test 3 above discriminates)

**Before trusting any ice thermal run (melting!), resolve this.** Suggested first experiments:
1. track T_real(t) and T_dummy(t) from a zero-velocity cold start — does energy flow dummy->real at all?
2. disable epairs (sEpairs=0) in the same setup — isolates SR coupling as the energy sink/source
3. non-PBC water cluster — isolates PBC image enumeration
4. check whether the per-row noise amplitude should be mass-weighted for rows representing heavy-vs-light effective DOFs

## 2026-12-22 (late): nnode 22 vs 15 — quantified waste, fix deferred

Python harness builds xylitol with nnode=15 (5C + 5O + 5 donor-H), C++ production builds 22 (every real atom).
The 7 extra nodes are carbon-bound H with exactly ONE neighbor — no angular terms can ever exist on them,
and their pi rows are inert. Quantified cost: nvec 52->59 (+13% rows in every kernel), bonded kernel span
+47% (22 vs 15 nodes), mdReplica local memory +1.8 kB/replica (FN array) — significant against the <=6 kB
occupancy budget (T4.9 rule 3). Fix: C++ typing should cap non-donor H exactly like the python
`toMMFFsp3_loc_PN` path does. Careful: verify the extra nodes carry no sigma-hole epairs in the C++ bundle
injection before capping them.
