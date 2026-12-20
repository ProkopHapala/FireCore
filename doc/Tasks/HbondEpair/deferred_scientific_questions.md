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

---

## Explicitly closed by the review (do NOT reopen)

- Unused hybrid CPU/GPU execution modes — closed, hard-errors in place, no repair warranted.
- Further benchmark/performance campaigns — not warranted.
- Architectural redesign of chunked damped MD — the design is validated and intentional
  (GPU launch/sync cost motivated); it is NOT full FIRE (dt adaptation is commented out in
  `FIRE::update_params` — terminology corrected in the report).
