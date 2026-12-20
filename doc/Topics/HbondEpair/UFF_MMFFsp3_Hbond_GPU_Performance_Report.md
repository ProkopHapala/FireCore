---
type: PerformanceReport
title: UFF/MMFFsp3 + H-bond epair GPU kernel optimization — performance measurement report
tags: [forcefield, h-bond, epair, opencl, performance, gpu, benchmark]
timestamp: 2026-12-20
---

# UFF/MMFFsp3 + H-bond epair GPU kernel optimization — performance measurement report

**Scope:** the OpenCL pipeline for multi-replica molecular relaxation/scanning with the PN
hydrogen-bond correction (`getNonBondReal_ex2` + `addEpairPN_ex2` split path, `getNonBondPN_ex2`
fused path, bonded UFF/MMFF kernels, integrator, FIRE-cvf host synchronization) on the production
scan workload (xylitol-class small molecules, thousands of parallel replicas) and the reference
dense periodic workload (waterbox_4x4x4).

**Companion documents:** correctness/audit inventory
[`PN_OpenCL_Audit_and_Design.md`](PN_OpenCL_Audit_and_Design.md) (bug list, ptxas table, OPT-1..13 plan);
step-by-step campaign log with per-item validation
[`HBond_Correction.check.md`](HBond_Correction.check.md) (P1–P7 checklist section);
visual verification artifacts `tests/tMMFF/epair/out_viz/` (trajectories + convergence).

---

## 1. System configuration

| component | specification |
|---|---|
| GPU | NVIDIA GeForce **RTX 3090** — 10 496 CUDA cores, **82 SMs**, 24 GB GDDR6X, boost 1.695 GHz, compute capability **sm_86** (Ampere), 48 KiB usable local memory/block, max 16 blocks/SM, 48 warps/SM |
| GPU driver | 550.120, OpenCL 2.0/3.0 (NVIDIA), `-cl-std=CL2.0` |
| CPU | AMD Ryzen 7 5800X 8-core (host orchestration, kernel enqueue) |
| OS / kernel | Linux 6.8.0-51-generic |
| Molecule | xylitol — PN layout **37 sites** (22 real + 15 lone-pair dummies), legacy layout 22 atoms |
| Production physics | SR3 sech epair law, SRcut=4.0 Å, Rdamp=0, sEpairs=1.0, split mode (`setPnGpuMode(2)`), fixed-dt chunked damped MD |

Timing provenance: device-true OpenCL event timings for kernels; wall-clock around one blocking
`mmff.run()` for end-to-end. Date of measurements: 2026-12-20.

---

## 2. Executive summary — the numbers that matter

**Scan throughput (xylitol, production PN path, power-of-two replica sweep):**

| nSys | UFF+PN (M replica-steps/s) | MMFF+PN | UFF legacy | MMFF legacy |
|---:|---:|---:|---:|---:|
| 64 | 1.41 | 1.65 | 1.99 | 3.05 |
| 128 | 2.65 | 2.22 | 3.92 | 6.03 |
| 256 | 4.65 | 6.21 | 7.36 | 10.93 |
| 512 | 7.18 | 9.10 | 11.34 | 19.62 |
| 1024 | 8.31 | 9.49 | 15.99 | 25.04 |
| 2048 | 10.06 | 11.20 | 18.21 | 25.78 |
| 4096 | 11.17 | 13.13 | 18.22 | 28.62 |
| **8192** | **11.91** | **13.68** | **20.73** | 28.19 |
| 16384 | 11.55 | 13.53 | 20.34 | **29.34** |

- **Saturation: ~8k replicas** on the RTX 3090 for xylitol-class molecules; beyond that flat/slightly declining.
- **Peak production throughput: UFF+PN 11.9M, MMFF+PN 13.7M replica-steps/s** = **0.084/0.073 µs per replica-step**.
- The GridFF paper (arXiv 2508.15522) reports 7–16M configurations/s *including* GridFF surface interpolation cost — **this build matches the paper band while additionally carrying the PN H-bond correction**.
- The epair correction costs **~2.2× per step** vs legacy (MMFF 29.3→13.7M, UFF 20.7→11.9M at scale). Part is intrinsic: 37 vs 22 sites (lone-pair dummies are real additional particles in the dynamics).
- Below ~256 replicas the pipeline is **kernel-launch-bound** (batch-step floor ~20–50 µs regardless of replica count): small-nSys benchmarks massively understate per-replica throughput. **All reporting must use replica-steps/s at nSys ≥ 4096.**

![throughput scaling](fig_perf/throughput_scaling.png)

---

## 3. Measurement methodology — read before quoting any number

1. **Units.** `µs/step` figures in this campaign are per **batch-step** (one MD step for *all* replicas at once). Per-replica-step cost = batch-step / nSys. The only meaningful cross-configuration metric is **replica-steps/s**.
2. **Launch-bound floor.** A single batch-step enqueues ~5–10 kernels; on this host that costs ~20–50 µs in launch+execute latency even for tiny grids. Any measurement at nSys ≲ 512 is dominated by this floor and says little about kernel quality.
3. **GPU clock ramping.** Cold-start `bench_md_e2e.py` runs vary up to **2×** run-to-run (P-state ramp). Warmup ≥ 20 steps is included, but cross-process comparisons of few-percent effects are meaningless. Use interleaved measurement for that (next point).
4. **Interleaved drift-controlled A/B** (`bench_pn_ab.py` pattern): both kernel variants compiled side-by-side in one process, alternating step-by-step (A,B,A,B… plus reversed B,A pass), device-event timing, waterbox_4x4x4 nSys=16. Residual slot-ordering bias ~2% — verify with an unchanged control kernel. This is the **only** valid method for few-percent kernel comparisons on this machine; it directly disproved one false "regression" during the campaign (machine drift moved the *unchanged baseline* by 15%).
5. **Harnesses:** end-to-end `tests/tMMFF/epair/bench_md_e2e.py` (production C++ path, `python3 -u bench_md_e2e.py xylitol on 5000 1000 20 uff`); kernel events `tests/tMMFF/epair/bench_kernels.py` scenario `py_kevents`; CSV record `tests/tMMFF/epair/out_bench/md_e2e_results.csv`.

---

## 4. Campaign history — what was optimized and what each item cost/paid

Baseline for "before/after" kernel numbers is commit `65a1c078` (itself containing the first
campaign phase P1–P3/P6 + audit bugfixes BUG-1..7). Full per-item detail in the two companion docs.

### Phase 1 (perf agent "P-series", in `65a1c078`)

| item | change | measured result |
|---|---|---|
| P1 | GPU-side FIRE `cvf` reduction (`reduceClearCVF`/`applyBrakes` kernels replace full-array PCIe round-trips) | xylitol e2e at nSys=256: UFF ~81→70 µs, MMFF ~51→42 µs batch-step |
| P2 | removed provably redundant force-clear kernels | no measurable e2e win (documented honestly; kept for semantic clarity) |
| P3 | exclusion-cursor hoisted to register per row | split real kernel −9.3%, fused −11.4% (interleaved A/B) |
| P4 | dummy-class workgroup specialization | **REJECTED: 0% non-PBC, −15.7% PBC** — reverted; negative result documented |
| P6 | squared-distance pre-filter in split SR kernel | SR kernel −3.9% (SRcut=4) / −12.2% (SRcut=1.5) |
| CPU | `exclimg[512]` bitmap → cursor merge | bitwise identical, 1.05× CPU eval; removed silent `ipbc≥512` fallback |

### Phase 2 (audit + OPT series, uncommitted working tree)

| item | change | measured result |
|---|---|---|
| OPT-1 | pure-dummy workgroups fast-exit in `getNonBondReal_ex2` (57% of workgroups were staging tiles just to write 0) | part of split-real win below |
| OPT-2 | tile=64/128, ly=4 | **REJECTED: SM starvation on 82-SM card** — reverted |
| OPT-3 | distance-first pre-filter placement (before exclusion cursor/mixing) | part of SR win |
| OPT-4 | `-DPN_NO_PBC` compile-time specialization | registers 63→40/55→38/53→39, 0 spills — unlocks occupancy |
| OPT-5 | SFU math: `rsqrt` for Rdamp=0 (warp-uniform, bitwise-identical Rdamp>0), SR3 cutoff/division cleanup | part of both wins |
| OPT-6 | UFF kernel stack frames eliminated (48 B→0), dead writes removed | register table below |
| OPT-7/10 | single-sync UFF chunk: max(raw_f²) + NaN folded into `reduceClearCVF`; dynamic workgroup size | removed per-chunk full-force PCIe download + one pipeline stall |
| OPT-11 | exact triclinic fractional-box PBC image culling in `addEpairPN_ex2` + direct image displacement | **the big SR win**; also 118× more accurate than incremental shifts on sheared cells |
| BUG-8 | CPU heap OOB `shifts[-1]` read at nPBC=(0,0,0) root-caused & fixed | intermittent `Ec=inf/nan` eliminated |

### Kernel-level results (waterbox_4x4x4, 448 sites, nSys=16, interleaved reversed-order A/B, SR3 SRcut=4.0)

| workload | baseline `65a1c078` | optimized | speedup | parity max\|dF\| |
|---|---:|---:|---:|---:|
| PBC(1,1,1) split real | 0.9748 ms | 0.7229 ms | **1.35×** | 3.6e-7 |
| PBC(1,1,1) split SR | 0.6758 ms | 0.0952 ms | **7.10×** | 3.6e-7 |
| PBC(1,1,1) split total | 1.6507 ms | 0.8182 ms | **2.02×** | 3.6e-7 |
| PBC(1,1,1) fused | 1.7838 ms | 1.7889 ms | 1.00× (not optimized — split-only changes) | 3.6e-7 |
| isolated split total | 0.1139 ms | 0.1055 ms | 1.08× | 2.7e-7 |
| isolated fused | 0.1421 ms | 0.1331 ms | 1.07× | 2.4e-7 |
| xylitol nSys=256 split total | 0.0307 ms | 0.0287 ms | 1.07× | 1.8e-7 |
| xylitol nSys=256 fused | 0.0338 ms | 0.0313 ms | 1.08× | 1.9e-7 |

![kernel benchmark panels](fig_perf/benchmark_results.png)

### Register pressure (ptxas -v, sm_86) — the mechanism behind the wins

| kernel | before | after | note |
|---|---|---|---|
| `getNonBondPN_ex2` (fused) | 63 reg | 40 reg | 63 sat 1 below Ampere's 64-reg cliff — root cause of the P4 regression |
| `getNonBondReal_ex2` (split) | 55 reg | 38 reg | `-DPN_NO_PBC` |
| `addEpairPN_ex2` (SR) | 53 reg | 39 reg | `-DPN_NO_PBC` |
| `updateAtomsMMFFf4` (UFF integrator) | 58 reg / 120 B stack | 38 reg / 32 B | ungated `printf` was forcing the frame |
| `evalBondsAndHNeigh_UFF` | 48 B stack | 0 B | `#pragma unroll` selects replace int-pointer casts |

### cvf synchronization cadence experiment (user-directed)

UFF chunk cadence `nPerVF` 10 vs 100 at nSys=5000: **10.76M vs 10.52M — no difference** (noise).
After OPT-7 the per-chunk reduction is fully amortized at production replica counts; the GPU is
compute-bound, not sync-bound. Cadence stays at 10 (also converged to lower max force in the test).
Note the integrator is **fixed-dt chunked damped MD** — cvf only adapts per-replica damping; true
FIRE's per-step global reduction was rejected by design exactly for this reason (same conclusion as
the GridFF paper).

---

## 5. Analysis — what limits what

1. **nSys ≲ 512:** kernel-launch latency floor (~20–50 µs/batch-step; UFF floor higher than MMFF because its bonded evaluation enqueues more kernels). Nothing kernel-side can fix this; the fix is production configuration (run thousands of replicas — which scans do anyway) or OPT-9 (fewer, larger kernels).
2. **nSys ≳ 8192:** compute-saturated. Throughput gains must come from kernel arithmetic/traversal reductions: the remaining candidates are OPT-9 (single-workgroup multi-step small-molecule kernel — also attacks the launch floor), OPT-12 (tile bounding-box rejection for dense boxes), OPT-8 (fuse `assembleForces_UFF` into the integrator, ~10–15% UFF scan win).
3. **PN cost decomposition:** epair-on costs ~2.2× vs legacy at scale. Contributors: (a) 68% more sites (37 vs 22 — dummies are real particles in the force loop), (b) the SR epair gather kernel itself, (c) image-aware exclusion machinery in real-real. This is the price of the physics, not an implementation defect — validated numerically at every step.
4. **Split vs fused under PBC:** the OPT series touched only split kernels; fused PBC is now relatively worse (2.2× slower than split total under PBC(1,1,1)). **Split is the production default** — already what `setPnGpuMode(2)` selects. If fused mode is ever needed for large PBC systems, porting OPT-11 there is the first item.
5. **The traversal-bound doctrine, confirmed:** the biggest kernel wins (7.1× SR) came from *reducing traversal* (per-pair image culling, dummy-workgroup elimination, pre-filter placement) — not arithmetic. Arithmetic micro-optimization without traversal reduction measured ≤ 4–12%. Future work should be evaluated against this doctrine.

---

## 6. Validation status (unchanged physics)

- **22/22 regression tests pass** on the final tree: oracle GPU-vs-CPU parity under PBC (`test_pbc_excl_compose`, max|dF| ~1e-10), multi-replica scan parity (max|dF| = 1.15e-5, momentum conserved), NaN-overwrite contract, NaN fail-loud (MMFF+UFF), boundary-brake exactness, chunk remainder, ABI/layout tests, 25/25 stress runs of the previously-flaky force-parity test.
- **Correctness bugs fixed en route** (8): silent GridFF additive-clear corruption; the exact 4.02 eV MMFF pi-energy mismatch (`-K*c` vs `K*(1-c)` — now 1.6e-6 eV); signed PBC exclusion-key overflow at npbc ≥ 128; ungated printf; +Inf force-cap zeroing; UFF double-PBC-shift/dead-load edge cases; cursor tail termination; CPU heap OOB `shifts[-1]`.
- **Visual verification** — corrected pipeline `tests/tMMFF/epair/viz_relax_epair_correct.py` (production physics end-to-end: Paolo-typed inputs, fitted `EpairTypes.dat` bundle via `apply_epair_bundle`, Morse kMorse=1.6, exact Coulomb, Lepairs=1.2). **External review 2026-12-20 corrected three errors in the first version of this section** — responses verified by re-measurement:
  - `ice64_ideal_relax.xyz` — ideal ice-Ic (64 waters, diamond O lattice a=6.35/nn 2.75, Bernal-Fowler ice-rules protons, exact initial tetrahedral geometry): relaxes to a fully H-bonded network — **128/128 contacts intermolecular proper H-bonds, H···O 1.94±0.04 A, O-H···O angle 163.3±8.7 deg (117/128 above 150 deg)**. 43 of the bonds cross periodic images. Image/fragment-aware analysis; numbers independently reproduced by the reviewing agent.
  - `ice64_noise025_relax.xyz` — same crystal with **rigid-molecule** perturbation (translation+rotation, covalent geometry intact; initial E=315.9, maxF=18.2 — physical disorder): the network **re-forms** to statistical identity with the ideal case (128 H-bonds, H···O 1.93±0.04 A, angle 162.7±9.6 deg), final energy -17.61 vs -17.79 ideal (correct ordering). *The first version of this experiment was invalid: per-atom noise + modulo-wrap tore 18 covalent bonds across the periodic boundary (initial E=35271, maxF=692); the fixture is now rigid-molecule and validated.*
  - `xylitol_paolo_pbc12_relax.xyz` — xylitol in 12 A cubic PBC box. **Corrected interpretation:** the molecule rearranges substantially (mean displacement 1.31 A, max 3.55 A) and forms 2 **intramolecular** H-bonds (H···O ~2.0 A, but bent: angle 130±17 deg) — NOT intermolecular bonds to periodic images as first reported (the analysis had not tracked fragment/image identity). Xylitol satisfies its donors internally. **Provenance caveat:** charges are heuristic locally-generated values (O2/H8/C_3/H_, neutralized), not Paolo RESP — xylitol results are exploratory; quantitative validation uses water only (Paolo charges). Confirmed typing/RESP for xylitol is an open ask in `tests/tMMFF/epair/Paolos_Data/questions_for_paolo.md`.
  - **Density note (corrected):** the fixed 12.7 A box fixes density at 0.935 g/cm3 by construction; the O···O expansion 2.75->2.89 during relaxation is internal structural distortion at fixed density, not evidence about equilibrium density. Equilibrium density requires the relaxed E(V) curve — see open items.
  - **Force floor (corrected, review point):** fp32-vs-fp64 force parity ~1e-5 at generic geometries does NOT by itself prove 1e-4 reachable — near equilibrium the coordinate-update precision also matters (fp32 position spacing at |x|~12 A is ~1e-6 A, larger than the per-step displacement of a damped optimizer at small dt — which explains the measured dt-scaling inversion: dt=0.1 saturates ~1e-2, dt=0.02 reaches ~2e-3, dt=0.005 converges *slower*). The defensible statement: the current brake+damped-MD optimizer is inefficient near equilibrium; fp32's contribution is unresolved pending the fixed-geometry fp32/fp64 residual experiment (open items).
  - **Deprecated:** `viz_relax_trajectories.py` (synthetic placeholder SR params, no bundle injection — wrong physics) now refuses to run without `--i-know-synthetic-params`.
![relaxation convergence](fig_perf/relax_convergence.png)

### 6.1 Production C++ optimizer audit (2026-12-20, review response P1.10)

The reviewer flagged that the harness convergence measurements do not validate the C++ production optimizer, and found convergence-semantics inconsistencies. Audit outcome — the problems were worse than reported:

1. **Convergence criteria unified to worst-atom force of the COMPLETE constrained objective.** Previously the MMFF GPU paths decided convergence on `fire.ff` = chunk-averaged **sum** of squared forces over all atoms — extensive in system size, so the meaning of `Fconv` depended on how big the molecule is, and a single stiff atom could hide in the average. Now `updateAtomsMMFFf4` (`relax_multi.cl`) and the UFF mover write into `cvf.w` each step the |f|² measured **after** constraint/bbox/inter-system forces are added and pi-forces are tangent-projected, but **before** Langevin thermal noise (R2.7-P0.1 — the round-1 version captured the bare force-field force before constraints, which could false-converge restrained scans or never converge when restraint and molecular forces correctly compensate). `reduceClearCVF` max-reduces it; `evalVFs`/`updateMultiExploring` consume it — same criterion in all GPU paths. Caveat: the force-field part is Flimit-clamped far from equilibrium, but clamping is inactive near convergence so the metric is exact where it matters. `fire.ff` is retained exclusively for integrator adaptation, never for convergence. The CPU hybrid path (`run_omp_ocl`, `move_FIRE`) used a mass-weighted sum-of-squares; it now computes the worst-atom |f|² over all vectors before the move and converges on that.
2. **Stale-readback + same-geometry defects fixed.** `run_ocl_opt` (the iParalel=2 production path) returned on convergence **without downloading positions or forces — downstream consumers silently saw the INPUT geometry**; `eval_MMFFf4_ocl` had its convergence early-return commented out entirely (never converged, always ran full budget) and also downloaded positions only. Both now download positions+forces before every exit. Additionally (R2.7-P0.2) the integration order meant downloaded forces were evaluated at the PRE-move positions of the last step — the returned geometry was never actually verified against Fconv. All three GPU paths (`run_ocl_opt`, `eval_MMFFf4_ocl`, `run_uff_ocl`) now re-evaluate forces at the final positions before download (MMFF: dt=0 mover pass, which stores forces and skips integration; UFF: force-kernel re-evaluation only, since the UFF mover only reads aforce). Regression test: `test_gpu_convergence_contract.py` strengthened in R2.7 — NaN-garbage mirror isolation before the loose run (the round-1 version's stale detection was vacuous because run 1 had already populated the mirror), independent dt=0 force re-evaluation at the returned geometry (must match bit-exactly), coverage of a hydrogen-bonded water dimer for BOTH MMFFsp3 and UFF. All three systems PASS with max|dF| = 0.0.
3. **`run_ocl_loc` (iParalel=3/4 for MMFFsp3) is broken by architecture and now fails loudly.** The fused `evalMMFFf4_local1/2` kernels iterate multiple steps fully in registers/local memory and write **neither** `cvf` **nor** `aforce**: convergence always false-fired at the first chunk with exactly |F|=0 (verified empirically), FIRE adaptation never happened (it ran fixed damped-MD), and force readback is structurally all zeros. This is not fixable by small surgery — the kernels would need chunk-end writeback of forces and cvf accumulation. The path is unused by current production workflows (python harness uses iParalel=2 for MMFFsp3, run_uff_ocl for UFF). R2.7 hardening: hard-errors for Fconv != 0 (the round-1 guard missed negative Fconv, which squares positive and hits the broken check anyway) and hard-errors unconditionally for PN systems (sr_model != 0) since the fused kernels contain only legacy LJQH evaluation.
4. **`run_omp_ocl` (CPU+GPU hybrid) now hard-errors in all wrong-physics configurations** (R2.7-P0.3 — round 1 only warned, violating fail-loud): bOcl=true with nonbonded active drops ALL nonbonded forces (pre-existing, deliberate since commit f841fae8); PN active (sr_model != 0) errors in both modes since the CPU branch evaluates legacy LJQ without the epair correction. `eval_MMFFf4_ocl` additionally used legacy direct task_NBFF dispatch — now uses the unified `enqueueMMFFNonbonded()` PN dispatch. `run_omp_ocl` with bOcl=false remains correct for LEGACY (non-PN) systems only.
5. **fp32 convergence-floor experiments (P1.8) done — with a methodology caveat added in R2.7.** Force variation after 1e-6 A position perturbations at near-equilibrium geometry measured 3.2e-5 eV/A RMS — BUT (R2.7-P1.3) this measurement conflates numerical noise with the PHYSICAL response ΔF ≈ -H·Δx of the Hessian (H ~ 10-100 eV/A² times 1e-6 A gives exactly the 1e-5..1e-4 eV/A scale observed), so it cannot discriminate fp32 noise from stiffness. The clean experiment — fixed-geometry fp32-vs-fp64 force comparison at a near-equilibrium configuration where cancellation is maximal — is in §6.3. The coordinate-magnitude control (shift box origin by +100 A: floor unchanged 9.50e-3 vs 9.52e-3) does show absolute-position ulp does not dominate at these displacements. Terminology correction (R2.7): the production GPU integrator is NOT full FIRE — the dt-adaptation lines are commented out in the C++ `FIRE::update_params` ("chunked damped MD intentionally keeps dt fixed"); it is chunked damped-MD with cosine-controlled velocity braking and damping adaptation at fixed dt. With that integrator the single-water contract test converges to host max|F| = 1.8e-4 within 300 steps — but this does not by itself establish that hydrogen-bonded systems converge below 1e-4 (see §6.3). The python-harness brake integrator should not be used for quantitative convergence claims.

### 6.2 Ice E(V) curve — first relaxed-density measurement (2026-12-20)

Relaxed energy per water vs cubic lattice parameter of the 64-water ice-Ic cell (`tests/tMMFF/epair/ice_ev_curve.py`, fixed ice-rules proton configuration, deep convergence 8000–20000 steps, best-converged value per volume):

| a (A) | nn (A) | rho (g/cm3) | E/water (eV) | maxF |
|---|---|---|---|---|
| 6.10 | 2.641 | 1.054 | -0.26752 | 8.5e-3 |
| 6.25 | 2.706 | 0.980 | -0.27543 | 9.2e-3 |
| 6.40 | 2.771 | 0.913 | -0.27923 | 1.5e-3 |
| 6.55 | 2.836 | 0.852 | -0.28580 | 1.1e-3 |
| 6.70 | 2.901 | 0.796 | -0.29310 | 6.7e-4 |
| 6.85 | 2.966 | 0.745 | -0.29454 | 1.1e-4 |

Findings and caveats:
- **The curve decreases monotonically over the entire range — no minimum found even at rho=0.745 g/cm3** (experimental ice-Ih rho ~= 0.92, nn 2.75-2.76). Either the model's equilibrium ice density is far below experiment, or the experiment design does not capture the true bulk equation of state (below).
- Compressed points remain under-relaxed even at 20000 steps (maxF 8-9e-3); residual-force truncation makes compressed energies *upper bounds*. CORRECTED INTERPRETATION (R2.7-P1.2, sign error in the previous version): because further relaxation can only LOWER the compressed energies, the true high-density end of the curve is lower than measured — which WEAKENS (or could even eliminate) the apparent monotonic preference for low density. The density question is therefore **inconclusive**, not conservative evidence against the fit. Shallow-scan (8000 steps) values were 2-6 meV/water higher at the compressed end — convergence depth matters at the few-meV scale, and a proper measurement needs uniform tight convergence (or pressure/force-equilibrated volume optimization) at every point.
- Coulomb image convergence itself is excellent: nPBC (1,1,1) vs (2,2,2) differ by 4e-5 eV/water. The proton configuration carries a net dipole of 3.0 e·A — fixed for all volumes; proton-config sampling (Bernal-Fowler ensemble) is not done and could shift the curve by meV-scale amounts comparable to the total variation (27 meV over the whole range).
- At large fixed volumes the network can distort internally (void formation, local reconstruction) rather than uniformly stretching H-bonds — so the curve is not a clean bulk EOS measurement even setting proton sampling aside.
- **This is a fit-quality question for Paolo/the user, not an implementation defect**: forces are oracle-validated, convergence measured. Decision needed: extend scan to larger volumes / add pressure control / accept as model property.

### 6.3 Round-2 review resolution (2026-12-20, R2.7)

**Initial-ice force anomaly (R2-P1.1) — RESOLVED, benign.** The review flagged that ideal ice starts at E=+308 eV, maxF=16.7 eV/A despite perfect tetrahedral network geometry. Decomposition (`ice_initial_force_decomp.py`, selective channel elimination at the initial geometry):

| configuration | E (eV) | maxF (eV/A) |
|---|---|---|
| full | +308.3 | 16.68 |
| no Coulomb | +335.9 | 17.02 |
| no SR/H2 | +321.7 | 16.84 |
| bonded+vdW only | +349.3 | 17.21 |
| **isolated single H2O, same internal geometry** | **+8.7** | **16.93** |

The isolated water alone carries essentially the entire initial force — **the strain is intramolecular, not intermolecular**: the ice builder places waters with H-O-H angle 109.47 deg (tetrahedral, for ice-rules network bookkeeping) and O-H 0.9572 A, while the forcefield's internal equilibrium is angle ~104.5 deg and O-H l0=0.973 A (plus the epair/pi dummy network has its own angular stiffness Ksp=4.8 and radial k=10 at l0=1.2 whose idealized initial arrangement is strained by the covalent mismatch). Coulomb and SR are both slightly binding at the initial geometry, not straining. Conclusion: large initial forces are the expected consequence of an idealized initial geometry, not a physics or fit anomaly — relaxation first resolves intramolecular+dummy strain, then network strain. Caveat for future fixtures: ice-builder waters should ideally be pre-relaxed internally before network assembly if clean initial conditions matter.

**Convergence contract round-2 (R2.7-P0.1/P0.2/P0.3/P0.4 + strengthened P1.4) — all implemented and verified**, see items 1-4 of §6.1 and `test_gpu_convergence_contract.py` / `test_pack_preflight.py`: worst-atom metric now measures the complete constrained objective post-constraints/pi-projection; all GPU paths re-evaluate forces at the final positions before download (same-geometry contract — verified bit-exact max|dF|=0.0 by independent dt=0 re-evaluation on water monomer, MMFF dimer and UFF dimer); PN-incompatible C++ paths hard-error instead of warning; post-encoding exclusion rows are validated+canonicalized in atom-major/image-minor order; bundle-config consistency enforced at pack time (init_PN settings must match the fit's global sr_model/SRcut/Rdamp/kMorse/sEpairs).

**Round-3 acceptance checkpoint (2026-12-20) — MET.** Per the third review's closing definition: (1) python packing/harness overhead eliminated — exclusion preflight fully vectorized (reviewer-measured 115x speedup class, ~45s→0.4s extrapolated at 16k replicas), canonicalization duplicate-detection defect fixed, 3x per-step queue.finish() removed from the python harness (-17% step time even on a single water; larger at scale); (2) convergence verification completed — verifyFinalForces() at every convergence exit confirms the fresh same-geometry forces satisfy Fconv (verified live: 1.5e-4/2.2e-2/6.0e-3 vs 5e-2 on the three contract systems), chunk cadence nPerVFs now configurable via setNPerVFs(); (3) all targeted regressions pass. Residual accepted caveat: the convergence metric uses post-clamp forces — a restraint stronger than Flimit could compensate a clamped force (requires |fFF|>Flimit AND compensating restraint simultaneously); the final-geometry verification uses raw pre-clamp forces, which bounds this case conservatively. Deferred by reviewer agreement: fp64 floor investigation, ice density/xylitol RESP science, unused hybrid-mode repairs.

**Round-4 closing corrections (2026-12-20) — IMPLEMENTATION CAMPAIGN CLOSED.** The fourth review accepted the python/kernel/exclusion work and found two defects in the round-3 C++ changes, both fixed: (1) verifyFinalForces() now **decides** convergence — returns bool, all three exits declare convergence only if the fresh same-geometry forces satisfy Fconv (x2 tolerance), failure continues integration while budget remains and honestly reports NOT CONVERGED at exhaustion; explicit NaN check hard-errors (NaN comparisons are false, so NaN would have silently passed the maximum reduction); (2) run_ocl_opt's `nPerVFs = _min(10,niter)` had no local declaration — it assigned the MEMBER, permanently clobbering setNPerVFs() configuration; now a local const derived from the member. All regressions re-verified. **The deferred scientific questions are now tracked in [`../../Tasks/HbondEpair/deferred_scientific_questions.md`](../../Tasks/HbondEpair/deferred_scientific_questions.md)** — ice equilibrium density, xylitol RESP provenance, fp32 convergence floor, dummy-site angular strain. These are force-field quality/transferability/precision investigations, NOT implementation defects; production calculations can proceed with validated parameter sets.

**fp32 residual — status (R2.7-P1.3):** the clean fixed-geometry fp32-vs-fp64 comparison at a near-equilibrium configuration is NOT yet done — it requires wiring the fp64 CPU evaluator (or the fp64 nonbonded oracle plus fp64 bonded assembly) for a full production system, which does not currently exist in accessible form. What exists: GPU↔fp64-oracle nonbonded parity at generic geometries ~1e-5 eV/A (test_pbc_excl_compose), and the +100 A coordinate-shift control showing position-ulp does not dominate. The Hessian-contamination correction to the round-1 noise measurement is documented in §6.1 item 5. Tracked as Q3 in the deferred scientific questions document.

---

## 7. Reproduction recipes

```bash
cd tests/tMMFF/epair
# throughput at production scale (power-of-two sweep):
for ns in 64 128 256 512 1024 2048 4096 8192 16384; do
  python3 -u bench_md_e2e.py xylitol on  $ns 1000 20 uff 2>/dev/null | grep MD_E2E_RESULT
  python3 -u bench_md_e2e.py xylitol off $ns 1000 20 uff 2>/dev/null | grep MD_E2E_RESULT
done
# visual verification trajectories + convergence plots:
python3 -u viz_relax_epair_correct.py
# regression battery: see PN_OpenCL_Audit_and_Design.md §7.4 (22 tests)
```

## 8. Open items (prioritized for scan production)

1. **OPT-9** — single-workgroup multi-step fused kernel for natoms ≤ 64: biggest remaining scan win (attacks both the launch floor and per-step orchestration).
2. **OPT-8** — fuse `assembleForces_UFF` into `updateAtomsMMFFf4` (~10–15% UFF scan win, small).
3. **OPT-12** — per-tile bounding-box rejection in the SR kernel for large dense boxes (waterbox 8³+).
4. Fused-mode PBC: port OPT-11 if fused is ever needed there; otherwise document split as the permanent production default.
5. ~~Benchmark hygiene~~ DONE 2026-12-20: A/B harness archived self-contained (`bench_pn_ab_historical.py` + kernel snapshots), labeled SR4/1.5-synthetic vs SR3/4.0-production.
6. **Ice equilibrium density (fit-quality question for Paolo/user)** — the relaxed E(V) curve decreases monotonically down to rho=0.745 g/cm3 with no minimum (§6.2); real ice is 0.92. Decision needed: extend scan/pressure control, or accept as model property of the current fit. **Tracked as Q1 in [`deferred_scientific_questions.md`](../../Tasks/HbondEpair/deferred_scientific_questions.md)** with the full confound list.
7. **Xylitol RESP charges** — heuristic locally-generated charges make xylitol results exploratory; confirmation requested in `questions_for_paolo.md`. Water systems use Paolo's real charges and are unaffected. **Tracked as Q2 in the deferred scientific questions document.**
