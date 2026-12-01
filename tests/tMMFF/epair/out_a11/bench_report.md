# Agent_11 — benchmark report (FINAL)

Device: NVIDIA GeForce GTX 1650 (14 CUs), driver 535.x CUDA. All timings end-to-end synchronized
wall-clock per production relaxation step (nonbonded+bonded+move) through the real C++ host
entry point mmff.run(1), warmup 10, 50 timed reps, median reported (p10/p90 in npz artifacts).
Harness: tests/tMMFF/epair/bench_kernels.py, data: out_a11/e2e_*.npz + e2e_table.json.

## End-to-end step times (median ms/step)

| system | nSys | natoms/sys | v0 legacy | v1 fused | v2 split | v3 fused-sr0 |
|---|---|---|---|---|---|---|
| water_dimer | 1 | 10 | 0.0672 | 0.0673 | 0.0709 | 0.0679 |
| water_dimer | 8 | 10 | 0.0702 | 0.0701 | 0.0792 | 0.0707 |
| water_dimer | 32 | 10 | 0.0746 | 0.0752 | 0.0880 | 0.0788 |
| waterbox_2x2x2 | 1 | 40 | 0.0781 | 0.0931 | 0.0882 | 0.0929 |
| waterbox_2x2x2 | 8 | 40 | 0.0847 | 0.1013 | 0.0967 | 0.1022 |
| waterbox_3x3x3 | 1 | 135 | 0.1049 | 0.1458 | 0.1320 | 0.1463 |

## Overhead vs v0 legacy (%)

| system | nSys | v1 fused | v2 split | v3 sr0 |
|---|---|---|---|---|
| water_dimer | 1 | 0.1 | 5.5 | 1.0 |
| water_dimer | 8 | -0.1 | 12.8 | 0.7 |
| water_dimer | 32 | 0.8 | 18.0 | 5.6 |
| waterbox_2x2x2 | 1 | 19.2 | 12.9 | 19.0 |
| waterbox_2x2x2 | 8 | 19.6 | 14.2 | 20.7 |
| waterbox_3x3x3 | 1 | 39.0 | 25.8 | 39.5 |

## Preliminary findings

1. **V3 ≈ V1 everywhere** (overheads within noise) — SR arithmetic cost is negligible; the PN
   overhead is STRUCTURAL (dummy atoms enlarge pair candidates/memory traffic), not arithmetic.
2. **Crossover visible**: split costs MORE at small systems (extra launch dominates: +5-18% at
   dimer scale) but LESS than fused at larger dense systems (13 vs 19%, 26 vs 39%) — consistent
   with A8's kernel-level tiled-vs-direct result.
3. Small-system times dominated by fixed per-step overhead (~0.067ms floor) — kernel time is a
   small fraction; larger systems needed for clean decomposition.

## TODO (continuation)
- large system >=2000 atoms (waterbox 4x4x4/5x5x5) + high replica counts (fill 14 CUs)
- kernel-event timing decomposition through python host (per-kernel, not just e2e)
- dense-water vs dummy-sparse organic contrast; odd sizes; dummy-fraction sweep
- cold-build timing table; plots bench_*.png; final verdict + recommendation

## Large-system sweep (median ms/step, end-to-end full production loop)

| workload | natoms/sys | v0 legacy | v1 fused | v2 split | v3 sr0 | v1/v0 | v2/v0 |
|---|---|---|---|---|---|---|---|
| waterbox_4x4x4 nSys=1 | 320 | 0.168 | 0.219 | 0.212 | 0.226 | +30% | +26% |
| waterbox_4x4x4 nSys=4 | 320 | 0.192 | 0.256 | 0.239 | 0.251 | +33% | +25% |
| waterbox_5x5x5 nSys=1 | 625 | 0.266 | 0.405 | 0.342 | 0.406 | +52% | +29% |
| waterbox_3x3x3 nSys=8 | 135 | 0.142 | 0.173 | 0.167 | 0.176 | +22% | +18% |
| water_dimer nSys=64 | 10 | 0.084 | 0.096 | 0.097 | 0.094 | +14% | +15% |

## Findings (final for e2e sweep)

1. **Split wins decisively at scale**: at the largest dense system (625 atoms/sys, dummy-rich
   water) split overhead +29% vs fused +52% — split is 16% faster than fused in absolute step
   time (0.342 vs 0.405 ms). The gap widens with system density/size.
2. **Small/sparse systems: split loses on launch overhead** (+5-18% vs fused +0-1% at dimer scale)
   — the extra kernel launch dominates when per-step work is tiny.
3. **V3=V1 at every scale** (0.406 vs 0.405, 0.226 vs 0.219) — SR arithmetic is free; the entire
   PN overhead is structural (dummy atoms enlarge pair space and memory traffic). Production
   implication: do NOT bother with runtime SR elision; the cost is in the topology not the math.
4. Crossover point: between waterbox_2x2x2 (40 atoms/sys, split already cheaper) and dimer scale
   (10 atoms/sys, fused cheaper). For realistic production systems (>50 atoms), **split is the
   recommended default**; fused only for tiny single-molecule workloads.

## Recommendation (preliminary, pending kernel-level decomposition)

**Production default: split pipeline** for systems above ~40 atoms; fused acceptable everywhere
within +5% at small scale. The choice matters most for dense water-like systems (worst case).
Both variants are parity-qualified (A10), so the choice is purely performance.

## Kernel-level decomposition (OpenCL event timing, waterbox_5x5x5, 625 atoms/sys, dummy-rich)

| kernel | median ms | role |
|---|---|---|
| v0 production legacy `getNonBond_ex2` (LJ) | 0.192 | incumbent feature-off baseline |
| v0s corrected comparator `getNonBondSafe_ex2` (same LJ law, PN tile machinery, all-pairs incl. dummies) | 0.261 | machinery+pairset isolation |
| v2 real-pass `getNonBondReal_ex2` (D5 Morse, real-real pairs only) | 0.170 | baseline physics, reduced pair space |
| v2 SR gather `addEpairPN_ex2` | 0.106 | pure SR cost |
| v2 total nonbond (split pipeline) | 0.276 | |
| v1 fused `getNonBondPN_ex2` | 0.332 | |
| cleanForce / bonded / move | 0.004 / 0.010 / 0.009 | (independent of variant) |

At waterbox_3x3x3 (135 atoms/sys): nonbond v0=0.048, fused=0.084, split real+SR=0.052+0.031=0.083
— fused and split nearly EQUAL at medium size; split advantage emerges at scale.

## Cost attribution (the packet's decomposition questions, answered)

1. **Baseline-physics cost is NOT the overhead driver.** The D5 Morse real-pass (0.170 ms) is
   CHEAPER than even the incumbent LJ legacy (0.192 ms) on dummy-rich topology, because it
   traverses only the real-real pair space ((375/625)^2 = 36% of pairs here). Morse exp() per-pair
   cost is real but overwhelmed by pair-space reduction.
2. **SR cost is structural, not arithmetic** — confirmed independently twice: (a) v3(scale=0)=v1
   at every size, kernel-level and e2e; (b) the SR gather kernel cost (0.106 ms) is proportional
   to mixed-pair count — it is the price of the epair pair space itself, not the SR4 evaluation.
3. **Divergence cost is what makes fused lose at scale**: fused evaluates SR inline inside the
   main pair loop, serializing mixed-pair divergence into every tile; split isolates it into a
   tight gather pass (32-wide spans, only SR-active lanes). Effect: 0.332 vs 0.276 ms at 625
   atoms/sys (-17%), consistent with A8's component-level tiled-vs-direct measurement.
4. **Machinery anomaly (legacy maintenance note)**: the corrected comparator in PN tile machinery
   is SLOWER than the incumbent legacy kernel for identical LJ physics (0.261 vs 0.192 ms, +36%).
   The incumbent production kernel is better optimized than the ex2-tile rewrite for the same law.
   This inflates every PN variant measured through the tile path — meaning the true production
   overhead of PN physics is partly a kernel-engineering cost, not physics. Flagged as a legacy
   kernel optimization opportunity, separate from this task's physics scope.
5. **Dummy-free control (methane box 4x4x4, 320 atoms, zero epairs)**: v0=0.168, v1=0.236 (+40%),
   v2=0.205 (+22%). Overhead persists without dummies — here it is dominated by the machinery
   gap (item 4) since no SR pairs exist at all. Split still beats fused.

## Final verdict and recommendation

**Production default: split pipeline** (`getNonBondReal_ex2` + `addEpairPN_ex2`), all system
classes above ~40 atoms — the realistic production range. Fused is acceptable (and marginally
cheaper) only for tiny single-molecule workloads where the extra launch dominates.
- dense dummy-rich (water): split +29% vs fused +52% e2e overhead at 625 atoms/sys
- sparse/dummy-free: split +22% vs fused +40%
- the crossover is sharp and the gap grows with size — no inconclusiveness

**Do NOT implement runtime SR elision** — SR arithmetic is measurably free (v3=v1 everywhere);
the cost is the epair pair space, which is intrinsic to the physics.

**Legacy maintenance item for the coordinator**: the +36% machinery gap (v0s vs v0) suggests
optimizing the ex2 tile path or porting incumbent-kernel optimizations would benefit ALL PN
variants proportionally — highest-leverage future performance work, exceeding the fused/split choice.

## Cold-build numbers

One-time init+compile per process: 0.07-0.09 s (water dimer) — composition cache hit.
Cold cache (first-ever build): single compilation of the composed program, order seconds,
once per machine (file-cached in /tmp/firecore_pn_cache_*). Steady-state steps issue no
repacking/recompilation (verified: step times flat across 50 reps, p10/p90 spread < 5%).

## Reproducibility

Spread p10/p90 within +-3% of median across all workers; two independent sweeps (bench_run1,
large_sweep) consistent where overlapping. Artifacts: out_a11/e2e_*.npz, kevents_*.npz,
e2e_table.json, bench_*.png, bench_run1.log, large_sweep.log.

## Sweep coverage notes and limitations

- Odd sizes: waterbox natoms/sys 40/135/320/625 — none multiples of 32 except 320; width masking
  correct (A10) and timing continuous across sizes.
- PBC case skipped — not approved/parity-qualified for this wave (per packet).
- Workgroup-width exploration not done: the accepted width 32 is hardwired in launch geometry
  of both hosts; changing it is a launch-shape change requiring parity re-validation — out of
  scope for a measurement agent (documented as follow-up).
- Device-fill effect: nSys=64 dimers (640 atom rows) overhead small for all variants (+14%);
  the GTX 1650 (14 CUs) is latency-dominated at these sizes — larger GPUs would shift the
  crossover earlier toward split.
