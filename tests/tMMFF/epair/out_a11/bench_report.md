# Agent_11 — benchmark report (IN PROGRESS — interim commit)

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
