---
type: BenchmarkReport
title: Corrected ex2 baseline timing analysis
description: Detailed interpretation of the Agent_5 getNonBondSafe_ex2 OpenCL timing smoke measurements for A11 benchmark design
tags: [epair, opencl, benchmark, baseline, a5, a11]
timestamp: 2026-12-01
---

# Corrected ex2 baseline timing analysis

## 1. Executive summary

The Agent_5 timing smoke measured the corrected legacy-physics comparator `getNonBondSafe_ex2` from `cpp/common_resources/cl/relax_nonbond_pn.cl` on an NVIDIA GeForce GTX 1650. The measurements are stable and internally consistent, but they are **not** a production performance comparison and must not be extrapolated to fused or split PN performance.

Median kernel-only times and dense-candidate throughput were:

| atoms | median kernel time | dense candidate slots | dense throughput | dense cost |
|---:|---:|---:|---:|---:|
| 100 | 0.051200 ms | 10,000 | 1.953e8 slots/s | 5.120 ns/slot |
| 500 | 0.202080 ms | 250,000 | 1.237e9 slots/s | 0.808 ns/slot |
| 2000 | 0.837408 ms | 4,000,000 | 4.777e9 slots/s | 0.209 ns/slot |

The strong increase in effective throughput with system size is primarily a **parallelism-fill effect**, not evidence that the algorithm becomes asymptotically cheaper. A 100-atom single-replica launch creates only four 32-lane workgroups, far too few to occupy the GPU. A 2000-atom launch creates 63 workgroups and amortizes instruction latency much better.

The measured kernel is a useful **V0 smoke baseline** for A11. It is not yet an A11-quality benchmark because it uses only 3 warmup launches, 20 timed repetitions, one replica, one dense all-real lattice geometry, p25/p75 spread, and no end-to-end host-path timing. A11 requires at least 10 warmups, at least 50 repetitions, p10/p90 spread, realistic system classes, synchronized end-to-end timing, cold-build timing, and parity-qualified fused/split variants.

## 2. Artifact identity and reproduction

### Source under test

| item | value |
|---|---|
| source | `cpp/common_resources/cl/relax_nonbond_pn.cl` |
| kernel | `getNonBondSafe_ex2` |
| source sha256 | `ce12f7b3ec33be69523451a4e47552faf0e58d2c8735fb947b907583a77e533a` |
| git blob sha1 | `c287e4868f46c7e7492990b1a3a56efc5395aedb` |
| source size | 7993 bytes |
| repository HEAD in artifact | `6367d33b5b0b678064796db528697ee5f2330506` |
| build options | empty string |
| artifact timestamp | 2026-12-01 05:29:45 CET |

### Device and compilation environment

| item | value |
|---|---|
| device | NVIDIA GeForce GTX 1650 |
| vendor | NVIDIA Corporation |
| platform | NVIDIA CUDA, OpenCL 3.0 CUDA 12.1.98 |
| device version | OpenCL 3.0 CUDA |
| OpenCL C version | OpenCL C 1.2 |
| driver | 530.41.03 |
| compute units | 14 |
| device maximum work-group size | 1024 |
| kernel local size used | `(32,1)` |
| kernel reported local memory | 1040 B |
| kernel reported private memory | 0 B |

### Machine-readable artifacts

| artifact | content |
|---|---|
| `tests/tMMFF/epair/out_a5/baseline_timings.json` | all timing repetitions, launch geometry, device metadata, kernel metadata |
| `tests/tMMFF/epair/out_a5/validation_results.json` | oracle validation rows, repeatability evidence, tolerances |
| `tests/tMMFF/epair/out_a5/Agent05_benchmark_review.md` | combined correctness and benchmark review by Agent_5 |
| `tests/tMMFF/epair/test_ex2_baseline.py` | reproduction driver |

Reproduction command:

```bash
cd /home/prokophapala/git/FireCore/tests/tMMFF/epair
PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 python3 -u test_ex2_baseline.py
```

The command rewrites `validation_results.json` and `baseline_timings.json`.

## 3. What exactly was measured

### Kernel and physics

`getNonBondSafe_ex2` is the corrected legacy comparator:

- legacy LJQH pair law transcribed from `relax_multi.cl::getLJQH`;
- additive radius mixing in `REQ.x`;
- multiplicative root-well-depth and charge products in `REQ.yz`;
- Coulomb damping radius `Rdamp=0.5`;
- legacy unhalved directed energy convention;
- chain 1–2 and 1–3 exclusions;
- no nonbonded cutoff in the legacy comparator, so candidate enumeration is dense `N²`;
- no SR/epair contribution;
- no production dispatcher or host integration path.

### Input generation

The timing cases are not the random mixed real/dummy validation systems. They use:

- lattice positions with spacing 2.3 Å;
- `nnode=0`;
- `idum0=natoms`, so every atom is in the real range;
- one system/replica per launch;
- `nPBC=(0,0,0)`, hence isolated nonperiodic evaluation;
- symmetric chain exclusions;
- four random atom types with nonzero LJQH parameters.

Consequences:

1. This is a dense all-real lattice workload.
2. It does **not** represent dummy-sparse organic systems.
3. It does **not** represent dummy-rich water boxes.
4. It does not measure SR candidate density, dummy recoil, or real/dummy span effects.
5. It does not measure PBC cost.

### Launch and timing protocol

| parameter | value |
|---|---:|
| warmup launches | 3 |
| timed repetitions | 20 |
| local size | `(32,1)` |
| global y | 1 replica |
| timer | OpenCL event `START` to `END` |
| host-device transfer | excluded |
| host enqueue/orchestration | excluded |
| force composition/integration | excluded |
| input residency | allocated and uploaded before timing |

The event-time method measures kernel execution after the command starts on the device. Each timed launch is serialized with `evt.wait()`, so repetitions do not overlap or pipeline. Event timing is appropriate for kernel smoke comparison but does not measure production step time.

## 4. Correctness qualification of the timed kernel

The timing baseline is meaningful because the same source snapshot passed standalone oracle validation:

- all 23 validation rows passed;
- atom counts 31, 32, 33, 63, 64, 65, and 100 were covered;
- exact workgroup-boundary and padded-lane cases were covered;
- multi-replica outputs matched independent oracles, including the final replica;
- dummy outputs in the separate real-only pass were exactly zero on dirty reused buffers;
- ten repeated executions were bit-identical for both kernels;
- no dynamic race checker was installed, so race evidence is guarded-access inspection plus sentinels plus repeatability.

This validates the corrected comparator as a kernel-correctness baseline. It does **not** parity-qualify fused or split PN production variants; those still require A10 acceptance before A11 comparison.

## 5. Raw timing results

| atoms | global x | global y | workgroups | median ms | mean ms | std ms | min ms | max ms | p25 ms | p75 ms | std/mean |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 128 | 1 | 4 | 0.051200 | 0.051227 | 0.000050 | 0.051168 | 0.051360 | 0.051200 | 0.051264 | 0.097% |
| 500 | 512 | 1 | 16 | 0.202080 | 0.202086 | 0.000563 | 0.201056 | 0.202752 | 0.201552 | 0.202672 | 0.279% |
| 2000 | 2016 | 1 | 63 | 0.837408 | 0.837307 | 0.001080 | 0.835584 | 0.839872 | 0.836760 | 0.837896 | 0.129% |

Run-to-run spread is small:

| atoms | min-max range / median | std / median | p75-p25 / median |
|---:|---:|---:|---:|
| 100 | 0.375% | 0.097% | 0.125% |
| 500 | 0.839% | 0.279% | 0.554% |
| 2000 | 0.512% | 0.129% | 0.136% |

The timings are therefore repeatable within this run. This does not prove stable clocks or exclusive GPU access; neither device clock state nor competing GPU load was recorded.

The recorded time values appear quantized in approximately 64 ns increments. Even for the smallest case this is only about 0.125% of the median, so timer quantization is not a significant uncertainty source here.

## 6. Launch geometry and lane utilization

The kernel requires local width 32. Global x is rounded up to a multiple of 32; padded x lanes participate in tile traversal and barriers but do not evaluate or write destination outputs.

| atoms | global x | valid x lanes | padded x lanes | valid lane fraction | workgroups | source tiles per destination row |
|---:|---:|---:|---:|---:|---:|---:|
| 100 | 128 | 100 | 28 | 78.125% | 4 | 4 |
| 500 | 512 | 500 | 12 | 97.656% | 16 | 16 |
| 2000 | 2016 | 2000 | 16 | 99.206% | 63 | 63 |

Two distinct small-system penalties occur simultaneously at 100 atoms:

1. only four independent workgroups exist, too few for a 14-compute-unit GPU;
2. 21.875% of launched x lanes are padded and cannot produce destination work.

At 2000 atoms the padded-lane fraction is negligible, but 63 workgroups are still only 63 warps in this launch shape. This is much better than four warps, yet not necessarily enough to saturate all latency-hiding capacity of the device. No occupancy counter was collected, so the exact achieved occupancy remains unknown.

## 7. Candidate-count and throughput analysis

### Dense traversal slots

The artifact defines `dense_candidate_pairs_per_launch = natoms^2`. This count includes self-candidates and excluded candidates because those lanes still execute traversal-control work even when the pair force is skipped.

| atoms | dense slots | median time | dense throughput | dense cost |
|---:|---:|---:|---:|---:|
| 100 | 10,000 | 0.051200 ms | 1.953e8 slots/s | 5.120 ns/slot |
| 500 | 250,000 | 0.202080 ms | 1.237e9 slots/s | 0.808 ns/slot |
| 2000 | 4,000,000 | 0.837408 ms | 4.777e9 slots/s | 0.209 ns/slot |

### Physically evaluated directed pairs

For the chain exclusion generator, directed exclusions are:

```text
2 * [(N-1) + (N-2)] = 4N - 6
```

Including self-candidates, the skipped candidate count for this generator is:

```text
N + 4N - 6 = 5N - 6
```

Thus the physically evaluated directed-pair count is derived as:

| atoms | dense slots | skipped self/excluded slots | evaluated directed pairs | evaluated-pair throughput | cost per evaluated pair |
|---:|---:|---:|---:|---:|---:|
| 100 | 10,000 | 494 | 9,506 | 1.857e8 pairs/s | 5.386 ns/pair |
| 500 | 250,000 | 2,494 | 247,506 | 1.225e9 pairs/s | 0.816 ns/pair |
| 2000 | 4,000,000 | 9,994 | 3,990,006 | 4.765e9 pairs/s | 0.210 ns/pair |

These evaluated-pair numbers are semantic throughput, not a replacement for the dense-slot cost. Skipped candidates still execute loop control, exclusion-row logic, and branches. Dense slots are therefore the better measure of traversal cost; evaluated pairs are useful when comparing against pair enumeration or future candidate-pruning implementations.

### Scaling ratios

| size transition | atom ratio | dense-work ratio | median-time ratio | throughput improvement |
|---|---:|---:|---:|---:|
| 100 → 500 | 5× | 25× | 3.947× | 6.334× |
| 500 → 2000 | 4× | 16× | 4.144× | 3.861× |
| 100 → 2000 | 20× | 400× | 16.356× | 24.456× |

Interpretation:

- Total dense work is `O(N^2)`.
- In the perfectly parallel row-gather limit, wall time initially grows closer to `O(N)` because additional destination rows supply additional parallel lanes/workgroups.
- Once the device is saturated, wall time must transition toward `O(N^2)` for fixed resources.
- The measured sweep is still in the underfilled or transition regime. Therefore none of these exponents should be extrapolated to larger production systems.

The near proportionality of time to atom count between 500 and 2000 atoms is evidence of increasing row parallelism, not proof of asymptotic linear scaling.

## 8. Memory-traffic and locality estimates

No memory-counter profiling was performed. The following are logical estimates derived from the kernel data layout, not measured DRAM traffic.

### Static buffer footprint

For the timing cases `nnode=0`, the principal allocated/input/output payload is approximately:

| array | bytes per atom |
|---|---:|
| `apos` float4 | 16 |
| `REQs` float4 | 16 |
| `aforce` float4 output | 16 |
| `excl` row, 16 int32 entries | 64 |
| total | 112 B/atom |

This gives approximate static footprints:

| atoms | principal footprint |
|---:|---:|
| 100 | ~10.9 KiB |
| 500 | ~54.7 KiB |
| 2000 | ~218.8 KiB |

These sizes are small enough that cache reuse may be significant. Consequently, the measured kernel is likely sensitive to instruction issue, branch behavior, local-memory synchronization, and latency hiding rather than being a simple DRAM-bandwidth benchmark.

### Logical tiled-source traffic

A full cooperative source tile load moves:

```text
32 positions * 16 B + 32 REQ records * 16 B = 1024 B
```

Tail tiles load fewer valid lanes. Each x-workgroup loads each valid source atom once, at 32 B per source atom for position plus REQ payload. Therefore the exact valid logical tile payload for one replica is:

```text
32 B * N * ceil(N/32)
```

The full-width upper bound is `1024 B * ceil(N/32)^2`. Valid-source logical payload before cache reuse is:

| atoms | tiles/workgroups in x | valid logical tile payload bytes | valid logical payload rate at median time |
|---:|---:|---:|---:|
| 100 | 4 | 12,800 B | 0.250 GB/s |
| 500 | 16 | 256,000 B | 1.267 GB/s |
| 2000 | 63 | 4,032,000 B | 4.815 GB/s |

These are logical load-stream rates, not measured memory bandwidth. L2/cache reuse may substantially reduce external memory traffic. The rates are far below what one should use as a memory-bandwidth roofline for this GPU, reinforcing that the current data do not support a bandwidth-bound conclusion.

### Kernel memory metadata

Queried kernel metadata:

| property | value |
|---|---:|
| local memory reported | 1040 B |
| logical tile payload | 1024 B |
| private memory | 0 B |
| preferred work-group multiple | 32 |
| maximum work-group size query | 256 |
| compile work-group size | unspecified `(0,0,0)` |

The fixed-width algorithm is valid only for width 32 even though the device query reports a larger maximum work-group size. Larger widths are a redesign requiring fresh correctness validation, not a benchmark-only knob.

## 9. Instruction and traversal-cost observations

The inner candidate loop does more than evaluate the pair law. For every source candidate it performs:

- loop control and source-range checks;
- self-candidate comparison;
- exclusion cursor read and advancement logic;
- destination/source activity predicates;
- branch-controlled pair evaluation;
- accumulation into a per-destination register accumulator.

The pair law itself contains multiple relatively expensive operations, including reciprocal/square-root and inverse-power arithmetic. The measured throughput therefore reflects a mixture of traversal control, exclusion logic, arithmetic, local-memory access, and barrier scheduling.

Important benchmark-design consequence: a fused PN kernel may pay additional arithmetic for SR candidates, while a split pipeline pays an additional launch and additional memory/output traffic. Neither cost can be predicted from this V0 measurement alone. The baseline establishes only the cost of the corrected legacy dense traversal.

## 10. Representativeness of the benchmark systems

### What the systems do represent

- dense all-pairs traversal;
- mostly nonzero pair interactions;
- all-real atoms;
- ordered lattice geometry with short but nonoverlapping separations;
- chain exclusions;
- single-replica kernel execution.

### What they do not represent

- mixed real/dummy PN systems;
- dummy-sparse organic molecules;
- dummy-rich water boxes;
- production reconstruction of dummy positions;
- SR cutoff hit-rate variation;
- active-fraction variation;
- PBC images;
- multi-replica small-system batching;
- bonded forces, recoil, integration, or host orchestration.

This input choice is acceptable for a corrected-comparator smoke test, but insufficient for production strategy selection.

## 11. Limitations relative to the A11 benchmark contract

| A11 requirement or desired measurement | current baseline status |
|---|---|
| warmup ≥ 10 | no — 3 |
| timed repetitions ≥ 50 | no — 20 |
| median + p10/p90 spread | partial — median + p25/p75/min/max/std |
| kernel event timing | yes |
| synchronized end-to-end host-path timing | no |
| cold-build timing | no |
| setup/packing timing | no |
| multi-replica sweep | no |
| realistic dense-water and dummy-sparse organic systems | no |
| odd sizes in benchmark sweep | no — 100/500/2000 are all even, though correctness used odd sizes |
| active-weight/dummy-fraction sweep | no |
| PBC case | no |
| occupancy/cache/spill counters | no |
| GPU clocks/utilization/concurrent load | no |
| fused/split comparison | impossible before A10 parity acceptance |
| production host entry point | no — direct PyOpenCL kernel launch |

Thus this artifact is a valid **input** to A11 design, not a substitute for the A11 benchmark suite.

## 12. Implications for A11 benchmark design

### Recommended system classes

A11 should include at least:

1. small single molecule around 100 atoms;
2. odd-size small molecules crossing workgroup boundaries, for example 95/97/101 or realistic molecular sizes;
3. dummy-sparse organic system;
4. dense water box / dummy-rich worst case;
5. small systems replicated many times to fill the GPU;
6. one large system at or above 2000 atoms;
7. fixed-topology SR-scale-zero variants for structural-versus-arithmetic cost separation.

### Recommended replica sweep

Single small launches underfill the device. For small systems, sweep replica count rather than only atom count. A useful initial series is:

```text
1, 4, 8, 16, 32, 64 replicas
```

subject to memory and runtime. Report both per-step time and aggregate replica throughput. Do not extrapolate multi-replica performance from the current single-replica data.

### Recommended size sweep

Include enough points to identify the parallelism-fill transition. The current three points are too sparse. A11 should sweep around workgroup and occupancy transitions, for example:

```text
31, 32, 33, 63, 64, 65, 100, 128, 256, 500, 1000, 2000 atoms
```

plus realistic system sizes determined by the actual molecular fixtures.

### Required timing separation

A11 should report at least four separate quantities:

1. kernel-only event time for each individual kernel;
2. composed split-pipeline event time for `getNonBondReal_ex2 + addEpairPN_ex2`, including ordering overhead;
3. synchronized wall-clock end-to-end step time through the real host path;
4. cold-build/setup time, separated from steady-state steps.

Steady-state steps should be checked for unexpected repacking, duplicate position uploads, SR parameter uploads, or recompilation.

### Required comparability controls

Comparisons are meaningful only if variants use:

- identical positions and atom types;
- identical exclusions;
- identical real/dummy partition;
- identical SR hit rates and cutoff;
- identical precision;
- equivalent energy accounting;
- parity-qualified pair sets;
- the same resident-buffer state and update frequency.

Otherwise differences in physics or pair enumeration will be misread as performance differences.

### Recommended instrumentation

Where available, record:

- device clocks before/during/after timing;
- GPU utilization and competing processes;
- occupancy or achieved active warps;
- cache hit/miss or memory counters;
- register count/spills if exposed by the compiler/runtime;
- local/private memory per kernel;
- launch dimensions and valid-lane fraction;
- composed-source hash and exact build options.

If the platform does not expose a counter, state that explicitly rather than inferring it.

## 13. Production-strategy caution

The baseline timing already shows why a naive fused-versus-split comparison can be misleading:

- At small `N`, kernel launch shape and underutilization dominate.
- At large `N`, dense `N^2` arithmetic dominates more strongly.
- Split implementations pay extra launch/output traffic but may reduce divergence by separating pair classes.
- Fused implementations avoid an extra pass but may increase inner-loop complexity and divergence.
- Dummy fraction controls both SR candidate count and active-lane utilization.
- Multi-replica batching changes GPU fill independently of single-system size.

Therefore no production default should be chosen from the current V0 data. The correct use of this artifact is as a stable reference workload and as evidence that the corrected legacy traversal itself is repeatable and inexpensive enough to serve as a comparator.

## 14. Bottom-line conclusions

1. The corrected comparator is stable in this smoke run: spread is below roughly 0.9% min-to-max even in the noisiest case.
2. Dense traversal throughput rises from `1.953e8` to `4.777e9` candidate slots/s as launch parallelism increases from 4 to 63 workgroups.
3. The small-system penalty is structural: few workgroups plus padded lanes, not necessarily excessive kernel complexity.
4. The benchmark input is a dense all-real lattice; it is not representative of dummy-rich PN production workloads.
5. Logical tiled memory traffic is modest and cache-sensitive; current evidence does not support a DRAM-bandwidth-bound interpretation.
6. A11 must repeat measurements with stricter protocol, realistic systems, multi-replica sweeps, end-to-end timing, and parity-qualified fused/split variants.
7. Until then, the only defensible use of these numbers is as a corrected legacy-physics smoke baseline for subsequent controlled comparisons.
