# Agent_5 corrected OpenCL ex2 baseline — validation and benchmark review

**Status:** complete; oracle validation passed  
**Scope:** corrected legacy comparator `getNonBondSafe_ex2` and C5 real-only initialization pass `getNonBondReal_ex2`  
**Out of scope:** SR/epair physics, production dispatcher integration, PBC oracle validation, edits to legacy kernel files  
**Report location:** `tests/tMMFF/epair/out_a5/Agent05_benchmark_review.md`

## 1. Executive summary

The new standalone OpenCL source `cpp/common_resources/cl/relax_nonbond_pn.cl` implements:

1. `getNonBondSafe_ex2` — a corrected traversal of the legacy `getNonBond_ex2` comparator, preserving the legacy ABI, LJQH pair law, exclusion semantics, and unhalved directed-energy convention.
2. `getNonBondReal_ex2` — the C5 real–real initialization pass using the D5 Morse-plus-damped-Coulomb law, half-share directed energy, and unconditional exact-zero writes to dummy destinations.

The independent numpy-oracle validation passed all **23 validation rows** on sizes around workgroup boundaries, multi-tile systems, dirty reused output buffers, and a three-replica batch including the final replica. Ten repeated runs were bit-identical for both kernels.

Timing smoke measurements for the corrected legacy comparator on an NVIDIA GeForce GTX 1650 were:

| atoms | dense candidate slots | median kernel time | effective candidate throughput |
|---:|---:|---:|---:|
| 100 | 10,000 | 0.051200 ms | 1.953e8 candidates/s |
| 500 | 250,000 | 0.202080 ms | 1.237e9 candidates/s |
| 2000 | 4,000,000 | 0.837408 ms | 4.777e9 candidates/s |

These are kernel-only OpenCL event timings for one replica and should be used as a corrected-baseline smoke input to A11, not as a prediction of production fused/split PN performance.

## 2. Source identity and artifacts

### Accepted source snapshot

File: `cpp/common_resources/cl/relax_nonbond_pn.cl`

- sha256: `ce12f7b3ec33be69523451a4e47552faf0e58d2c8735fb947b907583a77e533a`
- git object hash: `c287e4868f46c7e7492990b1a3a56efc5395aedb`
- size: 7993 bytes
- repository HEAD during validation: `6367d33b5b0b678064796db528697ee5f2330506`
- status: new untracked working-tree file at the time of validation

The legacy files `cpp/common_resources/cl/relax_multi.cl` and `cpp/common_resources/cl/relax_multi_mini.cl` were not edited. `git diff --exit-code` for both paths passes.

### Artifact inventory

| artifact | purpose | sha256 |
|---|---|---|
| `tests/tMMFF/epair/out_a5/validation_results.json` | complete machine-readable validation rows and metadata | `7ae463b0f7dd6d0701a69fbb55d6b44e3146d95624e0771169ce45c1a6e5d0c3` |
| `tests/tMMFF/epair/out_a5/baseline_timings.json` | raw timing repetitions and kernel/device metadata | `efdff99fcc24c9c55e3a33f32446f9c84862c122fe8e911c9ad4f97a6434b954` |
| `tests/tMMFF/epair/out_a5/existing_gpu_harness_status.json` | pre-existing GPU harness failure evidence | `12ad8955a8e8735aa47ec3d50747f721228f4572a3d8e2563079a2b8d583f84c` |
| `tests/tMMFF/epair/test_ex2_baseline.py` | validation and timing driver, sha256 `e0038726e7d1077bfbe2a9bba3df1cb7aedd03a484eee7e3a378ff32e73aae6d` | — |

## 3. Implementation under test

### 3.1 Kernel signatures

```c
__kernel void getNonBondSafe_ex2(
    const int4        nDOFs,
    __global float4*  apos,
    __global float4*  aforce,
    __global float4*  REQs,
    __global int*     excl,
    __global cl_Mat3* lvecs,
    const int4        nPBC,
    const float4      GFFParams
)
```

```c
__kernel void getNonBondReal_ex2(
    const int4        nDOFs,
    __global float4*  apos,
    __global float4*  aforce,
    __global float4*  REQs,
    __global int*     excl,
    __global cl_Mat3* lvecs,
    const int4        nPBC,
    const float4      GFFParams,
    const int         idum0
)
```

The first kernel intentionally retains the legacy eight-argument ABI. The second follows C5 by appending the explicit integer `idum0` as argument nine.

### 3.2 Pair laws

`getNonBondSafe_ex2` uses the legacy LJQH evaluator transcribed from `relax_multi.cl::getLJQH`:

- additive radius mixing: `REQ.x = R_i + R_j`
- multiplicative root-well-depth and charge products: `REQ.yz *= REQ_i.yz`
- damped Coulomb using `GFFParams.x` as the damping radius
- legacy `.w` is intentionally ignored

`getNonBondReal_ex2` uses the C2/D5 real–real evaluator:

- Morse term with `alpha = GFFParams.y`
- damped Coulomb with `Rdamp = GFFParams.x`
- output force coefficient and energy consistent with the independent scalar numpy oracle
- directed endpoint energy scaled by `0.5`, implementing the C5 half-share convention

No SR/epair radial law is present in either kernel.

### 3.3 Corrected traversal and barrier structure

The shared traversal uses two local `float4[32]` tile arrays for positions and parameters. Its required launch geometry is:

- local size `(32,1)`
- global x rounded up to a multiple of 32
- global y equal to the number of systems/replicas
- one system per workgroup through the y coordinate

Safety properties:

- all lanes, including padded destination lanes, execute every tile iteration
- destination-side reads of `REQs`, `apos`, and `excl` occur only when `iG < natoms`
- cooperative source loads occur only when the source index is inside the active j range
- no early return occurs before the tile loop
- a fill barrier is executed before tile use
- a second barrier is executed after all tile reads and before the next overwrite
- output writes are separately guarded by destination validity

Queried compiled metadata for both kernels on the validation device:

| property | value |
|---|---:|
| local memory | 1040 B |
| private memory | 0 B |
| preferred work-group multiple | 32 |
| maximum work-group size for kernel | 256 |
| compile work-group size | unspecified `(0,0,0)` |

The logical tile payload is 1024 B; the queried 1040 B includes implementation/runtime overhead.

## 4. Validation methodology

### 4.1 Independent oracle

The test implements a scalar numpy comparator directly from the actual device pair laws. It does not use the undefined pre-fix kernel behavior as a reference. Inputs are generated as float32-exact numpy arrays and uploaded directly to OpenCL buffers.

Test configuration:

- isolated systems: `nPBC=(0,0,0)`
- legacy damping radius: `Rdamp=0.5`
- D5 exponent: `alpha=2.0`
- exclusions: symmetric chain 1–2 and 1–3 rows
- `EXCL_MAX=16`
- positions and REQs nonzero random values
- legacy `REQ.w` filled with nonzero sentinel values to confirm that the legacy comparator ignores this channel
- `nnode=3`, giving a vector-stride tail with three pi-sized slots; this is used as a memory-layout sentinel rather than as a physical pi test

### 4.2 Structural cases

The validation covers:

- atom counts 31, 32, 33, 63, 64, 65, and 100
- exact workgroup-boundary cases
- padded lanes after the final valid atom
- multiple source tiles
- mixed real/dummy atom layouts
- the boundary case `idum0 == natoms`
- a three-replica batch with distinct per-replica positions and parameters
- final-replica addressing and contamination checks
- reused output buffers initialized with NaN/garbage
- sentinel memory beyond the valid vector output allocation

For the 33-atom case, launch width is 64: lanes 0–32 are valid destinations and lanes 33–63 are padded. This exercises the exact hazard class identified in the legacy kernel review.

### 4.3 Race and invalid-access evidence

No dynamic OpenCL memory/race checker was available on PATH. The test explicitly checked for:

- `oclgrind`
- `clarmor`
- `compute-sanitizer`
- `cuda-memcheck`

None was installed. Therefore the evidence is static plus empirical:

- source inspection confirms guarded destination accesses and uniform barrier participation
- sentinel memory beyond valid output slots remains NaN
- dummy outputs are exactly zero after kernel execution on dirty buffers
- outputs agree with independent oracles across boundary sizes and replicas
- ten repeated executions are bit-identical for both kernels

This is strong evidence for the tested launch shapes, but it is not a substitute for a dynamic race-checker certificate.

## 5. Validation results

All 23 rows passed. In the table below, `ratioF` and `ratioE` are normalized tolerance fractions recorded in the artifact; values below 1 pass. `systems` is the number of replica rows aggregated in the row group. `pairs` is the sum of directed candidate-pair counts after exclusions in the aggregated oracle rows.

| case | kernel | systems | directed pairs | max \|dF\| | ratioF | max \|dE\| | ratioE |
|---|---|---:|---:|---:|---:|---:|---:|
| energy-convention-two-active | `getNonBondSafe_ex2` | 1 | 992 | 9.337e-5 | 0.080 | 1.040e-5 | 0.060 |
| energy-convention-two-active | `getNonBondReal_ex2` | 1 | 992 | 2.104e-6 | 0.039 | 2.323e-7 | 0.004 |
| size31 | `getNonBondSafe_ex2` | 1 | 812 | 7.253e-6 | 0.085 | 1.226e-6 | 0.016 |
| size31 | `getNonBondReal_ex2` | 1 | 462 | 2.628e-7 | 0.008 | 4.738e-8 | 0.001 |
| size32 | `getNonBondSafe_ex2` | 1 | 870 | 2.389e-5 | 0.096 | 2.062e-6 | 0.021 |
| size32 | `getNonBondReal_ex2` | 1 | 462 | 6.300e-7 | 0.017 | 6.697e-8 | 0.001 |
| size33 | `getNonBondSafe_ex2` | 1 | 930 | 4.701e-6 | 0.074 | 7.723e-7 | 0.014 |
| size33 | `getNonBondReal_ex2` | 1 | 506 | 3.938e-7 | 0.015 | 4.788e-8 | 0.001 |
| size63 | `getNonBondSafe_ex2` | 1 | 3660 | 1.542e-4 | 0.318 | 1.947e-5 | 0.068 |
| size63 | `getNonBondReal_ex2` | 1 | 2070 | 3.227e-6 | 0.085 | 2.638e-7 | 0.005 |
| size64 | `getNonBondSafe_ex2` | 1 | 3782 | 1.498e-4 | 0.137 | 1.855e-5 | 0.058 |
| size64 | `getNonBondReal_ex2` | 1 | 2070 | 1.020e-6 | 0.035 | 6.315e-8 | 0.001 |
| size65 | `getNonBondSafe_ex2` | 1 | 3906 | 8.473e-5 | 0.058 | 8.077e-6 | 0.030 |
| size65 | `getNonBondReal_ex2` | 1 | 2162 | 6.988e-7 | 0.028 | 8.141e-8 | 0.002 |
| size100 | `getNonBondSafe_ex2` | 1 | 9506 | 2.597e-4 | 0.131 | 2.312e-5 | 0.098 |
| size100 | `getNonBondReal_ex2` | 1 | 5256 | 1.634e-6 | 0.037 | 2.686e-7 | 0.005 |
| real-only `idum0=natoms` | `getNonBondReal_ex2` | 1 | 3906 | 1.962e-6 | 0.039 | 3.545e-7 | 0.007 |
| multi-replica-final-check | `getNonBondSafe_ex2` | 3 | 2790 | 5.793e-5 | 0.130 | 7.613e-6 | 0.064 |
| multi-replica-final-check | `getNonBondReal_ex2` | 3 | 1518 | 2.944e-6 | 0.065 | 3.452e-7 | 0.007 |

Every row additionally satisfied:

- `force_pass=true`
- `energy_pass=true`
- `tail_nan_sentinel=true`
- `dummy_exact_zero=true`
- oracle directed-pair count equal to expected count

### 5.1 Error-scale interpretation

The real-only pass agrees with the float32 oracle at approximately `1e-7`–`3e-6` maximum absolute force error. The legacy comparator shows larger maximum deviations, up to `2.6e-4`, mainly in larger systems. This is consistent with:

- different accumulation order in the directed tiled reduction
- float32 rounding in large repulsive-force cancellation
- the legacy LJ inverse-power form being more ill-conditioned at short range than the tested D5 random configurations

The normalized worst force ratio remains below 0.318 in all rows. No systematic size- or boundary-dependent failure appears at 31/32/33 or 63/64/65, which is the important structural result. The errors do not cluster in the padded lanes because padded lanes produce no output; instead, valid lanes near the boundary retain correct values and sentinel memory remains intact.

## 6. Energy accounting evidence

A dedicated two-active-pair fixture isolates pair-energy accounting. Other atoms have zero interaction parameters, so only the selected pair contributes.

Measured endpoint/pair energy ratios:

| kernel | endpoint 0 ratio | endpoint 1 ratio | interpretation |
|---|---:|---:|---|
| `getNonBondSafe_ex2` | 1.000000848 | 1.000000848 | legacy unhalved directed pair energy on each endpoint |
| `getNonBondReal_ex2` | 0.500000351 | 0.500000351 | C5 half-share directed pair energy on each endpoint |

Thus summing legacy endpoint energies counts each unique nonexcluded pair twice, while summing real-only endpoint energies counts it once. This is intentional and must be preserved by downstream fused/split implementations. The two conventions must not be mixed when comparing total energies.

## 7. Repeatability and contamination checks

Ten repeated runs at the 33-atom padded-boundary case were bit-identical:

| kernel | runs | bit-identical | output sha256 |
|---|---:|---|---|
| `getNonBondSafe_ex2` | 10 | yes | `fba1b05f02f73ee19bcf54694355a4d60acf09c48fa775294a565ad4b11f0af1` |
| `getNonBondReal_ex2` | 10 | yes | `8dc804596123d91df705d4b3bb7baf687719c0a89cdd0481608affc800add9b0` |

The multi-replica test uses three replicas with distinct random positions and parameters. All three replicas match their own independent oracle, including the final replica. This checks both the atom-stride offsets (`i0a = iS*natoms`) and vector-stride offsets (`i0v = iS*nvec`).

The dirty-buffer test is inherent to the real-only validation setup: force output memory is prefilled with NaN/garbage. Dummy destinations are overwritten with exact `(0,0,0,0)`, not left as stale NaNs. The legacy comparator does not write dummy slots because it is not the C5 initialization pass; that distinction is intentional.

## 8. Timing benchmark review

### 8.1 Measurement protocol

- kernel: `getNonBondSafe_ex2`
- device: NVIDIA GeForce GTX 1650
- OpenCL platform: NVIDIA CUDA, OpenCL 3.0 CUDA 12.1.98
- driver: 530.41.03
- timing method: OpenCL command-event elapsed time
- warmup: 3 launches
- measured repetitions: 20
- single replica per launch
- input residence: buffers allocated and uploaded before timing; host-device transfer is not included
- local size: `(32,1)`
- no profiling of occupancy or device clocks

### 8.2 Results

| atoms | global x | dense candidate slots | median ms | mean ms | std ms | min ms | max ms | std/mean |
|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| 100 | 128 | 10,000 | 0.051200 | 0.051227 | 0.000050 | 0.051168 | 0.051360 | 0.097% |
| 500 | 512 | 250,000 | 0.202080 | 0.202086 | 0.000563 | 0.201056 | 0.202752 | 0.279% |
| 2000 | 2016 | 4,000,000 | 0.837408 | 0.837307 | 0.001080 | 0.835584 | 0.839872 | 0.129% |

Effective dense-candidate throughput:

| atoms | ns/candidate slot | candidates/s |
|---:|---:|---:|
| 100 | 5.120 | 1.953e8 |
| 500 | 0.808 | 1.237e9 |
| 2000 | 0.209 | 4.777e9 |

These throughput values use the dense rectangular iteration space `natoms^2`, including self and excluded candidate slots that are skipped by branches. They are a measure of traversal cost, not a count of physically evaluated nonzero pairs.

### 8.3 Performance interpretation

The asymptotic pair work is dense `O(N^2)`, but wall time does not scale as pure `N^2` over this size sweep because small launches do not provide enough parallel workgroups to occupy the GPU. At `N=100` there are only four 32-lane x-groups; at `N=500` there are sixteen; at `N=2000` there are sixty-three. The effective per-candidate cost therefore drops sharply with system size as device parallelism increases.

This has three consequences for A11:

1. Single small systems are a poor use of the GPU. Multi-replica batching should be included in production-relevant comparisons because the y dimension supplies additional independent workgroups.
2. The corrected baseline is already simple and memory-stream oriented. Fused/split PN variants should be compared only after pair-set parity is established; otherwise irrelevant differences in exclusions, ranges, or energy accounting can be mistaken for performance effects.
3. Kernel-only event times exclude host orchestration, force accumulation ordering, topology packing, and any SR candidate construction. A11 should report kernel time and synchronized end-to-end step time separately.

The very small spread (`std/mean` below about 0.3%) shows stable measurements in this run. It does not guarantee invariant clocks or exclusivity of the shared GPU across future runs. Future benchmark reports should record concurrent GPU load if the resource is shared.

### 8.4 Memory and occupancy observations

The kernel uses two logical local arrays of `32*16` bytes each, 1024 B total; the queried allocation is 1040 B. This is small and unlikely itself to limit occupancy. However:

- no occupancy metric was collected
- no compiler spill count is exposed in the current artifact
- `preferred_work_group_size_multiple=32` is consistent with the chosen width
- the maximum compile-time work-group size query is 256, but the indexing and tile arrays assume width 32, so larger widths are not valid without redesign

The timing smoke does not compare direct global-memory gathers against tiled local-memory staging. That comparison belongs to later performance work after correctness owners freeze the production pair sets.

## 9. Existing GPU regression-harness review

The nearest existing harnesses were probed but are blocked by pre-existing infrastructure failures before useful GPU parity execution:

| harness probe | failure | assessment |
|---|---|---|
| `tests/tUFF/test_MMFF_ocl_parity.py --fast-exit 1` | `KeyError: "Kernel 'runMD' not found in kernel headers"` | pre-existing harness/kernel-inventory mismatch |
| `tests/tUFF/test_MMFF_cpp_vs_pyocl_parity.py` | `libMMFFmulti_lib.so: undefined symbol: scan` | stale or mis-built C++ OpenCL library before GPU execution |
| `tests/tUFF/test_UFF_ocl.py --fast-exit 1` | ASan runtime not first while loading `libMMFF_lib.so` | pre-existing CPU library/loader issue |

`tests/tUFF/run_parity_mmff.sh` was not run because it deletes and rebuilds `cpp/Build/libs_OCL/libMMFFmulti_lib.so`, outside the Agent_5 write scope, and suppresses per-test output using `>/dev/null 2>&1`, conflicting with the full-output rule. This blocker does not affect the Agent_5 validation because the new kernels are compiled directly from the owned standalone source rather than through `MolecularDynamics` or `MMFFmulti_lib`.

## 10. Legacy hazards preserved for follow-up maintenance

The legacy `relax_multi.cl::getNonBond_ex2` remains unchanged. Hazards recorded for a separate maintenance task:

1. **Unguarded padded-lane destination reads.** `REQs[iaa]`, `apos[iav]`, and `excl[iaa*EXCL_MAX]` are read before the `iG < natoms` output guard. With x-size rounded to 32, padded lanes can read adjacent replica data, pi-vector slots, or memory beyond the allocation.
2. **Missing post-read tile barrier.** The barrier after tile fill exists, but the barrier before the next overwrite is commented out. This permits a local-memory reuse race.
3. **Fragile exclusion cursor advancement.** The legacy loop advances at most one exclusion-row entry per candidate and depends on dense sorted atom IDs. Range-limited passes need the corrected skip logic.
4. **Fixed 3×3 x/y PBC enumeration.** The loop is not a general implementation of arbitrary `nPBC`; z images are not enumerated and the same atom index is skipped across images.
5. **Duplicate hazard in `relax_multi_mini.cl`.** The mini variant duplicates the tiled logic and needs the same audit if it remains a supported consumer.

These legacy defects were not repaired in place because the legacy files are read-only for this packet and pre-fix behavior is undefined.

## 11. Limitations and open items

1. **No PBC oracle validation.** All oracle rows are isolated `nPBC=(0,0,0)` cases. The PBC path is transcribed from legacy behavior but should not be considered validated.
2. **No dynamic race checker.** The machine lacks the checked OpenCL/CUDA memory-race tools. Evidence is indirect although structurally strong.
3. **No production host contract yet.** Invalid launch-geometry rejection belongs to the A9 host-side contract. The test always uses valid geometry.
4. **No SR physics.** This is intentional. The real-only pass only initializes the RR part required by C5.
5. **No force accumulation semantics.** Both kernels overwrite their owned destination outputs. Ordered composition with SR addition, bonded terms, recoil and integration remains a downstream dispatcher responsibility.
6. **No occupancy/profile counters.** Timing is stable but minimal. A11 should collect deeper profiling only for variants that first pass parity.
7. **Homogeneous rectangular batching.** The test uses homogeneous system dimensions. Mixed-shape production batching is outside this packet.

## 12. Acceptance-gate assessment

| gate | result |
|---|---|
| independent scalar oracle implementing actual device pair law | pass |
| 31/32/33 and 63/64/65 atoms | pass |
| multi-tile case at 100 atoms | pass |
| padded lanes with sentinel memory | pass |
| final replica in multi-replica batch | pass |
| dirty reused force buffer | pass |
| dummy slots exactly zero after real-only pass | pass |
| `idum0=natoms` D5 oracle | pass |
| legacy directed-energy convention documented | pass |
| C5 half-share real-only energy documented | pass |
| ten-run bit repeatability | pass |
| legacy kernel files unchanged | pass |
| timing smoke artifact for 100/500/2000 atoms | pass |
| existing GPU harness execution | blocked by pre-existing infrastructure; documented |
| contract-change requests | none |

## 13. Handoff recommendations

### For A7 (fused implementation)

- Start from the accepted source hash `ce12f7b3...` / object `c287e486...`.
- Preserve the corrected barrier and guarded-access structure exactly while extending the traversal.
- Do not reinterpret legacy `.w` as an SR channel in the comparator; the comparator intentionally ignores it.
- Keep energy accounting explicit at every accumulation point. The legacy comparator is unhalved directed energy; the PN real-only initialization is half-share.
- Treat PBC as unvalidated until an independent periodic image oracle exists.

### For A8 (split implementation)

- Use the same accepted snapshot read-only as the traversal reference.
- `getNonBondReal_ex2` is an overwrite/initialization pass, not an accumulation pass.
- Dummy destinations must be exactly zero after this pass even when buffers are dirty.
- Any later SR addition must use ordered commands/events and must not race with this initialization.

### For A9 (host contract)

- Validate launch geometry before enqueue: local x must be 32, local y 1, global x a positive multiple of 32, global y equal to replica count.
- Validate `0 <= idum0 <= natoms` and the intended homogeneous rectangular batching assumptions.
- Reject unsupported mixed-shape batches explicitly rather than silently flattening them.
- Pass `idum0` as a scalar 32-bit integer kernel argument.

### For A11 (benchmarking)

- Use the supplied JSON as a smoke baseline only.
- Add multi-replica timings for small systems because single small launches underfill the GPU.
- Separate candidate construction/packing, kernel time, ordered force-composition time, and synchronized end-to-end step time.
- Record GPU utilization/clock state where possible because the GPU is shared.
- Compare only variants with identical pair sets, exclusions, precision, and energy accounting.

## 14. Reproduction command

```bash
cd /home/prokophapala/git/FireCore/tests/tMMFF/epair
PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 python3 -u test_ex2_baseline.py
```

The command rewrites `validation_results.json` and `baseline_timings.json`. It compiles `relax_nonbond_pn.cl` directly and does not depend on the currently broken `MMFFmulti_lib` harness.

## 15. Final validation stdout

```text
=== Agent_5 corrected OpenCL ex2 baseline validation ===
kernel_path=/home/prokophapala/git/FireCore/cpp/common_resources/cl/relax_nonbond_pn.cl
outdir=/home/prokophapala/git/FireCore/tests/tMMFF/epair/out_a5
source sha256=ce12f7b3ec33be69523451a4e47552faf0e58d2c8735fb947b907583a77e533a git_blob=c287e4868f46c7e7492990b1a3a56efc5395aedb repo_head=6367d33b5b0b678064796db528697ee5f2330506
OpenCL platforms/devices:
  platform[0] Intel(R) OpenCL HD Graphics vendor=Intel(R) Corporation version=OpenCL 3.0 
    device[0] Intel(R) Graphics [0x46a6] vendor=Intel(R) Corporation version=OpenCL 3.0 NEO  gpu=True
  platform[1] NVIDIA CUDA vendor=NVIDIA Corporation version=OpenCL 3.0 CUDA 12.1.98
    device[0] NVIDIA GeForce GTX 1650 vendor=NVIDIA Corporation version=OpenCL 3.0 CUDA gpu=True
Selected OpenCL device: NVIDIA GeForce GTX 1650 vendor=NVIDIA Corporation version=OpenCL 3.0 CUDA preferred_nvidia=True
Compiling relax_nonbond_pn.cl with default build options ...
Compilation complete. kernels=['getNonBondReal_ex2', 'getNonBondSafe_ex2'] build_log='\n'
KERNEL-META getNonBondSafe_ex2: local_mem=1040B private_mem=0B preferred_multiple=32 max_wg=256 compile_wg=[0, 0, 0]
KERNEL-META getNonBondReal_ex2: local_mem=1040B private_mem=0B preferred_multiple=32 max_wg=256 compile_wg=[0, 0, 0]
Oracle inputs: isolated nPBC=(0,0,0), rdamp=0.5, alpha=2.0, exclusions=symmetric chain 1-2/1-3, positions/REQs float32-exact
CASE energy-convention-two-active/sys0 getNonBondSafe_ex2 n=32 idum0=32 gx=32 pairs=992 max|dF|=9.337e-05 max|dE|=1.040e-05 ratioF=0.080 ratioE=0.060 tailNaN=True dummyZero=True sumE gpu=2.45209579e+01 ref=2.45209371e+01 unique=1.22604686e+01
CASE energy-convention-two-active/sys0 getNonBondReal_ex2 n=32 idum0=32 gx=32 pairs=992 max|dF|=2.104e-06 max|dE|=2.323e-07 ratioF=0.039 ratioE=0.004 tailNaN=True dummyZero=True sumE gpu=6.61769450e-01 ref=6.61768985e-01 unique=6.61768985e-01
ENERGY-CONVENTION legacy endpoint/pair ratios=(1.000000848,1.000000848) expected≈1; real endpoint/pair ratios=(0.500000351,0.500000351) expected≈0.5
CASE size31/sys0 getNonBondSafe_ex2 n=31 idum0=24 gx=32 pairs=812 max|dF|=7.253e-06 max|dE|=1.226e-06 ratioF=0.085 ratioE=0.016 tailNaN=True dummyZero=True sumE gpu=1.48713767e+01 ref=1.48713817e+01 unique=7.43569087e+00
CASE size31/sys0 getNonBondReal_ex2 n=31 idum0=24 gx=32 pairs=462 max|dF|=2.628e-07 max|dE|=4.738e-08 ratioF=0.008 ratioE=0.001 tailNaN=True dummyZero=True sumE gpu=1.51658786e+00 ref=1.51658782e+00 unique=1.51658782e+00
CASE size32/sys0 getNonBondSafe_ex2 n=32 idum0=24 gx=32 pairs=870 max|dF|=2.389e-05 max|dE|=2.062e-06 ratioF=0.096 ratioE=0.021 tailNaN=True dummyZero=True sumE gpu=2.71908249e+01 ref=2.71908190e+01 unique=1.35954095e+01
CASE size32/sys0 getNonBondReal_ex2 n=32 idum0=24 gx=32 pairs=462 max|dF|=6.300e-07 max|dE|=6.697e-08 ratioF=0.017 ratioE=0.001 tailNaN=True dummyZero=True sumE gpu=-4.03395835e-02 ref=-4.03396688e-02 unique=-4.03396688e-02
CASE size33/sys0 getNonBondSafe_ex2 n=33 idum0=25 gx=64 pairs=930 max|dF|=4.701e-06 max|dE|=7.723e-07 ratioF=0.074 ratioE=0.014 tailNaN=True dummyZero=True sumE gpu=4.92457401e+00 ref=4.92457224e+00 unique=2.46228612e+00
CASE size33/sys0 getNonBondReal_ex2 n=33 idum0=25 gx=64 pairs=506 max|dF|=3.938e-07 max|dE|=4.788e-08 ratioF=0.015 ratioE=0.001 tailNaN=True dummyZero=True sumE gpu=-8.59270426e-02 ref=-8.59270622e-02 unique=-8.59270622e-02
CASE size63/sys0 getNonBondSafe_ex2 n=63 idum0=48 gx=64 pairs=3660 max|dF|=1.542e-04 max|dE|=1.947e-05 ratioF=0.318 ratioE=0.068 tailNaN=True dummyZero=True sumE gpu=1.08267745e+02 ref=1.08267776e+02 unique=5.41338882e+01
CASE size63/sys0 getNonBondReal_ex2 n=63 idum0=48 gx=64 pairs=2070 max|dF|=3.227e-06 max|dE|=2.638e-07 ratioF=0.085 ratioE=0.005 tailNaN=True dummyZero=True sumE gpu=1.80367537e+00 ref=1.80367539e+00 unique=1.80367539e+00
CASE size64/sys0 getNonBondSafe_ex2 n=64 idum0=48 gx=64 pairs=3782 max|dF|=1.498e-04 max|dE|=1.855e-05 ratioF=0.137 ratioE=0.058 tailNaN=True dummyZero=True sumE gpu=1.14426688e+02 ref=1.14426733e+02 unique=5.72133663e+01
CASE size64/sys0 getNonBondReal_ex2 n=64 idum0=48 gx=64 pairs=2070 max|dF|=1.020e-06 max|dE|=6.315e-08 ratioF=0.035 ratioE=0.001 tailNaN=True dummyZero=True sumE gpu=-3.33776865e-02 ref=-3.33776557e-02 unique=-3.33776557e-02
CASE size65/sys0 getNonBondSafe_ex2 n=65 idum0=49 gx=96 pairs=3906 max|dF|=8.473e-05 max|dE|=8.077e-06 ratioF=0.058 ratioE=0.030 tailNaN=True dummyZero=True sumE gpu=8.39954120e+01 ref=8.39954189e+01 unique=4.19977095e+01
CASE size65/sys0 getNonBondReal_ex2 n=65 idum0=49 gx=96 pairs=2162 max|dF|=6.988e-07 max|dE|=8.141e-08 ratioF=0.028 ratioE=0.002 tailNaN=True dummyZero=True sumE gpu=-6.49017311e-01 ref=-6.49017524e-01 unique=-6.49017524e-01
CASE size100/sys0 getNonBondSafe_ex2 n=100 idum0=75 gx=128 pairs=9506 max|dF|=2.597e-04 max|dE|=2.312e-05 ratioF=0.131 ratioE=0.098 tailNaN=True dummyZero=True sumE gpu=3.63452988e+02 ref=3.63453056e+02 unique=1.81726528e+02
CASE size100/sys0 getNonBondReal_ex2 n=100 idum0=75 gx=128 pairs=5256 max|dF|=1.634e-06 max|dE|=2.686e-07 ratioF=0.037 ratioE=0.005 tailNaN=True dummyZero=True sumE gpu=2.29729557e+00 ref=2.29729525e+00 unique=2.29729525e+00
CASE real-only-idum0-equals-natoms/sys0 getNonBondReal_ex2 n=65 idum0=65 gx=96 pairs=3906 max|dF|=1.962e-06 max|dE|=3.545e-07 ratioF=0.039 ratioE=0.007 tailNaN=True dummyZero=True sumE gpu=5.65423690e-01 ref=5.65424202e-01 unique=5.65424202e-01
CASE multi-replica-final-check/sys0 getNonBondSafe_ex2 n=33 idum0=25 gx=64 pairs=930 max|dF|=4.493e-05 max|dE|=7.613e-06 ratioF=0.051 ratioE=0.015 tailNaN=True dummyZero=True sumE gpu=9.75336203e+01 ref=9.75336105e+01 unique=4.87668053e+01
CASE multi-replica-final-check/sys1 getNonBondSafe_ex2 n=33 idum0=25 gx=64 pairs=930 max|dF|=5.793e-05 max|dE|=6.664e-06 ratioF=0.130 ratioE=0.064 tailNaN=True dummyZero=True sumE gpu=2.50420579e+01 ref=2.50420499e+01 unique=1.25210250e+01
CASE multi-replica-final-check/sys2 getNonBondSafe_ex2 n=33 idum0=25 gx=64 pairs=930 max|dF|=3.447e-05 max|dE|=5.058e-06 ratioF=0.095 ratioE=0.045 tailNaN=True dummyZero=True sumE gpu=2.15674122e+01 ref=2.15673992e+01 unique=1.07836996e+01
CASE multi-replica-final-check/sys0 getNonBondReal_ex2 n=33 idum0=25 gx=64 pairs=506 max|dF|=1.358e-07 max|dE|=2.381e-08 ratioF=0.006 ratioE=0.000 tailNaN=True dummyZero=True sumE gpu=3.20820390e-01 ref=3.20820415e-01 unique=3.20820415e-01
CASE multi-replica-final-check/sys1 getNonBondReal_ex2 n=33 idum0=25 gx=64 pairs=506 max|dF|=2.944e-06 max|dE|=3.452e-07 ratioF=0.065 ratioE=0.007 tailNaN=True dummyZero=True sumE gpu=8.46551937e-01 ref=8.46551474e-01 unique=8.46551474e-01
CASE multi-replica-final-check/sys2 getNonBondReal_ex2 n=33 idum0=25 gx=64 pairs=506 max|dF|=4.688e-07 max|dE|=6.699e-08 ratioF=0.020 ratioE=0.001 tailNaN=True dummyZero=True sumE gpu=-9.62717002e-02 ref=-9.62716520e-02 unique=-9.62716520e-02
REPEATABILITY getNonBondSafe_ex2: 10 runs bit-identical=True sha256=fba1b05f02f73ee19bcf54694355a4d60acf09c48fa775294a565ad4b11f0af1
REPEATABILITY getNonBondReal_ex2: 10 runs bit-identical=True sha256=8dc804596123d91df705d4b3bb7baf687719c0a89cdd0481608affc800add9b0
OpenCL memory/race checker availability: oclgrind/clarmor/compute-sanitizer/cuda-memcheck not found on PATH; using guarded-access inspection, sentinel memory, oracle agreement and 10-run bit repeatability
Wrote validation artifact: /home/prokophapala/git/FireCore/tests/tMMFF/epair/out_a5/validation_results.json
TIMING getNonBondSafe_ex2 n=100 gx=128 median=0.0512 ms p25=0.0512 p75=0.0513 min=0.0512 max=0.0514
TIMING getNonBondSafe_ex2 n=500 gx=512 median=0.2021 ms p25=0.2016 p75=0.2027 min=0.2011 max=0.2028
TIMING getNonBondSafe_ex2 n=2000 gx=2016 median=0.8374 ms p25=0.8368 p75=0.8379 min=0.8356 max=0.8399
Wrote timing artifact: /home/prokophapala/git/FireCore/tests/tMMFF/epair/out_a5/baseline_timings.json
ALL VALIDATION ROWS PASSED rows=23 elapsed=0.431s
=== Agent_5 test complete ===
```
