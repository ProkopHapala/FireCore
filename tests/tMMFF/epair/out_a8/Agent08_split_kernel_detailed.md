# Agent_8 split OpenCL epair kernel — detailed validation report

## Executive summary

**Status: PASS.**

Agent_8 implemented and validated the split OpenCL short-range epair gather kernel `addEpairPN_ex2`. The kernel composes with Agent_5's read-only real-only pass `getNonBondReal_ex2`: the real-only pass initializes all atom outputs, and the SR pass subsequently accumulates mixed real–dummy contributions with `+=` semantics.

Final validation result:

```text
ALL SPLIT VALIDATION ROWS PASSED rows=14
=== Agent_8 test complete ===
```

The validation was run synchronously and unbuffered:

```bash
cd /home/prokophapala/git/FireCore/tests/tMMFF/epair
PYTHONUNBUFFERED=1 python3 test_gpu_split.py
```

Exit code: `0`.

The composition matches an independent float64 numpy oracle for:

- real–real D5 initialization from `getNonBondReal_ex2`;
- mixed real–dummy SR4 accumulation from `addEpairPN_ex2`;
- half-per-directed-visit energy accounting;
- exclusion-only eligibility;
- padded-span destination mapping;
- dirty output reuse;
- in-order pass ordering;
- zero-real and zero-dummy limits;
- exact cutoff behavior;
- multi-replica batches;
- tiled and direct-read kernel variants.

No correctness blockers remain. The isolated v1 kernel is explicitly nonperiodic.

---

## 1. Ownership, provenance, and immutable inputs

### Owned files

Only the packet-owned files were written:

| Path | Role |
|---|---|
| `cpp/common_resources/cl/relax_epair.cl` | New split SR OpenCL source |
| `tests/tMMFF/epair/test_gpu_split.py` | Validation, composition, oracle, edge cases, timing probe |
| `tests/tMMFF/epair/out_a8/` | Generated evidence and reports |

Files intentionally not modified include:

- `cpp/common_resources/cl/relax_nonbond_pn.cl`
- `cpp/common_resources/cl/relax_multi.cl`
- `cpp/common_resources/cl/relax_multi_mini.cl`
- `doc/Tasks/HbondEpair/task_master.md`
- all files owned by other agents

### Source hashes at final validation

| Source | SHA-256 |
|---|---|
| `EpairSR.cl` | `3adbd5882b1a9c145896ac300d9abc9a2ba4012d1883a021ad115b2b75869cea` |
| `relax_epair.cl` | `7c85d847a1c92d2d85376c26b752cd79ed67ba6c38206322c9f0cb3785a4eb2a` |
| `relax_nonbond_pn.cl` | `281a94258e54f10e1a6b7d7bed6f7f5e9352316e7751fa317532635af5bf3d94` |
| composed split source | `18ecd33922d49f097efcb9cb22243fdde53e2cf728204969dd583afaf07861b9` |
| `test_gpu_split.py` | `3fc30162af68063d1b9e853cee03d09e15861b1c5a6ab8dd70519cdb6a9ec6ff` |
| `validation_results.json` | `80ca8dc0e41d8d4a7d1b022ff144109ec907cc14d6b55e58fe6b3508dbf14023` |

### Device and runtime

| Property | Value |
|---|---|
| GPU | NVIDIA GeForce GTX 1650 |
| Platform | NVIDIA CUDA |
| OpenCL version | OpenCL 3.0 CUDA |
| Driver | 530.41.03 |
| Queue | in-order, profiling enabled |
| Production tile width | 32 |

An Intel OpenCL GPU was also visible, but the NVIDIA GPU was selected explicitly. No CPU fallback was used.

---

## 2. Implemented kernels

### 2.1 Production kernel

The production entry point is:

```c
__kernel void addEpairPN_ex2(
    const int4        nDOFs,
    __global float4*  apos,
    __global float4*  aforce,
    __global float4*  REQs,
    __global int*     excl,
    __global cl_Mat3* lvecs,
    const int4        nPBC,
    const float4      GFFParams,
    const int         idum0,
    __global const float4* srParams,
    const float       iSRcut2,
    const float       sEpairs
)
```

This exactly follows the ordered contract-v4 ABI:

```text
(nDOFs, apos, aforce, REQs, excl, lvecs, nPBC, GFFParams,
 idum0, srParams, iSRcut2, sEpairs)
```

The last three ABI entries have the required types:

```text
int, __global const float4*, float, float
```

`REQs`, `lvecs`, and most of `GFFParams` are present only for ABI compatibility. The SR-only pass does not use real–real REQ data.

### 2.2 Direct-read diagnostic kernel

The file also contains:

```c
__kernel void addEpairPN_direct_ex2(...same ABI...)
```

This is **not** the production entry point. It is a controlled performance diagnostic requested for the tiled-versus-direct comparison. It preserves the same:

- destination mapping;
- source ranges;
- exclusion traversal;
- amplitudes;
- energy scaling;
- accumulation semantics.

The only intentional difference is that source positions and SR parameters are read directly from global memory rather than staged through local memory tiles.

---

## 3. Data layout and memory indexing

### 3.1 Vector-stride data

Positions and forces use vector stride:

```text
nvec = natoms + nnode
i0v  = iS*nvec
```

where `iS` is the replica index, `y` in the OpenCL dispatch.

Atom `i` in replica `iS` uses:

```text
apos  [i + i0v]
aforce[i + i0v]
```

The `.xyz` lanes of `aforce` are force components and `.w` is the accumulated pair-energy share.

### 3.2 Atom-stride data

REQs, SR parameters, and exclusions use atom stride:

```text
i0a = iS*natoms
```

The SR record layout is:

```text
srParams[i+i0a].x = eAmplitude0 for dummy role
srParams[i+i0a].y = eAmplitude1 for dummy role
srParams[i+i0a].z = realWeight for real-source role
srParams[i+i0a].w = unused/zero
```

Validation uses unmixed per-atom `srParams`. The kernel itself performs only the required role multiplication and global scale `sEpairs`; it performs no type mixing or parameter-table lookup.

### 3.3 Exclusion rows

Exclusions are packed rows with:

```text
EXCL_MAX = 16
```

per atom. Rows contain sorted unique absolute atom IDs padded by `-1`. The row for destination `i` starts at:

```text
(i + i0a)*EXCL_MAX
```

The kernel assumes the frozen D3 transport contract: these rows are the complete eligibility policy. There is no molecule ID, hydrogen-only rule, or additional topology filter in the kernel.

---

## 4. Destination mapping and workgroup-uniformity proof

### 4.1 Definitions

Let:

```text
R    = idum0
D    = natoms - idum0
L    = PN_TILE_WIDTH = 32
Rpad = round_up(R,L) = ceil(R/L)*L
Dpad = round_up(D,L) = ceil(D/L)*L
```

The required host launch shape is:

```text
global size = (Rpad + Dpad, nSystems)
local size  = (32, 1)
```

### 4.2 Lane mapping

For the first padded span:

```text
x in [0,Rpad)
    destination class = real
    destination atom  i = x
    valid iff x < idum0
```

For the second padded span:

```text
x in [Rpad,Rpad+Dpad)
    xoff = x - Rpad
    destination class = dummy
    destination atom  i = idum0 + xoff
    valid iff xoff < ndum
```

Every valid atom index in `[0,natoms)` is covered exactly once. Padded lanes never form an i-side global-memory address and never write output.

### 4.3 Uniformity proof

Both `Rpad` and `Dpad` are integer multiples of the tile width `L=32`. Therefore the span boundary `x=Rpad` is also a workgroup boundary.

Consequently:

1. workgroups with indices below `Rpad/L` lie entirely in the real padded span;
2. workgroups with indices at or above `Rpad/L` lie entirely in the dummy padded span;
3. no width-32 workgroup straddles the real/dummy boundary;
4. all lanes in a workgroup have the same destination class;
5. all lanes in a workgroup have the same source interval `[jmin,jend)`;
6. all lanes execute the same number of tile iterations;
7. all lanes reach both tile barriers the same number of times.

Divergence inside the inner per-source loop does not affect barrier correctness because both barriers are outside that inner loop and are workgroup-uniform.

The proof is also embedded as a comment in `relax_epair.cl`. The Python harness independently enumerates all padded lanes and checks exact-once coverage and one-class-per-workgroup uniformity for every fixture.

### 4.4 Boundary mapping evidence

| Case | `natoms` | `idum0` | `ndum` | `Rpad` | `Dpad` | `gx` | exactly once | uniform |
|---|---:|---:|---:|---:|---:|---:|:---:|:---:|
| `boundary-64-32-exact-exact` | 64 | 32 | 32 | 32 | 32 | 64 | yes | yes |
| `boundary-65-32-realexact-dumoff` | 65 | 32 | 33 | 32 | 64 | 96 | yes | yes |
| `boundary-65-33-realoff-dumexact` | 65 | 33 | 32 | 64 | 32 | 96 | yes | yes |
| `boundary-66-31-both-nonexact` | 66 | 31 | 35 | 32 | 64 | 96 | yes | yes |
| `boundary-64-31-both-offbyone` | 64 | 31 | 33 | 32 | 64 | 96 | yes | yes |
| `small-33-1-real1-dum32` | 33 | 1 | 32 | 32 | 32 | 64 | yes | yes |

These cover exact multiples, off-by-one boundaries in either span, both spans off by one, and nonexact padded tails.

---

## 5. Pair classification and source ranges

| Destination class | Valid destination interval | Source interval | Interaction |
|---|---|---|---|
| real | `i in [0,idum0)` | dummy sources `[idum0,natoms)` | SR4 mixed epair |
| dummy | `i in [idum0,natoms)` | real sources `[0,idum0)` | SR4 mixed epair |

The source intervals are disjoint from the destination class:

- real destinations never scan real sources in this kernel;
- dummy destinations never scan dummy sources;
- therefore dummy–dummy pairs cannot occur by construction.

The oracle confirms exactly zero directed dummy–dummy contributions in every validation row.

### Heavy-atom eligibility

Dummy destinations scan **all** real sources `[0,idum0)`, including active heavy atoms. The only filtering is through:

1. the exclusion rows; and
2. multiplicative `realWeight`, which may legitimately be zero for inactive real atoms.

There is no hydrogen-only source selection. In the fixtures, real atom 0 is explicitly assigned full real weight as an active heavy-atom sentinel.

### Amplitude selection

For a real destination `i` gathering dummy source `j`:

```text
dummy amplitudes = srParams[j].x/y
real weight      = srParams[i].z
```

For a dummy destination `i` gathering real source `j`:

```text
dummy amplitudes = srParams[i].x/y
real weight      = srParams[j].z
```

In both cases:

```text
A = sEpairs * eAmplitude0 * realWeight
B = sEpairs * eAmplitude1 * realWeight
```

---

## 6. Tiled kernel algorithm

For each workgroup:

1. Determine destination span, destination atom, validity, and source interval.
2. Valid destinations load their own position, SR record, and first exclusion key.
3. The exclusion cursor seeks past all keys below `jmin` before traversal begins.
4. For each 32-wide source tile:
   - lanes cooperatively stage source positions into `LATOMS`;
   - lanes cooperatively stage source SR records into `LSR`;
   - first barrier;
   - each destination scans the tile in order;
   - the sorted exclusion cursor is advanced monotonically;
   - nonexcluded pairs are evaluated through `SR_EVAL`;
   - second barrier before the next tile overwrite.
5. Each valid destination writes only its own output slot using `+=`.

There are no atomics and no cross-lane output reductions. Exact-once destination mapping prevents write collisions.

### i-side guarding

Padded lanes:

- do not read their own position;
- do not read their own SR record;
- do not read their own exclusion row;
- do not write `aforce`;
- do participate in source-tile loads and both barriers.

This satisfies the C5 requirement to guard each span before forming any i-side address while preserving workgroup-uniform tiling.

---

## 7. SR evaluator composition and energy convention

### 7.1 Composition recipe

The A2 byte-composition recipe was followed exactly:

1. read exact bytes of `cpp/common_resources/cl/EpairSR.cl`;
2. append one newline only if needed;
3. append exact bytes of `cpp/common_resources/cl/relax_epair.cl`;
4. compile with:

```text
-cl-std=CL2.0 -DSR_EVAL=getSR4_EF
```

No runtime model switch exists. The evaluator is bound entirely at compile time.

The composed source is archived as:

```text
tests/tMMFF/epair/out_a8/epair_split_composed.cl
```

The build logs are archived as:

```text
tests/tMMFF/epair/out_a8/build_epair_split.log
tests/tMMFF/epair/out_a8/build_real_only.log
```

Both successful NVIDIA build logs are empty/one-byte files.

### 7.2 SR4 mathematical form

With:

```text
q = r² * iSRcut2
V = 1-q
G = A+Bq
```

the SR4 evaluator implements, for `q<1`:

```text
E = G V²
F = dp * [2*iSRcut2*V*(B*V - 2*G)]
```

and exactly zero for `q>=1`.

The kernel multiplies only the energy lane by `0.5` after evaluator return:

```text
fij.w *= 0.5
```

Force lanes are not halved.

### 7.3 Directed-pair energy accounting

Each unique mixed pair is visited twice:

1. once with the real atom as destination;
2. once with the dummy atom as destination.

Each directed visit contributes half of the pair energy. The sum of endpoint `.w` values therefore recovers the full unique-pair energy, while each endpoint receives the full physically appropriate force contribution.

Numerical single-pair evidence:

| Quantity | Value |
|---|---:|
| GPU real endpoint energy | `6.67486787e-02` |
| GPU dummy endpoint energy | `6.67486787e-02` |
| independent oracle half energy | `6.67486733e-02` |
| sum of GPU endpoint halves | `1.33497357e-01` |

---

## 8. Real-only composition and host ordering contract

The tested execution order is:

1. `getNonBondReal_ex2`
2. `addEpairPN_ex2`

on the same in-order queue.

### Responsibilities

`getNonBondReal_ex2`:

- initializes every atom output slot;
- evaluates real–real D5 interactions;
- overwrites dummy slots exactly to zero before the SR pass;
- uses half-share directed energy for real–real pairs.

`addEpairPN_ex2`:

- does not initialize outputs;
- accumulates mixed SR forces into `.xyz`;
- accumulates half mixed SR energies into `.w`;
- writes only valid atom destination slots.

### A9 host contract

A9 must enforce one of the following:

- use a single in-order OpenCL queue and enqueue `getNonBondReal_ex2` before `addEpairPN_ex2`; or
- use an explicit event dependency making the SR launch depend on completion of the real-only launch.

The completed nonbonded accumulation must occur before bonded/recoil evaluation and integration.

### Ordering evidence

In every validation case:

```text
sr_start >= real_end
```

using OpenCL profiling timestamps.

The double-run test additionally verified serialized repeated SR execution:

```text
sr2_start >= sr1_end
```

### Double-run accumulation proof

Procedure:

1. run real-only pass;
2. copy baseline output;
3. run SR pass once and copy output;
4. run SR pass a second time and copy output;
5. compare the first increment with the second increment.

Result:

```text
max increment repeat difference = 2.9802322387695312e-08
```

This proves additive `+=` behavior rather than overwrite behavior.

---

## 9. Exclusion traversal and the nonzero-source-start trap

### 9.1 Cursor algorithm

Exclusion IDs are absolute atom IDs even when a source interval starts at a nonzero atom index. For real destinations, the dummy source interval starts at `idum0`, so the first relevant source index is generally nonzero.

Before traversal, the kernel performs:

```text
while jex != -1 and jex < jmin:
    advance to next exclusion entry
```

Inside the source loop it similarly advances:

```text
while jex != -1 and jex < ja:
    advance to next exclusion entry
```

Then the pair is excluded iff:

```text
jex == ja
```

Because rows are sorted and source IDs increase monotonically, the cursor moves forward only and each row entry is examined at most once.

### 9.2 Explicit trap fixture

The known trap is a row containing multiple real IDs before the first excluded dummy ID. The explicit fixture used:

```text
natoms = 35
idum0  = 32
destination real atom 0 exclusion row = [1,2,3,32]
```

Dummy atom 32 is exactly the first atom in the dummy source span. The pair `(0,32)` was placed at distance `1.2`, inside the SR cutoff, and excluded reciprocally.

Sensitivity if the pair were incorrectly included:

```text
would-be |F| = 7.019520e-01
would-be E   = 4.202496e-01
```

Observed final oracle mismatch for the complete fixture:

```text
max|dF| = 5.223903427054033e-07
max|dE| = 9.418031188257459e-08
```

Thus the implementation correctly skips over multiple preceding real exclusions and compares absolute source IDs without shifting them by `idum0`.

---

## 10. Independent oracle methodology

The test harness implements an independent float64 numpy oracle rather than reusing GPU code.

### 10.1 Real–real D5 oracle

The real–real oracle follows the frozen D5 implementation used by `getNonBondReal_ex2`:

```text
u  = exp(-alpha*(r-R0))
Ec = COULOMB_CONST*q_i*q_j/sqrt(r²+rdamp²)
EM = eps*(u²-2u)
E  = EM+Ec
```

with force evaluated using the same transcription as the frozen real-only implementation. Each directed real–real visit receives half the pair energy.

### 10.2 Mixed SR oracle

For mixed pairs, the oracle applies the unmixed role-separated amplitudes and the SR4 formula above. Each directed visit receives half the pair energy.

### 10.3 Pair-count self-check

For `nreal=idum0` and `ndum=natoms-idum0`:

```text
rr_expected = nreal*(nreal-1) - 2*(unique real-real exclusions)
sr_expected = 2*nreal*ndum     - 2*(unique mixed exclusions)
dd_expected = 0
```

The oracle enumeration matched these analytic counts exactly in all fixtures. Tables below report observed/expected counts; identical values mean exact agreement.

### 10.4 Tolerances

The validation uses the provisional float32 limits specified in the master contract:

```text
energy absolute tolerance   = 1.0e-6 eV
force component tolerance   = 1.0e-5 eV/Å
relative tolerance          = 1.0e-5
```

Pass criterion:

```text
error <= atol + rtol*abs(reference)
```

Force comparison is componentwise, not merely vector-norm comparison.

---

## 11. Full validation matrix

### 11.1 Main numerical table

| Case | Sys | `n/idum0` | RR directed obs/exp | SR directed obs/exp | DD | max abs force err | max abs energy err | ratioF | ratioE | Result |
|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|:---:|
| `single-pair-half-energy` | 0 | 2/1 | 0/0 | 2/2 | 0 | `1.606e-08` | `5.418e-09` | 0.001 | 0.003 | PASS |
| `boundary-64-32-exact-exact` | 0 | 64/32 | 870/870 | 2042/2042 | 0 | `2.730e-07` | `3.623e-08` | 0.020 | 0.019 | PASS |
| `boundary-65-32-realexact-dumoff` | 0 | 65/32 | 870/870 | 2106/2106 | 0 | `2.137e-07` | `3.059e-08` | 0.015 | 0.017 | PASS |
| `boundary-65-33-realoff-dumexact` | 0 | 65/33 | 930/930 | 2106/2106 | 0 | `2.219e-07` | `2.641e-08` | 0.020 | 0.022 | PASS |
| `boundary-66-31-both-nonexact` | 0 | 66/31 | 812/812 | 2164/2164 | 0 | `3.340e-07` | `4.356e-08` | 0.025 | 0.027 | PASS |
| `boundary-64-31-both-offbyone` | 0 | 64/31 | 812/812 | 2040/2040 | 0 | `1.977e-07` | `4.372e-08` | 0.017 | 0.030 | PASS |
| `small-33-1-real1-dum32` | 0 | 33/1 | 0/0 | 60/60 | 0 | `6.795e-08` | `1.088e-08` | 0.007 | 0.007 | PASS |
| `exclusion-seek-start-dummy-span` | 0 | 35/32 | 868/868 | 184/184 | 0 | `5.224e-07` | `9.418e-08` | 0.036 | 0.024 | PASS |
| `cutoff-exactness` | 0 | 4/1 | 0/0 | 6/6 | 0 | `2.534e-13` | `1.018e-19` | `2.534e-08` | `1.018e-13` | PASS |
| `zero-real-all-dummy` | 0 | 33/0 | 0/0 | 0/0 | 0 | `0.000e+00` | `0.000e+00` | 0.000 | 0.000 | PASS |
| `multi-replica-final-check` | 0 | 37/23 | 420/420 | 638/638 | 0 | `2.776e-07` | `4.183e-08` | 0.020 | 0.019 | PASS |
| `multi-replica-final-check` | 1 | 37/23 | 420/420 | 638/638 | 0 | `4.042e-07` | `7.005e-08` | 0.023 | 0.030 | PASS |
| `multi-replica-final-check` | 2 | 37/23 | 420/420 | 638/638 | 0 | `4.055e-07` | `4.300e-08` | 0.032 | 0.016 | PASS |
| `direct-read-parity-boundary-66-31` | 0 | 66/31 | 812/812 | 2164/2164 | 0 | `3.897e-07` | `2.431e-08` | 0.034 | 0.017 | PASS |

### 11.2 Aggregate error summary

Across production tiled rows:

| Metric | Worst observed value |
|---|---:|
| maximum force component error | `5.223903427054033e-07` |
| maximum energy error | `9.418031188257459e-08` |
| worst normalized force ratio | `0.03568674907369676` |
| worst normalized energy ratio | `0.03035534099586248` |

The worst normalized ratios are about 28× and 33× below the acceptance limit of 1, respectively.

### 11.3 Interpretation

The errors are consistent with float32 accumulation-order differences between:

- tiled GPU traversal ordered by source tiles; and
- independent scalar float64 oracle enumeration ordered by destination/source loops.

No systematic sign error, missing pair class, double-counted pair class, or exclusion mismatch is observed. Exact-zero cases remain exactly zero.

---

## 12. Dirty-output and vector-tail sentinel validation

### Dirty-output setup

Every validation upload intentionally prefilled the complete `aforce` vector buffer with NaN before kernel execution. This simulates reused or dirty output memory.

Observed result in every composition case:

```text
dirty atom slots initially NaN = true
atom outputs finite            = true
oracle comparison              = pass
```

This confirms that:

- the real-only pass correctly overwrites all atom slots before SR accumulation;
- the SR pass does not depend on zero-initialized input;
- composition is robust to reused output buffers.

### Vector-tail sentinel setup

Positions and forces include `nnode` vector tail slots after the first `natoms` atom slots. These tail slots were also initialized to NaN and are not valid destinations for either nonbonded kernel.

Observed result:

```text
pi/vector-tail NaN sentinel preserved = true
```

for every fixture. Neither pass wrote outside atom destination slots.

---

## 13. Cutoff, zero-range, and empty-dispatch behavior

### 13.1 Exact cutoff test

Three independent mixed pairs were placed at:

```text
r = SRcut - 1e-6
r = SRcut
r = SRcut + 1e-6
```

Oracle SR energies:

```text
[5.284844285281809e-13, 0.0, 0.0]
```

The tiny inside-cutoff value is finite because the polynomial reaches zero continuously at the boundary. Exact-cutoff and outside-cutoff values are exactly zero. GPU parity in this fixture reached:

```text
max|dF| = 2.534e-13
max|dE| = 1.018e-19
```

### 13.2 Zero-real case

Fixture:

```text
natoms=33, idum0=0
```

There are no eligible real sources. Results:

```text
rr directed   = 0
SR directed   = 0
dummy-dummy   = 0
force error   = exactly 0
energy error  = exactly 0
```

### 13.3 Zero-dummy case

Fixture:

```text
natoms=33, idum0=33
```

There are no dummy atoms and therefore no mixed pairs. The SR kernel was deliberately launched as a no-op. Output bytes before and after the SR launch were exactly identical:

```text
bitwise unchanged = true
```

A host may instead skip the SR dispatch entirely when either `idum0=0` or `natoms-idum0=0`, because no mixed pairs exist in either case.

---

## 14. Multi-replica validation

A batch of three distinct systems was tested with homogeneous dimensions:

```text
natoms=37
idum0=23
nSystems=3
```

Each system had distinct deterministic positions, types, REQ values, SR amplitudes, and weights. All three replicas independently passed, including the final replica. This validates:

- correct use of `iS=get_global_id(1)`;
- vector-stride offsets `iS*nvec`;
- atom-stride offsets `iS*natoms`;
- absence of cross-replica contamination;
- correct behavior beyond replica zero.

---

## 15. Direct-read variant and timing probe

### 15.1 Purpose

The direct variant exists only to isolate the cost/benefit of local-memory tiled staging. It is not a production alternative selected at runtime.

The timing experiment was run only after tiled and direct implementations both passed oracle parity.

### 15.2 Fixture and protocol

| Property | Value |
|---|---:|
| atoms | 512 |
| `idum0` | 320 |
| replicas | 1 |
| warmup launches | 3 |
| measured launches | 20 |
| timing method | OpenCL event start/end duration |
| device | NVIDIA GTX 1650 |

The fixture is a compact dense lattice-like synthetic system. It is useful as a smoke probe but is not a representative production molecular benchmark.

### 15.3 Results

| Kernel | Median ms | p25 ms | p75 ms | min ms | max ms |
|---|---:|---:|---:|---:|---:|
| `addEpairPN_ex2` tiled | 0.081936 | 0.081920 | 0.082056 | 0.081824 | 0.083072 |
| `addEpairPN_direct_ex2` direct | 0.106144 | 0.105856 | 0.106496 | 0.104992 | 0.107008 |

Ratio:

```text
direct/tiled median = 1.295
```

Interpretation:

- direct global reads were about 29.5% slower than tiled reads on this fixture;
- equivalently, the tiled kernel was about 23% faster than direct relative to direct time;
- the result supports keeping the tiled implementation as the production v1 path on this device/input.

### 15.4 Performance caveats

This is **not** the A11 production benchmark. It does not measure:

- realistic molecular spatial distributions;
- cutoff hit-rate dependence;
- fused-versus-split total time;
- real–real pass dominance;
- host packing overhead;
- multi-system occupancy scaling;
- production parameter bundles;
- multiple GPU architectures;
- cache behavior as a function of source-span size.

A11 should treat these numbers only as a parity-qualified preliminary signal.

---

## 16. Invalid modes and fail-loud behavior

### 16.1 PBC

Isolated v1 is nonperiodic. The supported input is exactly:

```text
nPBC=(0,0,0)
```

The host must reject nonzero PBC. The kernel additionally produces NaN device evidence if launched with nonzero PBC, but that is diagnostic failure evidence only, not a supported fallback mode.

### 16.2 Workgroup width

The tiled production kernel requires local width 32. Other widths are invalid because tile staging, barrier uniformity, and the host launch formula are defined for `L=32`.

### 16.3 Invalid `idum0`

The host must enforce:

```text
0 <= idum0 <= natoms
```

The kernel treats violations as invalid configuration. They are not supported execution modes.

---

## 17. A9 integration checklist

1. Compile the committed `relax_nonbond_pn.cl` real-only program unchanged.
2. Compile `EpairSR.cl + relax_epair.cl` by byte concatenation.
3. Use exactly:

   ```text
   -cl-std=CL2.0 -DSR_EVAL=getSR4_EF
   ```

4. Reject nonzero PBC for isolated v1.
5. Provide unmixed atom-stride `srParams`:
   - `.x/.y` = dummy amplitudes;
   - `.z` = real weight;
   - `.w` = zero/unused.
6. Enqueue `getNonBondReal_ex2` first.
7. Enqueue `addEpairPN_ex2` only after real-only completion using an in-order queue or explicit event dependency.
8. Complete nonbonded accumulation before bonded/recoil evaluation and integration.
9. Use launch geometry:

   ```c
   gx = round_up(idum0,32) + round_up(natoms-idum0,32);
   gy = nSystems;
   local = (32,1);
   ```

10. Host may skip SR dispatch when `idum0=0` or `natoms-idum0=0` because no mixed pairs exist.
11. Do not rely on the SR kernel to initialize output.
12. Use production kernel `addEpairPN_ex2`; reserve `addEpairPN_direct_ex2` for controlled performance experiments.

---

## 18. Artifact inventory

| Artifact | Purpose |
|---|---|
| `tests/tMMFF/epair/out_a8/split_kernel_report.txt` | Plain-text coordinator report |
| `tests/tMMFF/epair/out_a8/Agent08_split_kernel_detailed.md` | This detailed Markdown report |
| `tests/tMMFF/epair/out_a8/validation_results.json` | Machine-readable validation rows, mapping data, proofs, timing samples |
| `tests/tMMFF/epair/out_a8/epair_split_composed.cl` | Exact composed OpenCL source |
| `tests/tMMFF/epair/out_a8/build_epair_split.log` | Split program build log, empty on success |
| `tests/tMMFF/epair/out_a8/build_real_only.log` | Real-only program build log, empty on success |

Primary implementation files:

| File | Lines |
|---|---:|
| `cpp/common_resources/cl/relax_epair.cl` | 213 |
| `tests/tMMFF/epair/test_gpu_split.py` | 656 |

---

## 19. Residual limitations

1. **No periodic support in isolated v1.** This is deliberate and follows the approved PBC follow-up ordering.
2. **No production benchmark claim.** The tiled/direct result is a small smoke probe only.
3. **No A7 cross-fixture numerical comparison was executed in this run.** Agent_8 implemented the frozen D3/C5 eligibility contract directly and validated it against independent enumeration. At the time of execution, the coordinator had not supplied an accepted A7 fixture artifact for cross-comparison.
4. **C++ host integration remains A9 scope.** This validation establishes the OpenCL source composition and behavior through pyOpenCL; A9 must validate the production host build and dispatch integration.
5. **Build logs are empty on success.** The one-byte log artifacts are expected NVIDIA behavior, not missing evidence.

---

## 20. Final verdict

`addEpairPN_ex2` satisfies the Agent_8 acceptance gate for the isolated split OpenCL path:

- correct C5 ABI;
- correct padded two-span destination mapping;
- workgroup-uniform tiled traversal;
- exact exclusion-only eligibility;
- correct nonzero-source-start exclusion seek;
- correct heavy-real-source eligibility;
- no atomics and no destination write collisions;
- correct half-energy directed accounting;
- correct `+=` accumulation after real-only initialization;
- exact zero behavior at cutoff and in empty ranges;
- correct multi-replica indexing;
- oracle parity within strict float32 tolerances;
- tiled implementation parity-qualified and faster than the direct diagnostic in the smoke probe.

**Blockers: none.**

**Requested contract changes: none.**
