# Agent_7 fused OpenCL PN kernel — validation and benchmark review

## 1. Executive summary

Agent_7 implemented the fused PN nonbonded OpenCL kernel `getNonBondPN_ex2` in `cpp/common_resources/cl/relax_nonbond_pn.cl` and validated it with the independent numpy-oracle harness `tests/tMMFF/epair/test_gpu_fused.py`.

Final status: **PASS**.

- **35/35 validation rows passed** at the required float32 tolerances.
- Exact directed pair-class multiplicities matched an independent enumerator in every row.
- Maximum absolute force error: **4.016750e-06 eV/A**.
- Maximum absolute endpoint-energy error: **6.915356e-07 eV**.
- Worst normalized force tolerance ratio: **0.337**.
- Worst normalized energy tolerance ratio: **0.067**.
- Half-energy endpoint convention verified numerically for both real–real and mixed SR pairs.
- Dummy–dummy exact skip, exact SR cutoff behavior, exclusion exactness, padded-lane sentinel preservation, multi-replica behavior, and 10-run bit repeatability all passed.
- Plain-source and composed-source feature-off regression outputs for `getNonBondSafe_ex2` and `getNonBondReal_ex2` are bit-identical to archived Agent_5 hashes.
- No contract change is requested.

The kernel is intentionally the correctness-first dense-tile implementation. It does not implement tile-class skipping, split real/dummy destination spans, or performance-oriented specialization. The timing snapshot is useful as input to A11 but is not an end-to-end MD benchmark and not a like-for-like physics comparison.

## 2. Source identity and artifacts

### 2.1 Repository and device

| item | value |
|---|---|
| repository | `/home/prokophapala/git/FireCore` |
| branch | `prokop` |
| repo HEAD during validation | `0323233c417f2d13cfa18190d20530ea8af03dae` |
| device | NVIDIA GeForce GTX 1650 |
| platform | OpenCL 3.0 CUDA 12.1.98 |
| driver | 530.41.03 |
| device-reported OpenCL C | OpenCL C 1.2 |

### 2.2 Owned implementation files

- `cpp/common_resources/cl/relax_nonbond_pn.cl`
- `tests/tMMFF/epair/test_gpu_fused.py`
- `tests/tMMFF/epair/out_a7/`

`relax_multi.cl` and `relax_multi_mini.cl` were not modified. `git diff --exit-code` for both legacy files passes.

### 2.3 Source hashes

Agent_5 starting version of `relax_nonbond_pn.cl`:

| property | value |
|---|---|
| sha256 | `ce12f7b3ec33be69523451a4e47552faf0e58d2c8735fb947b907583a77e533a` |
| git blob | `c287e4868f46c7e7492990b1a3a56efc5395aedb` |
| size | 7993 bytes |

Current Agent_7 `relax_nonbond_pn.cl`:

| property | value |
|---|---|
| sha256 | `281a94258e54f10e1a6b7d7bed6f7f5e9352316e7751fa317532635af5bf3d94` |
| git blob | `2ded4319cf55f2ed6b8de8318b6c271d96c7625a` |
| size | 12842 bytes |

The git diff relative to the accepted A5 source is purely additive: 115 lines appended after `getNonBondReal_ex2`; no A5 baseline lines were rewritten.

`EpairSR.cl`:

| property | value |
|---|---|
| sha256 | `3adbd5882b1a9c145896ac300d9abc9a2ba4012d1883a021ad115b2b75869cea` |
| size | 8404 bytes |

Composed source:

| property | value |
|---|---|
| path | `tests/tMMFF/epair/out_a7/composed_relax_nonbond_pn.cl` |
| sha256 | `2545d71fe86fe870f667abe502c4578bddcb6a5c1659c607cb1225a975c465b2` |
| git blob | `dbd14dc511d293786fe65c026d5af64c1976e855` |
| size | 21246 bytes |

The composed byte count is exactly `8404 + 12842 = 21246`, confirming byte concatenation with no include preprocessing or inserted separator.

### 2.4 Artifact inventory

| artifact | sha256 | purpose |
|---|---|---|
| `out_a7/composed_relax_nonbond_pn.cl` | `2545d71fe86fe870f667abe502c4578bddcb6a5c1659c607cb1225a975c465b2` | exact compiled composed source |
| `out_a7/build_info.json` | `bfa148a8f02cf333630dc76c8f9ef684149bc99ad7acd7d818c2a5409cbc62c5` | hashes, options, signatures, kernel metadata |
| `out_a7/build_log.txt` | `f74408d8f5447d3795cb687c868b021a0700539439ccfbc6f4d64a3cf1b5d1a9` | plain and composed build logs |
| `out_a7/fused_validation_results.json` | `e67daee99093c710b9b8ed918f09b5ff60e0fd7d53a0cf75f0f571d782eab189` | complete validation rows and evidence |
| `out_a7/fused_timing_snapshot.json` | `820355e43916ba2963ca4df32e80a2c0d357e47e3a1252c0421bae7497959e48` | event timing snapshot |
| `out_a7/fused_comparison_outputs.npz` | `f6c572cb37112ce5a3bb41ff78f4b09c9393ef9e088ee53f440dad16ad0affab` | raw representative input/output/oracle arrays |
| `out_a7/fused_kernel_report.txt` | `832634d83e24eb8c2f23cde04a7ecb3440fa67bef3cbfa96ea9dbffa626dd649` | plain-text handoff report |
| `out_a7/Agent07_fused_kernel_review.md` | self artifact | this detailed markdown review |

Validation driver:

| property | value |
|---|---|
| path | `tests/tMMFF/epair/test_gpu_fused.py` |
| sha256 | `552240c9b0c04409b989e5b8f5f5f9b3ebd7efe952ca800cddbfd06162871f69` |
| git blob | `8d1c3fab133ee3992272bae9f976b44c39f0e4c0` |
| size | 47291 bytes |

The `.npz` comparison archive contains:

| array | shape |
|---|---|
| `apos` | `(3,36,4)` |
| `reqs` | `(3,33,4)` |
| `srParams` | `(3,33,4)` |
| `excl` | `(3,33,16)` |
| `gpu_combined` | `(3,36,4)` |
| `gpu_zero_scale` | `(3,36,4)` |
| `gpu_real_pass` | `(3,36,4)` |
| `oracle_full_atoms` | `(3,33,4)` |
| `oracle_real_atoms` | `(3,33,4)` |
| `oracle_sr_atoms` | `(3,33,4)` |

These are three distinct replicas with `natoms=33`, `nnode=3`, and `idum0=25`.

## 3. Implementation under review

### 3.1 Fused kernel signature

```c
__kernel void getNonBondPN_ex2(
    const int4              nDOFs,
    __global float4*        apos,
    __global float4*        aforce,
    __global float4*        REQs,
    __global int*           excl,
    __global cl_Mat3*       lvecs,
    const int4              nPBC,
    const float4            GFFParams,
    const int               idum0,
    __global const float4*  srParams,
    const float             iSRcut2,
    const float             sEpairs)
```

This matches the C5 ordered tuple exactly:

```text
(nDOFs, apos, aforce, REQs, excl, lvecs, nPBC, GFFParams,
 idum0, srParams, iSRcut2, sEpairs)
```

The extracted type-token positions were strictly increasing:

```text
[31, 74, 117, 160, 203, 246, 289, 332, 375, 418, 461, 504]
```

No contract deviation was needed.

### 3.2 Launch geometry

Validation launch contract:

- local size `(32,1)`
- global x `round_up(natoms,32)`
- global y `nsystems`
- one workgroup row per system through y

Examples:

| case | natoms | global x | global y |
|---|---:|---:|---:|
| small fixtures | 4 | 32 | 1 or 3 |
| n=31 | 31 | 32 | 1 |
| n=32 | 32 | 32 | 1 |
| n=33 | 33 | 64 | 1 |
| n=63 | 63 | 64 | 1 |
| n=64 | 64 | 64 | 1 |
| n=65 | 65 | 96 | 1 |
| multi-replica | 33 | 64 | 3 |
| timing | 500 | 512 | 1 |

This is the fused correctness-first dense destination span. It does not use the separate real/dummy split-span mapping contemplated for a later split/SR-only implementation.

### 3.3 Pair classification

Pair classes are resolved inside the inner loop by index comparisons only:

| class | condition | action |
|---|---|---|
| real–real | `iG<idum0 && ja<idum0` | D5 Morse + damped Coulomb |
| mixed | exactly one endpoint `>=idum0` | SR evaluator inside cutoff |
| dummy–dummy | `iG>=idum0 && ja>=idum0` | exact skip |
| self | `ja==iG` | skip |
| excluded | matching packed exclusion entry | skip |

Eligibility is therefore controlled by the exclusion rows plus the class partition. There is no `moleculeId` or `includeIntraSR` policy, matching contract v4.

### 3.4 Real–real law and mixing separation

Real–real pairs use the same D5 evaluator as `getNonBondReal_ex2`:

- additive radial mixing: `Rij = Ri + Rj`
- multiplicative epsilon-root mixing: `epsij = sqrtEps_i * sqrtEps_j`
- multiplicative charge product: `Qij = Qi * Qj`
- Morse term using `alpha`
- damped Coulomb term using `rdamp`

Crucially, this REQ mixing occurs only inside the real–real branch. It does not contaminate the SR parameters.

### 3.5 SR amplitude construction

The SR branch uses unmixed per-atom `srParams` records:

```text
srParams[atom] = (eAmp0, eAmp1, realWeight, 0)
```

For dummy destination `e` and real source `a`:

```text
A = sEpairs * sr[e].x * sr[a].z
B = sEpairs * sr[e].y * sr[a].z
```

For real destination `a` and dummy source `e`:

```text
A = sEpairs * sr[e].x * sr[a].z
B = sEpairs * sr[e].y * sr[a].z
```

Thus `sEpairs` is applied exactly once, and the dummy endpoint supplies amplitudes while the real endpoint supplies the real weight. This avoids the legacy unconditional REQ mixing pitfall.

### 3.6 Cutoff ordering

For every mixed displacement image, the kernel first computes:

```c
q = dot(dp,dp) * iSRcut2;
```

and returns exact zero for `q>=1.0f` before fetching the source `srParams` record. The evaluator itself also implements the same cutoff zero domain. This ordering satisfies the requirement to reject out-of-cutoff pairs before remaining mixed-parameter fetches.

The dense tile still cooperatively loads position/REQ data for all source atoms. That is intentional in the correctness-first implementation; the cutoff-specific requirement concerns additional mixed-parameter fetches, especially `srParams`, not the unconditional cooperative tile fill.

### 3.7 Compile-time evaluator binding

The only evaluator call is:

```c
SR_EVAL( dp, A, B, iSRcut2 )
```

The production v1 validation binds it with:

```text
-DSR_EVAL=getSR4_EF
```

There is no runtime SR model branch. The fused kernel is wrapped in `#ifdef SR_EVAL`, so plain `relax_nonbond_pn.cl` still compiles without the SR source or macro.

### 3.8 Energy and force ownership

- Each destination lane gathers full force contributions for its own atom.
- No force is halved.
- Pair energy is multiplied by `0.5` once per directed visit.
- Each endpoint therefore carries half the physical pair energy.
- Each active atom output is overwritten once.
- There are no atomics and no cross-group read/modify/write.
- Pi/tail vector slots are not written by the nonbonded kernel.

### 3.9 Barrier and memory-access structure

The fused kernel preserves the corrected ex2 traversal invariants:

1. All lanes execute every tile iteration, including padded destination lanes.
2. Tile source fills are guarded by `i<natoms`.
3. Destination-side reads are guarded by `iG<natoms`.
4. First local-memory barrier: after tile fill and before tile use.
5. Second local-memory barrier: after all tile reads and before the next tile overwrite.
6. Barriers are unconditional and workgroup-uniform.
7. Only active destination lanes write `aforce`.

Compiled metadata on the validation device:

| property | `getNonBondPN_ex2` | `getNonBondReal_ex2` | `getNonBondSafe_ex2` |
|---|---:|---:|---:|
| local memory | 1040 B | 1040 B | 1040 B |
| private memory | 0 B | 0 B | 0 B |
| preferred work-group multiple | 32 | 32 | 32 |
| maximum work-group size | 256 | 256 | 256 |
| compile work-group size | `[0,0,0]` | `[0,0,0]` | `[0,0,0]` |

## 4. Composition and build evidence

Composition followed A2's recipe verbatim:

```text
EpairSR.cl bytes + relax_nonbond_pn.cl bytes
```

Logical build options:

```text
-cl-std=CL2.0 -DSR_EVAL=getSR4_EF
```

Plain source without `SR_EVAL` builds successfully and exposes exactly:

```text
getNonBondReal_ex2
getNonBondSafe_ex2
```

Composed source builds successfully and exposes exactly:

```text
getNonBondPN_ex2
getNonBondReal_ex2
getNonBondSafe_ex2
```

Both build logs are empty. This verifies that:

- the fused kernel is correctly preprocessor-guarded;
- legacy/real-only entry points remain available in both plain and composed programs;
- the direct evaluator binding is compile-time only.

## 5. Validation methodology

### 5.1 Independent oracle

The numpy oracle in `test_gpu_fused.py` is independent scalar Python code. It does not import or call the OpenCL implementation. It enumerates directed pairs and implements:

- D5 real–real Morse + damped Coulomb;
- SR4 mixed-pair evaluator;
- unmixed SR role parameters;
- symmetric exclusions;
- dummy–dummy skip;
- half directed pair energy.

A second independent enumerator recomputes exact pair-class counts for every row.

### 5.2 Common oracle inputs

| parameter | value |
|---|---:|
| `nPBC` | `(0,0,0)` |
| `rdamp` | 0.5 |
| `alpha` | 2.0 |
| `SRcut` | 1.5 |
| `iSRcut2` | float32 `4.444444478e-01` |
| `sEpairs` | 0.7 |
| exclusions | symmetric chain 1–2/1–3 |
| dummy layout | contiguous tail `[idum0,natoms)` |

Correctness cases used `nnode=3`; pi/tail slots were prefilled with NaN sentinels. Output buffers were dirty/NaN before kernel execution.

### 5.3 Tolerances and ratio interpretation

Float32 validation gates:

```text
force:  atol = 1e-5 eV/A, rtol = 1e-5
energy: atol = 1e-6 eV,   rtol = 1e-5
```

The tables report:

- `max dF`: maximum absolute force-component error;
- `max dE`: maximum absolute endpoint-energy error;
- `rF`: maximum `error/(atol+rtol*abs(reference))` over force components;
- `rE`: same normalized ratio for endpoint energy.

A ratio below or equal to 1 is a pass. The ratios are more informative than raw errors because they include the relative tolerance scale.

### 5.4 Structural coverage

The validation covers:

- exact two-endpoint real–real and mixed SR fixtures;
- SR4 exact overlap;
- cutoff below, exactly at, and above `SRcut`;
- excluded close mixed pair;
- close dummy–dummy pairs;
- sizes 31, 32, 33, 63, 64, 65;
- exact workgroup boundaries and padded lanes;
- multiple tiles;
- contiguous dummy tails;
- three distinct replicas including final replica;
- reused dirty output buffers;
- NaN sentinel pi/tail memory;
- feature-off archived A5 regression;
- zero-scale real-only partition;
- SR increment at fixed enabled topology;
- 10-run bit repeatability.

## 6. Validation results

### 6.1 Global summary

| metric | value |
|---|---:|
| rows passed | 35/35 |
| failures | 0 |
| maximum absolute force error | 4.016750e-06 |
| maximum absolute energy error | 6.915356e-07 |
| worst normalized force ratio | 0.337152 |
| worst normalized energy ratio | 0.067115 |

The worst normalized ratios leave substantial margin: even the worst force row uses only about one third of its allowed tolerance.

### 6.2 Complete validation table

Abbreviations:

- `RR`: directed real–real class count
- `Mix`: directed mixed class count
- `SRin`: directed mixed count inside the SR cutoff
- `DD`: directed dummy–dummy class count

| case | sys | row kind | n | idum0 | RR | Mix | SRin | DD | max dF | max dE | rF | rE |
|---|---:|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|
| fixture-real-pair | 0 | combined-full-oracle | 4 | 2 | 2 | 8 | 0 | 2 | 1.130e-06 | 1.254e-07 | 0.040 | 0.045 |
| fixture-mixed-sr-pair | 0 | combined-full-oracle | 4 | 1 | 0 | 6 | 2 | 6 | 1.388e-08 | 2.748e-09 | 0.001 | 0.002 |
| fixture-sr4-exact-overlap | 0 | combined-full-oracle | 4 | 1 | 0 | 6 | 2 | 6 | 0.000e+00 | 2.078e-09 | 0.000 | 0.001 |
| fixture-sr-cutoff | 0 | combined-full-oracle | 4 | 1 | 0 | 6 | 2 | 6 | 9.775e-09 | 4.887e-13 | 0.001 | 0.000 |
| fixture-sr-cutoff | 1 | combined-full-oracle | 4 | 1 | 0 | 6 | 0 | 6 | 0.000e+00 | 0.000e+00 | 0.000 | 0.000 |
| fixture-sr-cutoff | 2 | combined-full-oracle | 4 | 1 | 0 | 6 | 0 | 6 | 0.000e+00 | 0.000e+00 | 0.000 | 0.000 |
| fixture-excluded-mixed-pair | 0 | combined-full-oracle | 4 | 1 | 0 | 4 | 0 | 6 | 0.000e+00 | 0.000e+00 | 0.000 | 0.000 |
| fixture-dummy-dummy-close | 0 | combined-full-oracle | 4 | 1 | 0 | 6 | 4 | 6 | 0.000e+00 | 0.000e+00 | 0.000 | 0.000 |
| size31 | 0 | combined-full-oracle | 31 | 24 | 462 | 330 | 22 | 20 | 2.199e-06 | 4.166e-07 | 0.172 | 0.051 |
| size31 | 0 | zero-scale-real-oracle | 31 | 24 | 462 | 330 | 22 | 20 | 2.199e-06 | 3.848e-07 | 0.172 | 0.051 |
| size31 | 0 | sr-increment-oracle | 31 | 24 | 462 | 330 | 22 | 20 | 4.782e-08 | 4.281e-08 | 0.005 | 0.042 |
| size32 | 0 | combined-full-oracle | 32 | 24 | 462 | 378 | 24 | 30 | 1.056e-06 | 1.551e-07 | 0.040 | 0.045 |
| size32 | 0 | zero-scale-real-oracle | 32 | 24 | 462 | 378 | 24 | 30 | 1.056e-06 | 1.551e-07 | 0.040 | 0.044 |
| size32 | 0 | sr-increment-oracle | 32 | 24 | 462 | 378 | 24 | 30 | 4.854e-08 | 1.492e-08 | 0.005 | 0.015 |
| size33 | 0 | combined-full-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 2.347e-06 | 3.621e-07 | 0.081 | 0.053 |
| size33 | 0 | zero-scale-real-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 2.347e-06 | 3.438e-07 | 0.081 | 0.050 |
| size33 | 0 | sr-increment-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 8.698e-08 | 1.824e-08 | 0.009 | 0.018 |
| size63 | 0 | combined-full-oracle | 63 | 48 | 2070 | 1434 | 30 | 156 | 4.017e-06 | 3.063e-07 | 0.337 | 0.050 |
| size63 | 0 | zero-scale-real-oracle | 63 | 48 | 2070 | 1434 | 30 | 156 | 4.017e-06 | 2.856e-07 | 0.337 | 0.047 |
| size63 | 0 | sr-increment-oracle | 63 | 48 | 2070 | 1434 | 30 | 156 | 1.781e-07 | 5.157e-08 | 0.018 | 0.051 |
| size64 | 0 | combined-full-oracle | 64 | 48 | 2070 | 1530 | 32 | 182 | 2.760e-06 | 6.915e-07 | 0.181 | 0.066 |
| size64 | 0 | zero-scale-real-oracle | 64 | 48 | 2070 | 1530 | 32 | 182 | 2.760e-06 | 6.915e-07 | 0.181 | 0.067 |
| size64 | 0 | sr-increment-oracle | 64 | 48 | 2070 | 1530 | 32 | 182 | 1.875e-07 | 3.327e-08 | 0.019 | 0.033 |
| size65 | 0 | combined-full-oracle | 65 | 49 | 2162 | 1562 | 34 | 182 | 3.280e-06 | 5.803e-07 | 0.133 | 0.066 |
| size65 | 0 | zero-scale-real-oracle | 65 | 49 | 2162 | 1562 | 34 | 182 | 3.233e-06 | 5.803e-07 | 0.133 | 0.066 |
| size65 | 0 | sr-increment-oracle | 65 | 49 | 2162 | 1562 | 34 | 182 | 5.249e-08 | 1.999e-08 | 0.005 | 0.020 |
| multi-replica-final-check | 0 | combined-full-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 1.453e-06 | 1.730e-07 | 0.046 | 0.040 |
| multi-replica-final-check | 1 | combined-full-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 2.883e-06 | 2.289e-07 | 0.189 | 0.045 |
| multi-replica-final-check | 2 | combined-full-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 3.539e-06 | 5.285e-07 | 0.114 | 0.047 |
| multi-replica-final-check | 0 | zero-scale-real-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 1.453e-06 | 1.730e-07 | 0.046 | 0.039 |
| multi-replica-final-check | 0 | sr-increment-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 2.530e-08 | 1.362e-08 | 0.003 | 0.014 |
| multi-replica-final-check | 1 | zero-scale-real-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 2.883e-06 | 2.289e-07 | 0.189 | 0.046 |
| multi-replica-final-check | 1 | sr-increment-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 1.408e-07 | 2.376e-08 | 0.014 | 0.024 |
| multi-replica-final-check | 2 | zero-scale-real-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 3.539e-06 | 5.285e-07 | 0.114 | 0.047 |
| multi-replica-final-check | 2 | sr-increment-oracle | 33 | 25 | 506 | 394 | 24 | 30 | 3.497e-08 | 2.616e-08 | 0.003 | 0.026 |

### 6.3 Pair-count evidence

For every oracle row, a second independent enumerator recalculated:

- `rr_directed`
- `mixed_directed`
- `dd_directed`
- `sr_inside_directed`

All values matched exactly. The partition identity

```text
candidate_directed = rr_directed + mixed_directed + dd_directed
```

held in every row. This is important because energy half-counting can be correct per pair while still producing wrong totals if the pair multiplicity is wrong; that failure mode was explicitly excluded.

### 6.4 Error-scale interpretation

The largest raw force error, `4.017e-06`, occurs in the dense n=63 case. It is small compared with the force tolerance floor `1e-5`, and its normalized ratio is `0.337` because some reference components are large enough to add relative tolerance.

The largest raw endpoint-energy error, `6.915e-07`, is close to but below the `1e-6` absolute energy tolerance floor. Its normalized ratio is only `0.067` because that row's reference endpoint energy magnitude adds relative allowance.

The SR increments are much smaller in magnitude and show correspondingly smaller errors, generally around `1e-8` to `2e-7`. This supports the interpretation that the implementation is limited by normal float32 accumulation/rounding rather than a systematic pair-class or coefficient error.

## 7. Energy half-counting evidence

### 7.1 Pure real–real pair

Independent pair energy:

```text
0.3519470566899183 eV
```

Observed endpoint energies:

```text
atom0: 0.17597365379333496 eV
atom1: 0.17597365379333496 eV
```

Endpoint/pair ratios:

```text
0.5000003564410426
0.5000003564410426
```

Maximum net endpoint-force cancellation residual:

```text
0.0
```

### 7.2 Pure mixed SR pair

Independent pair energy:

```text
0.023069271909918726 eV
```

Observed endpoint energies:

```text
atom0: 0.011534638702869415 eV
atom1: 0.011534638702869415 eV
```

Endpoint/pair ratios:

```text
0.500000119115595
0.500000119115595
```

Maximum net endpoint-force cancellation residual:

```text
0.0
```

### 7.3 Interpretation

The results demonstrate all three required properties simultaneously:

1. force vectors are full, opposite endpoint forces;
2. energy is not duplicated as a full pair energy on both endpoints;
3. each directed visit contributes half the pair energy to its destination endpoint.

The small deviations from exactly `0.5` are ordinary float32 rounding/device-oracle differences and are far below tolerance.

## 8. Exact behavior fixtures

### 8.1 SR4 exact overlap

At exact overlap `dp=0`, SR4 is finite and has zero Cartesian force by construction.

Observed:

- Cartesian force exactly zero: **true**
- endpoint energy each: `0.045570001006126404 eV`
- expected half amplitude `A/2`: `0.04556999892771243 eV`

The difference is about `2.1e-09 eV`, consistent with float32 representation and well below tolerance.

### 8.2 SR cutoff exactness

The cutoff fixture used three homogeneous replicas:

| replica | distance | expected | observed |
|---|---:|---|---|
| 0 | `SRcut-1e-4` | nonzero | nonzero |
| 1 | `SRcut` | exact zero | exact zero |
| 2 | `SRcut+1e-4` | exact zero | exact zero |

This verifies the `q>=1` boundary exactly, including the equality case.

### 8.3 Exclusion exactness

A close mixed pair inside the SR cutoff was explicitly excluded in both rows. Output was exact zero. This confirms that exclusion eligibility is applied before SR evaluation and that excluded mixed pairs do not leak force or energy.

### 8.4 Dummy–dummy exactness

Close dummy–dummy pairs inside the SR cutoff produced exact zero output. This confirms the class skip occurs before SR evaluation and is not merely a consequence of zero amplitudes.

### 8.5 Sentinel preservation

Every correctness row with `nnode=3` preserved NaN sentinel values in pi/tail output memory. This is evidence that:

- padded lanes did not write beyond atom slots;
- final replica lanes did not overwrite adjacent replica memory;
- the nonbonded kernel did not write vector-stride tail slots owned by other passes.

## 9. Partition, zero-scale, and additivity analysis

### 9.1 Zero-scale fused output versus real-only oracle

For the size and multi-replica cases, the fused kernel was rerun with `sEpairs=0.0` while keeping the same enabled topology. This output was compared against the independent real-only oracle. All rows passed.

This validates that:

- zero SR scale removes the SR contribution numerically;
- the enabled topology still excludes dummy–dummy and mixed real–real LJ/Coulomb paths;
- the real–real D5 portion of the fused kernel matches the intended real-only physics.

### 9.2 Direct comparison against `getNonBondReal_ex2`

The same zero-scale fused output was also compared directly against `getNonBondReal_ex2`:

| metric | value |
|---|---:|
| compared system rows | 9 |
| maximum force difference | 4.768372e-07 |
| maximum energy difference | 0.0 |
| maximum normalized force ratio | 0.028049 |
| maximum normalized energy ratio | 0.0 |
| numerical pass | yes |

The outputs are not bit-identical in every lane. This is not a correctness failure. The fused kernel and real-only kernel are different compiled kernel bodies; the compiler may contract or reorder float32 arithmetic differently even when the mathematically enabled pair sequence is the same. The observed differences are one-ulp-scale force differences, with exact agreement in energy for these rows.

Important supporting evidence:

- both outputs independently match the same real-only oracle;
- direct numerical differences are far below tolerance;
- feature-off archived regression for `getNonBondReal_ex2` is bit-identical;
- fused repeatability itself is bit-identical over 10 runs.

### 9.3 SR increment and combined additivity

The SR increment was computed as:

```text
combined_output - zero_scale_output
```

at fixed enabled topology and compared against an independent SR-only oracle. This is the packet-approved method because there is no separate fused SR-only output kernel in Agent_7.

All SR-increment rows passed. Worst observed SR-increment errors were approximately:

- force: `1.875e-07`
- energy: `5.157e-08`

Because combined, zero-scale, and SR-increment outputs each match their independent oracle decomposition, pair partitioning and additive composition are validated within float32 accumulation tolerance.

## 10. Feature-off regression

The feature-off regression uses the archived A5 input:

```text
natoms=33, idum0=25, seed=9033
```

### 10.1 `getNonBondSafe_ex2`

| output | sha256 |
|---|---|
| expected A5 archive | `fba1b05f02f73ee19bcf54694355a4d60acf09c48fa775294a565ad4b11f0af1` |
| plain program | `fba1b05f02f73ee19bcf54694355a4d60acf09c48fa775294a565ad4b11f0af1` |
| composed program | `fba1b05f02f73ee19bcf54694355a4d60acf09c48fa775294a565ad4b11f0af1` |

Bit-identical: **true**.

### 10.2 `getNonBondReal_ex2`

| output | sha256 |
|---|---|
| expected A5 archive | `8dc804596123d91df705d4b3bb7baf687719c0a89cdd0481608affc800add9b0` |
| plain program | `8dc804596123d91df705d4b3bb7baf687719c0a89cdd0481608affc800add9b0` |
| composed program | `8dc804596123d91df705d4b3bb7baf687719c0a89cdd0481608affc800add9b0` |

Bit-identical: **true**.

This is strong evidence that adding the preprocessor-guarded fused kernel did not perturb either baseline entry point.

## 11. Repeatability and memory-safety evidence

### 11.1 Repeatability

`getNonBondPN_ex2` was run 10 times on identical input:

- bit-identical runs: **10/10**
- output sha256: `6701ffda2959685e4c097b7af1b79a2808fad6ea3f1feced3dcd494525963d2c`
- case: `natoms=33`, `idum0=25`

This is expected for a deterministic gather kernel with no atomics, but it is still useful evidence against accidental race-dependent output ordering.

### 11.2 Dynamic checker availability

No dynamic OpenCL memory/race checker was available on PATH:

| tool | status |
|---|---|
| `oclgrind` | not found |
| `clarmor` | not found |
| `compute-sanitizer` | not found |
| `cuda-memcheck` | not found |

Therefore the memory/race evidence is not a dynamic checker certificate. It consists of:

- source inspection of guarded accesses;
- workgroup-uniform barriers;
- NaN sentinel preservation;
- final-replica coverage;
- padded-lane coverage;
- dirty-output overwrite behavior;
- oracle agreement;
- 10-run bit repeatability.

## 12. Timing benchmark review

### 12.1 Measurement protocol

The timing case used:

- `natoms=500`
- `idum0=375`
- `nnode=0`
- one replica
- isolated `nPBC=0`
- local `(32,1)`, global `(512,1)`
- 3 warmup launches
- 20 measured launches
- OpenCL event start/end timestamps

For this input, independent class counting gives:

| class | directed count | undirected equivalent |
|---|---:|---:|
| real–real | 138756 | 69378 |
| mixed | 93744 | 46872 |
| dummy–dummy | 15006 | 7503 |
| total nonexcluded class visits | 247506 | 123753 |
| mixed inside SR cutoff | 144 | 72 |

The chain 1–2/1–3 exclusion rows exclude 1994 directed candidates relative to the `500*499=249500` non-self directed upper bound.

### 12.2 Final measured results

| kernel | median ms | mean ms | p25–p75 ms | min–max ms |
|---|---:|---:|---:|---:|
| `getNonBondSafe_ex2` | 0.140944 | 0.140885 | 0.140800–0.141168 | 0.139808–0.141312 |
| `getNonBondPN_ex2` | 0.188512 | 0.189198 | 0.188416–0.190464 | 0.188320–0.190848 |

Median ratio:

```text
fused / legacy-safe = 1.337496
```

### 12.3 Approximate visit rates

Using non-self/exclusion-filtered directed class visits `247506`:

| kernel | directed class visits/s |
|---|---:|
| `getNonBondSafe_ex2` | about 1.756 billion/s |
| `getNonBondPN_ex2` | about 1.313 billion/s |

For the fused kernel, dummy–dummy class visits are exact-skipped before parameter evaluation. Counting only real–real plus mixed class visits (`232500` directed) gives approximately `1.233 billion/s` potential class evaluations. These are rough kernel-level rates, not application throughput.

### 12.4 Interpretation

The fused kernel is about 34% slower than the legacy-safe comparator in this snapshot. This should not be overinterpreted:

1. **Different physics.** `getNonBondSafe_ex2` evaluates the legacy LJ/Coulomb comparator. `getNonBondPN_ex2` uses D5 Morse+damped Coulomb for real–real pairs and SR logic for mixed pairs.
2. **Different transcendental cost.** D5 uses an exponential in the Morse term; the legacy comparator does not.
3. **Different control flow.** The fused kernel performs per-pair class resolution and cutoff rejection.
4. **Dense correctness-first traversal.** No tile skipping or class-range specialization was attempted.
5. **Shared GPU/clock sensitivity.** Two consecutive validation executions produced substantially different absolute timings, approximately `0.20/0.27 ms` in the first run versus `0.14/0.19 ms` in the final run, while the fused/legacy ratio remained close to `1.34`.

The correct conclusion is narrow: the fused correctness-first implementation is in a plausible kernel-only performance range and costs roughly one third more than the simple comparator on this smoke input. It is not evidence about end-to-end MD speed, production quality, or optimal GPU performance.

## 13. Acceptance-gate assessment

| gate item | status | evidence |
|---|---|---|
| exact C5 fused ABI/order | pass | signature token positions strictly ordered |
| compile-time `SR_EVAL` binding | pass | direct call in composed source, no runtime branch |
| byte composition recipe | pass | composed size exactly 8404+12842 bytes |
| plain build without `SR_EVAL` | pass | exposes only safe/real kernels |
| composed build | pass | exposes fused/safe/real kernels |
| real–real D5 correctness | pass | zero-scale and combined oracle rows |
| unmixed SR role parameters | pass | mixed-pair fixtures and oracle rows |
| dummy–dummy exact skip | pass | exact zero fixture |
| cutoff exactness | pass | inside/exact/outside fixture |
| exclusions respected | pass | exact zero excluded mixed fixture |
| energy half-counting | pass | endpoint ratios approximately 0.5 |
| exact pair multiplicities | pass | independent count equality every row |
| odd sizes/padded lanes | pass | n=31/33/65 rows and sentinel tails |
| workgroup boundaries | pass | n=32/64 rows |
| multiple tiles | pass | n=63/64/65 rows |
| multi-replica distinct content | pass | 3 replicas including final replica |
| real-only regression | pass | zero-scale oracle and direct real-pass numerical comparison |
| combined/SR increment | pass | SR increment oracle rows |
| feature-off legacy bit-identical | pass | exact A5 archive hashes |
| repeatability | pass | 10/10 bit-identical |
| timing snapshot | complete | event timings archived |

## 14. Limitations and open caveats

1. **PBC path not oracle-validated.** All oracle validation uses isolated `nPBC=(0,0,0)`. The fused kernel transcribes the corrected ex2 fixed-image traversal, but periodic behavior needs separate oracle coverage before production use with PBC.
2. **SR4 only.** Production v1 binding `getSR4_EF` was validated. Other SR evaluators were not part of this packet.
3. **No dynamic race/memory checker.** Such a tool was not available. Existing evidence is strong but indirect.
4. **Homogeneous launch metadata.** Multi-replica validation uses homogeneous `natoms/nnode/idum0`, matching the scalar kernel ABI.
5. **Dense correctness-first implementation.** No performance specialization is included. Future tile skipping must remain workgroup-uniform and preserve exclusion traversal.
6. **Timing is a smoke measurement.** It is not end-to-end MD performance and not a same-physics comparison.

## 15. Handoff recommendations

### 15.1 For A9 host binding

The host integration should:

1. Compose exactly `EpairSR.cl + relax_nonbond_pn.cl` as bytes; do not use include preprocessing.
2. Use `-DSR_EVAL=getSR4_EF` for production v1; record actual build options and device/driver in cache keys.
3. Pass arguments in exactly the validated order:

   ```text
   (nDOFs, apos, aforce, REQs, excl, lvecs, nPBC, GFFParams,
    idum0, srParams, iSRcut2, sEpairs)
   ```

4. Treat `srParams` as flat per-system atom-stride `float4` records containing unmixed `(eAmp0,eAmp1,realWeight,0)`.
5. Ensure `idum0` is homogeneous across all replicas in one launch.
6. Use `local=(32,1)`, `global_x=round_up(natoms,32)`, `global_y=nsystems` for this fused entry point.
7. Remember that `apos/aforce` use vector stride `nvec=natoms+nnode`, while `REQs/srParams/excl` use atom stride `natoms`.
8. Treat fused output as overwrite-once, not accumulation.
9. Preserve sorted 16-entry exclusion rows with `-1` padding.
10. Compute `iSRcut2` host-side as float32 consistent with the selected `SRcut` and pass `sEpairs` separately.

### 15.2 For A8 split implementation

The fused kernel's dense dispatch is not a template for mandatory split dispatch geometry. A8 can use the C5 split real/dummy spans if appropriate, but must preserve:

- the same common ABI;
- exact exclusion semantics;
- half energy per directed visit;
- full endpoint forces;
- unmixed SR role parameters;
- no atomics;
- workgroup-uniform barriers.

### 15.3 For A11 performance work

Do not use the current timing ratio as a final performance verdict. Recommended follow-up measurements:

1. same-physics comparisons rather than fused PN versus legacy LJ;
2. separated real-only/fused/split variants;
3. controlled GPU clock/contention conditions;
4. multiple sizes and dummy fractions;
5. memory-transfer-inclusive and kernel-only timings clearly separated;
6. profiling of branch cost, transcendental cost, and `srParams` gather frequency;
7. only then evaluate tile skipping or class-segmented dispatch.

## 16. Contract-change assessment

No contract-change requests.

C5 was implementable as written. The fused kernel exposes the ordered common ABI, preserves feature-off entry points, uses compile-time evaluator binding, maintains single-owner outputs, applies half directed energy, and validates the required eligibility/class semantics.

## 17. Reproduction

Run synchronously with full unbuffered output:

```bash
cd /home/prokophapala/git/FireCore/tests/tMMFF/epair
PYTHONDONTWRITEBYTECODE=1 PYTHONUNBUFFERED=1 python3 -u test_gpu_fused.py
```

Expected final line:

```text
ALL FUSED VALIDATION ROWS PASSED rows=35
```

The exact runtime elapsed value can vary slightly. Timing absolute values can vary more substantially with GPU clocks and shared-device contention.

## 18. Final conclusion

The Agent_7 fused implementation is correct at the specified float32 validation level for the isolated production-v1 SR4 contract. The evidence supports exact pair partitioning, correct unmixed SR coefficient use, correct D5 real–real behavior, half-energy accounting, exclusion fidelity, exact dummy/cutoff behavior, feature-off preservation, and deterministic execution.

The kernel should be accepted as the correctness-first fused PN baseline. Performance specialization should be a separate measured task, not a modification folded into this correctness baseline.
