# Agent_1 Report — CPU Short-Range `epair` Evaluators SR1–SR9

**Status:** PASS  
**Date:** 2026-06-24  
**Packet:** `doc/Tasks/HbondEpair/agent01_sr_evaluators_cpu.md`  
**FireCore revision at validation:** `6367d33b5b0b678064796db528697ee5f2330506`  
**FitREQH reference revision:** `34bc2664ac547926759403f627cc0b829b711adb`

---

## 1. Executive summary

The CPU scalar radial short-range evaluators SR1–SR9 were implemented in the new header-only module `cpp/common/molecular/EpairSR.h` and validated against the pinned `FitREQ_PN.h` oracle.

The final validation run passed all correctness gates:

- energy parity: maximum residual `4.44e-16 eV`, versus required `<1e-12 eV`;
- analytic forces: every model/case passed finite-difference validation with best-step relative metric `<1e-5`;
- exact cutoff behavior: exact zero energy and force at and beyond cutoff;
- exact-overlap behavior: zero amplitudes return exact zeros; nonzero-amplitude cusp models fail loudly;
- SR6 piecewise join: continuous to machine precision;
- SR5/SR8 normalization branches: both branches exercised;
- saturated exponential branches: copied and validated against the pinned reference behavior;
- invalid parameter validation: confirmed loud process failure.

A scalar CPU throughput benchmark was added. On the validation machine, throughput ranged from about **69 million evaluations/s** for the hyperbolic/exponential SR3/SR9 forms to about **297 million evaluations/s** for the polynomial SR4 form, for complete energy+force evaluation in double precision.

---

## 2. Files created or modified

### Implementation

- `cpp/common/molecular/EpairSR.h` — header-only implementation of SR1–SR9, normalization helpers, clipping helpers, and parameter validation.

### Test infrastructure

- `tests/tMMFF/epair/test_sr_cpu.cpp` — correctness, edge-case, artifact-generation, and benchmark executable.
- `tests/tMMFF/epair/run_sr_cpu.sh` — synchronous build/run script and plot generation.

### Generated artifacts

All generated artifacts are in `tests/tMMFF/epair/out_a1/`:

- `test_sr_cpu.log` — complete unfiltered validation stdout;
- `sr_radial_scan.dat` — radial energy/force scan, 4500 rows;
- `sr_shapes.png` — radial energy and force shapes;
- `sr_benchmark.dat` — machine-readable benchmark table;
- `sr_benchmark.png` — benchmark bar plot;
- `checkSRparams_rejection.log` — expected-failure validation log;
- `overlap_fail_sr1.log` — expected-failure validation log;
- `overlap_fail_sr5.log` — expected-failure validation log;
- `overlap_fail_sr8.log` — expected-failure validation log;
- `test_sr_cpu` — compiled local test binary.

No files owned by other agents were edited. `task_master.md` was not edited.

---

## 3. Reference provenance

The preferred direct pinned-reference build path was used. No transcription fixture was needed.

Reference file:

```text
/home/prokophapala/git/FireCore-fitREQH/cpp/common/molecular/FitREQ_PN.h
```

Reference identity:

```text
FitREQH commit: 34bc2664ac547926759403f627cc0b829b711adb
FitREQ_PN.h sha256: a63b42687da11d03d7efc36533642e0be46259ba1a928141848455f35bda797f
```

The test binary includes this exact header directly and compares against its reference implementations at runtime.

---

## 4. Public API and downstream contract

Include path for downstream integration:

```cpp
#include "EpairSR.h"
```

The implemented functions are:

```cpp
double getSR1_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut);
double getSR2_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut);
double getSR3_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut);
double getSR4_EF(const Vec3d& dp, Vec3d& f, double A, double B, double SRcut);
double getSR5_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut);
double getSR6_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut);
double getSR7_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut);
double getSR8_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut);
double getSR9_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut);

double getSR5_Mnorm(double R0, double SRcut);
double getSR8_Mnorm(double R0, double SRcut);
void   checkSRparams(int model, double H, double R0, double SRcut);
```

### Geometric and force convention

- `dp = rj - ri`.
- Returned energy is in eV.
- Returned `f` is the Cartesian force on endpoint `i`, in eV/Å.
- For nonzero radius the force is generated as:

```cpp
f = dp * (dE/dr) / r
```

### Amplitude convention

`H`, `A`, and `B` are final effective amplitudes. The caller must already have included:

- the global `sEpairs` scale;
- donor/acceptor mixing factors;
- any sign or type-dependent factors.

For SR5 and SR8 the caller must additionally fold in inverse normalization:

```cpp
H_eff = H_mixed / getSR5_Mnorm(R0,SRcut);
H_eff = H_mixed / getSR8_Mnorm(R0,SRcut);
```

This division is intentionally not repeated inside the evaluators because the normalization depends only on pair parameters and should be evaluated once per pair type, not once per distance evaluation.

### SR4 specialization

SR4 is implemented directly as the squared-distance `m=n=2` polynomial. It uses `dp.norm2()` and does not call `sqrt` or `pow`.

### Cutoff behavior

All models return exactly zero energy and exactly zero force for `r >= SRcut` or, for SR4, `q >= 1` where `q=dot(dp,dp)/SRcut^2`.

### Exact-overlap behavior

- Zero amplitude returns exact zeros for every model, including at exact overlap.
- SR4 exact overlap is mathematically well-defined and returns `E=A`, `f=0`.
- SR1/SR5/SR8 have nonzero radial slope at the origin for ordinary parameters. Because the Cartesian direction is undefined at exact overlap, these evaluators print an explicit error and terminate for nonzero amplitude.
- Smooth-slope models can evaluate exact overlap when their radial slope vanishes.

### Parameter validation

`checkSRparams` rejects:

- unsupported model ids;
- non-finite parameters;
- non-positive cutoff;
- non-positive radial scale for radial-scale models;
- invalid `R0 >= SRcut` for SR5/SR6/SR8.

For SR4, the generic validator slots are currently used as `H=A` and `R0=B` only for finiteness validation. SR4 has no radial `R0` scale. This awkward generic-slot mapping is explicitly documented in the header and should be kept in mind during integration.

---

## 5. Implementation notes

### 5.1 Design choices

The implementation is header-only and uses only scalar `double` arithmetic plus `Vec3d`. There is no dynamic allocation and no dependency on the broader MMFF state. This makes it suitable for:

- direct CPU use;
- straightforward porting or transcription to OpenCL;
- independent numerical validation;
- inlining into caller loops.

The implementation intentionally exposes radial evaluators rather than hiding pair-parameter preprocessing inside them. Host-side preprocessing is important because normalization and mixing are per-pair-type operations, while the radial evaluator may be called millions of times.

### 5.2 Branch and clipping fidelity

The saturated exponential constants and branch structure were copied from the pinned reference implementation rather than mathematically “corrected”. This is deliberate: the validation target is behavioral parity with the frozen reference, not an improved but divergent formula.

One reference inconsistency was confirmed:

```text
exp(233)      = 1.5510088770296359e101
UPEXP3_LIMIT  = 1.5317749383170121e101
ratio         = 0.98759907889794996
```

Thus the stored `exp3` clipping constant is not exactly `exp(233)`. This produces a small absolute but non-negligible relative discontinuity just above the clipping threshold for SR3/SR9. The behavior was copied verbatim for parity.

### 5.3 SR9 status

SR9 currently aliases SR3, matching the pinned reference duplication. If the broader project later assigns distinct meaning to SR9, both CPU and GPU implementations must be updated consistently.

### 5.4 Exact clipping-equality interpretation

The implementation follows the explicit strict-interior indicator convention: at exact clipping equality the derivative contribution of the saturated exponential is zero. This affects only exact measure-zero threshold hits; values on either side were tested explicitly.

---

## 6. Validation method

### 6.1 Build and execution command

The complete validation and benchmark command is:

```bash
cd /home/prokophapala/git/FireCore/tests/tMMFF/epair
./run_sr_cpu.sh
```

The runner compiles with:

```text
g++ -std=c++20 -O2 -w
```

and uses direct include paths into both FireCore and the pinned FitREQH reference checkout.

The run is synchronous and unbuffered. The complete output is stored in `out_a1/test_sr_cpu.log`.

### 6.2 Energy parity scan

Energy parity was checked against the pinned reference over:

- radial range: `r ∈ [0.05,2.0] Å`;
- 400 radial samples;
- 8 displacement directions;
- cutoff: `SRcut=1.5 Å`;
- three amplitude cases:
  - `(H,R0)=(0.5,0.6)`;
  - `(H,R0)=(-0.3,1.0)`;
  - `(H,R0)=(0.0,0.8)`.

For SR4 the corresponding amplitude cases were:

- `(A,B)=(1.0,0.5)`;
- `(A,B)=(0.7,-0.4)`;
- `(A,B)=(0.0,0.0)`.

### 6.3 Force validation

Analytic forces were checked by central finite differences in two independent ways:

1. finite difference of the implementation's own energy versus analytic force;
2. finite difference of the pinned-reference energy versus analytic force.

Steps:

```text
h = 1e-4 Å
h = 1e-5 Å
h = 1e-6 Å
```

The validation metric was:

```text
metric = |Ffd - Fan| / (|Fan| + 1e-9)
```

This tests directional Cartesian force components, not just radial magnitudes.

---

## 7. Correctness results

### 7.1 Final result

The final validation output ended with:

```text
test_sr_cpu RESULT PASS all acceptance gates satisfied
checkSRparams_rejection expected failure confirmed rc=1
overlap_fail_sr1 expected failure confirmed rc=1
overlap_fail_sr5 expected failure confirmed rc=1
overlap_fail_sr8 expected failure confirmed rc=1
run_sr_cpu.sh RESULT PASS
```

### 7.2 Energy parity residuals

Maximum absolute energy residual over all radial samples, directions, and parameter cases:

| model | max abs residual [eV] | required gate |
|---|---:|---:|
| SR1 | `5.5511151231257827e-17` | `<1e-12` |
| SR2 | `8.3266726846886741e-17` | `<1e-12` |
| SR3 | `1.1102230246251565e-16` | `<1e-12` |
| SR4 | `4.4408920985006262e-16` | `<1e-12` |
| SR5 | `2.7755575615628914e-16` | `<1e-12` |
| SR6 | `0.0000000000000000e+00` | `<1e-12` |
| SR7 | `1.6653345369377348e-16` | `<1e-12` |
| SR8 | `2.7755575615628914e-16` | `<1e-12` |
| SR9 | `1.1102230246251565e-16` | `<1e-12` |

The largest residual is therefore about 2250 times smaller than the required `1e-12 eV` gate.

### 7.3 Finite-difference force results

Maximum metric over all nonzero-amplitude cases:

| FD step | own-energy check max metric | reference-energy check max metric |
|---|---:|---:|
| `1e-4 Å` | `9.3627984974388543e-04` | `9.3627984974388543e-04` |
| `1e-5 Å` | `9.3794482063525505e-06` | `9.3794482063525505e-06` |
| `1e-6 Å` | `9.0202485611885757e-06` | `9.0202485611885757e-06` |

Worst best-step row:

```text
model=6 case=0 check=ownE/refE bestMetric=6.463733388921758e-06
```

All models and parameter cases pass the `<1e-5` best-step gate. The `1e-5` and `1e-6` values show the expected finite-difference plateau: further decreasing the step no longer improves the error because floating-point roundoff becomes significant near small forces, the cutoff, and the SR6 piecewise join.

Zero-amplitude cases produce exactly zero force error.

---

## 8. Edge-case validation

### 8.1 Cutoff edge

At `r=SRcut` and `r=SRcut+1e-9 Å`, all models returned exact zeros:

```text
E = +0
F = (+0,+0,+0)
```

At `r=SRcut-1e-9 Å`, energies were small and continuous. Most models were in the `1e-20–1e-18 eV` range. SR6 showed `4.440892098500626e-16 eV` because of cancellation in the expanded quintic expression near zero; this is still numerically negligible and continuous at the cutoff.

### 8.2 Exact overlap

SR4 exact overlap:

```text
E = A = 1
F = (0,0,0)
```

Zero-amplitude exact overlap: exact zero energy and force for every model.

Measured one-sided radial cusp slopes for nonzero base amplitude:

| model | one-sided numeric slope near origin [eV/Å] |
|---|---:|
| SR1 | `-0.6250000517127319` |
| SR5 | `-0.4682365606356598` |
| SR8 | `+0.3133604487004504` |

These nonzero slopes imply that a Cartesian force direction is undefined at exact overlap. Child-process tests confirmed loud process termination with return code 1 for nonzero-amplitude exact overlap in SR1, SR5, and SR8.

### 8.3 SR6 piecewise join

At the SR6 join `r=R0`:

```text
energy difference = 0
force difference  = 7.302865039772577e-17 eV/Å
```

Thus the piecewise form is continuous to machine precision at the join for the tested parameters.

### 8.4 SR5/SR8 normalization branches

Both normalization branches were exercised:

| helper | branch | parameters | normalization |
|---|---|---|---:|
| SR5 | low-a | `R0=0.6, a=0.4` | `0.6000000000000001` |
| SR5 | high-a | `R0=1.0, a=2/3` | `0.7555688509461098` |
| SR8 | low-a | `R0=0.6, a=0.4` | `0.7056000000000001` |
| SR8 | high-a | `R0=1.0, a=2/3` | `0.3918247312280290` |

### 8.5 Saturated exponential branches

The branch points around the reference clipping thresholds were evaluated explicitly.

SR1/SR2 saturated cases agreed with the reference to at most approximately `1e-320 eV` absolute in the tested extreme cases.

For SR3/SR9, the reference constant mismatch creates a small discontinuity at the clipping transition:

```text
u=232.999999999  E ≈ 8.211080839e-103 eV
u=233            E ≈ 8.211080831e-103 eV
u=233.000000001  E ≈ 8.314184375e-103 eV
```

This discontinuity is inherited from the pinned reference and copied intentionally. Away from the exact threshold, SR3/SR9 analytic derivatives matched reference finite differences with relative differences of about `1.1e-9`.

### 8.6 Invalid parameter validation

The child-process test invoked:

```cpp
checkSRparams(5,0.5,1.6,1.5);
```

Because `R0=1.6 >= SRcut=1.5` is invalid for SR5, validation printed an explicit error and exited with return code 1, as required.

---

## 9. Benchmark methodology

### 9.1 Purpose

The benchmark is a CPU implementation baseline for the new scalar evaluators. It answers:

> How many complete energy+Cartesian-force evaluations per second does one CPU core sustain for each radial model under simple contiguous-array streaming conditions?

It is not a full production integrator benchmark. In particular, it does not include neighbor lists, parameter mixing, random memory access, force-array writeback, or interaction with other force-field terms.

### 9.2 Machine and compiler

```text
CPU:     12th Gen Intel(R) Core(TM) i5-12500H
Kernel:  Linux 5.19.0-41-generic
Compiler: g++ (Ubuntu 11.4.0-1ubuntu1~22.04) 11.4.0
Flags:   -std=c++20 -O2 -w
```

### 9.3 Benchmark setup

For each model:

- number of input displacements per repetition: `200000`;
- repetitions: `20`;
- total evaluations: `4000000`;
- input layout: contiguous `std::vector<Vec3d>`;
- radii: deterministic distribution in approximately `[0.02,1.49] Å`;
- cutoff: `1.5 Å`, so the normal in-cutoff branch dominates;
- directions: deterministic pseudo-random unit vectors;
- base parameters: `H=0.5`, `R0=0.6`, SR4 `A=1.0`, `B=0.5`;
- SR5/SR8 use inverse-normalized amplitudes, as required by the production contract;
- one cache-warmup pass is performed before timing;
- energy and force components are consumed into a checksum so the compiler cannot discard the calculation;
- timing uses `std::chrono::steady_clock`.

The measured time includes:

- input loads from the contiguous array;
- evaluator arithmetic;
- loop control;
- checksum consumption.

It excludes memory allocation and input generation. Because the input array is about 4.8 MB, repeated streaming is partly cache/memory sensitive rather than a pure register-only arithmetic microbenchmark.

### 9.4 Benchmark results

Final validation-run results:

| model | time for 4M evals [s] | cost [ns/eval] | throughput [million eval/s] |
|---|---:|---:|---:|
| SR1 | `0.047902` | `11.975` | `83.505` |
| SR2 | `0.047447` | `11.862` | `84.305` |
| SR3 | `0.057947` | `14.487` | `69.028` |
| SR4 | `0.013458` | `3.365` | `297.216` |
| SR5 | `0.022675` | `5.669` | `176.406` |
| SR6 | `0.025206` | `6.301` | `158.694` |
| SR7 | `0.031421` | `7.855` | `127.305` |
| SR8 | `0.024140` | `6.035` | `165.697` |
| SR9 | `0.056251` | `14.063` | `71.110` |

Machine-readable data: `out_a1/sr_benchmark.dat`  
Plot: `out_a1/sr_benchmark.png`

A repeated immediately preceding run gave similar values, generally within a few percent. These numbers should therefore be treated as an indicative implementation baseline, not as a highly controlled performance-study measurement.

### 9.5 Benchmark interpretation

- **SR4 is fastest** because it is a pure squared-distance polynomial and avoids both the radius normalization cost and transcendental functions.
- **SR5/SR8/SR6 are next**, reflecting simple polynomial arithmetic plus the initial vector norm.
- **SR7 is somewhat more expensive** because of the rational Lorentzian factor.
- **SR1/SR2 are dominated by exponential evaluation.**
- **SR3/SR9 are slowest** because they evaluate exponential/hyperbolic-type factors and presently duplicate the same implementation.

The measured costs are already low enough that production performance is likely to be dominated by neighbor traversal, memory access, parameter mixing, and integration overhead rather than by the radial arithmetic itself. Nevertheless, the polynomial forms provide useful headroom for CPU fallback and for cases with many repeated evaluations per parameter set.

---

## 10. Reproduction instructions

From a clean shell:

```bash
cd /home/prokophapala/git/FireCore/tests/tMMFF/epair
./run_sr_cpu.sh
```

The script performs all of the following:

1. compiles `test_sr_cpu.cpp` with direct inclusion of the pinned `FitREQ_PN.h`;
2. runs energy parity scans;
3. runs finite-difference force validation;
4. runs cutoff, origin, piecewise-join, normalization, and saturated-exponential tests;
5. writes `sr_radial_scan.dat`;
6. runs the scalar CPU benchmark and writes `sr_benchmark.dat`;
7. runs expected-failure child-process tests;
8. writes `sr_shapes.png` and `sr_benchmark.png`;
9. prints PASS/FAIL synchronously.

Expected final line:

```text
run_sr_cpu.sh RESULT PASS
```

---

## 11. Artifact hashes

Final hashes after the benchmark-enabled validation run:

```text
e5d8356dad6d707b2d60e42701340a2d48c0fad08bf249dd85aa1b1ba603c910  cpp/common/molecular/EpairSR.h
5eb0a0f6cabfc593f546c8b1d0b363d7b8b0dacba7a797a2ca436efed5d901b3  tests/tMMFF/epair/test_sr_cpu.cpp
6574f96b46e63a4cf209dbdc86d48313234a3ab73bbca1d473154d6289f35748  tests/tMMFF/epair/run_sr_cpu.sh
54484132faa8bb9ee7762193ee8ef1ba6623be0c89825e0d663666a83bd8e480  tests/tMMFF/epair/out_a1/test_sr_cpu.log
0962e42df8d88998effa10207ad3db79bc7e205e4c9fd5eb866135e60060f222  tests/tMMFF/epair/out_a1/sr_radial_scan.dat
f79f403ff2706886fda29cc1cd028ff3361a98f68af3c5d5436ba83cf9f9793b  tests/tMMFF/epair/out_a1/sr_shapes.png
62ff16f71fe6df8d83c6f7846285626878e2f394d03738250020032242cf45aa  tests/tMMFF/epair/out_a1/sr_benchmark.dat
6413d4235994897c0ec64aa3ef7da0ab0d669932b2915952b23169d61f4a81f5  tests/tMMFF/epair/out_a1/sr_benchmark.png
```

---

## 12. Known limitations and integration warnings

1. **Reference clipping constants are inconsistent with exact exponentials.**  
   This is inherited deliberately for parity. Do not “fix” the constants without a coordinated reference/CPU/GPU decision.

2. **SR9 currently duplicates SR3.**  
   This matches the reference implementation but may be semantically incomplete in the broader project.

3. **Exact overlap is exceptional.**  
   Nonzero-amplitude cusp models intentionally fail loudly at exact overlap. Downstream integration should avoid silently bypassing this behavior.

4. **Normalization is caller-side.**  
   Forgetting to divide SR5/SR8 amplitudes by `getSR5_Mnorm` or `getSR8_Mnorm` will produce incorrect absolute energies even though shapes may look plausible.

5. **`checkSRparams` has generic parameter slots.**  
   For SR4, `H` means `A` and `R0` means `B` only for validation. A future cleaner interface could use a small parameter struct or model-specific validation helper, but no such API change was made here.

6. **Benchmark is a scalar baseline, not production integration timing.**  
   It does not include neighbor-list construction, force accumulation memory traffic, parameter mixing, SIMD batching, or multi-threading.

---

## 13. Conclusion

The CPU SR1–SR9 evaluator implementation is complete for the Wave-1 packet. It is numerically consistent with the pinned FitREQH oracle to machine precision, has validated analytic forces, implements the required cutoff/overlap behavior, fails loudly for invalid states, and now includes a reproducible scalar CPU throughput baseline.

No blockers remain for downstream CPU integration or for using this implementation as the numerical reference for GPU/OpenCL parity work.
