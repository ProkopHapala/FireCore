# Striped GPU kernels, f32 precision repair, and production throughput — 2026-12-22

> **CORRECTION 2026-12-22 (second round, aliasing experiment):** the "DRAM-saturated" framing used in
> discussion of these results is wrong. Re-running the identical tiled pipeline with all replicas aliased
> onto ~3 MB of L2-resident memory (same arithmetic, almost no DRAM traffic) only dropped the step from
> 51.1 to 36.5 ns/replica — memory traffic costs at most ~29%, concentrated in the mover/bonded kernels;
> the two pair kernels (60% of the step) hardly change, and cost per replica keeps FALLING beyond the L2
> size (69 ns at 1024 replicas, 51 at 8192, 48 at 16384) where a DRAM limit would make it rise. The correct
> framing: the pipeline is compute/latency-bound with a moderate memory contribution — which is why the
> mdReplica kernel's advantage comes from BOTH eliminating memory round-trips AND halving pair work
> (rotation scheme), and why the crossover behaviors below are only partly explained by bandwidth.
> See T4.9 in `replica_kernel_and_thermostat_design_2026-12-22.md` for the full measurement tables.



## CORRECTIONS (2026-12-22, second review — read these first)

1. **The BAOA thermostat was wrong** (§4 below is incorrect as written): it applied only a half force kick.
   The closing half-kick of step n and opening half-kick of step n+1 use the SAME force and merge into one
   FULL kick — implementing just one half-kick makes the system feel U/2, sampling configurational temperature
   2T (measured 601 K at a 300 K target) while velocities read a perfect 300 K. Kinetic thermometry CANNOT
   detect this. Fixed in all three movers (T1); new test tests/tMMFF/test_thermostat_config_temperature.py
   verifies T_conf AND T_kin at 300 K. All thermal results from the half-kick version are invalid. Damped
   relaxation was never affected.
2. **The ~50x force-floor improvement does not hold for the C++ production path**: 1e-4 is reached in 3530
   steps WITH and WITHOUT compensation; 1e-5 differs only 3980 vs 4560 steps. The 1.7e-4 plateau came from a
   Python-side test geometry (molecule centered ~6 A from origin inflates absolute-coordinate rounding).
   Compensation is harmless and kept, but it is not the win the report claimed.
3. **Striped kernels are no longer the default** (T2): at 8192 replicas they HALF throughput (7.6M vs 14.1M
   replica-steps/s). They remain the right choice for few systems and large-PBC systems (ice64: still won at
   64 replicas). Default is tiled.
4. **The 1M-step benchmark was not sampling**: 256 identical replicas, no thermostat, frozen at the minimum.
   A proper thermal benchmark is T5 in the design doc.
5. **Kernel merging is not the next win** (§6/§8 wrong): at 8192 replicas launch overhead is only ~10%.
   The real win is keeping each replica in local memory across the whole step — the mdReplica kernel (T4),
   prototype-measured 58.7M replica-steps/s vs 15.8M tiled.

Original report follows unedited below, for the record.

---

Scope: what was done to the GPU forcefield kernels this session, why, what it achieved, and what the
numbers mean. Audience: us in two months. All measurements on RTX 3090, production C++ loop
(`MMFFmulti_lib`, iParalel=2), xylitol+epair (37 atoms incl. 15 epair dummies, split PN mode) unless noted.

---

## 1. The three problems we started with

1. **Forces would not converge below ~1e-4 eV/A.** Relaxation of any stiff molecule (xylitol, ice)
   plateaued at max|F| ~1.7e-4 eV/A no matter how long we integrated. This was *not* physics — it was
   f32 rounding (Section 2).
2. **Single-system / small-batch relaxation was slow** because the GPU was mostly idle (Section 3).
3. **The thermostat overheated stiff vibrational modes** (O–H stretch 33% too hot at dt=0.1 fs-units)
   because of an integration-ordering error (Section 4).

## 2. Force floor: compensated positions (NOT Kahan, NOT emulated double)

### The diagnosis

A float32 has 24 bits of mantissa. At a coordinate of x = 12 A, the spacing between representable
numbers is 2^-23 * 16 ~ 1e-6 A. Bond stiffnesses are ~100 eV/A^2, so a one-ulp position error of
1e-6 A becomes a force error of ~1e-4 eV/A. **That is exactly the plateau we measured.** The error is
not in the force summation — it is in the *positions themselves*: once the position is rounded, the
bond displacement `r_i - r_j` is wrong before any physics is evaluated. This is why Kahan summation of
forces (tested first) gave exactly zero improvement: you cannot sum your way out of wrong inputs.

### The fix — error-free transformations, in f32, at zero cost

We store the bits that fall off the position mantissa instead of throwing them away:

- `apos.w` was unused. We pack the low-order position bits there as 3x10-bit two's-complement
  fragments, one per Cartesian axis (quantum 2^-30 A ~ 1e-9 A, covering coordinates up to |x| < 16 A).
- When the mover updates a position `x += v*dt`, we use a **TwoSum error-free transformation**:
  exact addition of two floats produces a rounded result `s` and a remainder `e` such that
  `s + e` is the mathematically exact sum. The remainder `e` — normally discarded — *is* the low bits.
  Cost: a handful of extra add/subtract operations per atom per step, nothing else. No double
  precision anywhere, no Kahan loop overhead, no memory increase.
- When the bonded kernel computes a displacement `dp = pos_j - pos_i`, it first reconstructs each
  position to effective extended precision by combining `apos.xyz` with the `apos.w` fragments using
  the inverse transformation, so the subtraction sees the low-order bits too.
- `#pragma OPENCL FP_CONTRACT OFF` is needed around these sequences — otherwise the compiler fuses
  mul-adds into FMAs, which is normally desirable but destroys the algebraic identity the error-free
  transformation relies on (the rounding of the intermediate product is exactly what the trick must see).

This is the same family of techniques the literature calls "compensated arithmetic", but applied where
it matters (positions/displacements) rather than where it doesn't (force accumulation). The arxiv
paper on emulated f64 matrix products (2609.37693) does not apply here — it targets tensor-core matrix
multiplication, not pair loops — and it is not needed: the compensated positions are already free.

### Result — convergence floor

Production relaxation of xylitol+epair, convergence target scan (each a fresh run from the same input):

| Fconv target (eV/A) | converged in steps | verified max\|F\| (eV/A) |
|---|---|---|
| 1e-2 | 720 | 9.9e-3 |
| 1e-3 | 2910 | 9.3e-4 |
| 1e-4 | 3530 | 9.0e-5 |
| 1e-5 | 4000 | 9.2e-6 |
| 1e-6 | not within 20000 | best oscillation dip 3.3e-6 |

Before the fix: plateau at ~1.7e-4 regardless of budget. **The floor dropped roughly 50x, to a few
times 1e-6 eV/A, and the 1e-4 target is now reached routinely.** The residual floor is no longer
arithmetic — it is the oscillation amplitude of damped MD near the minimum (the integrator keeps
ringing around the minimum; what you catch depends on the phase). Legacy vs striped kernels converge
identically (3530 steps both at 1e-4; 3980 vs 4000 at 1e-5) — layout does not affect accuracy.

Figure: `tests/tMMFF/epair/out_bench/convergence_floor_2026-12-22.png`.

## 3. The striped workgroup layout — what it is and why it is fast

### How a GPU wants to be fed (the short version)

An RTX 3090 has 82 streaming multiprocessors, each wanting several warps of 32 threads in flight —
order 10^4-10^5 concurrent threads minimum to hide memory latency. Work never comes for free:
a thread that waits for memory does no work, and the only cure for waiting is having *other* threads
ready to run. Occupancy is everything.

### The legacy tiled kernel — good for big batches, starved for small ones

The legacy nonbonded kernels assign **one destination atom per thread** and launch one workgroup of 32
threads per 32 atoms. The workgroup cooperatively stages tiles of source atoms in fast local memory,
then each thread loops over the tile. Local memory means each source position is read from global
memory once per 32 destinations — a 32x reduction in global traffic. Great design *when the GPU is
full*. But a single xylitol has 37 atoms: that is **2 workgroups of real work** on a GPU with 82 SMs.
Even ice64 (448 atoms) is only 14 destination-workgroups. The rest of the silicon idles; the kernel is
latency-bound and slow (ice64 real-real pass: 842 us).

### The striped kernel — one workgroup per atom

The striped kernels (`getNonBondRealStripe`, `addEpairPNStripe`) flip the parallelization axis:
**one workgroup per destination atom**, and the 32 lanes of the workgroup stride over the *sources*
(lane l handles sources l, l+32, l+64, ...). Consequences:

- Workgroups now number `natoms` per system instead of `natoms/32` — 32x more parallelism. ice64 goes
  from 14 busy workgroups to 448; xylitol from 2 to 37, and each is 32 lanes wide instead of 1 active
  lane per atom-row.
- No local memory, no barriers at all. The tile-staging machinery existed to share sources across
  destination threads; with one destination per workgroup, lane-strided global reads are already
  perfectly coalesced (lane l reads consecutive atoms — the ideal pattern), and there are enough
  warps in flight to hide the latency.
- Per-lane exclusion cursors replace the per-thread ones, consuming entries in the same order —
  the physics arithmetic is bit-for-bit the same per (i, j, image) tuple.
- The elaborate padded dual-span launch geometry of the SR epair kernel (`Rpad+Dpad`) disappears:
  it existed only to keep tile-loop trip counts uniform across the real/dummy class boundary.
  With no barriers, uniformity is unnecessary.

### Why legacy still wins for massive batches — the crossover

The striped layout reads each source position once per destination atom: global traffic scales as N^2.
The tiled layout reads each source once per 32 destinations: N^2/32. When the batch is large enough
that even the legacy kernel fills the GPU, *occupancy stops being the bottleneck and memory bandwidth
becomes it* — and then the 32x traffic reduction wins. Measured crossover for xylitol+epair: **~256
replicas**. This is why both kernels are kept and runtime-selectable (`setNbStripeMode(0/1)`,
harness `md.pn_use_stripe`): striped for few-system relaxation and big-PBC systems, legacy for
massively parallel screening.

### Measured speedups

Kernel level, ice64 (448 atoms, PBC 3x3x3, single system):
- real-real nonbonded pass: 842 -> 31 us (**27x**)
- SR epair pass: 126 -> 11 us (**11.6x**)

End-to-end production step latency, single xylitol replica: 42.6 -> 23.1 us/step (**1.85x**; the rest
is bonded/mover/launch overhead — see Section 6).

## 4. Thermostat: BAOA splitting (scientific correctness fix)

For a harmonic mode of frequency w integrated with timestep dt, the previous thermostat ordering
(bump-drift-noise, "BOA-shape") amplified positional variance by 1/(1 - w^2 dt^2/4): the O-H stretch
ran 33% too hot at dt=0.1 and 2.2x too hot at dt=0.15 — silently wrong temperatures for exactly the
modes we care about in hydrogen bonding. The fix is operator splitting done right ("BAOA"): half-kick,
half-drift, exact Ornstein-Uhlenbeck noise step, half-drift; the closing half-kick merges with next
step's opening one for free. Cost: one multiply-add per atom per step. Result: exact variance (1.0000)
at all w*dt in the harmonic scan, validated end-to-end at 300 K across dt and gamma.

Along the way the thermostat coefficients (c1 = exp(-gamma dt), c2 = sqrt((1-c1^2) kT)) moved from
per-thread-per-step kernel evaluation to a single host computation per run (they are constants!).
The RNG became a counter-based nested Wang hash — no memory traffic, no per-step state, statistically
clean (variance 0.9995, no systematic collisions).

## 5. Production throughput benchmark (the numbers asked for)

Protocol: `tests/tMMFF/epair/bench_md_e2e.py` — one blocking `mmff.run()` call, xylitol+epair
(pre-typed Paolo input), split PN mode, GPU preflighted, finite-force validation after every run.
CSV: `tests/tMMFF/epair/out_bench/md_e2e_results_v2.csv`.

Replica-steps per second (xylitol+epair, 37 atoms, mode `on`):

| nSys replicas | striped | legacy tiled |
|---|---|---|
| 1 | 43 300 | 23 500 |
| 64 | 2.45 M | 1.45 M |
| 256 | 5.2-5.9 M | 5.8-5.9 M |
| 1024 | 7.06 M | 10.3 M |
| 4096 | 6.84 M | 12.1 M |
| 8192 | 7.04 M | 13.3 M |

Reference points reproduced: no-epair xylitol (22 atoms, mode `off`) at 8192 replicas: 27-28 M both
kernels — consistent with the historical ~30 M quote; legacy with-dummies at 8192: 13.3 M vs the
historical ~14 M quote. The measurement chain is consistent with previous numbers.

**Endurance / realistic length**: 1 000 000 MD steps x 256 replicas (= 2.56 x 10^8 replica-steps):
- striped: 43.1 us/batch-step, 5.94 M replica-steps/s sustained, wall 43.1 s
- legacy: 43.6 us/batch-step, 5.87 M replica-steps/s sustained, wall 43.6 s

Throughput is flat over the full million steps — no degradation, no thermal or memory effects,
positions/forces finite at the end. At 256 replicas the two kernels are exactly at their crossover.

Extrapolation examples: a 4096-replica batch of xylitol+epair for 1M steps/replica takes
~10^6 steps x 338 us = 5.6 min (legacy); an 8192-replica batch ~10^6 x 615 us = 10.2 min — i.e.
~10^9 replica-steps in coffee-break time.

Figure: `tests/tMMFF/epair/out_bench/throughput_scaling_2026-12-22.png`.

## 6. What this means for workflow choice (practical guidance)

- **Single molecule or few replicas** (relaxation, scanning, ice melting in one box): striped.
  Up to 2x end-to-end on small molecules, 27x kernel-level on big PBC systems. Now the default.
- **Massive replica screening** (4096+ parallel small molecules): legacy tiled — set
  `mmff.setNbStripeMode(0)`. ~1.9x more throughput than striped at 8192 replicas.
- Crossover ~256 replicas for xylitol-size molecules; larger systems shift the crossover to larger
  replica counts (more atoms/system fill the GPU sooner). An automatic occupancy-based selector is a
  possible future refinement.
- The remaining single-system bottleneck after striping is *everything else*: bonded kernel, mover,
  launch overhead. For xylitol more than half the 23 us step is now non-nonbonded — kernel merging is
  the next big win for small systems. For the harness: python orchestration (~500 us/step) dwarfs
  everything; use the production C++ loop for anything serious.

## 7. Validation summary (all PASS)

- Force parity striped vs legacy at f32-noise level: real-real max|dF| 6e-7 eV/A (single step),
  SR epair 1.5e-5 eV/A after 5 accumulated steps (ice64 PBC)
- End-to-end production convergence identical: 120/120 steps (contract dimer), 3530/3530 at 1e-4
- Thermostat validation 294-305 K across dt/gamma; harmonic-mode scan exact after BAOA
- Regressions: convergence contract x3, UFF chunk brake, PN overwrite, pack preflight,
  harness PN Langevin, mdpars ABI
- 1M-step endurance: finite forces, flat throughput

Tests: `tests/tMMFF/epair/test_nbstripe_parity.py`, `test_sr_stripe_parity.py`,
`test_harness_pn_langevin.py`, `tests/tMMFF/test_langevin_thermostat.py`, benchmark driver
`bench_md_e2e.py` (now with stripe-mode CLI arg 7).

## 8. Not done / open

- PBC gauge dependence of the 27-image Coulomb sum (E shifts by 0.056 eV when molecules are shifted
  by a lattice vector — sum centers on raw positions, not fragments). Real defect, needs design
  decision. Note: per project decision 2026-12-22, true periodic electrostatics is out of scope —
  PBC is a better-than-vacuum approximation for a stochastic environment, so this is low priority
  science but the gauge dependence can still bite ice numbers quantitatively.
- DSF nearest-image Coulomb: rejected — rigor-vs-speed trade not worth it given the above.
- Compensation covers |x| < 16 A; larger absolute coordinates silently lose the benefit.
  The gauge fix would solve this too.
- Kernel merging (bonded+mover+nonbonded) — the next big small-system win.
- Rigid O-H bonds for larger dt — not tested.
