# Design: thermostat fix and replica-per-workgroup MD kernel (2026-12-22)

**For:** the agent implementing this. **Status:** design only, nothing here is implemented in the repo.
**Goal:** maximum throughput of *correct* thermal sampling for 1k–8k+ replicas of small molecules (tens of atoms) on one GPU. Single-system latency is a secondary goal.

| Task | What | Why | Size |
|---|---|---|---|
| **T1** | Full force kick in the thermostat, plus a configurational-temperature test | Sampling currently runs at 2T (600 K instead of 300 K) | 3 lines + test |
| **T2** | Tiled nonbonded kernels as default | Striped default halves throughput at 8192 replicas | 1 line + docs |
| **T3** | Cheap `evalLinearAnglePN` | Half of the bonded kernel, ~13 % of the step | 2 lines |
| **T4** | New kernel `mdReplica`: one workgroup = one replica, many steps per launch | 3.7× throughput in the prototype | new kernel + host mode |
| **T5** | Thermal benchmark in independent samples/s | Current benchmark measures frozen molecules | script |
| **T6** | Correct the 2026-12-22 report | Several claims do not hold | docs |

Do them in order. T1–T3 are independent of T4 and should be separate commits. **T1 blocks every thermal production run.**

All numbers were measured on the RTX 3090 with xylitol + epairs (22 real atoms + 15 dummies), no PBC, unless noted. Items marked *(untested)* are design proposals, not results.

Rules that apply throughout: follow `AGENTS.md` (fail loudly, back up before major changes, comment out instead of deleting, ask before runs over ~1 minute or ~1 GB RAM). Do not remove the tiled or striped kernels.

---

## T1. Thermostat: apply the full force kick

### Problem
The driven branch does: half-kick, half-drift, OU, half-drift. The code comment says the closing half-kick "is the NEXT step's opening half-kick". That is wrong. In BAOAB each step has **two** half-kicks:

    B(dt/2) A(dt/2) O(dt) A(dt/2) B(dt/2) | B(dt/2) A(dt/2) O(dt) ...

The closing `B` of step *n* and the opening `B` of step *n+1* use the same positions, hence the same force, so they merge into one **full** kick `B(dt)`. The present code applies only one of the two. The system therefore feels `U/2` with noise at `T`, which samples `exp(-U/(2kT))`: the configurational distribution of temperature **2T**. Velocities still show `T`, so a kinetic-temperature test cannot detect it.

### Evidence (target 300 K)

| System | Kick | T from velocities | T from positions |
|---|---|---|---|
| Harmonic springs, `updateAtomsMMFFf4` in `relax_multi.cl` and `UFF.cl`, ω·dt = 0.1–1.3 | as is | 300–301 | **600–602** |
| same | full | 299–301 | 299.5–301 |
| Xylitol, dt = 0.05 / 0.10 | as is | 301 / 301 | **606 / 601** |
| Xylitol, dt = 0.05 / 0.10 / 0.15 | full | 301 / 300 / 301 | 301 / 299 / 304 |

`finishForcesPN` was not run on springs; it contains the same formula. The xylitol rows come from the T4 prototype with either kick.

### Change

| Location | Now | Change to |
|---|---|---|
| `cpp/common_resources/cl/relax_multi.cl:1598` (`updateAtomsMMFFf4`) | `ve.xyz += fe.xyz*(dt*0.5f);` | `ve.xyz += fe.xyz*dt;` |
| `cpp/common_resources/cl/relax_multi.cl:1265` (`finishForcesPN`) | `v += fe.xyz*(md.x*0.5f);` | `v += fe.xyz*md.x;` |
| `cpp/common_resources/cl/UFF.cl:988` (`updateAtomsMMFFf4`) | `ve.xyz += fe.xyz*(dt*0.5f);` | `ve.xyz += fe.xyz*dt;` |

Leave both half-**drifts** at `dt*0.5f`. Replace the wrong comment with: *"B: full kick = closing half-kick of the previous step + opening half-kick of this one (same positions, same force)."*

### Tests
1. **New: `tests/tMMFF/test_thermostat_config_temperature.py`.** Independent harmonic springs through the real movers. The springs come from the kernels' own constraint force (`constr`, `constrK`), so no other kernel is needed. `T_conf = K<x²>/kB`. Working code is in Appendix B (runs in seconds). Cover both `updateAtomsMMFFf4` kernels **and** `finishForcesPN`. Its argument list and `MDparams` layout differ, see T4.4.
   - Pass: `|T_conf/T − 1| < 3 %` and `|T_kin/T − 1| < 3 %` for ω·dt ∈ {0.1, 0.5, 1.0, 1.3}, dt ∈ {0.1, 0.15}.
   - Run it **before** the fix as well. It must fail with ~600 K, otherwise the test is not testing anything.
2. **Molecular check** on xylitol + epairs, from the virial with forces evaluated **at the same positions**:

       T_conf = - < Σ_i (r_i - r_com)·F_i > / ((3N - 3) kB)

   N is all atoms including dummies; pi rows are excluded. The mover leaves positions one step ahead of the stored forces, so do a force-only pass (dt = 0) before reading. Pass: within 3 % of target at dt = 0.05 and 0.10.
3. Tighten `tests/tMMFF/epair/test_harness_pn_langevin.py`, which now accepts 150–500 K for a 300 K target. Use more replicas or samples rather than a wide tolerance.

### Consequence
Thermal results produced with the half-kick code (added 2026-12-22) are invalid and must be regenerated. Damped relaxation uses the other branch and is not affected.

---

## T2. Make the tiled kernels the default

At 8192 replicas, 300 K, production C++ loop: **striped 7.57 M, tiled 14.13 M replica-steps/s**. Striping only helps when the GPU is underfilled.

- `cpp/common/molecular/MolWorld_sp3_multi.h:205`: `int nbStripeMode = 0;`
- Update the matching defaults and texts: `MMFF_multi.py::setNbStripeMode(mode=1)`, the printf in `MMFFmulti_lib.cpp::setNbStripeMode`, and the `stripe=1` default in `bench_md_e2e.py`.
- Keep `setNbStripeMode(1)` available. It is right for one or a few systems, and for ice64 with 27 images it still won at 64 replicas.
- Do not add an automatic selector now. The crossover depends on atoms, images and replicas, and T4 replaces both layouts for the main use case.

---

## T3. Cheap linear-angle term

`evalLinearAnglePN` (`relax_multi.cl:144-146`) uses `length()` and a division. Together they cost half of the bonded kernel.

```c
    // was: const float s  = 0.5f * length(hr1.xyz - hr2.xyz);
    // was: const float fr = -k / (4.f*s);
    const float3 dh  = hr1.xyz - hr2.xyz;
    const float  d2  = dot(dh,dh);
    const float  id  = native_rsqrt(d2);
    const float  s   = 0.5f*d2*id;      // sin(theta/2)
    const float  fr  = -0.5f*k*id;      // = -k/(4*s)
```

Measured at 8192 replicas: bonded kernel 127 → 65 µs, max|dF| = 3e-8 eV/Å, relaxation floor unchanged (2.3e-5).

These did **not** help on top, so leave them alone: the same trick in the bond-length and cos-half-angle terms (127 → 126 µs each), the f64 literal `1e-7` in `evalAngleCosHalf` (no speed change; making it `1e-7f` is still good hygiene), scoping or removing `FP_CONTRACT OFF`, and `-cl-mad-enable`.

**Do not** build `relax_multi.cl` with `-cl-unsafe-math-optimizations` or `-cl-fast-relaxed-math`. It gives the same bonded speedup but permits the compiler to remove the compensated positions.

---

## T4. `mdReplica`: one workgroup = one replica

### T4.1 Why
Tiled production kernels at 8192 replicas (Python harness, nvec = 52), µs per batch step:

| clean | nonbonded | epair SR | bonded | mover | sum | wall |
|---|---|---|---|---|---|---|
| 20 | 92 | 143 | 126 | 83 | 465 | 517 |

No kernel dominates, and launch overhead is only ~10 %. So merging launches alone gains little. The waste is that each replica's few kB of state goes through global memory between five kernels on every step.

Instead, load one replica into `__local` memory, run `nsub` complete MD steps there, and write it back. This also gives:

- **Each pair is evaluated once.** The reaction force goes straight into local memory (T4.3).
- **Parameters are read from one shared copy**, not one per replica, so they stay in cache.
- **No recoil round trip.** `fneigh` becomes a small local array.

### T4.2 Measured

| 8192 replicas, same topology | M replica-steps/s |
|---|---|
| tiled kernels (Python harness, wall) | 15.8 |
| tiled kernels (C++ loop, 300 K, nnode = 22, not 15) | 14.1 |
| `mdReplica`, nsub = 1 / 10 / 100 (short runs) | 40 / 55 / 56 |
| `mdReplica`, sustained 100 000 steps, 300 K | **58.7** |
| same with `-cl-fast-relaxed-math` (thermal only) | **76.6** |

At nsub = 100: 1024 replicas 48.5 M, 4096 replicas 53.4 M.

Parity with production: forces 5e-7 eV/Å; positions after 200 damped steps 5e-7 Å.

Ablation at 8192 replicas (148 µs/step): without bonded 66, without the pair loop 74, without the SR part 99. **Bonded is the largest part**, so apply T3 first: with it and two similar minor changes the prototype went from 56.8 to 63.4 M in the same test.

Tried and rejected: copying the bonded parameters into `__local` made it **slower** (148 → 168 µs). Read them from shared global memory.

### T4.3 Algorithm

Constants fixed at build time: `NR` = `idum0` (real atoms), `ND` = natoms − idum0 (dummies), `NA` = natoms, `NN` = nnode, `NV` = nvecs = NA + NN.

    load P,V of this replica into __local; REQ and SR tables from the shared copy
    repeat nsub times:
        clear F[NV], FN[NN*8]
        pair loop (real-real + real-dummy)      -> F
        bonded terms, lane = node               -> F, FN
        gather recoil FN, constraints, mover, thermostat -> P, V
    write back P, V, F and the convergence summary

**Rotation instead of atomics.** Lane `i` owns real atom `i`. At iteration `t` it handles partner `j = (i+t) mod NR`. At a fixed `t` all lanes have different `j`, so `F[j] -= f` never collides.
- Real–real: only `1 <= t <= NR/2`. For even `NR`, at `t = NR/2` only lanes with `2i < NR` compute, otherwise that pair is counted twice.
- Real–dummy: every `t`, dummy index `j < ND`. Real and dummy partners write to different rows.
- The barrier between iterations is required by the OpenCL model. Always keep it. The workgroup is one 32-lane warp (`reqd_work_group_size(32,1,1)`).

**Exclusions** become two bitmasks per real atom, `(real partners, dummy partners)`, built on the host from `excl`. Because each pair is evaluated once, the exclusion table **must be symmetric**. Assert this on the host and exit loudly if not.

**Local memory** is ~6 kB per workgroup for the C++ xylitol layout (NV = 59, NN = 22).

### T4.4 Differences between the prototype and production: read before porting

The kernel in Appendix A is the tested prototype. It follows the **Python harness mover** (`finishForcesPN`). The C++ path uses `updateAtomsMMFFf4`, which differs:

| | Harness / Appendix A | C++ production |
|---|---|---|
| `MDpars` | `(dt, damp, Flimit, brake retention)` | `(dt, Flimit, damp, cf)` |
| Damped branch | `v = damp*v + dt*f`, then per-atom uphill brake | `v *= MDpars.z; v += f*dt`, **no** per-atom brake |
| Reported force | after constraints and pi projection | raw force, **before** clamp, walls and constraints |
| Convergence data | none | `cvf`: Σ\|f\|², Σ\|v\|², Σf·v and max\|f\|² |

**The C++ version must reproduce `updateAtomsMMFFf4` exactly**, in the same order: gather recoil → store raw force → `Flimit` clamp → z-wall and constraints → pi projection → metrics → move. Copy that code; do not adapt Appendix A's mover. `TDrive = (c1, c2, bDrive, seed)` is the same in both.

Noise must use the same key, `langevin_noise3(seed, step0+is, iS, iG)` with `step0 = nloop`. Then the new kernel follows the same noise sequence as the tiled path, which makes a trajectory parity test possible with the thermostat on.

### T4.5 Kernel source and build

- New file `cpp/common_resources/cl/relax_replica.cl` holding `mdReplica`.
- **Do not copy the force functions.** The prototype extracts them from the existing files by text processing. In production, share the source *(untested proposal)*:
  1. In `relax_multi.cl`, declare the `apos`, `fapos` and `fneigh` pointers of `evalMMFFf4` as `DYN_AS float4*`, and its two index lines as `BOND_IG` / `BOND_IS`. Defaults: `__global`, `get_global_id(0)`, `get_global_id(1)`. The replica build passes `__local`, `get_local_id(0)`, `0`.
  2. Wrap everything the replica build does not need in `#ifndef REPLICA_LOCAL`, in `relax_multi.cl` and `relax_nonbond_pn.cl`. Also guard the `cl_Mat3` typedef, which both files define. Needed: header, bonded helpers, `getLJQH`, compensated-position helpers, `evalMMFFf4`, `hash_wang`, `langevin_noise3`, `getRealRealD5_pn`, and all of `EpairSR.cl`.
  3. Generalize `OCL_MM::buildProgramComposed2` to N files, with the same content-hash cache.
  4. After step 1, confirm that the existing kernels give bit-identical forces.
- Energy is not needed while stepping. Do not accumulate it.
- Build in `setup_MMFFf4_ocl()`, where sizes are known, with `-DNR -DND -DNN -DNV -DNA`. Bind the SR law with the same options as `makeKernels_PN` (`sr_model` 3 or 4). Appendix A calls `getSR3_EF` directly; production should use `SR_EVAL` and support both, or exit loudly for `sr_model != 3`.

**Fast-math build:** a second, optional program for thermal runs only (`-cl-fast-relaxed-math`). Never use it for tight relaxation. This flag also lets the compiler assume no NaN/Inf, so `isfinite()` can be optimized away. In this build test the bits instead:

```c
inline bool bad_f32(float x){ return (as_uint(x)&0x7f800000u)==0x7f800000u; }
```

### T4.6 Host integration

In `OCL_MM.h`:
- `makeKernels_Replica(...)` and `setup_mdReplica(...)`, with `local = (32,1)`, `global = (32, nSystems)`.
- New buffer `exclMask`: `NR` × `uint2`, one copy for all replicas.
- Bind the existing per-replica parameter buffers. The kernel indexes them without a system offset, so it reads system 0. System 0 of `bkNeighs` has zero offset and is already correct. Do **not** use `bkNeighs_new`: its pi rows lack the `4*nnode` offset.
- Store the argument indices of `step0` and `nsub` at binding time, as `iarg_step_updateAtoms` does. **Do not hard-code them.** The prototype had an off-by-one here that silently ran 1 step instead of 100 and reported 4000 M steps/s; only the parity test exposed it.

In `MolWorld_sp3_multi.h`:
- `int replicaMode = 0;` plus `setReplicaMode()` in `MMFFmulti_lib.cpp` and `MMFF_multi.py`. Off by default until all T4.8 tests pass.
- In `run_ocl_opt`, replace the inner `for(j<nj)` loop by one launch with `nsub = nj`, then `nloop += nj; niterdone += nj;`.
- Write the convergence summary directly from the kernel into `cvfsum`, in the layout of `reduceClearCVF`: `[2*iS] = (Σff, Σvv, Σfv, ibad)` accumulated over the `nsub` steps and over all atom and pi rows, `[2*iS+1] = (max|f|² of the last step, 0, 0, 0)`. In this mode `evalVFs()` skips `task_reduceCVF` and only downloads. FIRE adaptation, brakes and NaN detection then work unchanged.
- Keep the final dt = 0 verification pass on the existing kernels. It is an independent check of the new one.
- Default `nPerVFs`: keep 10 for relaxation, because FIRE adapts per chunk. Use 100 for thermostatted runs: 10 → 100 gained 24 % for the tiled kernels at 1024 replicas, 2 % at 8192.
- Keep each launch below ~50 ms, since this GPU also drives the desktop. 100 steps × 8192 replicas takes ~15 ms.

**Supported cases.** `setReplicaMode(1)` must print the reason and exit if any of these is violated. No silent fallback:

| Condition | Reason |
|---|---|
| `idum0 <= 32`, `ndum <= idum0`, `nnode <= 32` | one lane per real atom/node, 32-bit masks |
| no PBC (`nPBC = 0`) | no image loop |
| no surface, GridFF, groups or inter-system bonds | need per-step external kernels |
| PN layout with `bExclusion2`, `iPnGpuMode == 2`, no vdW subtraction | the only physics implemented |
| parameters identical in all replicas | one shared copy; compare the packed host arrays with replica 0 (not needed if parameters are read per replica, see T4.9 rule 4) |

For the last check compare `REQs`, `srParams`, `excl`, `neighs`, `neighCell`, `MMpars`, `BLs`, `BKs`, `Ksp`, `Kpp`, and `bkNeighs` after removing the system offset. Repeat it whenever parameters are uploaded. Positions, velocities, `MDpars`, `TDrive`, constraints and walls may differ per replica.

Constraints and the z-wall are per-replica and cheap, so include them in the first version. Skip them with a kernel argument when no replica uses them.

### T4.7 Later extensions *(all untested)*
In this order, each only after a measurement shows a gain:
1. **Dummies > real atoms:** rotate modulo `M = max(NR,ND)` with both ≤ 32, and skip `j >= NR` for real–real.
2. **Up to ~64–128 real atoms:** keep the 32-lane workgroup and split atoms into blocks of 32. A diagonal block uses the half rotation above, an off-diagonal block a full rotation of 32. Every pair is still computed once without atomics. Local memory grows, so watch occupancy.
3. **GridFF surface:** sample the B-spline grid inside the kernel, in the mover loop over real atoms.
4. **Skip inactive pi rows** when `Ksp = Kpp = 0` for a node.
5. **PBC:** not a target. Ice stays on the striped/tiled kernels.

Also find out why C++ builds xylitol with `nnode = 22` (every real atom a node, nvec = 59), while the Python harness builds 15 (nvec = 52). If the seven extra nodes carry no angular or pi terms, they are wasted work in every kernel.

### T4.8 Acceptance tests
New file `tests/tMMFF/epair/test_replica_kernel.py`, in this order:

1. **Force parity**, one step at dt = 0, distorted geometry (σ = 0.05 Å): max|dF| < 5e-6 eV/Å against the tiled path, atoms **and** pi rows. Use non-identical replicas and compare all of them, to catch system-index errors.
2. **Exclusion symmetry** assertion fires on a deliberately broken table.
3. **Trajectory parity**, 200 steps, damped **and** thermostatted with the same seed: max|dx| < 1e-5 Å. Thermal trajectories are chaotic: if this fails late, also compare after 20 steps before suspecting a bug.
4. **Chunking invariance:** nsub = 1, 10 and 100 give the same positions for the same total number of thermostatted steps. This catches step-counter and argument-index errors.
5. **Convergence:** the same Fconv = 1e-4 is reached, and the dt = 0 verification by the old kernels agrees.
6. **Sampling:** T_kin and T_conf (T1, test 2) within 3 % at dt = 0.05 and 0.10, for the normal and the fast-math build.
7. **NaN:** inject a NaN position in one replica. The run must abort and name that replica, in both builds.
8. **Unsupported setups** (PBC, > 32 atoms, differing parameters) exit with a clear message.
9. **Throughput** through the C++ loop at 8192 replicas, 300 K: at least **3×** the tiled kernels measured in the same session.

If test 1 fails, stop and fix it before looking at any timing.

### T4.9 Measured design rules and inventory of earlier local-memory kernels (2026-12-22, second round)

All numbers: RTX 3090, xylitol + epairs (37 sites, 15 nodes), 8192 replicas, 300 K unless noted, kernel files of commit `9bb83b0d` (T3 included). Forces of every `mdReplica` variant agree with the tiled kernels to 2e-7 eV/Å.

#### The tiled pipeline is not DRAM-saturated
Test: same kernels, same 8192 replicas, but all of them aliased onto 256 memory slots (~3 MB, fits in L2). Arithmetic is the same, DRAM traffic is almost gone.

| ns per replica-step | clean | nonbonded | epair SR | bonded | mover | sum |
|---|---|---|---|---|---|---|
| normal | 2.5 | 12.0 | 18.5 | 7.9 | 10.2 | **51.1** |
| aliased (L2 only) | 1.3 | 10.4 | 17.5 | 4.2 | 3.1 | **36.5** |

Memory traffic costs at most ~29 %, mostly in the mover and bonded kernels. The two pair kernels (60 % of the step) hardly change. Cost per replica also keeps *falling* beyond the L2 size (69 ns at 1024 replicas, 51 at 8192, 48 at 16384); a DRAM limit would make it rise. So T4 must reduce **both** global traffic and pair work.

#### What each T4 choice is worth
M replica-steps/s at `nsub` = 1 / 10 / 100. Registers and spills are from standalone `ptxas` (CUDA 12.2, sm_86); the driver's own compiler may differ slightly.

| Variant | nsub 1 | 10 | 100 | Registers | `__local` |
|---|---|---|---|---|---|
| **base (Appendix A)** | 48.4 | 63.0 | **64.1** | 140 | 4.9 kB |
| every pair computed twice (2023 style) | 38.9 | 45.0 | 45.8 | 156 | 4.9 kB |
| one parameter copy per replica | 47.7 | 60.6 | 62.3 | 156 | 4.9 kB |
| bonded parameters kept in registers (2023 style) | 46.1 | 60.0 | 61.5 | 135 | 4.9 kB |
| velocities in registers | 47.5 | 60.5 | 63.7 | 140 | 4.1 kB |
| +3 kB unused `__local` | 47.2 | 58.1 | 57.3 | 158 | 8.0 kB |
| +7 kB unused `__local` | 34.8 | 41.9 | 42.7 | 190 | 12.1 kB |
| +19 kB unused `__local` | 22.2 | 26.8 | 27.3 | 190 | 24.3 kB |

No variant spills. Rules that follow:

1. **Rotation (each pair once) matters most: +40 %.** Keep it.
2. **`nsub` = 10 already gives 98 % of the speed.** Relaxation can keep `nPerVFs = 10`. Even `nsub` = 1 gives 75 %, so features that need another kernel between steps are still worthwhile.
3. **Local memory is the scarce resource, not registers.** 48 kB per SM allows ~9 replicas at 4.9 kB; 140 registers would allow ~14. Budget: **≤ 6 kB is safe, 8 kB costs ~10 %, 12 kB a third, 24 kB more than half.**

       bytes = 16*(3*NV + 8*NN + NR) + 8*ND

   Harness xylitol 4.9 kB; C++ xylitol (`nnode` = 22) 6.1 kB; 64 real atoms, all nodes, 32 dummies ~17 kB. So before extending to 64 atoms, shrink `FN` (it holds 8 `float4` per node, half of them pi recoils that are often zero).
4. **Sharing parameters between replicas gains only ~3 %.** If the identical-parameters check (T4.6) is a burden, read per-replica parameters instead and drop that restriction. This also allows different charges or parameters per replica. **Recommended for the first version.** `bkNeighs` then needs its system offset removed, or a shared copy.
5. Where parameters or velocities live changes little (≤ 4 %). Do not spend time there.

#### Inventory of earlier local-memory kernels
| Kernel | Status | Result |
|---|---|---|
| `evalMMFFf4_local1`, `_local2` (`relax_multi.cl`, 2023) | **Compile, registered in `OCL_MM.h`, callable** via `run_ocl_loc` / `eval_MMFFf4_ocl(itest)` | **2.1× faster** than separate kernels (below) |
| `relax_multi_local.cl`, `relax_multi_local_2.cl` (2023) | Sketches, not referenced by host code | none |
| `localMD` in `eFF.cl` | Used; one workgroup per molecule, many steps, atom-parallel gather | force errors found and fixed during porting (`8045a2a9`); no timing found |
| XPDB / XPBD cluster solvers | Used for tests | correct, no timing found |
| Tiled 3D convolution (`a41eb5f4`) | Tested | no clear speedup |
| `getNonBond_GridFF_Bspline` (`096829e1`) | Fixed | **deadlock**: some work-items returned before a barrier |
| Tile width 64/128 (OPT-2 in the performance report) | Rejected | too few workgroups to fill the GPU |

The 2023 kernels, re-measured with the same legacy LJ+Coulomb physics on the same 37 sites (niter = 100):

| | M replica-steps/s | Registers |
|---|---|---|
| separate kernels | 21.2 | |
| `evalMMFFf4_local1` (one atom per lane) | 30.8 | 183 |
| `evalMMFFf4_local2` (node + cap atom per lane) | **44.8** | 211 |

So the 2023 idea worked. What stopped it was correctness, and T4 must not repeat it:
- pi orbitals never rotate: the mover does `hp.xyz += hp.xyz*dt` instead of `vp.xyz*dt` (lines 5780 and 6137 of `relax_multi.cl` in `9bb83b0d`). The 2023 commit message (`0654d422`) already notes "pi-planes does not seem to rotate".
- `local2` writes cap atoms back to `apos[ica]` instead of `apos[icv]`, which is wrong for every replica except the first.
- forces and `cvf` were never written, so convergence fired immediately with |F| = 0.
- different physics: legacy pair law, no epairs.

Lessons for T4: compare **all** replicas, not only replica 0; include pi rows in parity; write `aforce` and `cvfsum`; and never `return` from a lane before a barrier (use flags such as `bR`).

---

## T5. A benchmark that measures sampling

The existing 1M-step run used 256 replicas with no thermostat and ended at Fmax = 3e-6, so identical molecules sat frozen at the minimum. Extend `bench_md_e2e.py`:

1. Options `T`, `gamma`, `dt`, `nPerVFs` and kernel mode, all written to the CSV.
2. Start from different geometries or equilibrate first. After 800 steps from the raw input, T_kin was still 377 K; after 2200 steps, 304 K.
3. After every thermal run report T_kin, T_conf and the spread between replicas. Fail if T_conf is off by more than 5 %.
4. Standard points: 1024, 4096 and 8192 replicas; tiled and replica mode. 100 000 steps × 8192 took 14 s with the prototype. A full 1M steps × 8192 takes ~2.3 min with it and ~10 min with the tiled kernels, so **ask the user first**.
5. **Primary metric: independent samples per second.** For a slow observable (torsion cosines, O–O distances) get the integrated autocorrelation time τ in steps, then

       samples/s = replica_steps_per_s / (2 τ)

   Use this to choose dt and gamma. With T1 fixed, dt = 0.15 kept T_conf within ~1 % for xylitol (dt = 0.05 is used in the benchmarks above), which could give up to 3× more sampling per step. Check this on other molecules before changing a default.

---

## T6. Corrections to `striped_kernels_precision_report_2026-12-22.md`

Add a dated correction section at the top; do not rewrite history.

| Report says | Correct |
|---|---|
| BAOA is exact, validated at 300 K (§4) | Only half the force is applied; configurations sample 2T. Kinetic tests cannot see it (T1). |
| Force floor dropped ~50× in production (§2) | In the C++ path 1e-4 is reached in 3530 steps **with and without** compensation; 1e-5 in 3980 vs 4560. The 1.7e-4 plateau came from a Python test with the molecule centred ~6 Å from the origin, probably the reason for the difference. Compensation is harmless; keep it. |
| Striped kernels are the default (§6) | Wrong default for many replicas (T2). |
| 1M steps × 256 replicas = realistic length (§5) | No thermostat, frozen identical replicas (T5). |
| Kernel merging is the next win (§6, §8) | At 8192 replicas launches cost only ~10 %. The gain comes from keeping the replica in local memory (T4). |

---

## Appendix A. Prototype kernel (tested)

Taken verbatim from the tested prototype. It is compiled after: the header and helper functions of `relax_multi.cl`, its compensated-position block, `evalMMFFf4` with `apos/fapos/fneigh` changed to `__local`, `get_global_id(0)` → `get_local_id(0)` and `get_global_id(1)` → `0`, `hash_wang`, `langevin_noise3`, `EpairSR.cl`, and `getRealRealD5_pn`.

Remember T4.4: the mover and the `MDparams` layout here are the **harness** ones. There are no constraints, walls or convergence metrics.

Options: `-cl-std=CL2.0 -DNR=22 -DND=15 -DNN=15 -DNV=52 -DNA=37`. Launch: `global=(32,nSys)`, `local=(32,1)`.

```c
__attribute__((reqd_work_group_size(32,1,1)))
__kernel void mdReplica( const int4 nDOFs, __global float4* apos, __global float4* avel, __global float4* aforce,
  __global const float4* REQs, __global const float4* srP, __global const uint2* exclM,
  __global int4* neighs, __global int4* neighCell, __global float4* apars, __global float4* bLs, __global float4* bKs, __global float4* Ksp, __global float4* Kpp,
  __global cl_Mat3* lvecs, __global float4* shifts, __global const int4* bk, __global const float4* MDparams, __global const float4* TDrives,
  const float alpha, const float iSRcut2, const float sEp, const int step0, const int nsub, const int bMove ){
  __local float4 P[NV]; __local float4 V[NV]; __local float4 F[NV]; __local float4 FN[NN*8];
  const int iL=get_local_id(0), iS=get_global_id(1), i0=iS*NV;
  for(int v=iL;v<NV;v+=32){ P[v]=apos[i0+v]; V[v]=avel[i0+v]; }
  const float4 md=MDparams[iS], TD=TDrives[iS]; const float dt=md.x;
  const bool bR=iL<NR; const float4 Ri=REQs[bR?iL:0]; const float wi=srP[bR?iL:0].z*sEp; const uint2 ex=exclM[bR?iL:0];
  __local float4 LR[NR]; __local float2 LS[ND];
  if(bR) LR[iL]=REQs[iL]; if(iL<ND) LS[iL]=srP[NR+iL].xy;
  const float4 GP=(float4)(0.f,alpha,0.f,0.f);
  for(int is=0; is<nsub; is++){
    for(int v=iL;v<NV;v+=32) F[v]=float4Zero;
    for(int v=iL;v<NN*8;v+=32) FN[v]=float4Zero;
    barrier(CLK_LOCAL_MEM_FENCE);
    float3 fi=float3Zero; const float3 pi=P[bR?iL:0].xyz;
    for(int t=0;t<NR;t++){            // rotation: at fixed t every lane talks to a different partner, so reaction forces need no atomics
      if(bR){
        int j=iL+t; if(j>=NR) j-=NR;
        if( (t>0) && (2*t<=NR) && !((2*t==NR)&&(2*iL>=NR)) && !((ex.x>>j)&1u) ){
          float4 q=LR[j]; q.x+=Ri.x; q.yz*=Ri.yz; q.w*=Ri.w; const float3 f=getRealRealD5_pn(P[j].xyz-pi,q,GP).xyz; fi+=f; F[j].xyz-=f; }
        if( (j<ND) && !((ex.y>>j)&1u) ){ const float3 d=P[NR+j].xyz-pi;
          if(dot(d,d)*iSRcut2<1.f){ const float2 s=LS[j]; const float3 f=getSR3_EF(d,s.y*wi,s.x,iSRcut2).xyz; fi+=f; F[NR+j].xyz-=f; } }
      }
      barrier(CLK_LOCAL_MEM_FENCE);
    }
    if(bR) F[iL].xyz+=fi;
    barrier(CLK_LOCAL_MEM_FENCE);
    evalMMFFf4(nDOFs,P,F,FN,neighs,neighCell,0,apars,bLs,bKs,Ksp,Kpp,lvecs,lvecs,shifts,1,0,true);
    barrier(CLK_LOCAL_MEM_FENCE);
    for(int v=iL;v<NV;v+=32){
      float4 pe=P[v]; float3 p=pe.xyz; const bool bPi=v>=NA; float3 f=F[v].xyz; const int4 g=bk[v];
      if(g.x>=0)f+=FN[g.x].xyz; if(g.y>=0)f+=FN[g.y].xyz; if(g.z>=0)f+=FN[g.z].xyz; if(g.w>=0)f+=FN[g.w].xyz;
      if(bPi) f-=p*dot(p,f);
      F[v]=(float4)(f,0.f); if(!bMove) continue;
      const float f2=dot(f,f); if(md.z>0.f && f2>md.z*md.z) f*=md.z/sqrt(f2);
      float3 u=V[v].xyz; if(bPi) u-=p*dot(p,u); float3 lo=bPi?float3Zero:lo_unpack(pe.w); float3 pn;
      if(TD.z>0.5f){ u+=f*dt; pn=comp_drift(p,u*(dt*.5f),&lo); u=u*TD.x+langevin_noise3(as_uint(TD.w),step0+is,iS,v)*TD.y; if(bPi)u-=p*dot(p,u); pn=comp_drift(pn,u*(dt*.5f),&lo); }
      else { u=md.y*u+dt*f; if(dot(u,f)<0.f) u*=clamp(md.w,0.f,1.f); pn=comp_drift(p,u*dt,&lo); }
      if(bPi) pn=normalize(pn);
      V[v]=(float4)(u,0.f); P[v]=(float4)(pn,bPi?0.f:lo_pack(lo));
    }
    barrier(CLK_LOCAL_MEM_FENCE);
  }
  for(int v=iL;v<NV;v+=32){ apos[i0+v]=P[v]; avel[i0+v]=V[v]; aforce[i0+v]=F[v]; }
}
```

Exclusion masks on the host, for each real atom `i`: bit `j` of `.x` is set if real atom `j` is in `excl[i]`; bit `j` of `.y` is set if dummy `NR+j` is.

## Appendix B. Configurational-temperature test on harmonic springs (tested for the two `updateAtomsMMFFf4` kernels)

As run, the script patches the kernels to compare both kicks. For the repo test, remove `fix()`, add the assertions from T1, resolve the path relative to the test file, and add `finishForcesPN`.

```python
# production mover kernels driving independent harmonic springs (constraint force inside the kernel): exact <x^2>=kT/K, <v^2>=kT
import pyopencl as cl, numpy as np, sys, time
R='/home/prokop/git/FireCore/cpp/common_resources/cl/'
ctx=cl.Context([cl.get_platforms()[0].get_devices(cl.device_type.GPU)[0]]); q=cl.CommandQueue(ctx)
kB=8.617333262145e-5; T=300.; kT=kB*T; mf=cl.mem_flags
def test(src,uff,label,gam=0.1):
    prg=cl.Program(ctx,src).build('-I%s -cl-std=CL2.0 -DDBG_UFF=0'%R); K=cl.Kernel(prg,'updateAtomsMMFFf4')
    na,ns=64,256; N=na*ns; B=lambda a:cl.Buffer(ctx,mf.READ_WRITE|mf.COPY_HOST_PTR,hostbuf=a)
    for dt in (0.1,0.15):
        w=np.array([0.1,0.5,1.0,1.3]); Ks=(w/dt)**2; k=np.tile(np.repeat(Ks,na//4),ns).astype('f4')
        z4=lambda n:np.zeros((n,4),'f4')
        pos=z4(N); vel=z4(N); con=z4(N); con[:,3]=1; cK=np.repeat(k[:,None],4,1).copy()
        c1=np.exp(-gam*dt); TD=np.tile(np.array([c1,np.sqrt((1-c1*c1)*kT),1,1.234],'f4'),(ns,1)); MD=np.tile(np.array([dt,1e6,1,0],'f4'),(ns,1))
        ap,av,af,cv,fn=B(pos),B(vel),B(z4(N)),B(z4(N)),B(z4(16)); bk=B(np.full((N,4),-1,'i4'))
        a=[np.array([na,0,0,0],'i4'),ap,av,af,cv]+([] if uff else [fn,bk])+[B(con),B(cK),B(MD),B(TD)]
        if not uff: a+=[B(np.zeros((ns,12),'f4')),B(np.zeros((ns*4),'i4')),B(z4(ns*4))]
        a+=[np.int32(0)]; K.set_args(*a); ist=len(a)-1
        zero=np.zeros((N,4),'f4'); x2=0;v2=0;n=0; nstep=6000
        for s in range(nstep):
            K.set_arg(ist,np.int32(s)); cl.enqueue_fill_buffer(q,af,np.float32(0),0,N*16); cl.enqueue_nd_range_kernel(q,K,(na,ns),None)
            if s>=2000 and s%40==0:
                cl.enqueue_copy(q,pos,ap); cl.enqueue_copy(q,vel,av); x2=x2+(pos[:,:3]**2).reshape(ns,4,-1).mean((0,2)); v2=v2+(vel[:,:3]**2).reshape(ns,4,-1).mean((0,2)); n+=1
        print(label,'dt',dt,'w*dt',w,' T_conf',np.round(x2/n*Ks/kB,1),' T_kin',np.round(v2/n/kB,1),flush=True)
rm=open(R+'relax_multi.cl').read(); uf=open(R+'UFF.cl').read()
def fix(s):
    n=s.count('ve.xyz += fe.xyz*(dt*0.5f);'); assert n==1,n
    return s.replace('ve.xyz += fe.xyz*(dt*0.5f);','ve.xyz += fe.xyz*dt;')
t=time.time()
test(rm,0,'MMFF as-is'); test(uf,1,'UFF  as-is'); test(fix(rm),0,'MMFF full-kick'); test(fix(uf),1,'UFF  full-kick'); print('wall',time.time()-t)
```
