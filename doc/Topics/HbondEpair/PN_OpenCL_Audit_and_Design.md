# PN H-Bond OpenCL Audit & Optimization Design Document

**Date:** 2026-12-19  
**Audited state:** `HEAD = 17e589a9` + uncommitted working tree (P1 + P2 + P3 + reverted P4 + P6)  
**Target hardware:** NVIDIA GeForce RTX 3090 (Ampere `sm_86`, 82 SMs, 65,536 regs/SM, max 48 warps/SM, max 16 blocks/SM, 32-thread warps)  
**Scope:** Forensic correctness audit, scientific rigor check, OpenCL `.cl` kernel performance analysis (`ptxas -v` verified), critique of the previous agent's work, and prioritized optimization design. **Read-only audit — no code changes applied.**

---

## 1. Executive Summary

The previous agent's performance work (P1, P2, P3, P6, and the honest revert of P4) delivered real wins on GPU `cvf` traffic (P1) and exclusion-cursor caching (P3), and introduced good regression tests (`test_pn_overwrite_nan.py`, `test_uff_clear_redundancy.py`). However, a close inspection of the OpenCL kernels, C++ dispatch code, and actual `ptxas` register/stack output reveals:

1. **Seven concrete bugs / scientific-rigor issues** — including a **P2 data-corruption bug** on UFF GridFF+PN fallback, the **exact 1-line root cause of the open 4.02 eV HCONH2 MMFF GPU pi-energy bug**, a **signed 32-bit overflow bug** in PBC exclusion keys for `npbc >= 128`, an **ungated `printf`** bloating `UFF.cl::updateAtomsMMFFf4` to 58 registers and a 120-byte stack frame, and an **incomplete P1** in `run_uff_ocl` that still downloads the full `aforces` buffer and stalls the GPU twice per chunk.
2. **A flawed structural diagnosis from P4/P6:** The previous agent concluded *"the kernels are dominated by pair traversal, not per-pair arithmetic"* and recommended stopping optimization. That conclusion is an artifact of **three unaddressed GPU bottlenecks** that were never inspected:
   - **33% hard occupancy ceiling:** Every PN/MMFF/UFF kernel launches with `local = (32, 1)` (1 warp/block). On Ampere (`sm_86`, max 16 blocks/SM, max 48 warps/SM), this hard-caps SM occupancy at **16/48 = 33.3%** regardless of registers or shared memory.
   - **57% wasted workgroups in `getNonBondReal_ex2`:** On `waterbox_4x4x4` (`192` real, `256` dummy, `natoms=448`), 8 of 14 workgroups are pure-dummy workgroups that still execute the entire real-atom tile-load + 12-barrier loop just to write `0.0f`.
   - **Inverted filter order in `addEpairPN_ex2`:** The P6 distance pre-filter was placed *after* the exclusion `while`-loop, `LSR[jl]` load, `bRealSpan` selects, `A/B` mixing, and `if(bPBC)` branch — so even at `SRcut=1.5` (99% rejection), every rejected pair still paid all of that work.
   - **`ptxas` register cliff explains P4 & revives P5:** `getNonBondPN_ex2` uses **63 registers** (literally 1 register below Ampere's 64-register cliff), `addEpairPN_ex2` uses **53 registers** vs **36 registers** for non-PBC `addEpairPN_direct_ex2`. Adding P4's dynamic bounds pushed past 64 regs; compiling `-DPN_NO_PBC` (P5) drops register count into the ≤40-register (100% occupancy) tier once `local > 32`.

---

## 2. Measured `ptxas` Resource Profile (`sm_86`, RTX 3090)

Compiled directly from the current working tree with `-cl-std=CL2.0 -cl-nv-verbose` (`-DSR_EVAL=getSR3_EF -DSR_MIX_SR3` for PN, `-DDBG_UFF=0` for `UFF.cl`):

| Kernel | Source | Regs/thread | Stack frame | Spills | Shared mem | Launch `local` | Max warps/SM (reg limit) | Actual warps/SM (`local` limit!) |
|---|---|---:|---:|---:|---:|---|---:|---:|
| `getNonBondPN_ex2` | `relax_nonbond_pn.cl` | **63** | 0 B | 0 B | 1040 B | `(32,1)` | 32 (66.7%) | **16 (33.3%)** |
| `getNonBondReal_ex2` | `relax_nonbond_pn.cl` | **55** | 0 B | 0 B | 1040 B | `(32,1)` | 32 (66.7%) | **16 (33.3%)** |
| `addEpairPN_ex2` | `relax_epair.cl` | **53** | 0 B | 0 B | 1040 B | `(32,1)` | 32 (66.7%) | **16 (33.3%)** |
| `addEpairPN_direct_ex2` *(no PBC)* | `relax_epair.cl` | **36** | 0 B | 0 B | 0 B | `(32,1)` | **48 (100%)** | **16 (33.3%)** |
| `evalBondsAndHNeigh_UFF` | `UFF.cl` | 39 | **48 B** | 0 B | 0 B | `(32,1)` | 48 (100%) | **16 (33.3%)** |
| `evalAngles_UFF` | `UFF.cl` | 42 | 0 B | 0 B | 0 B | `(32,1)` | 48 (100%) | **16 (33.3%)** |
| `evalDihedrals_UFF` | `UFF.cl` | 44 | 0 B | 0 B | 0 B | `(32,1)` | 32 (66.7%) | **16 (33.3%)** |
| `evalInversions_UFF` | `UFF.cl` | 35 | 0 B | 0 B | 0 B | `(32,1)` | 48 (100%) | **16 (33.3%)** |
| `assembleForces_UFF` | `UFF.cl` | 30 | 0 B | 0 B | 0 B | `(32,1)` | 48 (100%) | **16 (33.3%)** |
| `updateAtomsMMFFf4` | `UFF.cl` | **58** | **120 B** | 0 B | 0 B | `(32,1)` | 32 (66.7%) | **16 (33.3%)** |
| `reduceClearCVF` | `UFF.cl` | 32 | 0 B | 0 B | 2576 B | `(128,1)` | 48 (100%) | 48 (but 3/4 warps idle for `nvec<64`) |
| `applyBrakes` | `UFF.cl` | 8 | 0 B | 0 B | 0 B | `(32,1)` | 48 (100%) | **16 (33.3%)** |

**Key takeaway from the table:** Every production kernel is **block-count capped at 33.3% occupancy** by `local=(32,1)`, while `getNonBondPN_ex2` is sitting at 63/64 registers (explaining P4's cliff), and `UFF.cl` has two unnecessary local-memory stack frames (120 B in `updateAtomsMMFFf4`, 48 B in `evalBondsAndHNeigh_UFF`).

---

## 3. Straight-Away Bugs & Scientific Rigor Issues

### BUG-1 (HIGH) — P2 `bNbOverwrite` skips `clear_fapos` before additive GridFF kernels in `eval_UFF_ocl`
- **Where:** `cpp/common/molecular/MolWorld_sp3_multi.h:1544-1550` (`eval_UFF_ocl`) and `MolWorld_sp3_multi.h:2271-2276` (`run_uff_ocl`).
- **Mechanism:**
  ```cpp
  const bool bNbOverwrite = bNonBonded && (ffu.sr_model!=0);
  if(!bNbOverwrite && uff_ocl->task_clear_fapos){ uff_ocl->task_clear_fapos->enque(); }
  if(bNonBonded){
      if(bGridFF && bSurfAtoms){
          // launches task_NBFF_Grid_Bspline(_ex2) which uses `forces[iaa] += fe;`!
  ```
  1. `eval_UFF_ocl()` does **not** call `validatePNActiveForEval()` (only `run_uff_ocl()` does).
  2. When `bGridFF && bSurfAtoms` and `ffu.sr_model!=0`, `bNbOverwrite` is `true`, skipping `clear_fapos`, and then the `if(bGridFF && bSurfAtoms)` branch runs `getNonBond_GridFF_Bspline(_ex2)` (`UFF.cl:1800, 1993`), which **accumulates** (`forces[iaa] += fe;`) onto stale/uninitialized forces.
- **Required fix:** Call `validatePNActiveForEval()` in `eval_UFF_ocl()` when `ffu.sr_model!=0`, AND change the predicate in both `eval_UFF_ocl` and `run_uff_ocl` to:
  `const bool bNbOverwrite = bNonBonded && !(bGridFF && bSurfAtoms) && (ffu.sr_model!=0);`.

### BUG-2 (HIGH — Scientific Rigor) — Root cause of the open 4.02 eV MMFF GPU pi-energy mismatch
- **Where:** `cpp/common_resources/cl/relax_multi.cl:163` (`evalPiAling`) vs `cpp/common/math/Forces.h:290` (CPU `evalPiAling`).
- **Mechanism:**
  - CPU (`Forces.h:290`): `double E = K*(1-c);` (zero energy at parallel alignment `c = 1`).
  - GPU (`relax_multi.cl:163`): `float E = -K*c;` (missing `+K` offset → `-K` at parallel alignment!).
  - On `HCONH2`, the two conjugated pi-pi bonds (`O=C` and `C-N`) have `sum(Kpp) ≈ 4.02 eV`, producing the exact `-4.02 eV` GPU energy shift recorded in `HBond_Correction.check.md:1155-1164` while forces remain identical to `1e-6`!
  - Note: the previous agent saw disabling `doPiPiI` did not change the gap because `evalMMFFf4` in `relax_multi.cl` ignores the `doPiPiI` switch (and `doBonds`/`doAngles`/`doPiSigma`) — another silent CPU/GPU behavioral divergence.
- **Required fix:** Change `relax_multi.cl:163` to `float E = K*(1.0f - c);` and verify `HCONH2` CPU-vs-GPU bonded energy parity.

### BUG-3 (HIGH) — Signed 32-bit overflow in PBC exclusion key comparison (`npbc >= 128`)
- **Where:** `cpp/common_resources/cl/relax_nonbond_pn.cl:118-119, 290-291` and `cpp/common_resources/cl/relax_epair.cl:135-136`.
- **Mechanism:**
  ```c
  const int jac = ((ipbc+1)<<24)|ja;
  while((jex!=-1) && ((jex&0xFFFFFF)==ja) && (jex<jac)){ ... }
  ```
  `jac` and `jex` are **signed 32-bit `int`**. Whenever `npbc >= 128` (e.g., `nPBC = (3,2,2)` → `7*5*5 = 175` images, or `(2,2,3)`), `ipbc + 1 >= 128` sets bit 31, making `jac` negative. Signed `jex < jac` then evaluates false/inverted, causing excluded 1-2/1-3 pairs in high images to be evaluated as unexcluded close contacts (catastrophic repulsion/NaN), and at `ipbc + 1 >= 256` it wraps to `0`.
- **Required fix:** Use `uint` for packed key comparisons (`(uint)jex < (uint)jac` while `jex != -1`) and enforce a fail-loud host check `npbc <= 254` (previously undocumented/unchecked on GPU path; `relax_epair.cl:5` also carries a stale comment about single-image exclusions).

### BUG-4 (MEDIUM) — Ungated `printf` inside `UFF.cl::updateAtomsMMFFf4`
- **Where:** `cpp/common_resources/cl/UFF.cl:961`.
- **Mechanism:** `if(iS==0){printf("GPU::constr[...] ...");}` is not guarded by `#if DBG_UFF`.
- **Impact:** Confirmed by `ptxas -v`: forces a **120-byte stack frame** and **58 registers** on a trivial leapfrog integrator (compared to ~18–22 regs without `printf`), and floods stdout on every MD step whenever any constraint is active on replica 0.
- **Required fix:** Guard with `#if DBG_UFF > 1` (or remove).

### BUG-5 (MEDIUM) — Force-clamp `+Inf` overflow silently zeroes force in `relax_multi.cl`
- **Where:** `cpp/common_resources/cl/relax_multi.cl:1318-1321`.
- **Mechanism:**
  ```c
  float fr2 = dot(fe.xyz,fe.xyz);
  if( fr2 > (Flimit*Flimit) ){ fe.xyz *= (Flimit/sqrt(fr2)); }
  ```
  Unlike `UFF.cl:941` (`if( isfinite(fr2) && (fr2 > (Flimit*Flimit)) )`), `relax_multi.cl` does not check `isfinite(fr2)`. If a finite force exceeds `~1.8e19 eV/Å`, `fr2` overflows to `+Inf`, `Flimit/sqrt(+Inf)` evaluates to `0.0f`, and `fe.xyz` is **silently zeroed** instead of propagating as nonfinite or clamping safely — violating the fail-loud contract.
- **Required fix:** Match `UFF.cl:941`: `if( isfinite(fr2) && (fr2 > (Flimit*Flimit)) )` (or normalize safely when `fe` is finite).

### BUG-6 (MEDIUM) — Pre-existing broken legacy branches & switch edge cases
- `UFF.cl:452-468` (`evalAngles_UFF`, legacy `bSubtractAngleNonBond != 0`): `hneigh` already includes `pbc_shifts` from `evalBondsAndHNeigh_UFF`, so `dp_ik = (qij.xyz/qij.w) - (qkj.xyz/qkj.w)` already contains the PBC shift — lines 466-468 add `(shift_jk - shift_ji)` a **second time**.
- `UFF.cl:633-639` (`evalDihedrals_UFF`, legacy `SubNBTorsionFactor > 1e-6f`): PBC shift lookup is unfinished (`// lookup logic omitted for brevity`).
- `OCL_UFF.h:779-780`: if `setSwitchesUFF` sets `bUFF_inversions=true` (or `bUFF_dihedrals=true`) on a molecule with `nInversions==0`, `eval()` enqueues a kernel with `global.x == 0` → `CL_INVALID_GLOBAL_WORK_SIZE`. Should gate `if (bUFF_inversions && nInversions > 0)`.
- `UFF.h:1815` (`UFF::run_omp` CPU): does not check `if(bNonBonded)` before evaluating nonbonded forces (serial `UFF::run` does).

### BUG-7 (LOW) — P3 exclusion cursor fails to terminate on full 16-entry rows
- **Where:** `cpp/common_resources/cl/relax_nonbond_pn.cl:109, 280`.
- **Mechanism:** `if(iex<iex_end){ iex++; jex=excl[iex]; }else{ break; }` leaves `jex` at the last valid entry instead of setting `jex = -1` (unlike line 120 and `relax_epair.cl:114`). For any atom with 16 exclusions, every subsequent `ja` re-enters the `while(jex!=-1)` loop uselessly.
- **Required fix:** `else { jex = -1; break; }`.

---

## 4. Critique: What We Would Do Differently

### 4.1 P1 (`reduceClearCVF` & `applyBrakes`) — Left Half the Synchronization Overhead Behind in UFF
The previous agent rightly moved `cvf` reduction to GPU, cutting PCIe volume by ~74–118×. **However:**
1. **`run_uff_ocl` (`MolWorld_sp3_multi.h:2297-2323`) STILL does a full `aforces` download + a second `finishRaw()` stall EVERY 10 steps!**
   - Line 2298: `uff_ocl->download(ibuff_fapos, aforces); uff_ocl->finishRaw();` (downloads `nSystems * nAtoms * 16` bytes and drains the GPU pipeline) solely to compute `F2max` and check NaNs on CPU.
   - Line 2317: launches 1 lonely `updateAtoms` kernel.
   - Line 2321-2323: launches `reduceClearCVF`, downloads `cvfSum`, and executes a **second** `finishRaw()` pipeline drain in the same chunk step!
   - **What we would do differently:** Reduce `F2max` (and raw-force nonfinite detection) **inside `reduceClearCVF`** (either by reading `fapos` in the same reduction pass or storing `raw_f2` in the unused `cvf.w` lane inside `updateAtomsMMFFf4`). That collapses **2 GPU pipeline drains + 1 full `aforces` PCIe download** into **1 single 4 KB download** per chunk.
2. **Eliminate the `applyBrakes` kernel launch and CPU `cvfs` zero-upload:**
   - `run_uff_ocl` lines 2260-2263 still zero `cvfs` on CPU and upload `nAtomsTot * 16` bytes at every call entry. Use `clEnqueueFillBuffer` (or zero in `reduceClearCVF`).
   - Instead of uploading `brakeMask` + launching `applyBrakes`, pass a 1-bit brake flag into `MDpars` (e.g., negative `MDpars.z` or bit/sign on `MDpars.w`, or a `brakeMask` consumed once by `updateAtomsMMFFf4` on step 0 of the next chunk) — saving a kernel launch and an `avel` global memory pass whenever any replica brakes.
3. **Fix `reduceClearCVF` workgroup geometry (`CVF_REDUCE_WG = 128`):**
   - For xylitol (`nvec = 37–59`) and H2O (`nvec = 7`), 128 threads means **3 of 4 warps sit completely idle** in the loop yet still execute **7 `barrier(CLK_LOCAL_MEM_FENCE)`** calls (the final 5 strides `16, 8, 4, 2, 1` are inside a single warp!).
   - **What we would do differently:** Use `WG = 32` for `nvec <= 64` (single warp, minimal local memory, zero cross-warp overhead) and `WG = 128` only for larger systems, with warp-level unrolled reduction for the last 32 lanes.

### 4.2 P4 (Class Specialization) — Wrong Kernel Targeted; Massive Free Win Missed in Split Mode
- The agent tried adding dynamic per-lane bounds to `getNonBondPN_ex2` (which was already at **63/64 registers**) and saw a 15.7% PBC regression.
- **What they missed:** The production default is **split mode** (`getNonBondReal_ex2` + `addEpairPN_ex2`), and `getNonBondReal_ex2` currently launches over `roundUp(natoms, 32)` instead of `roundUp(idum0, 32)`!
  - On `waterbox_4x4x4` (`idum0=192, ndum=256, natoms=448`), **8 of 14 workgroups (57%)** have `iG >= idum0` on every single lane — yet they execute the **entire real-atom tile-loading loop and all 12 barriers** just to write `aforce[iav] = float4Zero`!
  - Simply having `addEpairPN_ex2` **overwrite** (`=`) for dummy rows (`!bRealSpan`) and accumulate (`+=`) for real rows (`bRealSpan`) allows `getNonBondReal_ex2` to launch ONLY `roundUp(idum0, nloc)` workgroups — eliminating 57% of workgroups on waterbox (40% on xylitol) with **zero register increase** and **100% bitwise-identical results**!

### 4.3 P6 (SR Pre-Filter) — Placed in the Wrong Spot, Leading to a False Structural Conclusion
- The agent put `if(dot(dp0,dp0)*iSRcut2 < 1.0f)` at line 155 of `relax_epair.cl` — **after** `while(jex...)`, `LSR[jl]`, `bRealSpan ? ...`, `A = sEpairs*e1*wreal`, `B = e0`, and `if(bPBC)`!
- Because every rejected pair still paid for exclusion cursor checks, shared memory `LSR` loads, and parameter mixing, setting `SRcut=1.5` (99% rejection) only saved 12.2%, leading to the incorrect conclusion that arithmetic/filtering can't help and only P7 neighbor lists remain.
- **What we would do differently:** Check `dot(dp0, dp0) < SRcut2` **immediately after loading `LATOMS[jl]`** — skipping `while(jex...)`, `LSR[jl]`, and `A/B` mixing completely for the ~95% of out-of-cutoff pairs! Because surviving `ja` indices are still strictly increasing, P3's monotonic cursor invariant remains **100% intact**.

### 4.4 Benchmarking Rigor
- The interleaved A/B harness (`/tmp/pn_ab_bench.py`) was a great idea (and should be moved into `tests/tMMFF/epair/` before `/tmp` is wiped!).
- However, future optimization decisions MUST pair timing with:
  1. **`ptxas -v` register/stack/spill audit** (explains cliffs instead of guessing),
  2. **Reversed A/B + B/A order** (eliminates the ~2% slot-ordering bias),
  3. **Workload stratification:** separate benchmarks for **(a) small-molecule multi-replica scans** (`xylitol` 37 atoms × 256–5000 replicas, non-PBC) and **(b) large periodic/dense systems** (`waterbox_4x4x4` 448 atoms × 16 replicas, isolated & PBC). Optimizations behave completely differently in these two regimes.

---

## 5. Remaining OpenCL Optimization Roadmap (Prioritized)

### Tier 1 — High ROI, Low Risk (Direct OpenCL Kernel & Launch Fixes)

| ID | Optimization | Target Kernel(s) | Why It Matters (Hardware Basis) | Expected Impact | Risk / Parity |
|---|---|---|---|---|---|
| **OPT-1** | **Eliminate dummy workgroups in `getNonBondReal_ex2`** | `relax_nonbond_pn.cl`, `relax_epair.cl`, `OCL_UFF.h`, `OCL_MM.h` | Launch `getNonBondReal_ex2` over `roundUp(idum0, nloc)` only; have `addEpairPN_ex2` overwrite (`=`) for `!bRealSpan` (dummies) and `+=` for `bRealSpan` (reals). Removes 57% of workgroups on waterbox (40% on xylitol) that currently load all real tiles and hit all barriers just to write zero. | **1.4×–2.0× faster** `getNonBondReal_ex2` | Very low; **bitwise identical** |
| **OPT-2** | **Break the `local=(32,1)` 33% occupancy ceiling** | All PN, UFF, MMFF kernels | `local=(32,1)` = 1 warp/block → hard-capped at 16 blocks/SM = **33.3% occupancy** on Ampere. Use **`local=(64,1)` or `(128,1)`** when `natoms >= 64` (2–4× fewer tiles/barriers, 2–4× less global `apos`/`REQs`/`srParams` bandwidth, 66.7%–100% occupancy). For small molecules (`natoms < 64`, `nSys >= 64`), use **`local=(32, 4)`** (4 replicas per workgroup, 4 warps/block → 100% occupancy, 4 KB smem). | **1.3×–2.0× faster** nonbond kernels across both regimes | Low; requires matching `PN_TILE_WIDTH` or 2D local array `[4][32]` |
| **OPT-3** | **Move `dot(dp,dp) < SRcut2` FIRST in `addEpairPN_ex2`** | `relax_epair.cl` | Pass `SRcut2` directly; test `dot(dp0,dp0) < SRcut2` right after `LATOMS[jl]` — BEFORE `while(jex...)`, `LSR[jl]`, and `A/B` mixing (and per-image under PBC before advancing `jex`). Eliminates >90% of `LSR` loads, mixing, and cursor branches on waterbox. Monotonicity of `ja` preserved! | **1.3×–2.0× faster** `addEpairPN_ex2` on medium/large systems | Very low; bitwise identical to current P6 |
| **OPT-4** | **Compile-time `-DPN_NO_PBC` specialization (P5 revisited)** | `relax_nonbond_pn.cl`, `relax_epair.cl` | `ptxas -v` shows `lvec` + `shift0/a/b` + `nxim/nyim/nzim` + 3D PBC nest cost **17–23 live registers** (`53→36` regs in `addEpairPN`, `63→~42` in `getNonBondPN`). Unlocks the **48 warps/SM (100% occupancy)** tier **when paired with OPT-2 (`local > 32`)**. Also removes `if(bPBC)` from the inner `jl` loop. | **1.15×–1.4×** on non-PBC scans (when paired with OPT-2) | Low; same shared source via `#ifdef PN_NO_PBC` |
| **OPT-5** | **Eliminate redundant SFU `sqrt`/`div` in `getRealRealD5_pn` and `getSR3_EF`** | `relax_nonbond_pn.cl`, `EpairSR.cl` | `getRealRealD5_pn` currently executes **2 `sqrt` + 2 IEEE `div`** (`sqrt(r2)`, `1/(r2+Rdamp2)`, `sqrt(ir2d)`, `/r`). With `ir = rsqrt(r2); r = r2*ir;`, when `Rdamp==0` (production!) Coulomb uses `ir` and `ir*ir` directly (**1 `rsqrt`, 0 `div`, 1 `exp`**); for `Rdamp>0`, 2 `rsqrt` and 0 `div`. In `getSR3_EF`, pass `r2` and loop-invariant `irc = 1/SRcut`, drop dead `u<=233.0f` (float32 `exp` underflows at `89`), reduce 5 IEEE divisions to 2 reciprocals (`1/(1+v2)` and `1/R0`). | **1.15×–1.3×** on `getNonBondReal_ex2` & in-cutoff SR3 | Low; shifts ~1–2 ULP (`~1e-7`), verify `<1e-6` vs float64 oracle |
| **OPT-6** | **Remove stack frames in `UFF.cl`** | `UFF.cl` | Guard/remove `printf` in `updateAtomsMMFFf4:961` (**120 B stack, 58→~20 regs**). Replace `(int*)&ng` pointer casting in `evalBondsAndHNeigh_UFF:214-216` with `#pragma unroll` / vector components (**48 B stack → 0 B**). | Cleaner, faster UFF bonded/mover kernels | Trivial; bitwise identical |

### Tier 2 — High ROI, Moderate Scope (End-to-End Pipeline & Kernel Fusion)

| ID | Optimization | Target | Why It Matters | Expected Impact | Risk / Effort |
|---|---|---|---|---|---|
| **OPT-7** | **Fold `F2max` + nonfinite check into `reduceClearCVF` & eliminate `applyBrakes` launch** | `UFF.cl`, `relax_multi.cl`, `MolWorld_sp3_multi.h` | Removes the remaining **full `aforces` PCIe download** and **2nd `finishRaw()` stall** every 10 steps in `run_uff_ocl`. Uses `clEnqueueFillBuffer` for initial `cvf` clear. Consumes brake mask inside `updateAtomsMMFFf4` on step 0 of the next chunk. | **1.15×–1.3×** UFF e2e speedup on xylitol | Low-Medium |
| **OPT-8** | **Fuse `assembleForces_UFF` into `updateAtomsMMFFf4`** | `UFF.cl`, `OCL_UFF.h`, `MolWorld_sp3_multi.h` | Both run on the exact same `(natoms, nSystems)` grid back-to-back. Mirrors MMFF's `updateAtomsMMFFf4` (which already gathers `fneigh` recoil before integrating). Saves 1 kernel launch + 1 global `fapos` read/write per step (keep `dt=0` early-exit after storing raw assembled force for force-only eval). | **~10–15%** UFF e2e speedup on small molecules | Low-Medium |
| **OPT-9** | **Single-workgroup local-memory fused MD chunk kernel for small molecules (`natoms <= 64–128`)** | New specialized kernel (patterned on `relax_multi.cl::evalMMFFf4_local2`) | **Biggest win for xylitol / nucleobase / dimer scan workloads.** Currently UFF runs **7–8 kernels/step** (MMFF: **4 kernels/step**), writing `apos`/`fapos`/`hneigh`/`fint` to global DRAM 70–80 times per 10-step chunk. For `natoms <= 64`, `apos` + `REQs` + `srParams` + `fapos` + `avel` = **< 5 KB** — fits completely in `__local` SRAM! Running all 10 steps of a chunk inside a single workgroup eliminates ~70 kernel launches and ~70 global memory round-trips per chunk. | **2×–4× e2e speedup** on xylitol / small-molecule scans (`68 µs → ~15–20 µs/step`) | Medium-High (dedicated campaign; keep modular kernels as reference) |
| **OPT-10** | **Tune `reduceClearCVF` workgroup size** | `UFF.cl`, `relax_multi.cl`, `OCL_UFF.h`, `OCL_MM.h` | Use `WG=32` (1 warp) for `nvec <= 64` (eliminates 3 idle warps and cross-warp barriers). | Small clean win (~1–3 µs/chunk) | Very low |

### Tier 3 — Large Periodic / Dense Systems (`natoms >= 256`, Waterboxes, Crystals)

| ID | Optimization | Target | Why It Matters | Expected Impact | Risk / Effort |
|---|---|---|---|---|---|
| **OPT-11** | **PBC minimum-image culling for SR3 (`L > 2*SRcut`)** | `relax_epair.cl`, `relax_nonbond_pn.cl` | Under `nPBC=(1,1,1)` (27 images), `SR3` is strictly zero beyond `4 Å`. For any cell with perpendicular width `> 2*SRcut` (`8 Å`), at most **1 image** per pair can be inside `SRcut`. Computing the nearest image `(ix, iy, iz)` via `ilvec` (clamped to `[-nPBC, +nPBC]`) replaces 27 iterations with 1 — **exact** for the finite-image Hamiltonian! (Fall back to full image loop only if cell height `< 2*SRcut`.) | **Up to 10×–20× faster** periodic SR3 | Medium; exact when cell width `> 2*SRcut` (check host-side per system) |
| **OPT-12** | **Tile bounding-box rejection for SR3 (lightweight precursor to P7)** | `relax_epair.cl` | Compute per-tile `(bmin, bmax)` in `__local` memory during tile staging (6 floats/tile, 1 warp reduction). Before entering `for(jl=0..nL)`, if `dist2(posi, tile_bbox) >= SRcut2`, skip the entire 32/64-atom tile in 1 branch! Requires no host neighbor-list infrastructure, preserves P3's monotonic `ja` cursor, and is 100% exact. Most effective when atoms are spatially ordered (e.g., per-molecule ordering in waterboxes). | **2×–5× faster** `addEpairPN_ex2` on `waterbox_4x4x4` / `8x8x8` | Medium; 100% exact |
| **OPT-13** | **Full P7 tile-pair neighbor list for SR3** | Host + `relax_epair.cl` | Only justified if `natoms >= 500–2000` dense systems become a primary production target and OPT-12 leaves significant tile-staging overhead. | Scales `O(N)` instead of `O(N^2)` for SR3 | High (multi-session; must handle cursor resets) |

---

## 6. Recommended Execution Order

1. **Correctness cleanup first (small, surgical commit):**
   - Fix **BUG-1** (`bNbOverwrite` + `validatePNActiveForEval()` in `eval_UFF_ocl`), **BUG-2** (`evalPiAling` `K*(1-c)` in `relax_multi.cl` — closes the open 4.02 eV HCONH2 issue), **BUG-3** (`uint` PBC exclusion key comparison + host `npbc <= 254` guard), **BUG-4** (remove ungated `printf` in `UFF.cl:961`), **BUG-5** (`isfinite(fr2)` in `relax_multi.cl:1320`), **BUG-6** (`nInversions>0` launch guard), and **BUG-7** (`jex=-1` tail termination).
   - Move `/tmp/pn_ab_bench.py` into `tests/tMMFF/epair/` before `/tmp` is lost, and add reversed-order (A/B + B/A) runs + `ptxas -v` reporting.
2. **Low-risk OpenCL kernel sprint (OPT-1 through OPT-6):**
   - Apply one change at a time, checking `ptxas -v` registers/spills, interleaved A/B device-event timings (both `xylitol × 256/5000` and `waterbox_4x4x4 × 16` isolated & PBC), and the full oracle/NaN/momentum validation suite after each step.
   - Expected combined kernel gain: **2×–3×** on PN nonbond kernels with minimal code complexity.
3. **UFF end-to-end pipeline sprint (OPT-7 + OPT-8 + OPT-10):**
   - Close the 60% UFF-vs-MMFF throughput gap on xylitol by removing the double `finishRaw()` stall + full `aforces` download and fusing `assembleForces_UFF` into `updateAtomsMMFFf4`.
4. **Workload-driven decision gate:**
   - If **small-molecule scans** (`xylitol`, nucleobases, dimers, `nSys = 256–5000`) dominate production → invest in **OPT-9** (single-workgroup multi-step local-memory kernel).
   - If **large periodic boxes** (`waterbox 4x4x4..8x8x8`, molecular crystals) dominate production → invest in **OPT-11** (minimum-image PBC SR3 culling) + **OPT-12** (tile bounding-box rejection), before considering full P7 neighbor lists.

---

## 7. Implementation & Measured Results (Post-`65a1c078`)

### 7.1 Pre-Optimization Baseline Checkpoint (`65a1c078`)

All 7 audit bugs (**BUG-1..BUG-7**) were fixed, validated (15/15 regression tests + `HCONH2` energy parity `4.025 eV → 1.62e-6 eV` + `ipbc=140 >= 128` PBC exclusion test), and committed together with P1–P3/P6 as commit `65a1c078`.

### 7.2 Implemented Optimizations & Bonus Bugfix

| ID | Status | Implementation Summary | Files |
|---|---|---|---|
| **OPT-1** | **Kept** (workgroup-uniform fast exit) | Pure-dummy workgroups in `getNonBondReal_ex2` (`get_group_id(0)*nL >= idum0`) skip all tile loads, barriers, and pair loops, writing only `aforce[iav]=0` and returning. Preserves both overwrite-NaN (`test_pn_overwrite_nan.py`) and strictly-additive `addEpairPN_ex2` (`test_gpu_split.py`) contracts. | `relax_nonbond_pn.cl` |
| **OPT-2** | **Rejected** (measured regression) | `tile=64/128` starved 34–50 of 82 SMs on RTX 3090 for `wb_iso` (`0.128/0.125 ms` vs `0.106 ms` for `tile=32`); `ly=4` starved 18 SMs on `xyl_256` (`256→64` blocks) and added `lyOff` indexing overhead. Reverted cleanly to `tile=32, ly=1`. | — |
| **OPT-3** | **Kept** | Moved `dot(dp,dp)*iSRcut2 < 1.0f` **first** in `addEpairPN_ex2` (before `while(jex...)`, `LSR[jl]`, and `A/B` mixing) in both non-PBC and PBC loops; monotonic cursor invariant preserved. | `relax_epair.cl` |
| **OPT-4** | **Kept** | Compile-time `-DPN_NO_PBC` strips `lvec`, `shift0/a/b`, `nxim/nyim/nzim`, `ipbc0`, and the PBC branch for isolated runs, with fail-loud nonzero-`nPBC` host guards. `ptxas -v`: `getNonBondPN_ex2` `63→40` regs, `getNonBondReal_ex2` `55→38` regs, `addEpairPN_ex2` `53→39` regs (0 spills). | `relax_nonbond_pn.cl`, `relax_epair.cl`, `OCL_MM.h`, `OCL_UFF.h`, `MolWorld_sp3_multi.h`, `MolecularDynamics.py` |
| **OPT-5** | **Kept** | `getRealRealD5_pn`: warp-uniform `if(Rdamp2 == 0.f)` uses 1 `rsqrt` + 0 `sqrt` + 0 `div` for production PN (`Rdamp=0`), while `Rdamp>0` executes the exact `65a1c078` formula (bitwise-identical). `getSR3_EF`: upfront `r2*iSRcut2 >= 1.0f` exit, exact `sqrt(r2)` for cutoff boundary `x>=1`, `iR0=1/R0`, `inv1=1/(1+v2)`, `T*iR0*ir`, dead `u<=233` removed. | `relax_nonbond_pn.cl`, `EpairSR.cl` |
| **OPT-6** | **Kept** | Replaced `(int*)&ng/ngC/nB` casts in `evalBondsAndHNeigh_UFF` with `#pragma unroll` selects (`48 B → 0 B` stack frame, 40 regs). Removed dead `aforce[iaa]=fe` writeback and unused `float3 ix` in `UFF.cl::updateAtomsMMFFf4`. | `UFF.cl` |
| **OPT-7** | **Kept** | Folded pre-clamp `max(raw_f2)` into `cvfs[iaa].w` and `reduceClearCVF` (`cvfSum[2*iS+1].x`, plus `isfinite(q.w)`). Eliminated the per-chunk full `aforces` PCIe download and 1st `finishRaw()` stall in `MolWorld_sp3_multi::run_uff_ocl()`, and replaced CPU zero+upload of `cvfs` with `clEnqueueFillBuffer`. | `UFF.cl`, `relax_multi.cl`, `OCL_MM.h`, `OCL_UFF.h`, `MolWorld_sp3_multi.h` |
| **OPT-10** | **Kept** | Dynamic workgroup size `wg = (nvec <= 64) ? 32 : 128` in `reduceClearCVF` (eliminates 3 idle warps on small molecules like xylitol). | `UFF.cl`, `relax_multi.cl`, `OCL_MM.h`, `OCL_UFF.h` |
| **OPT-11** | **Kept** (generalized to **arbitrary triclinic cells**) | Inverts `lvec` once in `addEpairPN_ex2` prologue (zero ABI change) and computes exact Cauchy-Schwarz fractional box bounds `[ix0..ix1] × [iy0..iy1] × [iz0..iz1]` per pair clamped to `[-nPBC, +nPBC]`. Works for any orthogonal or sheared cell and any `L` vs `2*SRcut` (no fallback needed). Direct `dp + ix*a + iy*b + iz*c` also eliminates incremental-shift float32 drift (**118× more accurate** vs float64 oracle on sheared `nPBC=(2,2,2)`: `1.51e-7` vs `1.77e-5`). | `relax_epair.cl` |
| **Bonus BUG-8** | **Fixed** | Root-caused intermittent `Ec=inf`/`nan` in `test_mmff_eval_force_parity.py`: `NBFF::makePBCshifts()` unconditionally set `bPBC=true` even for `nPBC=(0,0,0)` (and never assigned `this->npbc`), causing `MMFFsp3_loc::eval_atom` to read `shifts[ingC[i]] = shifts[-1]` (24 B heap OOB). Fixed `makePBCshifts`, propagated `bPBC` in `MMFFsp3_loc::clone()`, and added a fail-loud `ipbc` bounds guard in `eval_atom()`. | `NBFF.h`, `MMFFsp3_loc.h` |

### 7.3 Measured Kernel Speedups (RTX 3090, Reversed-Order AB + BA Device Events vs `65a1c078`)

Measured in-process with alternating A/B and B/A passes (SR3, `SRcut=4.0`, `Rdamp=0.0`, `tile=32, ly=1`):

| Workload | Mode | Baseline (`65a1c078`) | Optimized | Speedup | Parity (`max\|dF\|`) |
|---|---|---:|---:|---:|---:|
| `waterbox_4x4x4` (`448` sites, `nSys=16`, `nPBC=(1,1,1)`) | split real | `0.9748 ms` | `0.7229 ms` | **1.35×** | `3.58e-7` |
| `waterbox_4x4x4` (`448` sites, `nSys=16`, `nPBC=(1,1,1)`) | split SR | `0.6758 ms` | `0.0952 ms` | **7.10×** | `3.58e-7` |
| `waterbox_4x4x4` (`448` sites, `nSys=16`, `nPBC=(1,1,1)`) | **split TOT** | **`1.6507 ms`** | **`0.8182 ms`** | **2.02×** | `3.58e-7` |
| `waterbox_4x4x4` (`448` sites, `nSys=16`, `nPBC=(1,1,1)`) | fused | `1.7838 ms` | `1.7889 ms` | `1.00×` | `3.58e-7` |
| `waterbox_4x4x4` (`448` sites, `nSys=16`, non-PBC) | split real / SR / **TOT** | `0.0481 / 0.0657 / 0.1139 ms` | `0.0471 / 0.0584 / 0.1055 ms` | `1.02× / 1.13×` / **1.08×** | `2.68e-7` |
| `waterbox_4x4x4` (`448` sites, `nSys=16`, non-PBC) | fused | `0.1421 ms` | `0.1331 ms` | **1.07×** | `2.38e-7` |
| `xylitol` (`44` sites, `nSys=256`, non-PBC) | split real / SR / **TOT** | `0.0154 / 0.0154 / 0.0307 ms` | `0.0143 / 0.0143 / 0.0287 ms` | `1.07× / 1.07×` / **1.07×** | `1.79e-7` |
| `xylitol` (`44` sites, `nSys=256`, non-PBC) | fused | `0.0338 ms` | `0.0313 ms` | **1.08×** | `1.94e-7` |

End-to-end C++ xylitol (`nSys=256`, `1000` steps, `bench_md_e2e.py`, warm GPU clock): MMFF **`36.45 µs/step`** (`7.02M` replica-steps/s, down from ~42–51 µs), UFF **`50.57 µs/step`** (`5.06M` replica-steps/s, down from ~70–81 µs — single-sync OPT-7 eliminated the extra PCIe download + `finishRaw()` stall). Note: inter-process GPU clock P-state ramping causes ~2× variance across cold runs in `bench_md_e2e.py`.

### 7.4 Validation Status

- **22/22 active regression tests PASS** (`test_sr_ocl.py`, `test_gpu_split.py`, `test_gpu_fused_vs_split.py`, `test_pn_overwrite_nan.py`, `test_pn_eval_contract.py`, `test_pbc_excl_compose.py`, `test_uff_pbc_excl.py`, `test_uff_cpu_pbc_oracle.py`, `test_uff_pbc_e2e_relax.py`, `test_uff_multireplica_scan_parity.py`, `test_uff_chunk_brake.py`, `test_uff_gpu_nan_failoud.py`, `test_uff_pn_gpu_smoke.py`, `test_uff_pn_gpu_torsion.py`, `test_mmff_cleanforce_padding.py`, `test_mmff_mdpars_abi.py`, `test_mmff_chunk_remainder.py`, `test_mmff_gpu_nan_failoud.py`, `test_mmff_eval_force_parity.py` [25/25 stress runs], `test_cpp_getmmff4pn_parity.py`, `test_cpp_production_relax.py`, `tUFF/test_uff_clear_redundancy.py`).
- **OPT-11 triclinic stress test PASS** across 4 sheared cells × `nPBC=(1,1,1),(2,2,2),(2,1,0)` × `SRcut=4,6 Å` (`max|dF| = 1.51e-7` vs float64 oracle).
- **`test_gpu_fused.py` note:** all numerical parity, edge-case, and repeatability checks pass; `getNonBondReal_ex2` is **bit-for-bit identical** to `65a1c078` (`sha256 = 334ef07d21...`), failing only against the pre-`a47004ca` archived hash (`8dc80459...` from before H2 `sH` was introduced).

### 7.5 Remaining High-Impact Opportunities (Not Yet Implemented)

- **OPT-8** (fuse `assembleForces_UFF` into `updateAtomsMMFFf4`) — ~10–15% UFF small-molecule launch-overhead win.
- **OPT-9** (single-workgroup local-memory fused MD chunk kernel for `natoms <= 64`) — **2×–4×** e2e speedup on xylitol / small-molecule scans (biggest remaining win for isolated scan workloads).
- **OPT-12** (per-tile bounding-box rejection in `addEpairPN_ex2`) — further 2×–5× on large dense boxes (`waterbox 4x4x4..8x8x8`).
