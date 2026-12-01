---
type: ReviewNote
title: Hydrogen-bond corrections (epair SR models) — code review and implementation notes
description: Comprehensive review of all modules relevant to porting FitREQ_PN epair short-range interactions into FireCore MD (CPU + OpenCL), written before formulating the concrete work plan
tags: [FitREQ_PN, epair, sigma-hole, hydrogen-bond, OpenCL, MMFF, porting]
timestamp: 2026-12-01
status: superseded-by-validated-implementation (see validation report)
---

# H-bond corrections via epairs — review notes before implementation

> **2026-12-02: implementation is complete and validated.** This document is the pre-implementation
> source audit — keep it for the reference-model semantics (SR1–SR9 radial laws, mixing rules,
> fitting-oracle behavior). For the validated production state, debugging postmortem, open issues
> and how-to-run see [Hbond_epair_validation_report.md](Hbond_epair_validation_report.md).

Source audit of FireCore `85cf4f32` and the local [FitREQH reference checkout](../../../FireCore-fitREQH/doc/DevNotes/FitREQ_PN_epair_porting_notes.md) at `34bc2664`. Static findings below precede implementation and hardware benchmarks.

**Highest-priority findings**

- `getNonBond_ex2` reads padded lanes before checking bounds and lacks a barrier before overwriting its local tile. Establish a correct GPU baseline before measuring alternative layouts.
- The C++ builder has two ways to construct dummies. The synthetic tail exposes only one of them. The standalone Python exporter also reuses the same generated-dummy slots across hosts.
- FitREQH fits the dummy term alongside a specific real–real model. Reproducing the SR term on fixed coordinates and transferring its fitted parameters into production MMFF require distinct validation.
- Both ends of every mixed pair need force. Compare directed gathers and use exactly one writer per destination per kernel. An SR dispatch over dummy endpoints alone misses the real-atom recoil.

---

## 1. The reference model (FitREQ_PN) — exact semantics

### 1.1 Canonical radial functions (CPU, `FitREQ_PN.h` lines 65–243)

All SR models share: compact support `r < SRcut` (global cutoff, NOT per-type), cubic smooth cutoff
`S(x) = 1 - 3x^2 + 2x^3` with `x = r/SRcut` for SR1–SR3, SR7, SR9; SR4–SR6, SR8 use polynomial forms vanishing at SRcut.

| `iEpairs` | form `E = sEpairs * ...` | notes |
|---|---|---|
| 1 | `H exp(-u) S(x)` | `u = r/R0` |
| 2 | `H exp(-u^2) S(x)` | Gaussian |
| 3 | `H sech(u) S(x)` | sech |
| 4 | `eps1 f1 + eps2 f2`, `f1=(1-x^2)^m`, `f2=x^n f1` | serial fit setting (SRcut=1.5 Å, m=n=2); special amplitudes below |
| 5 | normalized mix of `(1-x)^2` and `16x^2(1-x)^2`, shape param `a=R0/SRcut` | closed-form piecewise normalization `M(a)`; requires `0<R0<SRcut` |
| 6 | piecewise quintic bump, zero at r=0, max at R0, zero at SRcut | piecewise branch on `r<R0` |
| 7 | `H S(x)/(1+(r/R0)^2)` | Lorentzian-like × cubic cutoff |
| 8 | normalized `(1-(u-a)^2)^2 (1-u)^2` bump | normalization `M(a)`; requires `0<R0<SRcut` |
| 9 | same as SR3 currently | duplication — confirm with Paolo before use |

Amplitude/radius mixing rules for epair `e` interacting with real atom `a`:
- SR1–3, 5–9: `H = REQ[e].w * REQ[a].w` (product of Hb pseudo-charges), `R0 = REQ[e].x` — **radius of the epair ONLY, no additive mixing, real-atom radius does not enter**.
- SR4: `eps1 = REQ[e].x * REQ[a].w`, `eps2 = REQ[e].w * REQ[a].w` — both `REQ[e].x` and `.w` are energy amplitudes (eV), radial scale is the global `SRcut`.

### 1.2 Critical facts for porting

1. `evalEnergyDerivs()` differentiates fit parameters. The MD force requires differentiating the actual energy with respect to distance, including the cutoff and any reference saturation. SR1/2 use clipped `safe_exp`. SR3/9 use clipped `safe_exp3`. Keep the SR5/8 piecewise normalization from the header and precompute it per type when parameters change.
2. `evalEnergyComponents()` evaluates cross-fragment pairs. It identifies dummies via `host[i]>=0`. Dummy–real receives SR only, dummy–dummy contributes zero, and real–real uses the selected Coulomb, vdW and optional H correction. Any real atom with a nonzero fitted weight `REQ[a].w` can participate in SR. Hydrogen-only sources require proof from the actual parameter set.
3. `fillTempArrays()` reconstructs each dummy from its host and a normalized precomputed sample direction using `Lepairs`. It loads fitted type charges and subtracts the dummy charge from its host only when `bUpdateHostCharge` is enabled (default true). Under SR-only dummy semantics, that subtraction changes the active real-atom charge and can change the far-field net charge. Match effective reference charges in parity fixtures. Decide charge policy separately for production, including the net charge seen by electrostatics.
4. The serial fitting script selects Morse, point Coulomb, real–real H2 and SR4 with a 0.5 Å lever arm, 1.5 Å cutoff and `m=n=2`. Import parameter provenance as a bundle (types, units, charge policy, geometry, base terms, scales and fit revision). The production OpenCL LJ kernel uses damped Coulomb and ignores `.w`. The legacy CPU `getLJQH` adds a negative energy correction when the mixed `.w<0` and well depth is positive. Its radial shape differs from H2. Any production replacement or coexistence decision requires increment and total-energy tests.
5. The reference component API has a labeling defect. C++ `getEs_components()` declares `Es_Epairs` before `Es_Hbond`, then forwards those buffers to `evalEnergyComponents()`, which takes H correction before epairs. Python currently passes H correction followed by epairs, canceling the internal mismatch for that wrapper. Direct callers following the C++ parameter names receive swapped channels. Check with an SR-only and an Hcorr-only case before using either interface for golden data. The serial Python fit script also passes `SR4cut` to a wrapper that accepts `SRcut`.
6. Enforce finite parameters and positive `SRcut`. For radial-scale models require `R0>0`, and for SR5/6/8 require `R0<SRcut`. SR4 coefficients can be signed. For smooth SR4 cutoff require `m>=2` and for a smooth Cartesian origin use `n>=2` or the explicit constant basis case `n=0`. SR9 currently duplicates SR3. The older `FitREQ.h` and `FitREQ.cl` use different SR forms.

Sources: [FitREQ_PN.h](../../../FireCore-fitREQH/cpp/common/molecular/FitREQ_PN.h), [component C API](../../../FireCore-fitREQH/cpp/libs/Molecular/FitREQ_PN_lib.cpp), [Python binding](../../../FireCore-fitREQH/pyBall/FitREQ_PN.py), [fit settings](../../../FireCore-fitREQH/tests/tFitREQ_PN/01-run_serial.sh), [fit caller](../../../FireCore-fitREQH/tests/tFitREQ_PN/01-fit.py), [production CPU pair force](../../cpp/common/math/Forces.h#L461).

### 1.3 Explicit Cartesian forces for SR1–SR9

Use `dp = rj-ri`, `r = |dp|`, `c = SRcut`, `x = r/c`, and `u = r/R0`. Define scaled mixed amplitude `h = sEpairs * REQ[e].w * REQ[a].w`. In the SR4 formulas use `A = sEpairs * REQ[e].x * REQ[a].w` and `B = h`. For `0 < r < c`, return energy `E` and force `F_i = dp * (dE/dr)/r`, with `F_j = -F_i`. The table gives derivatives of the reference **energy**, including the saturation branches in the exponential helpers.

Let `S=(1-x)^2*(1+2*x)` and `Sx=dS/dx=-6*x*(1-x)`. Use `C_k(z)=exp(clamp(z,-k,k))` with the reference's stored endpoint constants. `I_k(z)=1` for `-k<z<k` and zero outside that interval. At a clipping threshold the two one-sided derivatives of the clipped energy can differ. The exact branch convention may use the interior derivative at equality, as the reference clamps with strict inequalities.

| Model | Energy inside the cutoff | Explicit `dE/dr` |
|---|---|---|
| SR1 | `h * C_700(-u) * S` | `h * C_700(-u) * (Sx/c - S*I_700(-u)/R0)` |
| SR2 | `h * C_700(-u²) * S` | `h * C_700(-u²) * (Sx/c - 2*u*S*I_700(-u²)/R0)` |
| SR3 | `h * P * S`, where `p=C_233(u)`, `P=2/(p+1/p)`, `T=(p-1/p)/(p+1/p)` | `h * P * (Sx/c - S*T*I_233(u)/R0)` |
| SR4 | `G * V^m`, where `G=A+B*x^n`, `V=1-x²` | `[B*n*x^(n-1)*V^m - 2*m*x*G*V^(m-1)]/c`. When `n=0`, the first term is identically zero. |
| SR5 | `h * (1-x)² * W / M5`, where `a=R0/c`, `W=1-a+16*a*x²` | `h * (1-x) * [32*a*x*(1-x) - 2*W] / (c*M5)` |
| SR6 | `h * (1-10*t³+15*t⁴-6*t⁵)`, where `t=1-r/R0` for `r<R0`, else `t=(r-R0)/(c-R0)` | `-30*h*t²*(1-t)² * t'`, where `t'=-1/R0` on the first branch and `1/(c-R0)` on the second. Both yield zero at `r=R0`. |
| SR7 | `h * S/L`, where `L=1+u²` | `h * [Sx/(c*L) - 2*u*S/(R0*L²)]` |
| SR8 | `h * P² * D² / M8`, where `a=R0/c`, `v=x-a`, `P=1-v²`, `D=1-x` | `-2*h*P*D*(2*v*D+P)/(c*M8)` |
| SR9 | Same as SR3 | Same as SR3. Both host model IDs can select the same compiled evaluator. |

For SR5, if `a < 1/(40*sqrt(5)-87)`, use `M5=1-a`. Otherwise use `z=1/4 + sqrt(6*a²-2*a)/(8*a)` and `M5=(1-z)²*(1-a+16*a*z²)`. For SR8, if `a < sqrt(2)-1`, use `M8=(1-a²)²`. Otherwise use the reference expression `z=(1+2*a-sqrt(a²-2*a+4))/3` and `M8=(1-(z-a)²)²*(1-z)²`. These normalizations are constant with respect to `r`. Compute them in float64 when loading or changing type parameters, using the reference expressions for parity. For float32 SR3/9, evaluate `P=2*v/(1+v²)` and `T=(1-v²)/(1+v²)` with `v=1/C_233(u)` to avoid overflow. Evaluate `v=exp(-u)` through `u=233` and use `1/1.531774938317012e101` above 233 for exact double-precision reference behavior. The stored constant differs from `exp(233)`, making the reference energy discontinuous at this extreme threshold. The one-sided branch derivatives in the table apply away from it. Treat the tiny saturated term and underflow under the documented float32 precision budget.

Return zero energy and force at or beyond the cutoff for the supported smooth exponents. SR2, SR3, SR4 with the supported exponents, SR6, SR7 and SR9 have zero Cartesian force at exact overlap. SR1, SR5 and SR8 generally have a finite nonzero one-sided radial slope at the origin and hence undefined Cartesian force there for nonzero amplitude. Handle exactly zero effective amplitude as zero and define a fail-loud overlap policy for the other cases. An epsilon denominator would change the force law. For the smooth models, evaluate the combined force coefficient with its analytic limit where practical to avoid small-distance division and cancellation.

#### SR4 with `m=n=2`

With `q=dot(dp,dp)/c²`, the selected serial-fit shape simplifies to

```text
E    = (A + B*q) * (1-q)^2
F_i  = dp * (2/c²) * (1-q) * (B*(1-q) - 2*(A+B*q))
F_j  = -F_i
```

At overlap `E=A`. This evaluator requires no square root, inverse distance, damping, or general power. Use the squared cutoff before the polynomial and specialize these exponents in the generated evaluator when selected.

---

## 2. Topology, parameter ownership and execution paths

| Path | Existing entry points and responsibilities | Audit finding and implementation boundary |
|---|---|---|
| C++ fitting topology | `MMFFBuilder::buildBondsAndEpairs` → `autoAllConfEPi`, `setPiLoop`, `addAllEpairsByPi`, `addSigmaHoles`; `MMFFBuilderBase::addEpair`; `listEpairBonds` | `addEpairsByPi` uses existing configuration geometry, inserts typed caps through the host's `ePairType` and consumes `conf.ne`. With its default negative length, `addEpair` takes the dummy type's `Ruff`. `addSigmaHole` requires a node with a valid epair type and one bond, places its cap along the outward bond direction, and prefers `E_h`. `addSigmaHoles` computes a per-host length and fails to pass it to the callee. Verify periodic bond displacement for the outward direction. The fitting inventory finds cap names beginning with `E` and normalizes their directions downstream. |
| C++ production topology | `MolWorld_sp3::buildMolecule_xyz` and the other `addAllEpairsByPi` call site; `makeMMFFs` → `sortConfAtomsFirst`, `assignTypes`, `toMMFFsp3_loc`, `makeBackNeighs` | Production explicitly inserts lone-pair caps in these paths. The audited call sites do not add sigma holes. The exporter copies inserted atoms in builder order with their existing types and bond parameters. It appends generic `E` sites only for remaining `conf.ne`, using the separate `Lepair=0.5 Å` and `Kepair=10` defaults. A zero synthetic-tail count can coexist with inserted typed dummies. Validate unique host ownership, final type and both radial and angular restraints on the actual path. |
| Parameters and charges | `MMFFparams::assignREQH/assignREs`, `MolWorld_sp3::initNBmol` and force-field initialization, `MMFFsp3_loc::chargeToEpairs` | Standard REQH represents vdW radius, square-root well depth, charge and legacy H weight. Existing `E_*` entries have zero vdW well depth but can have nonzero `Qbase`. Production initialization already calls `chargeToEpairs` for the exact generic `E` type. Import fitted SR4 amplitudes and real SR weights explicitly, with units and provenance. Retain the real REQH layout and use a separate SR parameter channel. Apply the declared charge policy once from base values, including after rebuild or reinitialization. |
| CPU evaluation | `MolWorld_sp3::eval`, per-atom relaxation loops and multi-system CPU paths; `NBFF::makeSecondNeighs`, `evalLJQs_ex2_atom`, other scalar/SIMD paths; `MMFFsp3_loc::eval_atom` | Multiple entry points differ in exclusion, PBC and subtraction policy. Land the scalar force/energy and pair eligibility contract first. Review each supported dispatcher, including SIMD, before claiming CPU support. The selected PN mode should fail during setup when a caller requests an unsupported combination. |
| C++ OpenCL | `MolWorld_sp3_multi::pack_system`, `setup_MMFFf4_ocl`, `run_ocl_opt`; `OCL_MM::setup_getNonBond_ex2` → canonical `relax_multi.cl` | `run_ocl_opt` selects plain `ex2` for the no-surface `bExclusion2` route. Surface/direct and GridFF routes can perform their own molecular nonbonded evaluation. Check their energy and force composition before enabling PN there. Device layout uses separate per-system strides for atom, node and vector arrays. The packer reads REQs and constraints through world state in several places. Verify ownership if systems can differ in topology, parameters or constraints. |
| Python | ctypes `pyBall/MMFF.py::init` → `cpp/libs/Molecular/MMFF_lib.cpp::init`; standalone `pyBall/OCL/MMFF.py::toMMFFsp3_loc`, `_ensure_node_first`, `_make_excl_1_2_3`; `MolecularDynamics::pack_system` and kernel bindings | The standalone builder is a separate implementation. Its dummy loop computes `ie = nnode + ncap + k - nbond` for every host, overwriting slots across hosts and leaving others unfilled. It uses generic `E` and separate 1.5 Å/100.0 defaults. `ManipulationPathOpt` calls it with epairs disabled and builds exclusions explicitly. The generic `run_MD_py` and `run_step_basic/rot` currently launch `getNonBond` on their plain route, even though `run_getNonBond_ex2` is exposed. Verify dispatch in a real entry-point test. |
| Other consumers | `relax_multi_mini.cl`, GridFF, surface/PLQ, GUI selections, constraints, export | The mini kernel duplicates the tiled logic. The main Python driver loads `relax_multi.cl`. Identify actual mini consumers and share the correction where practical. Define separately whether explicit substrate sites participate in SR. An existing grid of regular vdW/electrostatics cannot reproduce arbitrary fitted directional site interactions without a new grid contract. |

Sources: [C++ builder](../../cpp/common/molecular/MMFFBuilder.h#L947), [site insertion](../../cpp/common/molecular/MMFFBuilderBase.h#L903), [MD export](../../cpp/common/molecular/MMFFBuilder.h#L3501), [parameter data](../../cpp/common_resources/AtomTypes.dat), [CPU world](../../cpp/common/molecular/MolWorld_sp3.h#L1045), [C++ GPU packing](../../cpp/common/molecular/MolWorld_sp3_multi.h#L593), [C++ GPU dispatch](../../cpp/common/molecular/MolWorld_sp3_multi.h#L2120), [Python builder](../../pyBall/OCL/MMFF.py#L377), [Python GPU dispatch](../../pyBall/OCL/MolecularDynamics.py#L1500), [Python packing](../../pyBall/OCL/MolecularDynamics.py#L1678).

### 2.1 Atom order and persistent identity

Keep `[nodes][physical caps][dummies][pi vectors]` as the target physical order when the topology allows it. A contiguous hydrogen range is possible inside the cap segment for cap-only hydrogen. If any hydrogen is a node, keep the node prefix intact and benchmark a separate packed source view. Zero-weight source filtering must use fitted SR weights, including active heavy atoms. Keep `[0:natoms)` distinct from the pi-vector tail and preserve atom/vector strides across replicas.

Build a stable permutation once after typing. Retain old↔new IDs and explicit dummy→host and kind information. Rebuild or remap bonded neighbors and image shifts, back-neighbor slots, torsions, exclusions, fragment/group indices, constraints, parameter arrays and selections/exports. Validate against the topology graph, including both directions of every bond and the image inverse. Packing a read-only SR view is a lower-risk experiment before globally permuting simulation IDs. Measure indexed force gather and permutation costs as well as read coalescing. Pass a dedicated range or per-system descriptor through both host interfaces. The shared `nDOFs.z` and `GFFParams.yzw` already have users in other kernels. Current rectangular batching assumes homogeneous dimensions; group systems by compatible shape/ranges or provide validated per-system offsets.

### 2.2 Pair eligibility, PBC and subtraction

- Decide the production SR policy for same-molecule pairs beyond 1–3. The fitting oracle covers cross-fragment pairs only. If the policy excludes all same-molecule pairs, use a molecule ID comparison or filter during candidate construction and define whether a periodic copy of that molecule is distinct. A finite per-atom bonded exclusion table is a poor representation of whole-molecule exclusion.
- `NBFF::makeSecondNeighs` stores plain atom IDs. The C++ GPU packer copies them, while the PBC `ex2` kernel compares an atom-and-image key. Python packs a single image per partner, keeps the first one and uses only the second bond's image for 1–3. For image-aware exclusions, compose signed lattice shifts along both bonds, deduplicate complete keys, enforce symmetry under `(i,j,T) ↔ (j,i,-T)`, and support or reject multiple excluded images per partner. Range-split loops must advance/restart the cursor correctly across skipped entries. Check format capacity and overflow explicitly.
- `getNonBond_ex2` iterates a fixed 3×3 in x/y, although its offsets are derived from supplied `nPBC`. It also skips the same atom index for every image. Define exact supported shapes (including 0, asymmetric extents, and z), image enumeration and self-image energy policy before reusing this loop. Use an independently enumerated periodic pair oracle, including boundary-crossing 1–3 exclusions and translated/wrapped cells.
- For direct 1–2/1–3 exclusion, skip the selected pair/image exactly once. For the alternate add-then-subtract path, the cancellation must use the same term, displacement and damping, in both energy and force. C++ `run_ocl_opt` sets `bSubtractVdW = !bExclusion2`. `getMMFFf4` currently subtracts LJ plus damped Coulomb from 1–3 force with squared damping hardcoded to `1.0f`, and does not subtract its energy from the output. In an SR-only pass, handle SR eligibility in that pass and keep dummy pairs out of legacy LJ subtraction. Validate forces before and after the existing bonded recoil gather.

Sources: [CPU exclusion builder](../../cpp/common/molecular/NBFF.h#L211), [Python exclusions](../../pyBall/OCL/MMFF.py#L230), [packed upload](../../cpp/common/molecular/MolWorld_sp3_multi.h#L643), [GPU subtraction](../../cpp/common_resources/cl/relax_multi.cl#L561), [GPU exclusion traversal](../../cpp/common_resources/cl/relax_multi.cl#L2134), [recoil gather](../../cpp/common_resources/cl/relax_multi.cl#L1149).

---

## 3. OpenCL performance review

### 3.1 Correct the comparison baseline first

`getNonBond_ex2` is a destination gather. Each i lane owns one force/energy output, cooperatively loads consecutive j positions and parameters, and evaluates directed pairs. The current C++ launch rounds x up to 32. The kernel reads `REQs[iaa]`, `apos[iav]` and `excl[iaa*EXCL_MAX]` before the output guard. Padded lanes can touch the next system, pi slots or the end of the allocation. Guard i-side reads, compute and store independently of j-side load eligibility. All lanes must still participate in both tile barriers.

Two local `float4[32]` arrays use 1,024 bytes per group and constrain safe x width to at most 32 with the current indexing. A group must cover one system along the y dimension. A fill barrier is present, and the barrier after reading is commented out. Add the latter before any lane overwrites the tile. A range-based tile skip is safe only when uniform across the entire workgroup. Check the same hazards in the mini variant if it is in scope. Validate odd lengths, final replicas and multiple tiles before interpreting timings. [C++ launch](../../cpp/common/OpenCL/OCL_MM.h#L405), [kernel](../../cpp/common_resources/cl/relax_multi.cl#L2106), [mini kernel](../../cpp/common_resources/cl/relax_multi_mini.cl#L1406), [Khronos barrier semantics](https://registry.khronos.org/OpenCL/specs/unified/refpages/man/html/syncFunctions.html).

### 3.2 Compile one radial law per kernel variant

The radial model is uniform across an invocation. Resolve it once on the host. A small fixed OpenCL kernel template can bind a selected inline evaluator through a build macro such as `SR_EVAL` or source substitution of the function name and required parameter layout. Compile just the chosen PN variant on demand and cache it by device/driver, complete source and build options, radial model, and any specialized exponents or tile constants. Store the resulting kernel handle in the existing C++ or Python dispatch object. Changes to numeric coefficients, cutoff or scale should update parameters without recompiling unless they were deliberately specialized. For a heterogeneous batch of models, dispatch separate batches by model. Use the same scheme for CPU reference selection via a host dispatch to a specialized evaluator.

**Existing metaprogramming infrastructure (inventory — reuse, do not reinvent):**

| Component | Location | Role |
|---|---|---|
| `preprocess_opencl_source()` | [OpenCLBase.py:581](../../pyBall/OCL/OpenCLBase.py#L581) | Substitution engine: `//<<<file X` (inclusion), `//<<<function X` (name replacement), exact-line `//<<<X` (code-block substitution); writes generated source to file for debugging |
| `parse_cl_lib()` | [OpenCLBase.py:644](../../pyBall/OCL/OpenCLBase.py#L644) | Parses `//>>>function`/`//>>>macro` library sections into extractable bodies |
| `extract_macro_block()` | [NonBondFitting.py:13](../../pyBall/OCL/NonBondFitting.py#L13) | Regex extraction of `//>>>macro NAME` blocks |
| Pair-model macro library | [Forces.cl](../../cpp/common_resources/cl/Forces.cl) | `MODEL_LJQH2_PAIR`, `MODEL_MorseQ_PAIR`, `MODEL_LJr8QH2_PAIR`, `ENERGY_*`, `*_DECOMP` blocks — the SR1–SR9 evaluators belong here as new `//>>>macro`/`//>>>function` blocks |
| Template kernels with markers | [FitREQ.cl](../../cpp/common_resources/cl/FitREQ.cl) | `//<<<MODEL_PAIR_ACCUMULATION` (parallel+serial variants), `//<<<MODEL_PAIR_ENERGY`, `//<<<MODEL_PAIR_DECOMP`, `//<<<HBOND_GATE_DEFINE`, `//<<<CHARGE_SOURCE_DEFINE` |
| Production driver pattern | [FittingDriver.py:757](../../pyBall/OCL/FittingDriver.py#L757) | `compile_all_with_model()`: extract blocks → substitute → compile one specialized program per model → validate kernels exist. **This is the reference pattern for the SR-variant builds.** |
| scanNonBond substitution | [run_scanNonBond.py](../../pyBall/OCL/run_scanNonBond.py), [relax_multi_mini.cl:1527](../../cpp/common_resources/cl/relax_multi_mini.cl#L1527) | `//<<<GET_FORCE_NONBOND` precedent inside relax kernels |
| Workflow documentation | [OpenCLKernelMetaprogramming.guide.md](OpenCLKernelMetaprogramming.guide.md) | Existing guide |
| `-D` build options | [OCL.h:512](../../cpp/common/OpenCL/OCL.h#L512), [OpenCLBase.py:199](../../pyBall/OCL/OpenCLBase.py#L199) | Both host sides support compile flags; C++ has **no textual substitution** — porting the simple string replacement to C++ or shipping pre-generated variants is required for the C++ path |

Application to SR models: place SR1–SR9 energy+force evaluators (from §1.3) as `//>>>function getSR4_EF` style blocks in a shared `.cl` library; put a `//<<<SR_EVAL` marker at the pair-evaluation point of the nonbond kernel template; specialize `SR4m`/`SR4n` exponents as literal integers in the generated block (m=n=2 → fully unrolled polynomial, no `pow`, no sqrt). Cache key = (device, source hash, model id, exponents, build options). Verify in generated source that no model switch remains in the hot loop.

Generate fused and split candidates from the same model-specific evaluator and shared traversal sources. Maintain the radial formulas in one reviewed source per language or generate CPU/OpenCL evaluators from one formula definition if it preserves readable source and independent reference checks. Keep generated source and build logs available for debugging. Explicit variant tests must compile and exercise each supported model and reject an unsupported ID at setup. Verify in generated source or device compiler output that the hot loop contains a direct/inlined radial call and no model switch, function selector or per-atom model ID. SR6's distance branch, reference exponential saturation and the cutoff are mathematical branches within a model. Pair eligibility remains a topology decision.

### 3.3 Compare three destination-owned designs

Let `R` be the number of real atoms, `D` the number of dummies, and `A≤R` the number of real atoms with active SR weights. Ignoring excluded pairs and PBC multiplicity, the useful directed work is approximately `R(R-1)` baseline evaluations and `2AD` mixed evaluations. Partitioning reduces wasted candidates or control-flow overhead. Dense split and dense fused range-specialized variants share the same asymptotic work.

| Design | Ownership and candidate traversal | Main tradeoff |
|---|---|---|
| Unified tiled gather | One work-item per atom. Stage j positions and the required parameter channels. Evaluate RR and mixed terms using explicit pair role. Skip dummy–dummy. Split j loops at the real/dummy boundary or use group-uniform dispatch for full tiles. | One launch and one force write. Mixed i groups and parameter live ranges can increase divergence or register pressure. Keep a direct scalar/branch version as the GPU correctness baseline. |
| Split tiled or direct gather | RR gathers over real i and real j only. An SR launch assigns one lane to each participating destination. Real destinations gather dummy sources. Dummy destinations gather active real sources. Use homogeneous i workgroups and contiguous j spans or compact SR records. | The SR pass has a second force read/write or temporary contribution buffer and may launch too few groups. It avoids carrying the SR state through the RR loop. Initialize every output consumed later, including dummy and pi slots as required, before ordered accumulation. |
| Spatial SR gather | For large fixed-density workloads, bin eligible sites and gather adjacent bins with exact image-aware cutoff and exclusions. Compare compact occupied cell ranges or directed Verlet rows, with segment offsets and deterministic owner-written partial reductions for long rows if needed. | Reduced SR candidates can offset list construction, rebuild traffic and irregular reads. Rebuild by skin/displacement including dummy motion, cell changes and invalidations. Use sorting plus count/scan/fill or another owner-written construction without atomic writes. The unchanged RR all-pairs pass can still dominate total cost. |

A dummy-only loop over real partners computes only one endpoint. An optional pair-once design would write each edge force into its own slot and use a second signed incident-edge gather for both endpoints. Benchmark it only if the arithmetic saved justifies indexing and intermediate traffic. SR4's low arithmetic cost makes duplicate directed evaluation a plausible baseline. With directed pairs use full force at each endpoint and reduce pair energy once, for example by halving the sum of directed pair energies only. Keep bonded, surface and constraint energies under their own counting rules. Use ordered commands or event dependencies for RR initialization → SR addition → bonded/recoil → integration. Use per-destination writes with no floating-point atomics and no cross-workgroup read/modify/write.

### 3.4 Coalescing, tile reuse and occupancy

- Preserve aligned `float4` position and output streams and separate SR coefficients/weights from legacy REQH. Cooperatively load consecutive j slots, and have consecutive i lanes write consecutive output slots. Physical ranges avoid index loads. Compact source packing helps repeated gathers only if its device-side position refresh amortizes the indirection it replaces. The current atom-major exclusion rows make the same slot across lanes stride by 16 ints. Profile that traffic before considering slot-major storage or moving filtering into SR candidate generation.
- Compare cache-backed direct reads and cooperative staging for sparse and dense ranges. Local reuse depends on active i lanes sharing j, with two barriers per reused tile, and drops at tails. With 32 lanes the existing two streams load 32 bytes per valid j slot per i group, ideally reused across the active lanes. Extra per-site data and more live accumulators can increase register use or spills. Use the SR4 squared-distance cutoff before evaluating its polynomial. Hoist constants and per-i coefficients and avoid staging unrelated LJ parameters in an SR-only pass.
- Benchmark supported local sizes around the device's preferred multiple once array bounds and launch shape permit them. Independent tile width and workgroup width are reasonable if justified by measured reuse or occupancy. Report active lanes per group, groups per system and across replicas, local/private memory, compiler spills where exposed, achieved occupancy where available, and kernel plus step timings. For tiny systems use batching to supply workgroups. Increasing workgroup width can increase padded lanes, and splitting can decrease parallelism or launch efficiency. Keep device buffers resident, allocate once and upload topology/parameters on change. Time candidate rebuilds and any packing separately and include them in amortized step time. [Khronos kernel resource queries](https://registry.khronos.org/OpenCL/specs/unified/refpages/man/html/clGetKernelWorkGroupInfo.html).

---

## 4. Validation gates before selecting a work plan

1. **Freeze the scientific inputs.** Choose the exact fitted bundle and supported model(s), baseline and H-correction composition, effective charges and far-field target, geometry/attachment, intramolecular and PBC policy. SR4 at `m=n=2` is the smallest source-backed first candidate. Use a typed parameter file with explicit energy and length units. Limit the first parity fixture to frozen isolated fragments so integration, exclusions and fitting geometry can be examined independently.
2. **Verify topology before forces.** Compare against a bond-graph oracle across C++ and standalone Python. Include zero dummies, two acceptor hosts, a one-bond sigma-hole host, typed and synthetic paths, mixed active real atoms, permutation round trips and two replicas with distinct sentinel data. Assert counts, type, host, distance and direction, parameter slots, inverse maps and reciprocal image keys. Check exact addressed pair sets for 1–2, 1–3, farther same-molecule, inter-fragment, dummy–dummy, and periodic cases. Users of public MD/relaxation entry points must reach the intended kernel with those same inputs.
3. **Isolate the radial law and reference bridge.** Compare double-precision energies against the pinned reference helpers and each mixed pair against the SR component on identical frozen positions and effective charges. Central finite differences of the reference energy with several step sizes must recover the Cartesian force on each endpoint. Exercise signs and zero weights, rotations, interchange, the cutoff from both sides, origin behavior, and interior extrema. Verify SR-only and Hcorr-only channel labels before writing goldens. Require pair antisymmetry, net force and torque near roundoff on isolated systems. For included PBC images check force symmetry and wrapped representations against the explicit image oracle.
4. **Compare production and GPU contributions.** Use the exact same input buffers, then compare SR alone, baseline alone and their combination. Test force and pair counting on tiny hand-enumerated systems and one pre-integration step after recoil. Sweep around workgroup boundaries (such as 31/32/33 and 63/64/65 for width 32), the last replica and reused output buffers. Require exact structural agreement and zeros where defined. Use component-specific absolute plus relative tolerances in eV and eV/Å, calibrated against float64 and accumulation error. Report worst atom/component and energy errors. Check the disabled correction through the same public entry points.
5. **Validate transfer beyond reference parity.** Compare water-dimer distance/angular scans and ordering across acceptors, donors and at least one held-out dimer with the fitted or independent electronic-structure reference. Report well depth, equilibrium geometry, angular curvature and repulsive wall. If finite-stiffness dummy caps are selected, measure radial/angular displacement, effective stiffness and timestep sensitivity. For genuine MD with conservative forces, test NVE stability/drift with thermostat, FIRE damping and force clipping disabled. If sites are reconstructed from moving hosts, propagate `Jᵀ F_dummy` to every defining atom via gather and finite-difference the reconstructed total energy with respect to their coordinates. Simply assigning the force to the host omits the derivatives of the site direction.
6. **Benchmark only parity-passing variants.** Use small systems with one and many replicas, dense water boxes (dummy-rich), dummy-sparse organics, and periodic crystals where supported. Sweep atom count, density, dummy/active fractions and cutoff hit rates. Record device and driver, build flags, warm event times, synchronized end-to-end step time and variation across repeats, memory footprint, and amortized packing/list refresh. Compare corrected baseline, feature-disabled, fused gather and split gather with identical pair sets and precision. Use [existing CPU/GPU harness](../../tests/tMMFF/cpu_vs_gpu.sh) and [parity notes](MD_MMFF_OCL_parity.chat.md) as starting points. Measure the no-correction cost separately from the cost of the new physical term.

The audit checked the formulas against central finite differences of the compiled FitREQH radial helpers at 1,138 points, including samples inside the saturated exponential branches. The largest absolute residual on the ordinary fit-scale grid was 2.25 × 10⁻⁹ eV/Å. The SR4 check used the serial-fit exponents `m=n=2`. This check covered radial derivatives and did not exercise the MD force pipeline.

The unresolved design choices are the fitted parameter bundle and base model, same-molecule and periodic eligibility, dummy charge and attachment semantics, supported dispatch paths, and the measured GPU crossover. The source findings establish the prerequisites for a work plan. No production code, runtime parity result or GPU timing is included in this audit.
