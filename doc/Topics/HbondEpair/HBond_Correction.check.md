# USER

plese review current status of hydrogen bond correction evaluation both on GPU and CPU (but primarlily GPU OpenCL) both UFF and MMFFsp3  /home/prokop/git/FireCore/doc/Topics/HbondEpair/UserGuide_PN_MMFF_UFF.md /home/prokop/git/FireCore/doc/topical_audit/hbond_epair_correction.md , check both scientific rigor and numerical correctness and performance efficiency. Can you spot any further optimization opportunities especially in GPU kernels ?

---

# GPT 6.3 Astra

I’ll trace the CPU and OpenCL paths against the two documents, then rank the correctness risks and optimization opportunities. I’ll keep this read-only and separate measured results from predictions.

I found a mismatch in MMFFsp3: the OpenCL update uses the same parameter for force limiting and velocity damping. The usual water-dimer oracle fixture is missing here, so I’ll run a small in-memory SR3+H2 check against the explicit pair sum and time fused versus split kernels. Expected cost: seconds, under 500 MB including OpenCL setup.

The shared PN kernels passed the synthetic energy and force checks. Neither layout wins everywhere: fused was faster for the small periodic case, split for the larger isolated case. I also found that the CPU world evaluator selects legacy LJ under PBC before checking PN. I’ll verify the MMFF update and force-clear behavior with tiny, safely padded buffers.

# PN hydrogen-bond correction — scientific and GPU performance review

**My conclusion: the underlying SR3+H2 nonbonded evaluation is in good shape, but the complete force-field evaluation and relaxation infrastructure is not yet fully correct.** I found several concrete issues worth fixing before further large-scale scientific calculations, including two MMFFsp3 GPU problems that I reproduced directly on your RTX 3090.

There are also promising optimization opportunities without substantially rewriting your optimized kernels.

I reviewed the current commit `fa71f043`, both documents, the CPU and GPU evaluators, and the OpenCL dispatch and relaxation machinery. I also ran targeted numerical and performance experiments on the GPU. **I have not modified the repository.**

The [OpenCL benchmark and review canvas](/home/prokop/.cursor/projects/home-prokop-git-FireCore/canvases/PN-OpenCL-review.canvas.tsx) contains the measured timings and numerical errors, so you can keep them visible alongside the code.

---

# 1. Correctness issues discovered

## CRITICAL — MMFF GPU force clearing writes outside its buffer

**Experimentally confirmed on RTX 3090.**

The host launches `cleanForceMMFFf4` using:

```cpp
task->global.x = nvec + nloc-(nvec%nloc);
```

But the corresponding kernel writes:

```c
const int iav = iG + iS*nvec;
aforce[iav] = float4Zero;
```

There is **no bounds check for `iG>=nvec`**.

- Host: `@/home/prokop/git/FireCore/cpp/common/OpenCL/OCL_MM.h:1036-1051`
- Kernel: `@/home/prokop/git/FireCore/cpp/common_resources/cl/relax_multi.cl:1695-1724`

The allocation is exactly `nSystems*nvecs`, not padded.

I tested this safely using an oversized buffer filled with sentinel values.

```text
Device: NVIDIA GeForce RTX 3090
nvec = 6
global size = 32
Guard rows overwritten: 26 of 26
```

This means:

- Intermediate replicas overwrite part of the following replica's force buffer.
- The final replica writes beyond the allocated buffer.
- Even when `nvec` is divisible by 32, the current rounding expression launches an entire extra workgroup.

This is particularly relevant to `eval_force_MMFF`, which explicitly calls this clearing kernel.

**Recommended fix:** correct the rounding and add a bounds check:

```c
if(iG>=nvec) return;
```

There are no local-memory barriers in this kernel, so an early return is appropriate.

This is a small, necessary correction with negligible expected performance impact.

---

## HIGH — MMFFsp3 GPU uses velocity damping as the force limit

**Experimentally confirmed on RTX 3090.**

The host writes:

```cpp
MDpar.x = fire.dt;
MDpar.y = 1.0f - fire.damping;
MDpar.z = fire.cv;
MDpar.w = fire.cf;
```

But `relax_multi.cl` uses:

```c
float Flimit = MDpars.z;
```

and later:

```c
ve.xyz *= MDpars.z;
```

Thus the same parameter simultaneously controls two physically unrelated quantities:

- Maximum integration force, in eV/Å.
- Dimensionless velocity damping.

Locations:

- `@/home/prokop/git/FireCore/cpp/common/molecular/MolWorld_sp3_multi.h:1182-1206`
- `@/home/prokop/git/FireCore/cpp/common_resources/cl/relax_multi.cl:1313-1320`
- `@/home/prokop/git/FireCore/cpp/common_resources/cl/relax_multi.cl:1514-1527`

### Direct GPU experiment

I supplied a single atom with:

```text
F     = (10,0,0)
v     = (0,0,0)
dt    = 0.1
cv    = 0.9
```

The GPU returned:

```text
Raw force:  (10, 0, 0)
cvf.x:       0.80999994
Velocity:   (0.09, 0, 0)
Position:   (0.009, 0, 0)
```

Without the unintended force cap, the velocity would have been `1.0`, not `0.09`.

The kernel correctly preserves the raw force for reporting, but the actual integration force is capped at `0.9 eV/Å`.

### Consequences

- MMFF relaxation can be unnecessarily slow.
- Changing damping also changes the effective force cap.
- The convergence accumulator measures capped forces.
- UFF and MMFF do not use equivalent integration semantics.
- The documented recommendation of `Flim≈1000` does not describe this MMFF kernel's actual behavior.

UFF already has the more sensible layout:

```text
MDpars = (dt, Flim, velocity_damping, cf)
```

**Recommendation:** use that layout consistently for the C++ GPU relaxation paths, while explicitly checking the PyOpenCL callers before changing the shared kernel ABI.

Do not introduce true GPU FIRE. Your chunked damped-MD design remains reasonable.

---

## HIGH — CPU periodic evaluation bypasses PN

**Confirmed by source inspection.**

The shared CPU PN evaluator correctly implements periodic image traversal:

`@/home/prokop/git/FireCore/cpp/common/molecular/PNNonBond.h`

However, the main world evaluation dispatch does this:

```cpp
if(bPBC){
    E += nb.evalLJQs_ng4_PBC_omp();
}else{
    if(bExclusion2){
        // Select PN or legacy LJ
    }
}
```

Consequently, when PBC is enabled, the legacy LJ evaluator is selected **before checking whether PN is active**.

`@/home/prokop/git/FireCore/cpp/common/molecular/MolWorld_sp3.h:1942-1960`

The same ordering occurs in additional CPU relaxation paths:

- `@/home/prokop/git/FireCore/cpp/common/molecular/MolWorld_sp3.h:2417-2431`
- `@/home/prokop/git/FireCore/cpp/common/molecular/UFF.h:1633-1649`
- `@/home/prokop/git/FireCore/cpp/common/molecular/UFF.h:1795-1808`

This is scientifically important because a simulation can produce perfectly finite energies and forces while evaluating the **wrong potential**.

The periodic PN implementation already exists. The appropriate correction is dispatch ordering, not another evaluator.

**Until corrected, I would not use these CPU periodic paths as the reference for GPU PN validation.**

---

## HIGH — UFF CPU OpenMP reduction is inconsistent

The underlying CPU integrator returns:

```cpp
const Vec3d cvf{ v.dot(f), v.norm2(), f.norm2() };
```

`@/home/prokop/git/FireCore/cpp/common/molecular/ForceField.h:187-199`

But UFF's OpenMP loop accumulates:

```cpp
ff += cvf_.x;
vv += cvf_.y;
vf += cvf_.z;
```

and subsequently:

```cpp
cvf.x=vf;
cvf.y=vv;
cvf.z=ff;
```

`@/home/prokop/git/FireCore/cpp/common/molecular/UFF.h:1825-1849`

The resulting force and force–velocity components are reversed.

For example, starting from zero velocities with nonzero forces, the reported force norm can be zero despite the actual force being nonzero.

There is a second problem in the same function: `Enb` is shared and incremented in a parallel loop whose OpenMP reduction covers only `Eb`. The reduction on `Enb` appears later, in a different loop.

That creates a potential race in the reported nonbonded energy.

**The serial CPU UFF path and OpenMP path should not be assumed equivalent until this is fixed.**

---

## HIGH — NaNs can be interpreted as convergence

In UFF GPU relaxation:

```cpp
double F2max=0.0;
...
if(f2>F2max) F2max=f2;
```

If `f2` is NaN, the comparison is false. A nonfinite atom can therefore be ignored in the convergence calculation.

`@/home/prokop/git/FireCore/cpp/common/molecular/MolWorld_sp3_multi.h:2261-2278`

Moreover, the UFF integration kernel converts nonfinite force magnitudes to zero for integration:

`@/home/prokop/git/FireCore/cpp/common_resources/cl/UFF.cl:931-944`

MMFF's `evalVFs()` has a similar maximum-reduction concern.

This violates the project's fail-loud numerical policy.

**Recommendation:** detect nonfinite force or reduction values explicitly, report the offending replica, atom and iteration, and terminate the relaxation. Do not silently make a broken atom stationary.

---

## MEDIUM — MMFF force-only evaluation is not completely state-neutral

The updated force-only evaluation does several things correctly:

- Uses resident GPU coordinates.
- Includes configured PN nonbonded forces.
- Preserves the reduction accumulator.
- Temporarily sets `dt=0`.

`@/home/prokop/git/FireCore/cpp/libs_OCL/MMFFmulti_lib.cpp:264-316`

However, it still invokes the full integration kernel.

Even with `dt=0`, that kernel:

- Projects pi velocities.
- Normalizes pi vectors.
- Writes positions and velocities.
- Can evaluate a Langevin term containing division by `dt` if thermal driving is enabled.

The last case can produce nonfinite values.

Also, the CPU branch of `eval_force_MMFF` directly invokes `MMFFsp3_loc::eval()`, which evaluates bonded terms but does not itself add the shared PN nonbonded evaluator. Therefore, changing only `iParalel` is not a reliable CPU/GPU total-force comparison.

**Recommendation:** separate recoil assembly from integration, preferably through an explicitly specialized assembly-only kernel sharing the existing force-gather implementation.

This would improve correctness **and** eliminate unnecessary transfers.

---

# 2. Scientific rigor of the hydrogen-bond model

## What I consider scientifically sound

The core decomposition is well designed:

\[
E_{\mathrm{total}} =
E_{\mathrm{bonded}}
+E_{\mathrm{Morse+H2}}
+E_{\mathrm{Coulomb}}
+E_{\mathrm{SR3}}
\]

where the bonded contribution is supplied by either MMFFsp3 or UFF.

### Real–real interaction

The implemented Morse correction is:

\[
u=\exp[-\alpha(r-R_{ij})]
\]

\[
s_H=1-\min(H_iH_j,0)
\]

\[
E_{ij}=\epsilon_{ij}(u^2-2s_Hu)
+\frac{k_e Q_iQ_j}{\sqrt{r^2+R_d^2}}
\]

This gives additional attraction only for appropriately signed donor–acceptor products.

The CPU and GPU formulas agree algebraically, including the force derivative.

- CPU: `@/home/prokop/git/FireCore/cpp/common/molecular/PNNonBond.h:16-30`
- GPU: `@/home/prokop/git/FireCore/cpp/common_resources/cl/relax_nonbond_pn.cl:32-48`

### Dummy–real interaction

The SR3 potential is:

\[
E(r)=H\,\mathrm{sech}(r/R_0)
(1-x)^2(1+2x),\qquad x=r/R_{\mathrm{cut}}
\]

for \(r<R_{\mathrm{cut}}\), otherwise zero.

Its important properties are:

- Finite energy at overlap.
- Zero Cartesian force at exact overlap.
- Continuous energy and force at the cutoff.
- Analytic force evaluation.
- Directionality emerging from dummy-site geometry instead of expensive explicit angular hydrogen-bond functions.
- No artificial dummy–dummy interaction.

The OpenCL implementation uses a stable representation of sech and a small-argument expansion for `tanh(u)/u`.

`@/home/prokop/git/FireCore/cpp/common_resources/cl/EpairSR.cl:70-91`

I would **preserve this mathematical formulation**.

### Planar conjugated nitrogen

Your decision to omit localized lone-pair dummies on amide-, peptide- and pyrrole-like nitrogen is physically justified.

It avoids an artificial localized acceptor on a delocalized lone pair and avoids symmetry breaking by choosing one side of the molecular plane.

Pyridine-like nitrogen remains a different chemical case and should retain its in-plane acceptor.

The remaining scientific question is whether the fitted parameters and reference scans were generated with exactly this same construction policy. That deserves revalidation, but not additional force-field complexity.

---

## What remains scientifically insufficiently validated

### A. Fitting potential versus intramolecular potential

This is probably the most important remaining **scientific** issue.

Paolo's fitting evaluates intermolecular interactions. The general molecular force field also evaluates eligible intramolecular interactions beyond the 1–2 and 1–3 exclusions.

These are not equivalent objectives.

The existing design document correctly identifies this:

`@/home/prokop/git/FireCore/doc/Tasks/HbondEpair/generalization_plan.md:134-149`

The previous HCOOH result — hydroxyl hydrogen displacement of approximately 0.036 Å and dihedral change of 2.2° — is encouraging, but one molecule is insufficient.

I would prioritize testing:

- HCOOH and HCONH₂.
- Ethylene glycol and xylitol.
- Intramolecularly hydrogen-bonded aromatic molecules.
- Peptide-like fragments.
- Cytosine, guanine, adenine and thymine.

Compare relaxed monomers with and without the SR3 and H2 contributions, separately and together, retaining identical bonded parameters.

Do **not** indiscriminately exclude all 1–4 interactions.

### B. Transferability between UFF and MMFFsp3

Using the same nonbonded PN potential for both force fields is architecturally excellent.

However:

> Identical nonbonded energy at identical coordinates does not imply identical relaxed hydrogen-bond physics.

UFF and MMFFsp3 have different angular, inversion, torsion and pi-vector stiffnesses. Dummy-site compliance changes the effective directional interaction after minimization.

For scientific validation, distinguish:

1. **Rigid scan:** identical coordinates and dummy orientations.
2. **Dummy-relaxed scan:** real atoms fixed, dummy sites optimized.
3. **Fully relaxed scan:** all degrees of freedom optimized.

The difference between these three measurements tells you how much apparent hydrogen-bond attraction originates from artificial dummy flexibility.

### C. Periodic electrostatics

The implemented PN evaluator computes an explicit finite image sum, not Ewald or PME.

That is legitimate for a defined finite-image model, but matching an explicit-image oracle does not demonstrate converged periodic electrostatics.

Even neutral cells can have significant dipole-dependent image errors.

Before using this for crystals or molecular layers, check energy differences and forces as the image extent increases, using neutral cells and fixed physical geometry.

### D. Force validation versus energy validation

The existing audit records excellent agreement with the fitting oracle on six starter pairs.

`@/home/prokop/git/FireCore/doc/topical_audit/hbond_epair_correction.md`

That establishes meaningful implementation parity. It does not establish complete transferability or full-system force correctness.

I would still require finite-difference force tests for:

- Real atom displacement.
- Acceptor epair displacement.
- Donor sigma-hole displacement.
- Pi-vector rotation.
- Whole-fragment translation and rotation.
- Periodic boundary-crossing configurations.

Especially valuable are total force and torque conservation tests for isolated molecules, including all dummy sites and the appropriate pi-vector contributions.

---

# 3. Fresh GPU numerical validation

I directly tested both shared OpenCL PN implementations:

- `getNonBondPN_ex2` — fused.
- `getNonBondReal_ex2` + `addEpairPN_ex2` — split.

Using:

```text
GPU:          NVIDIA GeForce RTX 3090
Driver:       550.120
Model:        SR3 + H2
SRcut:        4.0 Å
alpha:        1.6 Å⁻¹
Rdamp:        0
Local size:   32
Precision:    GPU float32 vs CPU NumPy float64 oracle
```

The synthetic systems included real atoms, dummy sites, nonzero charges, active H2 amplitudes, exclusions, padded workgroups, multiple replicas and a periodic case.

The usual generated water-dimer oracle fixture was absent, so these were independent synthetic checks rather than a rerun of that fixture.

**Worst observed numerical differences across the tested configurations:**

- Total energy per replica: **5.85 × 10⁻⁶ eV**
- Individual force component: **6.22 × 10⁻⁸ eV/Å**
- Net-force component residual: **4.96 × 10⁻⁷ eV/Å**

Both fused and split passed.

This is excellent float32 agreement for these inputs.

It also supports an important distinction:

**The PN pair evaluation itself is not where I currently see the most serious correctness problems. The larger risks are in dispatch, buffer management, integration and convergence.**

These measurements do not cover bonded interactions, full C++ relaxation, fitted molecular topology, or the OpenMP CPU implementation.

---

# 4. GPU performance — actual measurements

I measured device execution using OpenCL event profiling, with 10 warmup launches and 50 timed repetitions per block, repeating in reversed order.

The following are representative median device times. Split timing is the sum of the two kernel durations.

### Small isolated system — 33 sites, 22 real, 1 replica

```text
Fused:     19.46 µs
Split:     19.46 µs
```

Essentially identical.

### Small isolated system — 33 sites, 256 replicas

```text
Fused:     21.38 µs
Split:     21.50 µs
```

Again essentially identical.

Notice that evaluating **256 replicas costs only about 10% more device time than evaluating one** in this particular experiment.

This is strong evidence that small systems severely underutilize the RTX 3090.

### Small periodic system — 33 sites, 256 replicas, three images

```text
Fused:     37.89 µs
Split:     42.91 µs
```

Fused requires approximately 12% less device time.

### Larger isolated system — 257 sites, 170 real, 64 replicas

```text
Fused:    103.42 µs
Split:     92.70 µs

Split breakdown:
    Real-real:   45.12 µs
    Epair SR:    47.10 µs
```

Split requires approximately 10% less device time.

**Conclusion: keep both implementations.** Neither is universally faster.

These are kernel-only synthetic measurements, not complete C++ MD throughput benchmarks. They exclude launch gaps, bonded evaluation, integration and host synchronization.

---

# 5. GPU optimization opportunities — ranked

## Priority 1 — Reduce host/device synchronization

**Highest priority for complete GPU relaxation performance.**

The present chunked algorithm periodically:

1. Downloads the entire `cvf` array.
2. Reduces it on the CPU.
3. Clears it on the CPU.
4. Uploads the entire zeroed array.
5. If any replica requires braking, downloads all velocities.
6. Clears selected velocities.
7. Uploads all velocities again.

UFF additionally downloads all atomic forces for its convergence check.

`@/home/prokop/git/FireCore/cpp/common/molecular/MolWorld_sp3_multi.h:2260-2305`

For MMFF:

`@/home/prokop/git/FireCore/cpp/common/molecular/MolWorld_sp3_multi.h:1344-1357`

I recommend **keeping your current chunked damped-MD algorithm**, but replacing the large transfers with a small GPU reduction.

```text
Current:

GPU cvf[nSys][nAtoms]
        ↓ download
CPU reduction
        ↓ upload
GPU zeroed cvf[nSys][nAtoms]


Proposed:

GPU cvf[nSys][nAtoms]
        ↓ GPU reduction + clear
GPU summary[nSys]
        ↓ download
CPU decides damping / brake
        ↓ upload
GPU MDpars[nSys] + brake flags
```

One summary record per replica could contain:

```text
float4 = (sumF2, sumV2, sumVF, maxF2)
```

With a separate nonfinite indicator or an explicitly propagating invalid-value convention.

The brake could be applied by a lightweight GPU operation or consumed once by the next integration step.

### Transfer arithmetic

For 256 replicas of 257 atoms:

- One full `float4` array: approximately 1.05 MB.
- Download and reupload of `cvf`: approximately 2.11 MB per chunk.
- One `float4` summary per replica: 4 KB.

This reduces the reduction-result download volume by a factor of **257**, although application speedup will depend on synchronization and other kernels.

This does not require true GPU-resident FIRE.

---

## Priority 2 — Eliminate unnecessary clearing kernels

The UFF relaxation loop currently launches:

```cpp
task_clear_fapos->enque();
task_clear_fint->enque();
```

before the PN evaluation.

`@/home/prokop/git/FireCore/cpp/common/molecular/MolWorld_sp3_multi.h:2235-2259`

But fused PN already ends with:

```c
if(bActiveDest){ aforce[iav] = fe; }
```

And split PN explicitly initializes real forces and writes zero to dummy destinations.

Therefore, **the initial `fapos` clear appears redundant for the standard full PN path**, provided nonbonded evaluation runs before all additive bonded contributions.

Likewise, `eval_force_MMFF` performs a clear before calling PN, even though the PN kernel overwrites atomic forces and the bonded kernel writes pi forces.

The `fint` clear needs more careful analysis because disabled bonded channels may leave previous values.

My recommendation:

- Remove redundant clears only for dispatch combinations proven to overwrite all required slots.
- Preserve explicit clearing when nonbonded evaluation is disabled or channels are incomplete.
- Test with NaN-initialized buffers.

Saving one or two kernel launches per iteration could be very valuable for small molecules.

---

## Priority 3 — Improve exclusion traversal

The fused kernel repeatedly executes:

```c
int jex = excl[iex];
```

inside its source-atom loop.

`@/home/prokop/git/FireCore/cpp/common_resources/cl/relax_nonbond_pn.cl:262-310`

The split SR kernel already carries `jex` between iterations, advancing only when necessary.

`@/home/prokop/git/FireCore/cpp/common_resources/cl/relax_epair.cl:83-116`

Since exclusion rows are sorted and have at most 16 entries, the optimal logical traversal is:

```cpp
int jex = first_exclusion;

for(each source atom j){
    while(exclusion_atom < j){
        jex = next_exclusion;
    }
    ...
}
```

Maintain both the cursor and current key in registers.

This reduces source-level exclusion loads from potentially one per candidate pair to one per actual exclusion, although the compiler may already eliminate some redundant loads.

### Additional opportunity: transpose the exclusion buffer

Currently:

```text
excl[system][atom][16]
```

Adjacent GPU lanes accessing the same exclusion slot are separated by 64 bytes.

Consider:

```text
excl[system][16][atom]
```

Then adjacent lanes initially load adjacent integers.

Advantages:

- Better coalescing.
- Reduced cache-line waste.
- Particularly helpful when many workgroups start reading their first exclusion.

Disadvantages:

- Later exclusion cursors diverge.
- Requires coordinated changes to host packing and GPU readers.
- Might not significantly improve performance if exclusion traffic is cached.

I would benchmark register-cached traversal first, before changing the layout.

---

## Priority 4 — Specialize the fused kernel by real/dummy destination class

The current fused implementation traverses all atom pairs:

```text
            Source
           Real   Dummy
Destination
Real       D5      SR3
Dummy      SR3     skip
```

The dummy–dummy block contributes exactly zero, but the fused traversal still enters its pair classification and, under PBC, image traversal.

`@/home/prokop/git/FireCore/cpp/common_resources/cl/relax_nonbond_pn.cl:185-234`

Because dummy atoms occupy a contiguous tail, we can specialize by workgroup.

### Proposed fused traversal

```text
Real destination workgroups:
    traverse real sources   → D5
    traverse dummy sources  → SR3

Dummy destination workgroups:
    traverse real sources   → SR3
    do not traverse dummy sources
```

This is essentially the class separation of the split implementation, but without requiring two completely separate force-buffer passes.

Benefits:

- No dummy–dummy iteration.
- Fewer per-pair conditional branches.
- Reduced REQ loads for mixed pairs.
- Reduced divergence.
- Reduced unnecessary image traversal.

If \(R\) is the number of real atoms and \(D\) the number of dummy atoms:

\[
N_{\mathrm{dense}}=(R+D)^2
\]

\[
N_{\mathrm{useful}}=R^2+2RD
\]

The unnecessary fraction of dense candidate pairs is:

\[
\frac{D^2}{(R+D)^2}
\]

For a water molecule with three real sites and four dummy sites, that is approximately **33% of candidate pairs**.

For a system containing one-third dummy sites, approximately 11%.

This does not translate directly to equivalent speedup because the existing dummy–dummy branch already skips arithmetic. But it is a promising optimization, especially under PBC.

**Important:** keep traversal bounds uniform within each workgroup. Never introduce lane-dependent early returns across local-memory barriers.

---

## Priority 5 — Specialized non-PBC PN kernel

Most of your hydrogen-bond fitting, molecular relaxation and isolated-molecule scans do not require PBC.

The current kernels carry:

- Lattice vectors.
- Image shift calculations.
- Image indices.
- Packed image comparisons.
- Runtime PBC branching.

Even when the runtime branch is uniform, the compiler may still reserve registers for the periodic path.

I would compile the same shared source with an additional specialization:

```c
#ifdef PN_NO_PBC
    // Plain atom-index exclusion and single displacement
#else
    // Current image-aware traversal
#endif
```

This is particularly attractive because the host already compiles specialized kernels for SR3 versus SR4.

Do not create independent copies of the force law.

Measure:

- Register count.
- Occupancy.
- Device event time.
- End-to-end relaxation time.

This is an optimization hypothesis, not a measured speedup.

---

## Priority 6 — Optimize SR3 arithmetic without changing the physics

The current SR3 implementation is mathematically good, but contains repeated operations that could be moved outside the inner loop.

For example:

```c
const float irc = sqrt(iSRcut2);
const float u   = r/R0;
```

and:

```c
1.0f/(R0*R0)
```

### Possible improvements

- Precompute `1/R0` for each dummy type.
- Precompute `1/SRcut`.
- Reuse the squared distance already calculated for cutoff rejection.
- Reuse the reciprocal of `1+v²` for both sech and tanh.
- Skip SR3 evaluation for exactly zero interaction amplitudes.
- In the split kernel, reject using squared distance before invoking the SR3 evaluator.

The split SR kernel currently calls `SR_EVAL` directly, while the fused implementation already performs a squared-distance cutoff check first.

For systems where most real–dummy pairs are outside the cutoff, this is attractive.

### What I would not do yet

I would not immediately replace:

```c
exp()
sqrt()
```

with:

```c
native_exp()
native_rsqrt()
```

Nor globally enable aggressive relaxed math.

First quantify the cost of the transcendental functions and test the numerical consequences. Short-range hydrogen-bond forces and near-cancellation at minima deserve more care than raw throughput benchmarks.

---

## Priority 7 — Spatial acceleration for large systems

The real–dummy SR interaction has a strict cutoff of 4 Å.

Nevertheless, your current evaluation remains dense:

\[
O(N^2N_{\mathrm{images}})
\]

For large molecular assemblies, a cell list or Verlet list could substantially reduce mixed-pair work.

I would initially apply spatial acceleration **only to the mixed SR3 channel**, retaining the dense D5 reference.

Why?

- SR3 is exactly zero beyond its cutoff.
- Therefore neighbor-list acceleration need not introduce any physical approximation.
- Real–real Coulomb is long-ranged and cannot simply be truncated without changing the model.
- Dense tiled evaluation may remain faster for small systems.

A particularly suitable approach for FireCore would be a **tile-based neighbor list** rather than an arbitrary per-atom list. Keep your 32-lane contiguous tiles and reject spatially separated tile pairs.

This preserves the current coalesced loads and gather-based design.

---

# 6. CPU performance opportunities

There is one particularly obvious inefficiency.

Inside the CPU shared PN evaluation, for every candidate atom pair:

```cpp
bool exclimg[512];
for(int q=0;q<512;q++) exclimg[q]=false;
```

Then the code searches the exclusion row again.

`@/home/prokop/git/FireCore/cpp/common/molecular/PNNonBond.h:52-74`

For an isolated 1000-atom system, this represents up to approximately 512 MB of logical clearing work per evaluation before considering compiler optimization and dummy-pair skips.

Yet the exclusion row contains at most 16 entries, and the packed image format supports at most 127 images.

This is unnecessary.

I would replace it with the same sorted exclusion merge traversal already used on GPU.

For non-PBC:

```cpp
int jex = exclRow[0];

for(int j=0; j<natoms; j++){
    // Advance exclusion cursor only when necessary
    ...
}
```

For PBC, compare the packed atom/image key directly.

This should:

- Remove the repeated temporary-array initialization.
- Remove repeated exclusion-row scans.
- Improve CPU cache behavior.
- Make CPU and GPU exclusion semantics easier to compare.
- Simplify subsequent SIMD optimization.

I consider this the highest-priority CPU performance improvement.

---

# 7. Documentation discrepancies

Both documents should eventually be updated again, because some statements are stronger than the current implementation supports.

### User guide

`@/home/prokop/git/FireCore/doc/Topics/HbondEpair/UserGuide_PN_MMFF_UFF.md`

The path matrix currently describes CPU and C++ GPU periodic PN support as `YES`.

I would distinguish:

- Periodic PN pair evaluator implemented.
- Periodic exclusion packing validated.
- Periodic PN kernel verified against oracle.
- Production periodic relaxation verified end-to-end.

These are four different levels of qualification. The CPU dispatch issue directly contradicts the blanket `YES`.

### Topical audit

`@/home/prokop/git/FireCore/doc/topical_audit/hbond_epair_correction.md`

The following statements need qualification:

- The correctness checkpoint is now committed as `fa71f043`, not uncommitted.
- Older FIRE terminology should distinguish chunked damped MD from FIRE.
- The legacy xylitol failure is described both as open and corrected.
- The PN pair kernel does not implement the same pair-force cap as the legacy LJ kernel.
- The MMFF force-only path is not completely state-neutral.
- Typed topology parity does not establish full combined force parity.
- Periodic CPU PN evaluation needs dispatch correction, not merely more tests.

---

# 8. Recommended implementation order

I would separate this into three independent campaigns rather than another large combined rewrite.

## Phase A — Numerical correctness

1. Fix MMFF `cleanForceMMFFf4` padded writes.
2. Separate MMFF force limiting from velocity damping.
3. Fix CPU periodic PN dispatch in both force fields.
4. Correct UFF OpenMP reduction and nonbonded energy accumulation.
5. Make nonfinite convergence checks fail loudly.
6. Implement state-neutral MMFF force-only assembly.

No performance-oriented changes to pair laws in this phase.

## Phase B — Low-risk performance improvements

1. Eliminate proven redundant force clearing.
2. Cache exclusion cursors in registers.
3. Remove the CPU `exclimg[512]` initialization.
4. Reduce `cvf` on GPU and brake selected replicas without velocity downloads.
5. Benchmark isolated versus periodic specialization.

## Phase C — Structural kernel optimization

1. Class-specialized fused real/dummy traversal.
2. SR3 parameter precomputation.
3. Alternative exclusion memory layout.
4. Tile-based neighbor lists for large short-range systems.
5. Select fused/split dispatch based on measured workload characteristics.

For all performance changes, preserve the existing pair kernels as the numerical reference and compare one structural change at a time.

---

# Final assessment

**I would keep the existing PN force-field architecture.** The spherical SR3 correction, explicit dummy topology, H2-modified Morse potential, contiguous dummy tail, gather-based OpenCL design and shared UFF/MMFF nonbonded evaluator are all sensible engineering decisions.

The fresh GPU numerical results are particularly encouraging.

However, I would not yet call the complete implementation production-qualified for arbitrary configurations.

The most important findings are:

- **A reproduced out-of-bounds GPU force-clear write.**
- **A reproduced MMFF integration force-limit/damping collision.**
- **CPU periodic paths that select legacy LJ instead of PN.**
- **Incorrect UFF OpenMP reduction semantics.**
- **Significant avoidable GPU synchronization and CPU exclusion-processing overhead.**

My recommendation is to address Phase A first, then optimize the surrounding GPU execution infrastructure before attempting any aggressive mathematical optimization of the actual hydrogen-bond potential. That is where I expect the best combination of reliability and performance improvement.

---

# Resolution status (2026-06-25, commit `79f10be0`)

*This section tracks which review findings are corrected and which remain open. The review body above is preserved as a historical snapshot.*

## Correctness issues — resolution

- [x] **CRITICAL — `cleanForceMMFFf4` OOB writes — FIXED.** Kernel `iG>=nvec` guard + exact host rounding in `OCL_MM.h`. Regression `test_mmff_cleanforce_padding.py` PASS (proven to catch the unguarded kernel: 23 overwritten guard rows without the fix).
- [x] **HIGH — MDpars force-limit/damping collision — FIXED.** Unified ABI `MDpars=(dt, Flim, vdamp, cf)` in `relax_multi.cl` (matching UFF.cl), host writers in `MolWorld_sp3_multi.h` (init/evalVF/evalVF_new/run_uff_ocl) and `pyBall/OCL/MolecularDynamics.py`. Force cap and velocity damping are now independent. Regression `test_mmff_mdpars_abi.py` PASS (all four ABI semantics verified on the real kernel).
- [x] **HIGH — CPU periodic evaluation bypasses PN — FIXED.** PN gate hoisted before the `bPBC` branch in all 4 dispatch sites in `MolWorld_sp3.h` and in `UFF::run`/`run_omp`. Root-cause fix: `nPBC` was never propagated to per-system forcefield objects — now copied in `makeMMFFs` and `MMFFsp3_loc::clone`. Regression `test_uff_cpu_pbc_oracle.py` PASS: CPU serial matches explicit-image oracle to 1.8e-10 eV/Å.
- [x] **HIGH — UFF CPU OpenMP reduction — FIXED.** cvf components un-permuted to the serial contract `(x=<f|v>, y=|v|^2, z=|f|^2)`; `Enb` reduction race removed; bonded interaction loops now gated by `bDo*` flags (previously evaluated even when disabled — OMP-vs-serial max|dF| was 1.6 eV/Å, now exactly 0.0).
- [x] **HIGH — NaN-as-convergence — FIXED for UFF, PARTIAL for MMFF.** `run_uff_ocl` now exits loudly with atom/iteration identification; silent NaN-zeroing in `UFF.cl` integration removed. Regression `test_uff_gpu_nan_failoud.py` PASS (child process rc=1 on injected NaN). **Still open: MMFF `evalVFs()` maximum-reduction has no nonfinite detection.**
- [x] **MEDIUM — force-only state neutrality — FIXED.** Kernel `dt=0` early-exit skips dynamics accumulation entirely (cvf round-trip dropped); CPU branch of `eval_force_MMFF` now includes PN-gated nonbonded evaluation. Additional root cause found during verification: legacy `setNonBond` forced `bSubtractAngleNonBond` on, double-counting 1-3 terms under exclusion2 (max|dF| was ~10 eV/Å CPU-vs-GPU) — now uses `setNonBondStrategy(..., bExclusion2)`. Regression `test_mmff_eval_force_parity.py` PASS: CPU-vs-GPU max|dF|=3.8e-6, NB contribution agrees to 1.4e-8, repeated evaluation bit-identical, positions unmoved.

## Benchmarks — completed results

- [x] **PN kernel numerical validation (done in review, SR3+H2, RTX 3090, float32 vs float64 oracle):** worst energy error 5.85e-6 eV/replica, worst force component 6.22e-8 eV/Å, net-force residual 4.96e-7 eV/Å. Both fused and split kernels pass.
- [x] **Fused-vs-split timing (done in review, device-event profiling, median of 50):** small isolated 33 sites — equal (19.46 µs); 256 replicas — equal (~21.4/21.5 µs, i.e. 256 replicas cost only ~10% over 1 → severe GPU underutilization); small periodic — fused wins 12% (37.9 vs 42.9 µs); large isolated 257 sites — split wins 10% (92.7 vs 103.4 µs). **Conclusion: keep both implementations.**
- [x] **Post-fix regression suite — 13/13 PASS on RTX 3090:** `test_uff_multireplica_scan_parity`, `test_uff_chunk_brake`, `test_mmff_chunk_remainder`, `test_cpp_getmmff4pn_parity`, `test_mmff_mdpars_abi`, `test_mmff_cleanforce_padding`, `test_uff_pn_gpu_torsion`, `test_uff_bond_orders`, `test_topology_typed`, `test_uff_pn_build`, `test_uff_gpu_nan_failoud`, `test_uff_cpu_pbc_oracle`, `test_mmff_eval_force_parity`.
- [x] **UFF CPU parity after run_omp fix:** serial-vs-OMP exact (0.0), serial-vs-oracle 1.8e-10, GPU-vs-oracle 2.1e-8 eV/Å.

## Open issues — still to do

### Implementation (small, localized)
- [x] **MMFF `evalVFs()` nonfinite detection — DONE (was already fixed in `79f10be0`, now regression-proven).** The active reduction path `evalVF_new()` checks every GPU `cvf` entry and exits loudly; only the dead/commented legacy `evalVF` lacks it. Regression `test_mmff_gpu_nan_failoud.py` PASS: child rc=1 with `ERROR evalVF_new(): nonfinite GPU reduction input in replica fire[0] ...` on injected NaN positions.
- [x] **End-to-end periodic PN relaxation through C++ — DONE (2026-06-25).** `test_uff_pbc_e2e_relax.py` PASS: production multi-step GPU relaxation of distorted H2O under nPBC=(1,1,0) with bonded terms ENABLED (the production Hamiltonian) — finite throughout, Fmax reduced, CPU-vs-GPU forces at the relaxed pose agree. Exercises image-aware exclusion packing, pbcshifts sizing, lvec upload, chunked loop and force assembly in one chain.
- [x] **PN + surface/GridFF — DONE (guard, 2026-06-25).** `validatePNActiveForEval` already rejected `bSurfAtoms`; now extended to `bGridFF` and additionally called from `run_uff_ocl` (previously the UFF GPU relaxation path skipped validation entirely). Compile-verified; runtime trigger not separately tested (no PN+surf fixture exists — the point is that there must never be one).

### Scientific validation (Section 2 items — none done yet)
- [ ] **A. Fitting-vs-intramolecular validation** — HCOOH alone is insufficient; test HCONH2, ethylene glycol, xylitol, peptides, nucleobases: relaxed monomers with/without SR3 and H2 separately, identical bonded parameters. Do NOT indiscriminately exclude all 1-4 interactions.
- [ ] **B. UFF↔MMFFsp3 transferability** — three-tier comparison: rigid scan / dummy-relaxed scan / fully-relaxed scan, to quantify how much apparent H-bond attraction comes from artificial dummy flexibility.
- [-] **C. Periodic electrostatics convergence — OMITTED by design decision (Prokop, 2026-06-25).** Not related to the H-bond correction itself — it is a general finite-image electrostatics question to be handled on a different path. Worth documenting, not worth measuring here.
- [x] **C2. Position wrapping — DESIGN DECISION (Prokop, 2026-06-25): NO explicit atom wrapping.** Documented as intended behavior, not a defect to fix. The real physical requirement behind the concern is instead: **no systematic drift forces** — the forcefield must conserve linear and angular momentum (Newton's 3rd law incl. epair recoil and pi-vector torques) so atoms are not spuriously propelled. Verified separately in the momentum-conservation validation.
- [x] **D. Finite-difference force validation matrix — DONE (2026-06-25) `test_uff_pn_force_validation.py` PASS.** FD central-difference consistency of the oracle: max|F_analytic - F_fd| = **9.6e-10** isolated / **6.1e-11** under PBC (covers real atoms AND epair dummies; transfers to production via the 1e-10 oracle parity). Isolated-system invariants on production forces: net force 0, net torque **2.2e-19** (CPU) / 4e-11 (GPU), translation invariance 1.3e-18, rotation equivariance 2.8e-18 (CPU machine precision; GPU at float32 noise ~5e-10). **New finding:** production does NOT wrap positions into the home cell — lattice-shift(+L) sensitivity is 5.5 eV/A identically on CPU and GPU (finite-image artifact, NOT a force bug — both backends implement the same finite-image model). Recorded as open issue below.

### Performance (Section 5/6 items — deliberately NOT in the correctness commit)

> **Ownership note (2026-06-25): a parallel agent works on the performance items. Do NOT duplicate P1-P7 here.**
> This thread owns: scientific validation (A-D) and the small implementation gaps above.
> Before prioritizing by arithmetic: measure first — the CPU exclusion item showed a predicted large win collapse to 1.05×.
- [x] *(perf agent)* **P1: GPU-side `cvf` reduction — DONE with explicit caveats (2026-06-25).**
  - **What/why:** added `reduceClearCVF` + `applyBrakes` to both canonical kernels (`relax_multi.cl`, `UFF.cl`) and wired them through `OCL_MM.h`/`OCL_UFF.h`/`MolWorld_sp3_multi.h`. At each chunk boundary the GPU now reduces the per-vector `cvf=(|f|^2,|v|^2,<f|v>)` accumulators, clears them in place, and downloads only one `float4` summary per replica; the host FIRE update itself (`nacc` normalization, adaptive dt/damping, one-shot boundary brake, MDpars ABI) is intentionally unchanged. Brakes upload a per-replica mask and zero velocities on GPU instead of doing a full velocity host round-trip. Purpose: remove PCIe transfer/synchronization overhead, not redesign the integrator.
  - **Traffic actually removed in the xylitol benchmark** (256 replicas): MMFF `nvec=59` avoids a 483,328 B `cvf` download+zero-upload round-trip per chunk and downloads 4,096 B instead (**~118× less cvf traffic**); UFF `nvec=37` avoids 303,104 B and downloads 4,096 B (**~74× less**). If any replica brakes, the same full-array velocity round-trip is replaced by a 1,024 B mask upload. The earlier "~2 MB / 257×" statement was a larger-scale estimate, not this benchmark.
  - **Measured end-to-end** (`bench_md_e2e.py xylitol on 256 1000 20`, RTX 3090, production PN split path): MMFF **51.2 → 42.0/40.5 µs/step** in two post-change runs (**~1.22–1.26×**); UFF **81.2 → 69.9/65.8 µs/step** (**~1.16–1.23×**). The baseline is only one recorded run, so treat these as measured estimates rather than tight error bars. End-to-end speedup is much smaller than traffic reduction because force evaluation, kernel launches, and the remaining chunk synchronization dominate.
  - **Validation PASS:** opt-library rebuild; `test_mmff_chunk_remainder.py`; `test_uff_chunk_brake.py` strengthened to two replicas — braked replica exactly zero, zero-initial unbraked replica remains nonzero (`vmax0=0`, `vmax1=0.1809`), proving replica-selective `applyBrakes`; `test_mmff_gpu_nan_failoud.py`; `test_uff_gpu_nan_failoud.py`; `test_uff_first_call_distinct_poses.py`; `test_uff_pbc_e2e_relax.py` (300-step production `scan_relaxed` under PBC, final-pose CPU-vs-GPU `max|dF|=2.352e-6 eV/Å`).
  - **Integration bug found and fixed during validation:** moving UFF reduction/brake setup out of `run_uff_ocl()` initially exposed `CL_INVALID_KERNEL_ARGS` in `scan_relaxed`, because `setup_kernels()` can leave non-null task pointers whose arguments were never bound. Update/reduction/brake arguments are now bound once in `setup_UFF_ocl()` (outside the MD loop); the PBC e2e scan validates this path.
  - **Controversial/risky aspects, not hidden:** (i) GPU tree reduction changes floating-point addition order, so trajectories are **not bitwise identical** to the old CPU serial reduction even though the mathematics is equivalent; strict golden-trajectory tests may need tolerances. (ii) Host `avel` mirror arrays are no longer synchronized as a side effect of braking; correct velocities are available only after explicit download. `scan_relaxed` already zeroes/uploads velocities per batch and the brake regression explicitly downloads, but any caller assuming fresh host mirrors without download would be wrong. (iii) The reduction uses a fixed 128-lane workgroup even for 37–59-vector molecules; correct and small, but not yet tuned. (iv) No proof of bitwise trajectory equivalence exists — acceptance rests on semantic regression tests and production e2e validation, not bit parity.
- [x] *(perf agent)* **P2: eliminate proven-redundant force-clear kernels — DONE with explicit caveat: end-to-end win is not measurable in the xylitol batch benchmark (2026-06-25).**
  - **Dispatch/write-semantics audit:** UFF native nonbond, UFF GridFF, and UFF surface kernels **accumulate** into `fapos` (`forces[...] += fe`), so `clear_fapos` is *not* redundant there. UFF fused PN overwrites every active atom row (`aforce[iav]=fe`); UFF split PN real-pass overwrites real rows and writes exact zero to dummy rows, then the SR pass accumulates. Therefore `clear_fapos` is proven redundant only for UFF PN fused/split dispatch with nonbonded enabled. UFF angle/dihedral/inversion kernels overwrite every valid referenced `fint` slot each step; however `fint` clearing is still required whenever a referenced channel is dynamically disabled, otherwise stale forces would be assembled. UFF bonds never use `fint` (they accumulate directly to `fapos`).
  - **MMFF audit:** production `run_ocl_opt()` already used overwrite-initialization through `enqueueMMFFNonbonded()` and did not launch a separate clear when nonbonded was enabled. The actual redundancy was in legacy/force-only paths: `eval_MMFFf4_ocl()` and `eval_force_MMFF()`. MMFF nonbond kernels (legacy, ex2, fused PN, split-real pass, and GridFF variants) overwrite atom rows; `getMMFFf4(PN)` overwrites every pi row and all four sigma+pi recoil slots for every node, including invalid-neighbor slots (they are written as zero because local `fbs/fps` are initialized before neighbor loops). Thus the full owned force/recoil state is rewritten without a separate clear when nonbonded is enabled.
  - **Implemented:** UFF `clear_fapos` is skipped only when `bNonBonded && sr_model!=0` (PN overwrite dispatch); legacy/non-PN/surface/GridFF and nonbonded-off paths still clear. UFF `clear_fint` is no longer unconditional inside `OCL_UFF::eval()`; it is enqueued only when assembly is enabled and a nonzero-count channel is disabled (`angles`, `dihedrals`, or `inversions`), which is exactly the stale-slot case. MMFF force-only now centralizes initialization through `enqueueMMFFNonbonded()` (which still enqueues `cleanForceMMFFf4` when `bNonBonded=false`), and the legacy per-step `cleanForceMMFFf4` was removed because the first nonbond kernel overwrites atom rows before `getMMFFf4(PN)` overwrites pi/recoil rows.
  - **Validation PASS:** `test_pn_overwrite_nan.py` — NaN-poisoned `aforce`, no preceding clear, fused and split PN both leave all owned atom rows finite and nonzero; pi rows are explicitly outside the nonbond ownership domain. `test_uff_clear_redundancy.py` — NaN-poisoned `fint` result is finite and bitwise identical to the zero-initialized reference on HCONH2 (all angle/dihedral/inversion channels present); production dynamic angle-disable then matches CPU with `max|dF|=4.461e-6` while the stale-angle signal is 6.402 eV/Å. `test_mmff_eval_force_parity.py` PASS (`max|dF|=3.814e-6`, repeated force-only evaluation bit-identical, zero displacement). `test_mmff_chunk_remainder.py` PASS. `test_uff_multireplica_scan_parity.py` PASS (`max|dF|=1.153e-5`). `test_uff_pbc_e2e_relax.py` PASS after 300 production GPU steps (`max|dF|=2.352e-6` at the relaxed pose).
  - **Measured performance reality check:** repeated `bench_md_e2e.py xylitol on 256 1000 20 uff` after P2 gave **68.98, 71.43, 66.27 µs/batch-step** (mean **68.89**) versus the two P1 measurements **69.93, 65.80** (mean **67.87**). Thus there is **no statistically meaningful end-to-end improvement** on this large-batch xylitol workload; the removed kernels are small compared with the dense nonbonded evaluation and asynchronous launch overhead. MMFF production timing is unchanged by construction because `run_ocl_opt()` already avoided the redundant clear. P2 is still retained because it removes provably useless memory writes/kernel launches and simplifies force-only dispatch, but it must not be represented as a demonstrated large-batch speedup.
  - **Residual risks:** correctness depends on the ownership invariant “first enabled nonbond writer overwrites all atom rows; bonded kernel overwrites all remaining rows/slots.” Future kernels that become additive must re-enable explicit clearing or the dispatch predicate will be wrong. The UFF dynamic-disable logic conservatively clears `fint` whenever a nonzero-count channel is off, even if it was off from the start and no stale data exists; this costs a little performance but is deliberately safe.
- [x] *(perf agent)* **P3: exclusion cursor caching in registers — DONE: split real-nonbond −9.3%, fused −11.4% kernel time, interleaved drift-controlled measurement (2026-06-25).**
  - **What/why:** in `relax_nonbond_pn.cl` the per-pair statement `int jex = excl[iex]` was hoisted out of the inner pair loop in both affected kernels — the fused `PN_EX2_TILE_TRAVERSE` macro (non-PBC and PBC branches) and the split real-real kernel `getNonBondReal_ex2`. The cursor is loaded once per destination row before the traversal starts and then carried in a register across the whole row. Correctness rests on a monotonicity invariant: within one thread the source index `ja` increases strictly monotonically through the entire row traversal (across all tiles and images), and exclusion rows are sorted atom-major/image-minor (`pn_excl_less`), so the cursor only ever needs to advance forward — restarting it per pair was pure redundant work. The per-pair skip semantics are unchanged: advance while `jax<ja`, stop when `jax>=jlimit`, exclude on equality. Non-PBC rows store plain atom indices (high bits zero), so the image-key mask decode `jex&0xFFFFFF` is a no-op there; PBC rows use the same encoded keys as before.
  - **Why it matters:** the reload was a dependent global-memory load in the hottest loop of the dominant kernel — every candidate pair had to fetch `excl[iex]` (or hit it in L1) before the exclusion test could even begin, serializing memory latency into the pair loop. Nonbond is ~45–80% of total per-step kernel time (0.05–0.13 ms of ~0.13 ms/step on waterbox 4x4x4), so this is the right place to optimize.
  - **Benchmark methodology warning (important for future work):** the xylitol end-to-end harness `bench_md_e2e.py` is **too noisy for few-percent kernel effects** — machine-state drift of ~15% was directly demonstrated: the *unchanged baseline* kernel measured 40.5 µs/batch-step in one session and 45.4–46.3 µs in a later session (same binary, same workload). An apparent "P3 regression" on xylitol MMFF (45.5–50.6 µs) was disproven by re-measuring the baseline in the same session (45.4–46.3 µs — identical within noise). All P3 numbers below therefore come from a **drift-controlled interleaved A/B benchmark**: both kernel variants compiled side-by-side in one process, alternating step-by-step (A,B,A,B,…), device-true OpenCL event times, waterbox 4x4x4 nSys=16, 60 steps after 10 warmup.
  - **Measured results (interleaved A/B, RTX 3090):** split real-nonbond kernel (production default): baseline median 0.05645 ms vs cursor median 0.05120 ms → **9.3% faster** (tight distributions, p10–p90 spread ~1%). Fused kernel: 0.12595 → 0.11162 ms → **11.4% faster**. Drift control: the SR epair kernel — bitwise unchanged, not using the modified macro — measured 1.9% faster in the B slot, i.e. run-order/clock bias accounts for at most ~2% of the effect; the corrected net gains are ≈**7.3% (split)** and ≈**9.5% (fused)**. Fused nonbond is now within ~10% of the combined split real+SR cost (0.112 vs 0.100 ms), narrowing the fused/split gap.
  - **Validation PASS:** `test_pn_overwrite_nan.py` (fused+split, overwrite contract unchanged); `test_uff_multireplica_scan_parity.py` split mode PASS (`max|dF|=1.153e-5`, identical to pre-P3) and fused-mode variant PASS (same numbers); `test_uff_pbc_e2e_relax.py` PASS (300-step production scan, final-pose CPU-vs-GPU `max|dF|=2.352e-6` — bitwise the same value as pre-P3); **`test_pbc_excl_compose.py` PASS — the decisive test for this change**: GPU-vs-oracle agreement max|dF|≈1e-10/1e-11 on PBC water with image-encoded exclusion keys, plus wrap-invariance, run in fused mode — i.e. it directly exercises the image-encoded cursor traversal across tile/image boundaries; `test_pn_eval_contract.py` PASS.
  - **Residual risks:** (i) correctness depends on the monotonic-`ja` traversal invariant — any future reordering of the tile/image loops (e.g. P4 class specialization, neighbor-list traversal) must re-check or reset the cursor per segment; this is now a non-obvious coupling between traversal order and exclusion logic, documented here and in the kernel comments. (ii) Register pressure increases by one live integer per thread — trivial, but the fused kernel is already register-heavy; no occupancy regression was measured (kernel got faster, not slower). (iii) The exclusion-layout transposition idea (`[system][16][atom]` coalesced) is now less attractive: with the cursor in a register, each row reads each exclusion entry at most once per traversal instead of once per pair, so the remaining traffic is small; not pursued.
- [x] *(perf agent)* **P4: class-specialized fused traversal — IMPLEMENTED, MEASURED, and REVERTED as a proven regression (2026-06-25). Valuable negative result — do not retry without a different mechanism.**
  - **Implementation (since reverted):** dummy destinations were restricted to real sources via a workgroup-uniform tile bound (`jlimWG = idum0` for all-dummy workgroups, exploiting sorted lanes so barrier trip counts stay uniform) plus a per-lane `jlimLane` pair guard. Correctness was exact by construction and verified: oracle PBC tests bitwise-identical (`|dE|=5.163e-13`), scan parity and overwrite contract unchanged — skipped pairs are exactly zero in the physics.
  - **Measured non-PBC: 0.0% — no effect** (interleaved A/B, waterbox 4x4x4, fused kernel: 0.11162 vs 0.11162 ms). Analysis: dummy-dummy pairs already early-out in `evalPNPairImage_pn` before any expensive arithmetic (no exp/sqrt, no SR record fetch), so the skipped work was only cheap loads/compares in a kernel bound by real-real D5 and mixed SR3 arithmetic. The "33% of candidate pairs" arithmetic in the roadmap overestimates the win because it counts pairs, not cost.
  - **Measured under PBC(1,1,1): 15.7% SLOWER** (2.0285 → 2.3475 ms median; even the B-slot best 2.1432 ms is worse than A's median, and the A/B slot-ordering bias measured in P3 favors B by ~2% — true regression ≈8–18%). Hypothesis: extra live registers (`jlimWG`/`jlimLane`/bound logic) in the deep image-loop nest reduce occupancy, or the dynamic bounds inhibit loop optimization. Mechanism unproven — but the measurement is decisive either way.
  - **Lesson recorded:** in these tiled kernels the bottleneck is arithmetic on surviving pairs, not traversal of cheap-skipped pairs; adding register pressure to skip cheap work is a net loss under PBC. The split kernel already avoids dummy-dummy traversal by construction (separate range-limited passes) *without* per-lane dynamic bounds — that is the better design pattern. Kernel was reverted to the exact P3 state (`git diff` verified: only the cursor hoisting remains).
- [ ] *(perf agent)* **P5: non-PBC specialized kernel compilation** (`PN_NO_PBC`), measuring registers/occupancy — hypothesis only, not measured.
- [x] *(perf agent)* **P6: squared-distance pre-filter in the split SR kernel — DONE: +12.2% (SRcut=1.5) / +3.9% (SRcut=4.0) SR-kernel speedup; remaining arithmetic items deliberately skipped (2026-06-25).**
  - **What/why:** `addEpairPN_ex2` in `relax_epair.cl` previously invoked `SR_EVAL` for every non-excluded real-dummy pair; for SR3 the evaluator's own cutoff test comes only *after* `r=sqrt(r2)`, so out-of-cutoff pairs paid a sqrt plus evaluator entry for nothing. Added a squared-distance pre-filter `if(dot(dp,dp)*iSRcut2 < 1.0f)` before `SR_EVAL` in both the non-PBC and per-image PBC branches — the exact same test the **fused kernel already uses in production** (`evalPNPairImage_pn` line ~212) and the same form as SR4's internal test. Boundary-shell semantics: for SR3 the internal test is `x=r*irc>=1` (post-sqrt rounding), which can differ from the squared test in a razor shell of width ~1e-7 relative — measure-zero in practice, both energy and force vanish continuously at the boundary (`S∝(1-x)²`), and the change makes split/fused boundary-consistent with each other. Validation confirms no fixture pair sits in the shell (values bitwise-identical, below).
  - **Measured results (interleaved drift-controlled A/B, same methodology as P3, split SR kernel `addEpairPN_ex2`, waterbox 4x4x4 nSys=16, RTX 3090):** SRcut=1.5: 0.04781 → 0.04198 ms → **12.2% faster**. SRcut=4.0 (production-like): 0.05010 → 0.04813 ms → **3.9% faster** (both tight distributions, ~1% p10–p90).
  - **Key structural insight (informs P7):** at SRcut=1.5 nearly *all* pairs are rejected by the pre-filter, yet the kernel speeds up only 12% — i.e. **the SR kernel cost is dominated by tile traversal (local-memory staging, barriers, exclusion-cursor logic), not by pair evaluation**. Consequently further arithmetic micro-optimization of the evaluator cannot pay off in the split kernel; the only large remaining win is reducing traversal itself (P7 neighbor lists, or class-restricted source ranges).
  - **Other P6 arithmetic items considered and deliberately skipped:** (i) precomputing `1/R0`/`1/SRcut` changes float rounding (division→reciprocal-multiply) — breaks the carefully maintained CPU/GPU parity chain for near-zero gain; (ii) reusing `1/(1+v²)` for sech/tanh in SR3 — the compiler already CSEs identical expressions (sound even in strict FP), nothing to gain; (iii) `H==0` early-out in SR3 — bitwise-exact but pointless: zero-amplitude pairs are already excluded by the class structure (real-dummy only, `wreal` selection); (iv) `native_exp`/fast-math — excluded by the roadmap itself.
  - **Validation PASS:** `test_pbc_excl_compose.py` — oracle values bitwise-identical to pre-P6 (`|dE|=5.163e-13` sr4, `max|dF|=6.651e-10` sr3, same numbers as P3 run); `test_uff_multireplica_scan_parity.py` split mode PASS (`max|dF|=1.153e-5`, identical to pre-P6 — confirms no boundary-shell flip in production scan configurations); `test_pn_overwrite_nan.py` rerun PASS. Note scan parity exercises the split SR path with SRcut=4 production parameters, which is exactly where the pre-filter matters.
  - **Residual risks:** none identified beyond the documented razor-shell semantics now shared with the fused kernel; the change adds one `dot`+multiply per candidate pair for in-cutoff pairs (compiler may CSE with the evaluator's own `dot` since both are inlined), which is included in the measured net win.
- [ ] *(perf agent)* **P7: tile-based neighbor lists** for large systems (SR3 channel only — exact, since SR3 is strictly zero beyond 4 Å; real-real Coulomb stays dense).
- [x] **CPU `exclimg[512]` removal — DONE (2026-06-25), with measured reality check.** Replaced with cursor-merged small list (exclusion rows are sorted atom-major/image-minor by `pn_excl_less`, `ipbc` increases monotonically through the image nest). Head-to-head benchmark (200 atoms, nPBC=(1,1,1), 27 images, same binary both versions): **bitwise-identical output (dE=0, max|dF|=0)** but speedup only **1.05×** (11.99 → 11.47 ms/eval) — the review's "~512 MB clearing" arithmetic overestimated the win because the 512-byte bitmap stays cache-hot when reused every pair; runtime is dominated by exp/sqrt pair evaluation. Still worthwhile: exact results, less memory traffic, removes the silent `ipbc>=512` → index-0 fallback. Lesson: validate performance arithmetic with measurement before prioritizing.

### Benchmarking debt
- [ ] The `fa71f043` kernel edits (padded lanes, barriers, image-aware exclusions) are **correctness-verified but never performance-benchmarked** — no zero-cost claim. **(belongs to the performance agent)**

## Momentum/drift validation and design decisions C, C2 (2026-06-25)

### Design decisions (user, 2026-06-25) — document only, do not implement
- **C (periodic electrostatics convergence):** OMITTED. The finite-image periodic sum is not
  converged Ewald — that is a design decision to be confronted on a different path, not a
  defect of the H-bond correction. Documented here; not measured, not handled.
- **C2 (no atom wrapping):** production never wraps positions into the home cell, and we do
  NOT want explicit wrapping — design decision. Consequence: lattice-shift invariance does
  not hold (measured: +Lx shift changes forces by 5.5 eV/Å, identical CPU/GPU — a model-level
  finite-image artifact, not an implementation bug). Harmless for relaxations that stay
  within ~1 cell; long PBC MD remains ill-defined in this respect by choice.
- **In place of wrapping, the requirement is absence of drift:** no systematic forces that
  erroneously propel atoms — Newton's 3rd law incl. epair recoil, linear and angular
  momentum conservation. Validated in `test_drift_momentum.py`:

### Momentum conservation results (HCONH2, full production forcefield, PN+epair+bonded)
| check | UFF CPU | UFF OMP | UFF GPU | MMFF CPU | MMFF GPU |
|---|---|---|---|---|---|
| net force | 2.0e-15 | 1.8e-15 | 1.0e-6 (f32) | 5.9e-16 | 1.7e-7 (f32) |
| net torque (atoms) | 2.4e-15 | 1.6e-15 | 6.9e-7 (f32) | 9.1e-4 | 9.1e-4 |

- **Linear momentum: exactly conserved everywhere** — no linear drift forces. Newton's 3rd
  law holds including epair recoil and the exclusion-corrected pair sums.
- **UFF angular momentum: exact** — UFF has no pi system, atoms are the only DOFs.
- **MMFF atomic torque 9.1e-4 ≠ 0 but identical CPU/GPU** — structural, not noise:
  pi vectors are independent orientational pseudo-DOFs in the pseudo-dynamics, so angular
  momentum is partitioned between atomic rotations and pi orientations. Instantaneous
  atoms-only torque need not vanish; the partition is consistent across backends.
  Regression enforces backend consistency (CPU≡GPU) rather than zero.

### NEW OPEN ISSUE — MMFF CPU-vs-GPU bonded-energy mismatch on pi-conjugated systems
- HCONH2: CPU E=+0.415 vs GPU E=-3.610 eV with nonbonded OFF (4.02 eV gap); forces match
  exactly (max|dF|~1e-6), nonbonded energy accounting is consistent — the discrepancy is in
  **bonded energy accounting, pi-systems only** (water/sp3 unaffected: parity test passes).
- Not PiPiI (disabling it changes neither side); no accumulation across repeated evals;
  all energy lands in atom slots (pi slots carry zero).
- **Impact:** forces and relaxation unaffected (forces agree). But energy comparisons across
  different pi-conjugated systems are unreliable on GPU until fixed. Relevant to validation
  item B (UFF↔MMFF transferability) — energies must be compared CPU-vs-CPU or UFF-vs-UFF.
- Needs per-term energy decomposition (Eb/Ea/Eps/EppT/EppI) CPU-vs-GPU on a pi system.
