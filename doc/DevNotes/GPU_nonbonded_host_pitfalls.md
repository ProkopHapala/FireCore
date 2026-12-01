# GPU nonbonded host-integration pitfalls (MMFF OpenCL pipeline)

Hard-won lessons from integrating the PN (epair/short-range) nonbonded kernels into both
OpenCL hosts (C++ `MolWorld_sp3_multi`/`OCL_MM` and python `pyBall/OCL/MolecularDynamics.py`).
Most of these cost hours of debugging because failures are **silent**: OpenCL kernel launches
return error codes that are easy to drop, buffers can be stale or never uploaded, and the
pipeline readback lag makes correct kernels look broken. Read this before touching any
nonbonded kernel wiring.

## 1. Force cleaning is fused into the first force-field kernel — ordering is a hard contract

The pipeline has **no separate force-zeroing pass in production** for performance reasons.
Cleaning is fused into kernel semantics (documented in `relax_multi.cl` itself):

```c
aforce[iav] = fe;    // If we do run it as first forcefield, we can just store force (no need to clean it before)
//aforce[iav] += fe; // If we don't run it as first forcefield, we need to add force to existing force
```

The contract:

| kernel | write semantics | rows covered |
|---|---|---|
| nonbonded (`getNonBond*`, `getNonBondPN_ex2`, `getNonBondReal_ex2`) | **overwrite `=`** | atom rows `[0:natoms]` only |
| `addEpairPN_ex2` (split SR gather) | **accumulate `+=`** | atom rows |
| bonded `getMMFFf4` | **accumulate** (reads `aforce[iav]` then writes back) | atoms **and** pi rows `[natoms:nvecs]` |
| `updateAtomsMMFFf4` (move) | reads forces, integrates, writes back recoil-adjusted `fe0+frec` — does **not** zero | atoms and pi rows |
| `cleanForceMMFFf4` | zeroes everything (incl. `fneigh`) | all rows |

Consequences:

1. **The nonbonded kernel must run FIRST in the iteration**, before bonded. If bonded runs
   first, the nonbonded overwrite *erases* the bonded contribution on atom rows.
2. **Split mode ordering**: real-only pass (overwrite) must complete before the additive SR
   gather (`+=`). Enqueue order on the in-order queue guarantees it. Running the gather
   twice without re-running the real pass **double-counts SR** (the dirty-buffer hazard).
3. **Pi-vector rows `[natoms:nvecs]` are never written by any nonbonded kernel.** They are
   only cleaned by `cleanForceMMFFf4` or by consumer-side semantics. `run_ocl_opt` does NOT
   enqueue `task_cleanF` (atom rows are implicitly cleaned by the nonbonded overwrite);
   `eval_MMFFf4_ocl` does enqueue it every iteration with the comment
   *"this should be solved inside task_move if we do not need to output force"*.
   Pi-row force accumulation across iterations is a pre-existing design question — do not
   "fix" it inside nonbonded kernels; they must stay atom-row-only.
4. **When running kernels standalone (tests!), you must run `cleanForceMMFFf4` first** or
   interpret results with the overwrite/accumulate semantics in mind. A nonbonded-only test
   after clean gives pure nonbonded forces — this is the correct validation decomposition
   (used in `test_host_isolation.py` and the python-host oracle check). Production omits the
   separate clean for performance; tests must not.

Canonical iteration order (both hosts):
```
[optional cleanForce] → nonbonded(=) → [surf] → bonded getMMFFf4(+=) → updateAtoms(move)
```

## 2. Pipeline readback lag — validation must warm up

`run()`/step pipelines enqueue asynchronously and force downloads lag kernel completion.
In the C++ multi-world the first **two** force readbacks after init are exactly zero;
correct values appear from step 2 onward, deterministically. This is not a bug and not
specific to PN. **Any validation harness must warm up ≥3 steps before comparing forces**,
or compare consistent position+force snapshots (both lag equally, so a snapshot pair is a
consistent past state). Hours were lost misreading warmup zeros as broken kernels.

## 3. useArg / kernel-setup pitfalls (C++ host, `OCL.h`/`OCL_MM.h`)

- Args are bound **once at setup time** by `clSetKernelArg` — scalars by value, buffers by
  `cl_mem` handle. Re-binding requires re-running setup or explicit `clSetKernelArg` (the
  production loop does this for `bSubtractVdW` on the bonded kernel, arg 16 — precedent for
  runtime-updated scalars).
- **Arg order must match the kernel signature exactly** — there is no compiler checking.
  `useArgBuff`/`_useArg` append in call order. A single transposed arg silently produces
  garbage physics or a dead kernel.
- `enque_raw()` returns the `clEnqueueNDRangeKernel` error code but **nobody checks it in
  most dispatch loops** (`err |=` accumulates into oblivion). A kernel with wrong/missing
  args fails `CL_INVALID_KERNEL_ARGS` at enqueue and *silently never runs* — forces come out
  as whatever the other kernels produce (e.g. bonded-only), looking almost-plausible.
  When debugging a "dead" kernel: check enqueue errors first.
- Kernel registration: `newTask(name, program, dim)` uses `task_dict.insert` which does
  **not** overwrite existing keys — a name collision silently binds the OLD task/program.
  PN kernels are created in explicit separate composed programs (`program_nonbond_pn`,
  `program_epair_sr`), never in the legacy program.
- Python host: `OpenCLBase.load_program()` short-circuits once `self.prg` is set. Additional
  programs MUST use separate explicit handles (`self.prg_pn`), never reload `self.prg`.
- pyOpenCL warns `RepeatedKernelRetrieval` when accessing `prg.kernel` per step — harmless
  for validation but cache the `cl.Kernel` object in production.

## 4. Buffer layout pitfalls — vector stride vs atom stride

- `apos`/`aforce`/`avel` use **vector stride** `nvecs = natoms + nnode` per system:
  rows `[0:natoms]` atoms, rows `[natoms:nvecs]` pi-orientation vectors.
  `REQs`/`srParams`/`neighs`/`excl` use **atom stride** `natoms`.
  The kernel computes `nvec` internally from `nDOFs=(natoms,nnode)` — **if the host's nnode
  does not match the topology the kernel assumes, every pi-row access is misaligned.**
- Per-system offsets: system `iS` starts at `iS*nvec` (vector arrays) or `iS*natoms`
  (atom arrays). Exclusions: 16 ints per atom, per-system stride `natoms*16`.
- `excl` rows must be packed **before upload** — enable `bExclusion2` before init/packing,
  not after. Rows are absolute atom IDs, sorted, -1-terminated.
- Upload coverage: verify every new buffer is in *both* the per-system upload and the bulk
  upload paths — a missing upload leaves zero-initialized device memory and silently
  zero physics for that channel.
- Verify host-mirror contents numerically before trusting device behavior
  (`gpu_srParams`/`gpu_excl` numpy views in the C++ host made this trivial).

## 5. Topology preparation pitfalls

- **nnode divergence**: for the same `water_dimer_close.mol2`, the multi-world builds
  `nnode=6` (all real atoms as nodes) while the single-world lib builds `nnode=2`
  (hydrogens as caps). Different bonded physics — **whole-system CPU-vs-GPU force
  comparison across these two hosts is apples-to-oranges** until this is understood.
- Legacy `bSubtractBondNonBond`/`bSubtractAngleNonBond` subtraction is **mutually exclusive**
  with direct exclusions — PN validation rejects the combination loudly. `setSwitches2()`
  is hazardous: `NonBonded>0` force-enables the subtraction flags; PN needs nonbonded on
  and subtraction off, which that API cannot express — use the explicit setter.
- PN layout must be enabled **before** topology construction; `sr_model` before init
  (active PN disables legacy charge transfer — D4). `sr_model=None` clears prior PN state
  by design.
- Python builder anomaly (open bug): `toMMFFsp3_loc_PN` produced `ndum=2` with
  `epairHost=[0,0]` for the water dimer (both dummies on the first oxygen) where the C++
  builder correctly produces `ndum=4` (two per oxygen). Geometrically suppresses SR-active
  pairs in python-built fixtures.

## 6. Composition and physics config

- Kernel composition is byte-exact concatenation of `EpairSR.cl` + kernel source, built
  with `-cl-std=CL2.0 -DSR_EVAL=getSR4_EF` — never preprocessor includes.
  `SR_EVAL` is a compile-time macro, never a runtime branch.
- SR amplitudes come from **unmixed** `srParams` records — never let real–real REQ mixing
  corrupt them (the A6 square-root bug: `REQ.y` already stores `sqrt(EvdW)`, mixing
  multiplies stored values directly).
- D5 damping/exponent must bind from the same config source as CPU (`ffl.Rdamp`,
  `ffl.alphaMorse` → `GFFparams`) — one source of truth. A7's standalone harness used
  different values (Rdamp=0.5, alpha=2.0); at close contact the Morse wall differs by
  a factor ~2 per unit alpha — config divergence masquerades as physics mismatch.
- Dummy charges exactly zero (D4); intramolecular eligibility purely via excl rows (D3);
  energy is HALF per directed visit, forces full endpoint contributions.

## 7. The validation decomposition that works

End-to-end whole-system force comparison is the *worst* way to validate wiring — too many
confounders (topology divergence, bonded contamination, position drift). What works:

1. Dump host-packed buffers; re-launch the same kernel standalone (pyopencl) on them —
   isolates kernel correctness from host wiring.
2. Compare against the independent numpy oracle at the same geometry — validates physics.
   (Oracle agreement achieved: 6e-6 eV C++ host, 1e-7 eV python host.)
3. Compare host per-atom energies (.w) against the standalone launch — validates wiring
   without bonded contamination (run nonbond-only after clean).
4. fused-vs-split cross-check through the real host — validates ordering/assembly
   consistency (bitwise-identical energies observed in both hosts).

See `tests/tMMFF/epair/out_a9/driver_report.txt` for the full evidence chain and
`tests/tMMFF/epair/test_host_isolation.py` for the isolation-test pattern.

## 8. Force-probe methodology — recoil assembly, Flimit clamp, and the missing bonded energy

Added 2026-12-02 after the angular-restraint debugging; full narrative in
[Hbond_epair_validation_report.md](Hbond_epair_validation_report.md) sec 3. Ironically, sec 6
above already warned that D5 parameters must have one source of truth — the python host's
`init_PN` defaults (Rdamp=1.0, alphaMorse=1.5) were exactly such a divergent source and cost
a full investigation cycle. The defaults are now fixed to production values.

- **Recoil forces are invisible until the update kernel runs.** `getMMFFf4` writes neighbor
  recoil into per-node slots of `fneigh`; only `updateAtomsMMFFf4` gathers them onto atoms via
  `bkNeighs`. After `run_getMMFFf4()` alone, `aforce` on capping atoms/dummies is exactly zero
  even when physics is perfect. Clean oracle: read the `fneigh` slots directly
  (`fneigh[host*4+slot]`, system 0) — see `tests/tMMFF/epair/probe_sigma_angle_force.py`.
- **Flimit clamp is applied BEFORE storing to `aforce`** in `updateAtomsMMFFf4` (the comment
  "store force before limit" is wrong). Force magnitudes read after update are clamped —
  a probe reading exactly `|F|=Flimit` for multiple different displacements is the signature.
  Clamping does not change equilibrium positions, only the path.
- **`getMMFFf4` accumulates bonded energy `E` and never writes it anywhere** —
  `fapos[iav] += (float4){fa, 0}`. There is no bonded-energy readout; energy probes of bonded
  terms read exactly zero regardless of displacement. Use force-FD oracles, or measure
  nonbonded-only energy via `aforce.w` (which IS written by the nonbonded kernels).
- **`evalAngleCosHalf` divides by ~2·sin(angle)** — exactly-linear angles (180°, e.g. sigma-hole
  dummies collinear with their bond) hit 0/0 NaN once stiffness is nonzero. Mitigations in place:
  skip evaluation when `apars.z==0` (exact no-op) and epsilon-regularized division. FD-verified
  exact at 150–179°.
- **Angular parameters carry a factor-4 convention**: `apars.z = 4·Kss` where Kss is the
  type-table value. When comparing against numpy oracles, use ssK=24 for Kss=6.
