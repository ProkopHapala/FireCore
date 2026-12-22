# Next steps after the T4 experiment (2026-12-22)

Review of commits `77170dfb`, `b4d2b63a`, `206ec16b`, `613fdd60`, and the tasks that follow from it.
Read together with `replica_kernel_and_thermostat_design_2026-12-22.md` (called "design doc" below; T4.x are its sections).

Goal, unchanged: maximum total sampling throughput with 4k-8k replicas of small molecules.

## 1. Review result

| Item | Status |
|---|---|
| `mdReplica` prototype | **Correct.** Re-run: forces 1e-6 eV/A, damped 200 steps 1e-6 A, thermal 20 steps 1e-6 A, chunking exact |
| Throughput, 8192 replicas | **Confirmed.** 54-56 M replica-steps/s, against 15-17 M for the tiled harness |
| Per-replica charges and SR parameters | **Work.** 1e-6 eV/A with different values in each of 16 replicas (not covered by the committed test) |
| Per-replica bonded parameters | **Silently wrong.** All replicas use the bonded parameters of replica 0; with +-20 % bond stiffness the force error is 0.06 eV/A and nothing reports it |
| Ice "thermalization anomaly" | **Not physics. Test setup bug**, see N1 |
| "Independent samples per second" | **Invalid number**, see N4 |
| C++ integration | Not started, see N3 |

## 2. Tasks, in order

### N1. Close the ice anomaly (small)

**Cause.** `replicate_params()` in `test_mdreplica_experiment.py` copies a fixed list of buffers to replicas 1+. `lvecs`, `ilvecs` and `pbc_shifts` are not in it, so these replicas have a zero lattice: all periodic images coincide, including each atom with itself, and real-atom forces are NaN. `finishForcesPN` then skips every row with a non-finite force without reporting it. Only replica 0 moves.

That explains every reported number: T_real = 300 K / (number of replicas).

| Ice, harness, dt 0.05, 300 K | non-finite replicas | T_real | T_dummy |
|---|---|---|---|
| 128 replicas, as committed | 127 | 2.3 K (= 300/128) | 299 K |
| 64 replicas, as committed | 63 | 4.7 K (= 300/64) | 300 K |
| 128 replicas, lattice copied | 0 | **301.4 +- 1.4 K** | 300.6 K |
| 192 real atoms (`ncell=2`), 32 replicas, lattice copied | 0 | **298.2 +- 1.0 K** | 299.7 K |
| C++ production path, 128 replicas | - | 297 K (T_conf 305 +- 8 K) | 300 K |

So the thermostat, recoil gather, SR cutoff and PBC code are not to blame, and the production path is not affected.

**Do:**
1. Copy `lvecs`, `ilvecs`, `pbc_shifts` in `replicate_params()`. Replace its "buffer missing - skipping" by an exception.
2. Move `replicate_params` / `replicate_state` into `MolecularDynamics.py` as one method. Other scripts need them, and logic belongs in shared modules.
3. Never freeze silently: `run_MD_PN` must raise after the run if any `aforce` row is non-finite, naming the replica and atom. Check once per call, not per step.
4. In `deferred_scientific_questions.md` mark the anomaly **RESOLVED** with this cause, and remove the ranked suspects and "no ice thermal run should be trusted".

**Tests:** ice `ncell=1`, 128 replicas: T_real and T_dummy both within 300 +- 10 K; with zeroed `lvecs`/`pbc_shifts` in replica 1 the run must raise.

### N2. Fix the C++ per-system uploads (small, real bug)

`OCLBuffer::toGPU(cpu_data, n, i0)` applies `i0` only to the GPU side; the caller must shift the host pointer. In `MolWorld_sp3_multi.h`:
- `upload_sys(isys)` (line 807, MMFF) passes unshifted host pointers for **positions, velocities, forces, constraints, lattice and the parameter arrays**. It therefore writes the data of system 0 into slot `isys`. Check every line of the function.
- `change_lvec` has the same fault for `lvecs` and `ilvecs`.
- `change_lvec` also calls `upload(ibuff_pbcshifts, pbcshifts, i0pbc)`: here `i0pbc` lands in the *count* argument, so the new shifts of system `isys` are never uploaded.

`upload_uff_sys` does it correctly (`atoms+i0a, nAtoms, i0a`); copy that pattern. The full `upload()` is not affected, so normal runs are fine; the fault appears when a single replica is updated and replicas differ. Found by reading, not yet reproduced: **write the failing test first.**

**Test:** 3 replicas with different positions, velocities, charges and lattices on the host. Call `upload_sys(1)` and, separately, `change_lvec` on replica 1; download all buffers. Replica 1 has its own values, 0 and 2 are unchanged.

### N3. Put `mdReplica` into C++ production (main task)

Follow T4.4-T4.8. Work in stages and commit each one only when its test passes.

**N3a. Shared kernel file.** Move the kernel string from the test into `cpp/common_resources/cl/mdReplica.cl`, used by both Python and C++. No second copy. The Python parity test must still pass unchanged.

**N3b. Bonded parameters.** Either index them per replica (preferred, ~3 % cost for all parameters together, T4.9 rule 4) or compare all replicas with replica 0 on upload and abort on a difference. Silent use of replica 0 is not acceptable.

**N3c. C++ mover.** Production `updateAtomsMMFFf4` differs from the harness mover: `MDpars = (dt, Flimit, damp, cf)` and no per-atom brake. Implement that order. Test against the *C++* tiled path, not the harness.

**N3d. Convergence and errors.** Write `aforce` and accumulate `cvf` as the production mover does, so `Fconv` works. Non-finite forces must abort with replica and atom index.

**N3e. Dispatch.** Explicit switch, default off. Abort with a clear message for: more than 32 real atoms, more than 32 dummies, PBC, GridFF or surface, constraints, walls, groups, and local memory above 8 kB. No silent fallback to the tiled path.

**Tests** (C++ `mdReplica` against C++ tiled, all replicas, non-identical geometries, atoms *and* pi rows):

| Test | Pass |
|---|---|
| forces, also with different charges, SR and bonded parameters per replica | < 1e-5 eV/A |
| 200 damped steps | < 1e-5 A |
| 20 thermal steps, same seeds | < 1e-5 A |
| 1x100, 10x10, 100x1 steps | identical |
| relaxation with `Fconv` = 1e-3 and 1e-4 | converges; the same replicas converge at the same step count +-1 launch |
| T_kin and T_conf of xylitol, 1024 replicas, 6000 steps equilibration | 300 +- 10 K |
| each unsupported setup; NaN in one replica | aborts |
| speed at 8192 replicas, `nPerVFs` 10 | > 40 M replica-steps/s |

Also tighten the committed Python bounds. They now allow 5e-2 A (damped) and 2e-1 A (thermal) while the real error is 1e-6 A; a real bug would pass. Use 1e-5.

### N4. Measure sampling honestly (needed before choosing a sampling method)

The committed number (tau = 422 steps, 0.07 M independent samples/s) is not a property of the molecule. It grows with the length of the run, because each replica's own mean is subtracted from a series much shorter than tau:

| Run length | 2 000 | 10 000 | 40 000 steps |
|---|---|---|---|
| reported tau | 424 | 1 804 | 4 486 |

With the mean taken over all replicas, the correlation of the 9 heavy-atom torsions hardly decays:

| Lag (steps) | 1 000 | 10 000 | 100 000 | 200 000 |
|---|---|---|---|---|
| 300 K | 0.73 | 0.70 | 0.66 | 0.62 |
| 600 K | 0.70 | 0.58 | 0.51 | 0.46 |

The slowest torsions still keep ~0.9 after 100 000 steps. Torsions do hop (2-57 times per 10^6 steps at 300 K), but mostly back and forth. tau is therefore **longer than the 600 000 steps measured**, probably millions. No carbon changed handedness, so this is slow conformer exchange, not broken molecules.

**Do:** replace the metric in `cmd_thermal`:
1. Observables: cos and sin of all heavy-atom torsions, not one end-to-end distance.
2. Mean and variance over **all replicas and times**, never per replica.
3. If the correlation has not dropped below 0.05 within a third of the run, print "NOT CONVERGED, tau > X" and no samples-per-second number.
4. Report raw replica-steps/s without position downloads (now ~30 M is reported where the kernel does ~55 M), and separately with them.
5. Compare the first and second half of the run for each torsion population.

**Test:** on independent harmonic springs, or an AR(1) series with known tau, the estimator returns tau within 10 %; on a series shorter than tau it reports NOT CONVERGED.

### N5. Temperature replica exchange (after N3; design first, short)

N4 means raw speed alone will not sample xylitol at 300 K: replicas stay near the conformer they started from. We already run thousands of replicas, so temperature exchange costs almost nothing.
- Temperature is already per replica (`TDrives`). Swap temperatures, not coordinates: exchange (c1, c2) and rescale velocities by sqrt(T_new/T_old).
- Needs the total potential energy per replica, computed in the kernel on the last step of a launch. **Check first** that this energy matches the forces (finite differences, < 1e-3 relative). A wrong energy gives wrong populations with no other symptom.
- Start: 8 temperatures from 300 to ~1000 K, 1024 ladders = 8192 replicas, swap attempt every 100-1000 steps. At 1000 K torsions hop 80-200 times per 10^6 steps.
- Dummies and pi vectors are part of the energy and the thermostat, so they count in the exchange. This affects the number of temperatures needed.

**Tests:** (a) harmonic springs: each temperature keeps its exact variance with swaps on; (b) swap acceptance 20-40 %; (c) torsion populations at 300 K agree between two runs started from *different* conformers. Plain MD should fail (c); that is the proof of benefit.

### N6. Extra C++ nodes (small gain, do last)

The 7 extra nodes in C++ xylitol are carbon-bound H with one neighbour. Capping them, as Python does, saves 13 % of rows and 1.2 kB of local memory per replica (`FN`: 7 nodes x 8 x 16 B = 0.9 kB, plus 7 pi rows). Before changing it, list which of the 7 carry a dummy; those must stay nodes.
**Test:** forces on all atoms and the relaxed energy unchanged (< 1e-5 eV/A, < 1e-5 eV) for xylitol, CG, AT and H2O.

## 3. Rules for this round

- When a result looks like new physics, first check that **every replica** has finite forces and complete parameters. Print per-replica values, not only the mean: here a mean of 2.3 K was one replica at 300 K and 127 frozen.
- A thermodynamic number needs a check that it does not change with run length.
- Do not write a mechanism into the docs before an experiment separates it from a setup error.
- The working tree is not clean: `out_bench/md_e2e_results.csv` is modified. It is a tracked benchmark output; ask the user whether to commit or untrack it.
