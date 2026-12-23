# Pulling deca-alanine with Paolo's H-bond correction

Example for free-energy work (thermodynamic integration, TI): hold the two end N atoms, step their distance from 14 to 36 A, first relaxed (T=0), then at 300 K.
It shows how to switch the H-bond correction on, constrain atoms, run many windows on one GPU and get a mean force. It is not a finished TI study.

**Use UFF for the paper** (`--ff UFF`, the default). `--ff MMFF` selects MMFFsp3 bonded terms for comparison. The non-bonded model with Paolo's correction is the same in both.

## Run
Build `MMFFmulti_lib` first (`cd cpp/Build && make MMFFmulti_lib`; commit `1ade99cb` or later), then in `tests/HBond_MD`:

```bash
python3 test_pulling.py [UFF|MMFF]               # checks of the example
python3 test_pyocl_vs_cpp.py [UFF|MMFF]          # pyOpenCL against C++
python3 pull_decaalanine.py relaxed              # T=0, pull and release, ~80 s
python3 pull_decaalanine.py thermal              # 300 K, 45 windows x 4 replicas x 51 ps, ~40 s
python3 pull_decaalanine.py thermal --nprod 500000 --neq 50000    # 255 ps per replica: 51 ps is too short for a usable F(L)
python3 pull_decaalanine.py relaxed --no_hbond   # same without the correction; then: thermal --no_hbond
python3 pull_decaalanine.py --plot               # out_pull/pulling_UFF.png
```
Times: RTX 3090, UFF, two runs sharing the GPU. `thermal` starts from the geometries saved by `relaxed`, so run that first. Results go to `out_pull/`: `uff_hb_*`, `uff_nohb_*`, `mmff_hb_*`, `mmff_nohb_*` (`nohb` = without correction).
`--help` lists all options. If the C++ library stops, the script prints the end of its log.

| file | content |
|---|---|
| `pyBall/MMFF_pulling.py` | all the logic: `Pull` (setup, constraints, observables), `relaxed_scan`, `thermal_scan`, `integrate` |
| `pull_decaalanine.py` | command line, output files, plot |
| `pyBall/OCL/UFF_PN.py` | the same UFF model and thermostat in pyOpenCL |
| `constraints_decaalanine.txt` | the pulled atoms and their start/end points, same format as `tFreeEnergy_multi/configs/constraints_*.txt` |
| `*_thermal_300K.dat` | first columns named as in `*_free_energy.dat` (lambda, TI_dE/dlambda, TI_F, TI_err, distance) |
| `*_relaxed_pull.xyz`, `*_release.xyz` | trajectories |

## Switching the correction on
Order matters. `Pull.__init__` does exactly this:
```python
mmff.setPNLayout(True); mmff.loadEpairTypes(EPAIR_DATA+'/EpairTypes.dat')      # Paolo's fitted parameters
mmff.setPnGpuMode(2); mmff.setExclusion2(1)
mmff.init(..., bMMFF=True, bEpairs=True, bUFF=True, sAtomTypes=EPAIR_DATA+'/AtomTypes.dat')  # EPAIR_DATA = tests/tMMFF/epair/Paolos_Data, not common_resources
mmff.getBuffs_UFF(); mmff.setSubtractNonBond(0, 0)                             # after init
mmff.run(n, dt=0.05, Fconv=0.0, iParalel=3)                                    # UFF molecular dynamics; iParalel=2 with UFF only evaluates
```
For MMFF: `bUFF=False`, `getBuffs()`, `iParalel=2`.
The xyz must use Paolo's atom types (N7, O3, H6 ...; drawings in Paolo's `types.pdf`, not in git) and carry charges in column 5. One process can hold one molecule only.

## What is computed
Both ends are held by springs, U = K/2 |x - target|^2. The force along the axis is f = K (target - x), averaged over the two ends, and dF/dL = <f>; F(L) is its integral.
- F(L) is for a fixed end-to-end *vector*. For the probability of a *distance* add -2 kT ln L.
- `f_ff` is the same mean force from the force-field force on the end atoms (as in the TI kernel of branch `Milan`). Both agree, but its error was larger here:
  0.011 vs 0.002 eV/A with UFF, 0.007 vs 0.002 with MMFF (K=1 eV/A^2, 20 ps, 32 replicas).
- `F_from_pull` and `F_from_release` use only replicas started from the pulled or the released geometries. **Their gap is the convergence test.** `TI_err` (scatter of replicas) is too small while they differ.
- Units eV, A, K. dt=0.05 is 0.51 fs. All masses are 1 amu: free energies are right, times and rates are not.

## Results (correction on / off)
- T=0, both force fields: the alpha helix (rings of 13) turns into a 3-10 helix (rings of 10), then into a ribbon with 7-membered rings near 28 A, then these break. Releasing does not refold it, so the T=0 curves depend on direction.
- 300 K, F(36 A) - F(14 A) in eV:

| | length | on | off | F from pull / release starts, on |
|---|---|---|---|---|
| UFF | 51 ps | 1.32 +- 0.06 | 0.96 +- 0.04 | 1.71 / 0.93: **not converged** |
| MMFF | 51 ps | 1.40 +- 0.04 | 1.02 +- 0.03 | 1.62 / 1.18: not converged |
| MMFF | 255 ps | 1.53 +- 0.02 | not run | 1.54 / 1.51 |

- UFF keeps the input geometry better: C-C(=O) bonds 1.52 A (input 1.53), MMFF 1.61 A. Free relaxation moves the heavy atoms by 0.9 A (UFF) and 0.7 A (MMFF) RMSD; both stay alpha-helical (7 of the i+4 H-bonds).

## Which code runs
| | C++ (`pyBall.MMFF_multi`) | pyOpenCL |
|---|---|---|
| UFF + correction | yes, used by this example (`run_uff_ocl`) | yes, new 2026-12-23: `pyBall/OCL/UFF_PN.py` |
| MMFF + correction | yes (`run_ocl_opt`) | yes: `pyBall/OCL/MolecularDynamics.py` (`init_PN`, `run_MD_PN`) |

Both paths use the same `.cl` files. On this molecule their forces are identical (UFF: 64 different geometries; MMFF: one), and UFF averages at 300 K agree: T 300.9 / 300.3 K, mean force -0.075 / -0.078 +- 0.004 eV/A.
Limits of `UFF_PN.py`: it takes the topology with the electron-pair sites from the C++ library (`export_uff_pn`), has no PBC, and no FIRE minimizer. Use C++ for production.
Before 2026-12-23 `pyBall/OCL/UFF.py` computed only replica 0 correctly when `nSystems > 1`, and crashed on some molecules with H on an sp2 atom. Both are fixed.

## Thermostat
Langevin, BAOA splitting, noise from `langevin_noise3(seed, step, replica, atom)` (`UFF.cl`, `relax_multi.cl`); no random state is stored, a run is reproducible from the seed. `tests/tMMFF/test_thermostat_config_temperature.py` checks the temperature of positions and velocities.

## Known limits
- Charges are CHARMM psf charges, not the RESP charges used in Paolo's fit. Do not compare with experiment yet.
- The correction was fitted between molecules; here it acts inside one. Only 1-2 and 1-3 pairs are excluded.
- The bonded parameters are generic, not fitted to peptides.
- Results sampled on `prokop` before commit `9bb83b0d` (2026-12-22) should be repeated: the old noise was constant within a block of steps and equal in all replicas.
