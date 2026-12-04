# tests/tMMFF/epair — H-bond epair (FitREQ_PN) harness

Production SR3+H2 hydrogen-bond correction (lone-pair / sigma-hole dummies) on MMFFsp3 or UFF,
CPU and GPU, with and without PBC.

**Run all scripts from this directory.** Paths are relative.

## Documentation (read these)

| doc | role |
|---|---|
| [User guide — run UFF/MMFF ± PN ± PBC](../../../doc/Topics/HbondEpair/UserGuide_PN_MMFF_UFF.md) | **How to run** every path |
| [Topic index](../../../doc/Topics/HbondEpair/README.md) | Links hub |
| [Scale campaign 2026-12-04](../../../doc/Tasks/HbondEpair/done/scale_campaign_2026-12-04.md) | Systems, benches, movies, break scan |
| [Topical audit](../../../doc/topical_audit/hbond_epair_correction.md) | Implementations / parity / open issues |
| [Design axioms](../../../doc/Tasks/HbondEpair/design_axioms_and_architecture.md) | Binding physics + architecture |
| [Validation report](../../../doc/DevNotes/Hbond_epair_validation_report.md) | Scan acceptance postmortem |

## Quick start

```bash
# GPU pyOpenCL water dimer (MMFFsp3+PN, no PBC)
python3 -u relax_water_dimer_movie.py

# Scale geometries + relax movies (diacid PBC, xylitol, real CG/AT)
python3 -u relax_pbc_movies.py all 250 5

# Break CG H-bond (relaxed COM scan)
python3 -u relax_basepair_break_scan.py CG

# C++ GPU MMFFsp3+PN / UFF+PN smokes + release gates
python3 -u test_cpp_production_relax.py
python3 -u test_uff_pn_gpu_smoke.py
python3 -u test_cpp_getmmff4pn_parity.py          # C++ getMMFFf4PN ↔ py bonded
python3 -u test_multi_replica_distinct_poses.py   # MMFF distinct poses
python3 -u test_uff_first_call_distinct_poses.py  # UFF bulk first-call
python3 -u test_uff_first_call_distinct_poses.py --per-replica
python3 -u test_uff_oute_parity.py                # UFF outE ↔ CPU + FD
# python3 -u test_uff_oute_parity.py Paolos_Data/mol_xyzs/HCOOH.xyz  # separate process

# CPU PBC MMFFsp3+PN
python3 -u test_driver.py cpp_pbc

# #48 timing matrix → out_bench/  (wall = full run_step_PN; force check before NB profile)
python3 -u bench_kernels.py scale_matrix
```

**Do not rediscover:** UFF energy/residency/per-replica offset bugs and channel ownership table are
documented in [scale_campaign §6](../../../doc/Tasks/HbondEpair/done/scale_campaign_2026-12-04.md).

## Main entry points

### Relaxation / movies / scans
- **`relax_water_dimer_movie.py`** — production water-dimer demo
- **`relax_pair_movie.py`** — scan-file pair → GPU relax movie (`--x0`, set `dt=0.1`)
- **`relax_pbc_movies.py`** — #48 prepare + movies (`prepare` / `movies` / `all`); forces `dt=0.1`
- **`relax_basepair_break_scan.py`** — CG/AT adiabatic COM break scan + plot/CSV/Jmol traj
- **`make_all_xyz_movies.py`** — batch monomer/pair movies

### Acceptance / oracles
- **`eval_scan_H2O.py`** / **`eval_scan_pairs.py`** / **`eval_scan_matrix.py`** — rigid scan vs wb97m
- **`test_oracle_scan_parity.py`** — GPU vs fitREQH oracle
- **`test_pbc_oracle.py`** — PBC kernel↔oracle
- **`test_pbc_excl_compose.py`** — excl compose + `run_step_PN` under PBC smoke
- **`test_pn_eval_contract.py`** — CPU/GPU UFF+PN contract
- **`test_cpp_getmmff4pn_parity.py`** — C++ multi `getMMFFf4PN` bonded ↔ pyOpenCL
- **`test_multi_replica_distinct_poses.py`** — MMFF multi-replica pose independence
- **`test_uff_first_call_distinct_poses.py`** — UFF first-call + `--per-replica` transfer
- **`test_uff_oute_parity.py`** — UFF GPU energy channel ↔ CPU + FD
- **`probe_sigma_angle_force.py`** — angular restraint / pin forces

### Scale / perf
- **`bench_kernels.py`** — `scale_smoke` / `scale_matrix` / pack / overhead
- **`epair_system.py`** — shared builder: fragments, diacid/xylitol/CG/AT, `frag_builder_sets`
- **`paolo_sr.py`** — AtomTypes / EpairTypes / mol_xyzs loaders

## Inputs

- **`Paolos_Data/mol_xyzs/`** — typed+charged monomers (Paolo)
- **`Paolos_Data/mol_xyzs_scale/`** — #48 geometries (+ `jmol/` element-only)
- **`Paolos_Data/AtomTypes.dat`**, **`EpairTypes.dat`** — required for `sr_model=3`
- Scan refs: sibling `FireCore-fitREQH/.../wb97m-split/` (not in this tree)

## Outputs (gitignored, regenerable)

| dir | contents |
|---|---|
| `out_relax/movies_xyz/` | Scale trajs; `jmol/` = real atoms only; `INDEX_scale_movies.txt` |
| `out_relax/break_scan/` | CG/AT break CSV/PNG/XYZ |
| `out_bench/` | `scale_matrix.csv`, `SCALE_MATRIX_SUMMARY.md`, plots |
| `out_scan/` | Rigid-scan comparisons |

## Shared modules (import, don’t treat as CLI)

- `epair_system.py`, `epair_scan.py`, `paolo_sr.py`, `relax_pair_movie.py` (helpers)

## Caveats

- `init_PN` / `setPNConfig` production = SR3, SRcut=4, Rdamp=0, α=1.6 — do not revert to campaign SR4 defaults for “production” claims
- Default `mm.dt=0.01` freezes movies; scale/break scripts set `0.1`
- Nucleobase scale charges are heuristic until Paolo RESP; #30 planar-N parked
- `out_*/` regenerable — force-add only curated evidence docs when needed
