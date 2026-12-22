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
| [GPU FIRE campaign 2026-12-09](../../../doc/Tasks/HbondEpair/done/gpu_relax_fire_campaign_2026-12-09.md) | UFF/MMFF ± PN FIRE movies, Flim policy, test validity |
| [Topical audit](../../../doc/topical_audit/hbond_epair_correction.md) | Implementations / parity / open issues |
| [Review response plan 2026-12-20](../../../doc/Tasks/HbondEpair/review_response_plan_2026-12-20.md) | External review rounds 1–4 — implementation CLOSED |
| [Deferred scientific questions](../../../doc/Tasks/HbondEpair/deferred_scientific_questions.md) | OPEN science: ice density, xylitol RESP, fp32 floor, dummy strain |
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

# Force-field rule + sampling gates (run after any change of type table, builder or MD kernel)
python3 -u test_conjugation_planarity.py          # COOH/amide/phenol/aniline/pyrrole planar, alcohols/amines free (~30 s)
python3 -u test_kpp_conjugation.py                # no pi-pi terms on sp3 carbon
python3 -u test_replica_exchange.py               # strict Boltzmann statistics + negative control (~30 s)
python3 -u test_picking_constraints.py            # user constraints survive picking

# CPU PBC MMFFsp3+PN
python3 -u test_driver.py cpp_pbc

# #48 timing matrix → out_bench/  (wall = full run_step_PN; force check before NB profile)
python3 -u bench_kernels.py scale_matrix

# C++ multi-replica e2e throughput (MMFFsp3 or UFF × on/off/sr0)
python3 -u bench_md_e2e.py H2O on 8 50 10 mmff
python3 -u bench_md_e2e.py H2O on 8 50 10 uff
python3 -u bench_md_e2e.py xylitol off 5000 1000 20 mmff
python3 -u bench_md_e2e.py xylitol on  5000 1000 20 uff

# Single-replica FIRE movies + log10 Fmax (xylitol/AT/CG × mmff/uff × on/off)
python3 -u relax_scale_fire_movies.py
# View Paolo-typed traj (not JSmol): from repo root
#   python -u -m pyBall.GUI.MolViewer -f tests/tMMFF/epair/out_relax/fire_movies/mmff_xylitol_on.xyz
```


**Do not rediscover:** UFF energy/residency/per-replica offset bugs and channel ownership table are
documented in [scale_campaign §6](../../../doc/Tasks/HbondEpair/done/scale_campaign_2026-12-04.md).

## Main entry points

### Relaxation / movies / scans
- **`relax_water_dimer_movie.py`** — production water-dimer demo
- **`relax_pair_movie.py`** — scan-file pair → GPU relax movie (`--x0`, set `dt=0.1`)
- **`relax_pbc_movies.py`** — #48 prepare + movies (`prepare` / `movies` / `all`); forces `dt=0.1`
- **`relax_scale_fire_movies.py`** — C++ GPU FIRE: xylitol/AT/CG × mmff/uff × on/off → `out_relax/fire_movies/` (XYZ + log Fmax)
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

### Convergence / correctness contract (external-review campaign 2026-12-20, CLOSED)
- **`test_gpu_convergence_contract.py`** — production GPU paths must satisfy the convergence contract: subprocess-per-system (MMFF monomer, MMFF H-bonded water dimer, UFF H-bonded dimer); tight-Fconv must NOT converge; loose-Fconv convergence must return same-geometry positions+forces (independent re-evaluation at returned geometry, bit-exact); final-geometry verification live in output
- **`test_pack_preflight.py`** — 7 pack_system guards: synthetic-params, missing/singular lattice, atom-major exclusion ordering, bundle-config consistency, post-encoding canonicalization, positive control
- **`test_uff_chunk_brake.py`** — UFF chunked damped-MD brake semantics
- **`test_pn_overwrite_nan.py`** — PN kernels overwrite (not accumulate) atom rows incl. NaN lanes, fused+split
- **`ice_initial_force_decomp.py`** — force decomposition at initial ice geometry (intramolecular strain evidence)
- **`ice_ev_curve.py`** — ice E(V) scan (status INCONCLUSIVE — see deferred questions)
- **`viz_relax_epair_correct.py`** / **`viz_relax_trajectories.py`** — corrected-physics relax movies + convergence CSVs → `out_viz/`. Integrator protocol (2026-12-21 analysis): full brake only for 200 warm-up steps, then brake OFF + damped MD (damp=0.98, dt=0.15) — ice64/xylitol reach maxF ~ 1.4-3.7e-4 in a few thousand steps (never below 1e-2 in 20k with the old full-quench protocol); both ice initial conditions converge to the SAME minimum -17.8157 eV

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
| `out_relax/fire_movies/` | FIRE Fmax CSV/PNG + Paolo-typed XYZ; `INDEX.txt` |
| `out_relax/break_scan/` | CG/AT break CSV/PNG/XYZ |
| `out_bench/` | `scale_matrix.csv`, `SCALE_MATRIX_SUMMARY.md`, plots |
| `out_scan/` | Rigid-scan comparisons |
| `out_viz/` | Corrected-physics validation artifacts: ice64/xylitol relax movies (201-frame xyz, with/without epair `X` sites — `*_realonly.xyz`), convergence CSVs, `validation_summary.png` (6-panel: convergence, energy, E(V), H-bond geometry histograms, force decomposition) |

## Shared modules (import, don’t treat as CLI)

- `epair_system.py`, `epair_scan.py`, `paolo_sr.py`, `relax_pair_movie.py` (helpers)

## Caveats

- `init_PN` / `setPNConfig` production = SR3, SRcut=4, Rdamp=0, α=1.6 — do not revert to campaign SR4 defaults for “production” claims
- Default `mm.dt=0.01` freezes movies; scale/break scripts set `0.1`; the PN harness production relax uses dt=0.15 with brake-off damped MD (see viz entry)
- **UFF PN-off** (legacy LJ) on H-bond geometries is a known fail under FIRE — not a PN regression; see [gpu_relax_fire_campaign_2026-12-09.md](../../../doc/Tasks/HbondEpair/done/gpu_relax_fire_campaign_2026-12-09.md)
- Fire movies use Paolo types + `X` epairs — open with `python -u -m pyBall.GUI.MolViewer -f …`, not raw JSmol
- Nucleobase scale charges are heuristic until Paolo RESP; #30 planar-N parked
- `out_*/` regenerable — force-add only curated evidence docs when needed
