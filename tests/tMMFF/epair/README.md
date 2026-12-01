# tests/tMMFF/epair — H-bond epair (FitREQ_PN) validation & production harnesses

Tests, probes, and demos for the hydrogen-bond correction via epairs (lone-pair and sigma-hole
charge-shift dummies). **Run scripts from this directory** — paths are relative.
Full context: [../../../doc/DevNotes/Hbond_epair_validation_report.md](../../../doc/DevNotes/Hbond_epair_validation_report.md)
(problems found, mechanisms, open issues) — read that first.

## Main entry points (start here)

- `relax_water_dimer_movie.py` — **the production demo**: water dimer relaxation with the full
  Paolo topology (4 lone pairs + 4 sigma holes), writes `out_relax/water_dimer_relax_split.xyz`
  (lone pairs as `X`, sigma holes as `He`) + convergence plot
- `eval_scan_H2O.py` — **the acceptance test**: rigid-scan production GPU vs wb97m reference
  (z00 slice), prints verdict, writes `out_scan/scan_z00_comparison.dat`
- `eval_scan_fitref.py` — same scan evaluated by Paolo's own fitting evaluator (ctypes
  FitREQ_PN, evaluation-only) — the fit-quality oracle; requires the sibling repo
  `/home/prokophapala/git/FireCore-fitREQH` (scan data + library source)
- `plot_scan_comparison.py` — three-way plot production/fitref/wb97m + residual panel
  → `out_scan/scan_z00_final.png`

## Correctness oracles

- `test_pbc_oracle.py` — kernel-vs-python-oracle parity for SR3/SR4/H2, fused/split modes
  (the core numerical correctness test, ~5e-6 agreement)
- `probe_sigma_angle_force.py` — recoil-force probe for angular restraints, reads `fneigh`
  slots directly (the only clean way — see validation report sec 3.1)
- `probe_epair_geometry.py` — verifies production dummy placement vs reference reconstruction
- `run_cpu_parity.py` / `test_parity_e2e.py` — CPU↔GPU parity (currently blocked: CPU evaluator
  lacks SR3+H2, see validation report open issue 2)

## Shared modules (imported, not run)

- `paolo_sr.py` — loaders for Paolo's typed+charged xyz (`mol_xyzs/*.xyz`) and AtomTypes.dat,
  production parameter injection (`apply_paolo_sr_params`)

## Development/validation harnesses (multi-agent campaign artifacts)

- `test_gpu_fused.py` / `test_gpu_split.py` / `test_gpu_fused_vs_split.py` — mode-specific kernel tests
- `test_host_isolation.py` — standalone kernel relaunch on host-packed buffers (isolation pattern)
- `test_ex2_baseline.py` / `test_sr_ocl.py` / `test_driver.py` / `test_topology.py` — wiring/topology tests
- `gen_goldens.py` — golden fixture generator (frozen-state references)
- `bench_kernels.py` / `plot_bench.py` — performance benchmarks

## Input data

- `Paolos_Data/mol_xyzs/H2O.xyz` — typed+charged water molecule (Paolo's format)
- `Paolos_Data/AtomTypes.dat` — type table with O1/H7/E_H7 types; H rows carry Kss=6.0
  angular stiffness (added 2026-12-02 — restrains sigma holes linear; lone pairs use O1's Kss=5.99)
- Scan reference data: NOT here — in `/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split/`

## Caveats

- `out_*/` directories are gitignored (regenerable artifacts) — force-add evidence docs only when needed
- `init_PN` defaults are the production configuration — do not override Rdamp/alphaMorse back
  to legacy values; see validation report problem 1
- Bonded energy is never written by `getMMFFf4` — energy printouts in relaxation are nonbonded-only
