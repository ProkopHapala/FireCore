# tMMFF — MMFF Tests (overcrowded; split planned)

> **Status: messy scratchpad.** ~94 Python scripts, generated artifacts mixed with source (~120 MB in `result_Trajectroy_Opt/` alone).  
> **Plan:** split into sibling folders — see [`../REORGANIZATION.plan.md`](../REORGANIZATION.plan.md). **Nothing moved yet.**

This folder currently mixes unrelated topics. After migration it should shrink to **core MMFF demos**, **assembly/batch relax**, and **`run_sample*` legacy samplers**.

**Local contract (unchanged for now):** run from this directory; `run.sh` symlinks `data` → `../../cpp/common_resources`. See `AGENTS.md`, `README_ASSEMBLY_RELAX.guide.md`, `GridFF_CaF2_doc_tutorial.guide.md`.

**H-bond PN / epair harness:** subdirectory [`epair/`](epair/README.md) — SR3+H2 on MMFFsp3/UFF (CPU/GPU ± PBC). User guide: [`doc/Topics/HbondEpair/UserGuide_PN_MMFF_UFF.md`](../../doc/Topics/HbondEpair/UserGuide_PN_MMFF_UFF.md).

---

## Planned migration map

| Topic | Destination | Example scripts here today |
|-------|-------------|---------------------------|
| Phonons, Hessians, vibrational solvers | **`tests/tVibrations/`** (new) | `test_diamond_phonon_bands.py`, `test_vibration_*.py`, `test_diatomic_hessian.py`, `test_hessian_fitting.py`, … |
| GridFF, electrostatics, folded kernels | **`tests/tSurfaces/`** (new) | `gen_gridff_nacl_gpu.py`, `run_test_GridFF*.py`, `test_gridff_alignment.py`, `test_electrostatics_comparison.py`, … |
| Rigid-body scans & dynamics | **`tests/tRigidBody/`** (new) | `test_interaction_scan.py`, `test_rigid_gridff_*.py`, `run_rigid_afm_scan.py`, `test_relaxed_scan_tip.py`, … |
| FDBM fitting + tip-spline AFM | **`tests/tAFM/`** | `consolidate_dft_data.py`, `test_fdbm_fit_*.py`, `gui_fdbm_fit.py`, `run_tipSpline_scan.py`, `TipSplineOptimizer.py`, … |
| Nanocrystal FTIR integration | **`tests/tSiNCs/`** (existing, specialized) | not moved here — `tVibrations` holds general machinery only |
| 2D Ewald | **`tests/tSurfaces/`** | currently in `tests/tEwald2D/` |
| **Stays in tMMFF** | — | `run_sample*.py`, `run.py`, `test_assembly.py`, `relax_batch_surface.py`, `run_gui.py`, polymer demos |

---

## Naming note

Files prefixed `test_*` here are **demos/workflows**, not automated tests. Future rename: `demo_*` (explore) or `check_*` (parity with pass/fail). See top-level [`tests/README.md`](../README.md).

---

## Output hygiene violations (must fix)

**Bonding rule:** all scripts → `out/<script_stem>/`. No outputs beside `.py` files.

| Current location | Problem |
|------------------|---------|
| `result_Trajectroy_Opt/` (~120 MB) | tip-spline optimizer SVG/dat dumps at repo path |
| `output_alignment/`, `results_electrostatics/` | GridFF reports mixed with code |
| `out_fdbm_mock/`, `out_ptcda_caf2_*` | scan outputs at folder root |
| `assembly_out_*`, `nacl_full_run/`, `afm_results/` | run artifacts |
| `response_x.xyz`, `eigenmodes.xyz`, `excitation_x.xyz`, `trj_debug_relax.xyz` | stray XYZ at root |

Do **not** blanket-`.gitignore` these if agents need to inspect them — relocate under `out/` and document cleanup policy.

---

## Entry point (current)

```bash
./run.sh                              # builds libs, runs test_diamond_phonon_bands.py (default)
./run.sh test_interaction_scan.py     # override script
python3 run.py                        # legacy CPU GridFF 1D scan demo
```

---

## Current inventory by topic (pre-split)

| Topic | Scripts | Notes |
|-------|---------|-------|
| **Phonons / vibrations** → `tVibrations` | `test_diamond_phonon_bands.py`, `test_diamond_gamma.py`, `test_ethane_gamma.py`, `test_vibration_spectra.py`, `test_vibration_solver_ladder.py`, `test_iterative_vibration_solvers.py`, `test_vibration_jacobi_ocl.py`, `test_nanocrystal_sparse_hessian.py` | default `run.sh` target |
| **GridFF** → `tSurfaces` | `gen_gridff_nacl_gpu.py`, `run_test_GridFF_CaF2.py`, `run_test_GridFF_ocl_new.py`, `test_gridff_alignment.py`, `test_electrostatics_comparison.py`, `test_GridFF_methods.py` | |
| **FDBM** → `tAFM` | `consolidate_dft_data.py`, `test_fdbm_fit_dft.py`, `gui_fdbm_fit.py` | |
| **Assembly → relax** (stays?) | `test_assembly.py` → `test_ditetraceno_surface.py` → `relax_batch_surface.py` | see `README_ASSEMBLY_RELAX.guide.md` |
| **Rigid scans** → `tRigidBody` | `test_interaction_scan.py`, `test_rigid_gridff_surface.py`, `run_rigid_afm_scan.py` | |
| **Tip spline** → `tAFM` | `run_tipSpline_scan.py`, `TipSplineOptimizer.py` | |
| **GUI** | `run_gui.py` | |
| **Legacy samplers** (stays) | `run_sample*.py`, `run_test_ewald.py` | exploratory, not checks |

---

## Ignore / obsolete

Files with `copy`, `bak`, or `messy` in the name. Legacy: `run_test_GridFF_ocl.py` → `run_test_GridFF_ocl_new.py`; local `ManipulationPathOpt.py` → `pyBall.OCL.ManipulationPathOpt`.

Ad-hoc diagnostics: `probe_grid*.py`, `check_grid.py`, `view_npy.py`, `test_debug.py`. Hardcoded Desktop paths: `run_attach_poly*.py`, `run_Hbonds.py`.

Parity scripts (`test_MMFF_ocl_parity.py`, `run_parity_mmff.sh`) live in **`tests/tUFF/`**, not here.
