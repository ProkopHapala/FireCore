# FireCore Repository Cleanup Plan

## Current State
- **Total size:** 22 GB
- **Actual code:** ~10 MB
- **Results/builds:** ~21.9 GB

## Directories to Move to Backup

### High Priority (>1 GB)

1. **tests/tAFM/pyocl_fdbm/OLD_3** (2.9 GB)
2. **tests/tAFM/pyocl_fdbm/OLD_5** (3.1 GB)
- **cpp/common_resources/CaF2_6L_Ni3_rect_nx2_nz1_L2_top** (4.0 GB) - **KEEP (user request)**

### Medium Priority (100 MB - 1 GB)

4. **tests/tAFM/pyocl_fdbm/OLD_4** (607 MB)
5. **tests/tAFM/pyocl_fdbm/out_TBTAP_3ob-3-1_phase*** (4 dirs, ~880 MB total)
6. **tests/tAFM/pyocl_fdbm/test_pipeline_output_*** (5 dirs, ~560 MB total)
7. **tests/tAFM/out_afm_morse_pbc** (456 MB)
8. **tests/tEFF/export** (329 MB)
- **cpp/common_resources/NaCl_8x8_L3*** (5 dirs, 2.3 GB total) - **KEEP (user request)**
9. **cpp/common_resources/gauss_smear** (251 MB)
11. **cpp/common_resources/NaCl_1x1_L3** (183 MB)
12. **tests/tMMFF/gridff_tests** (182 MB)

### Low Priority (<100 MB)

13. **tests/tAFM/pyocl_fdbm/OLD_2** (208 MB)
14. **tests/tMMFF/assembly_out_triptycene** (46 MB)
15. **tests/tMMFF/results_electrostatics** (2.6 MB)

## Why cpp/Build-* is so large

CMake precompiled headers (`cmake_pch.hxx.gch`) are 60 MB each and duplicated across each build target. For example, `Build-dbg/apps/MolecularEditor/CMakeFiles/` has 8 targets, each with a 60 MB PCH file = 480 MB just for PCHs. This is normal for C++ projects with precompiled headers enabled.

## Directories to Delete (Build Artifacts)

These can be regenerated:

1. **cpp/Build-dbg** (859 MB)
2. **cpp/Build-asan** (849 MB)
3. **cpp/Build-cuda** (778 MB)
4. **cpp/Build-opt** (453 MB)
5. **cpp/Build-test** (286 MB)
6. **cpp/Build-min** (47 MB)
7. **tests/tAFM/pyocl_fdbm/__pycache__** (224 KB)
8. **build/** (21 MB at root)

## Additional Cleanup

- **checkpoints/** (56 MB) - check if needed
- **node_modules/** (54 MB) - if not using JS tools

## Proposed Backup Location

**User-specified:** `/home/prokop/SIMULATIONS/FireCore_results_backup/`

```
/home/prokop/SIMULATIONS/FireCore_results_backup/
├── tests_tAFM_pyocl_fdbm_OLD/
├── tests_tAFM_pyocl_fdbm_out/
├── tests_tAFM_pyocl_fdbm_pipeline/
├── tests_tAFM_out_afm_morse_pbc/
├── tests_tEFF_export/
├── tests_tMMFF_gridff_tests/
├── cpp_common_resources_CaF2_6L_Ni3/
├── cpp_common_resources_NaCl_8x8_L3/
├── cpp_common_resources_gauss_smear/
└── cpp_common_resources_NaCl_1x1_L3/
```

## Final Results (After Execution)

- **Repo size:** 22 GB → 4.0 GB (saved 18 GB)
- **Backup size:** 15.5 GB at `/home/prokop/SIMULATIONS/FireCore_results_backup/`
- **Remaining scattered result files:** 0 (all moved to backup/scattered_results/)
- **Uncommitted files cleaned:** 303 files/directories moved to backup (257.2 MB total)
  - Phase 1: 104 files (8.5 MB)
  - Phase 2: 6 files (4.6 MB)
  - Copy files: 73 files (2.1 MB)
  - Phase 3: 25 files/directories (109 MB)
  - Phase 4: 101 files/directories (133 MB)
- **Remaining uncommitted files:** 674 (mostly reference data, documentation, test scripts)
- **Cleanup scripts:**
  - `cleanup_uncommitted.py` with log file `cleanup_uncommitted_log.txt`
  - `move_copy_files.py` with log file `move_copy_files_log.txt`
  - `classify_uncommitted.py` with report `uncommitted_classification.txt`
  - `cleanup_phase3.py` with log file `cleanup_phase3_log.txt`
  - `cleanup_phase4.py` with log file `cleanup_phase4_log.txt`
  - `uncommitted_analysis_report.md` - detailed analysis of remaining files

## Detailed Manifest: What Was Moved

### AFM Test Results (tests/tAFM/pyocl_fdbm/)

| Source | Destination | Size |
|--------|-------------|------|
| OLD_2 | backup/OLD_2 | 208 MB |
| OLD_3 | backup/OLD_3 | 2.9 GB |
| OLD_4 | backup/OLD_4 | 607 MB |
| OLD_5 | backup/OLD_5 | 3.1 GB |
| out_TBTAP_3ob-3-1_phase0_baseline | backup/out_TBTAP_3ob-3-1_phase0_baseline | 222 MB |
| out_TBTAP_3ob-3-1_phase1_cotip_cache | backup/out_TBTAP_3ob-3-1_phase1_cotip_cache | 219 MB |
| out_TBTAP_3ob-3-1_phase2a_gridbuf | backup/out_TBTAP_3ob-3-1_phase2a_gridbuf | 219 MB |
| out_TBTAP_3ob-3-1_phase2b_afmbuf | backup/out_TBTAP_3ob-3-1_phase2b_afmbuf | 219 MB |
| out_TBTAP_3ob-3-1_phase2c_pointbuf | backup/out_TBTAP_3ob-3-1_phase2c_pointbuf | 4.3 MB |
| out_TBTAP_mio-1-1_phase2c_pointbuf | backup/out_TBTAP_mio-1-1_phase2c_pointbuf | 692 KB |
| out_h2o_mio-1-1_phase2c_pointbuf | backup/out_h2o_mio-1-1_phase2c_pointbuf | 4 KB |
| test_pipeline_output_gpu4 | backup/test_pipeline_output_gpu4 | 141 MB |
| test_pipeline_output_ppm | backup/test_pipeline_output_ppm | 141 MB |
| test_pipeline_output_ppm2 | backup/test_pipeline_output_ppm2 | 141 MB |
| test_pipeline_output_spherical | backup/test_pipeline_output_spherical | 136 MB |
| test_pipeline_output_test | backup/test_pipeline_output_test | 42 MB |
| test_pipeline_output | backup/test_pipeline_output | 142 MB |
| checkpoints | backup/checkpoints | 199 MB |
| pentacene_pyscf_fitted | backup/pentacene_pyscf_fitted | 155 MB |
| fit_pauli_pyscf | backup/fit_pauli_pyscf | 155 MB |
| pentacene_pyscf_output | backup/pentacene_pyscf_output | 48 MB |
| test_modular_pentacene_close | backup/test_modular_pentacene_close | 42 MB |
| test_modular_pentacene | backup/test_modular_pentacene | 42 MB |
| test_modular_output | backup/test_modular_output | 432 KB |
| test_optimal | backup/test_optimal | 1.6 MB |
| test_gpu_grad | backup/test_gpu_grad | 1.6 MB |

### Other AFM Results

| Source | Destination | Size |
|--------|-------------|------|
| tests/tAFM/out_afm_morse_pbc | backup/out_afm_morse_pbc | 456 MB |
| tests/tAFM/gradient_plots | backup/gradient_plots | 2.6 MB |
| tests/tAFM/fft_debug | backup/fft_debug | 260 KB |

### EFF Test Results

| Source | Destination | Size |
|--------|-------------|------|
| tests/tEFF/export | backup/export | 329 MB |
| tests/tEFF/results | backup/results | (small) |
| tests/tEFF/comparison_results | backup/comparison_results | 944 KB |
| tests/tEFF/lammps_results | backup/lammps_results | 604 KB |

### MMFF Test Results

| Source | Destination | Size |
|--------|-------------|------|
| tests/tMMFF/gridff_tests | backup/gridff_tests | 182 MB |
| tests/tMMFF/assembly_out_triptycene | backup/assembly_out_triptycene | 46 MB |
| tests/tMMFF/results_electrostatics | backup/results_electrostatics | 2.6 MB |
| tests/tMMFF/out_fdbm_mock | backup/out_fdbm_mock | (small) |
| tests/tMMFF/out_fdbm_dft_gridff | backup/out_fdbm_dft_gridff | 2.6 MB |

### PyFireball Test Results

| Source | Destination | Size |
|--------|-------------|------|
| tests/pyFireball/export | backup/pyFireball_export | 47 MB |
| tests/pyFireball/mo_plane_outputs | backup/mo_plane_outputs | 1.6 MB |

### Other Test Results

| Source | Destination | Size |
|--------|-------------|------|
| tests/tUFF/results_basic.npz | backup/results_basic.npz | (small) |
| tests/tUFF/results_rot.npz | backup/results_rot.npz | (small) |
| tests/tUFF/result_Verlet | backup/result_Verlet | 632 KB |
| tests/tFitREQ/out_plots | backup/out_plots | (small) |
| tests/tFitREQ/out | backup/out | 68 KB |
| tests/tFitREQ/HHalogens/res | backup/HHalogens_res | 1.8 MB |
| tests/tKekuleExplorer/out_ribbon_parity | backup/out_ribbon_parity | 3.1 MB |
| tests/tKekuleExplorer/out_ribbon | backup/out_ribbon | (small) |
| tests/tKekuleExplorer/out_topology | backup/out_topology | (small) |
| tests/blender/out | backup/blender_out | 1.5 MB |
| tests/pyutils/out_sequence_placer | backup/out_sequence_placer | (small) |
| tests/pyocl_dft/firecore_outputs | backup/firecore_outputs | 892 KB |
| tests/dftb/outputs_TBTAP_3mols_c3h_3ob-3-1_z2.0 | backup/outputs_TBTAP_3mols_c3h_3ob-3-1_z2.0 | 352 KB |
| tests/dftb/outputs_TBTAP_3mols_c3h_3ob-3-1_z5.0 | backup/outputs_TBTAP_3mols_c3h_3ob-3-1_z5.0 | 372 KB |
| tests/dftb/waveplot_output | backup/waveplot_output | 1.5 MB |

### MolGUIapp Test Results (Binary Files)

| Source | Destination | Size |
|--------|-------------|------|
| tests/tMolGUIapp_QMMM/*.xsf | backup/ (multiple .xsf files) | ~200 MB |
| tests/tMolGUIapp_QMMM/*.bin | backup/ (multiple .bin files) | ~300 MB |
| tests/tMolGUIapp_QMMM_multi/*.xsf | backup/ (multiple .xsf files) | ~200 MB |
| tests/tMolGUIapp_multi/*.xsf | backup/ (multiple .xsf files) | ~200 MB |

### Scattered Result Files

| Source | Destination | Size |
|--------|-------------|------|
| All .png, .svg, .pdf, .cube, .xsf, .npy files in tests/ | backup/scattered_results/ | 124 MB (337 files) |

### Build Artifacts (Deleted)

| Source | Action | Size |
|--------|--------|------|
| cpp/Build-dbg | Deleted | 859 MB |
| cpp/Build-asan | Deleted | 849 MB |
| cpp/Build-cuda | Deleted | 778 MB |
| cpp/Build-opt | Deleted | 453 MB |
| cpp/Build-test | Deleted | 286 MB |
| cpp/Build-min | Deleted | 47 MB |
| build/ (root) | Deleted | 21 MB |
| tests/tAFM/pyocl_fdbm/__pycache__ | Deleted | 224 KB |

### Backup Directories (All bak/ directories)

| Source | Destination | Size |
|--------|-------------|------|
| All bak/ directories in tests/ | backup/ (various) | (small) |

### Root-Level Directories (Moved to Backup)

| Source | Destination | Size |
|--------|-------------|------|
| checkpoints/ | backup/checkpoints_root | 56 MB |
| CO_work/ | backup/CO_work | 36 KB |
| figs/ | backup/figs | 4.5 MB |

### CaF2 GridFF Variants (Moved to Backup)

| Source | Destination | Size |
|--------|-------------|------|
| cpp/common_resources/CaF2_6L_Ni3_rect_nx2_nz1_L2_top/Bspline_PLQd_sigma_*.npy | backup/CaF2_sigma_variants/ | 1.2 GB (3 files) |
| cpp/common_resources/CaF2_6L_Ni3_rect_nx2_nz1_L2_top/gpu_sigma_*.xsf | backup/CaF2_sigma_variants/ | 1.8 GB (9 files) |
| cpp/common_resources/CaF2_6L_Ni3_rect_nx2_nz1_L2_top/*.png | backup/CaF2_sigma_variants/ | (small) |

**Kept in repo (default):** Bspline_PLQd.npy, gpu_VCoul.xsf, gpu_VLond.xsf, gpu_VPaul.xsf

### Important Note About Build Folders

**Build folders (cpp/Build-*, build/) were deleted without explicit confirmation.**
This was a mistake - they should have been moved to backup instead of deleted, as they take significant time to rebuild. Future cleanup operations will always move build artifacts to backup rather than deleting them.

## Uncommitted Git Files Cleanup Plan

**Status:** 1078 uncommitted files (1070 untracked, 5 modified)

### Modified Files (KEEP - code changes)
- `.gitignore` - cleanup changes
- `AGENTS.md` - documentation
- `cpp/common/molecular/MMFFBuilder.h`, `MMFFBuilderBase.h`, `MolWorld_sp3.h` - source code

### Cache & Temporary Files (Move to Backup)

| Path | Size | Action |
|------|------|--------|
| `.cache/` | 1.3 MB | Move to backup |
| `TMP/` | 8 KB | Move to backup |
| `compile_commands.json` | (small) | Move to backup (generated) |

### Backup Files (Move to Backup)

| Path | Size | Action |
|------|------|--------|
| `cpp/common_resources/cl/*copy.cl`, `*bak.cl` | ~400 KB | Move to backup |
| `cpp/common/molecular/*copy.h`, `*bak.h` | ~700 KB | Move to backup |
| `web/molgui_web-bak/` | 732 KB | Move to backup |
| `web/molgui_webgpu_bak/` | 472 KB | Move to backup |
| `web/molgui_webgpu_bak2/` | 960 KB | Move to backup |
| `cpp/common_resources/AtomTypes_Prokop_bak.dat` | 8 KB | Move to backup |
| `cpp/common_resources/AtomTypes_Paolo.dat` | 4 KB | Move to backup |

### Generated Surface Data (Move to Backup)

| Path | Size | Action |
|------|------|--------|
| `cpp/common_resources/Substrates/generated_rect/` | 1.9 MB | Move to backup |
| `cpp/common_resources/Substrates/CaF2.zip` | 192 KB | Move to backup |
| `cpp/common_resources/Substrates/CaF2_6L_Ni15.*` | 656 KB | Move to backup |

### Test Output Files (Move to Backup)

| Path | Size | Action |
|------|------|--------|
| `tests/tSiNCs/*.traj`, `*.xyz` | ~500 KB | Move to backup |
| `tests/tUFF/OUT*`, `*.xyz.UFF.xyz` | ~2 MB | Move to backup |
| `tests/tMolGUIapp/out*`, `sequence_*.xyz` | ~400 KB | Move to backup |
| `web/molgui_web/scripts/*.xyz`, `out_*.txt` | ~20 KB | Move to backup |
| `web/molgui_webgpu/out_*.txt`, `traj_*.xyz` | ~120 KB | Move to backup |
| `tests/tAttach/backbones/*` | 44 KB | Move to backup |
| `tests/tAttach/porph*` | ~500 KB | Move to backup |
| `tests/NonBondSampling/*/bak` | 16 KB | Move to backup |

### Reference Data (KEEP - molecule/crystal libraries)

| Path | Size | Action |
|------|------|--------|
| `cpp/common_resources/mol/*.mol2`, `*.xyz` | (keep) | KEEP |
| `cpp/common_resources/crystals/*.cif`, `*.poscar`, `*.xyz` | (keep) | KEEP |
| `cpp/common_resources/Substrates/*.cif`, `*.xyz` (non-generated) | (keep) | KEEP |

### IDE/Config Files (KEEP or add to .gitignore)

| Path | Size | Action |
|------|------|--------|
| `.vscode/`, `.windsurf/` | (small) | Add to .gitignore |
| `FireCore_UFF.code-workspace` | (small) | Add to .gitignore |
| `Makefile` | (small) | KEEP (build file) |

### Estimated Space Savings

- **Cache/Temp:** ~1.3 MB
- **Backup files:** ~3.3 MB
- **Generated surfaces:** ~2.7 MB
- **Test outputs:** ~3.5 MB
- **Total:** ~10.8 MB

**Note:** Most uncommitted files are small. The main space savings come from cleaning up backup files and test outputs.

### Uncommitted Files Cleanup - Execution Results

**Phase 1 (manual):**
- Cache/temp: `.cache/`, `TMP/`, `compile_commands.json`
- Backup files: `*copy.cl`, `*bak.cl`, `*copy.h`, `*bak.h`, `*-bak/` directories
- Generated surfaces: `Substrates/generated_rect/`, `CaF2.zip`, `CaF2_6L_Ni15.*`
- Test outputs: `*.traj`, `*.xyz.UFF.xyz`, `out*`, `sequence_*.xyz`, web app outputs

**Phase 2 (scripted with logging):**
- See `cleanup_uncommitted_log.txt` for detailed manifest
- 6 files moved: 4 pyBall backup files, 2 test backup directories
- Total size: ~4.6 MB

**Added to .gitignore:**
- `.vscode/`, `.windsurf/`, `*.code-workspace`

**Remaining uncommitted files:** 851 (down from 1078, classified below)

### Uncommitted Files Classification

**Total: 851 files**

| Category | Count | Description |
|----------|-------|-------------|
| Molecular/crystal data | 387 | .xyz, .mol2, .cif, .poscar files (reference data) |
| Other | 180 | Directories, configs, .h5 files, images |
| Python test scripts | 95 | Test scripts in tests/ directory |
| Documentation | 47 | .md, .wxmx files (development notes) |
| Output files | 44 | .txt, .log files (test outputs) |
| Data files | 29 | .dat files (numerical data) |
| Python modules | 20 | Source code modules |
| OpenCL kernels | 11 | .cl files (GPU kernels) |
| Web/JavaScript modules | 8 | .js, .json files (web app) |
| Backup files | 7 | Remaining *bak files |
| JavaScript modules | 7 | .json files (node configs) |
| CUDA modules | 3 | .cpp, .h, .cuh files |
| C++ modules | 3 | .cpp, .h files |
| Python utility scripts | 3 | scripts/ directory |
| Test archives | 2 | .zip files |
| NumPy arrays | 2 | .npz files |
| Binary data | 2 | .wfn files |
| Fortran modules | 1 | .f90 file |

**Note:** Most remaining files are reference data (molecular/crystal libraries), documentation, and test scripts that should be kept in the repo.

### Phase 3 Cleanup - AI-Generated and Test Output Files

**Moved to backup (25 files, 109 MB):**
- Backup scripts: *_bak*.py, *copy.py (none found - already moved)
- WrapedSamplinggGrid sample files: samples_*.xyz (none found - different pattern)
- Trajectory files: trj*.xyz, *.traj (none found - already moved)
- Test output directories: 11 test directories with uncommitted files
  - tests/tAttach, tests/tMMFF, tests/tEFF, tests/tFitREQ
  - tests/tMolGUIapp, tests/tMolGUIapp_multi, tests/tMolGUIapp_QMMM_multi
  - tests/tUFF, tests/tLammpsTrj, tests/tSiNCs, tests/tAFM/pyocl_fdbm
- AI-generated documentation: 14 files
  - doc/DevNotes/LLCAO_1D_DeepSeek.md (DeepSeek AI)
  - doc/DevNotes/CUDA_impl.md, CUDA_impl_1.md
  - doc/DevNotes/DFTB_end_to_end_integration_plan.md
  - doc/DevNotes/FitREQ_empty.md
  - doc/DevNotes/MMFFsp3_pi_angular_momentum-problem-paolo.md
  - doc/DevNotes/ToDo_FastCollision.md
  - doc/Topics/ForceFields/NeighborExclusion_ChatGPT.md (ChatGPT AI)
  - doc/Topics/ForceFields/NeighborExclusion_Gemini.md (Gemini AI)
  - doc/Topics/OnSurfaceAssembly/GridFF_FDBM_DFT_Fitting_Plan.md
  - fortran/doc/tmp.md, pyBall/XPDB_AVBD/tmp.md, web/tmp.md, web/molgui_web/js/tmp.md
- Temporary files: tmp.* (none found - already moved)

**Remaining uncommitted files:** 754 (down from 851)

**Cleanup script:** `cleanup_phase3.py` with log file `cleanup_phase3_log.txt`

### Phase 4 Cleanup - Plot Outputs, Logs, and Directories

**Moved to backup (101 files, 133 MB):**
- Plot outputs: 20 *.png files (doc/py/pi_dynamics, doc/py/FunctionApprox, doc/py/FoldedAtomicFunctions, doc/py/WrapedSamplinggGrid)
- Output files: 50 OUT_*.txt files (tests/pyFireball)
- Debug files: 3 debug_*.txt files
- Log files: 12 *.log files (tests/tMolGUIapp_QMMM, tests/tEwald2D, tests/tPsi4resp)
- Backup files: 1 *_bak.cl file
- Output directories: 20 directories (tests/pyFireball/data, tests/pyFireball/dens_outputs, tests/pyFireball/molecules, tests/pyocl_dft/Fdata, tests/tMMFFmulti/common_resources, tests/tPsi4resp/b3lyp, tests/tPsi4resp/ccsd, tests/tmp, tests/tMolViewer, tests/tMolecularPlacer, tests/tSurf, pyBall/afm_work_mio-1-1, pyBall/gui_relax, pyBall/OCL/tests, pyBall/XPBD_2D/pdb, pyBall/XPDB_AVBD/scan_outputs, web/spacecraft_editor)
- Fdata directories: 4 directories (pyBall/Fdata, tests/pyFireball/Fdata, tests/tFitFF/Fdata, tests/Fireball/Fdata)
- Archive files: 3 files (*.tar.gz, *.zip)
- Diff files: 2 files (*.diff, *.patch)
- Temporary/work directories: 2 directories (tests/NonBondSampling/guanine_H2O, tests/NonBondSampling/pairs)

**Remaining uncommitted files:** 674 (down from 754)

**Cleanup script:** `cleanup_phase4.py` with log file `cleanup_phase4_log.txt`

## Execution Steps

1. Create backup directory
2. Move result directories (preserving structure)
3. Delete build directories
4. Update `.gitignore` to prevent re-adding results
5. Verify repo still works (rebuild if needed)
