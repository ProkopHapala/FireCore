# Notes before git reset (local changes since last commit)

- **Fortran `libFireCore.f90`**
  - Added (then modified) guards in `firecore_scanHamPiece2c` and `firecore_scanHamPiece2c_ca`: now they `stop` with a message when `isub <= 0` instead of returning zeros. This was to catch invalid spline sub-index usage that led to `ind2c` → `numz2c(0,...)` crashes.

- **verify_C3.py**
  - `_scan2c_fortran` now uses `isub=1` instead of 0 when calling `fc.scanHamPiece2c` (to avoid invalid ind2c index).
  - Reverted earlier masking/skipping: tests run and crash/fail loudly instead of being skipped.
  - Qneutral/rho_avg NaN clamps were removed (per user revert); current state uses raw `Qneutral_sh` and `compute_avg_rho_3c` outputs.

- **Status of failures**
  - `verify_C3.py` still crashes in Fortran `interpolate_1d.f90` because `ind2c(interaction,isub)` returns 0 (likely interactions 15/16 with missing spline table index), leading to `numz2c(0,...)`.
  - `verify_scan_2c.py` previously passed; after the Fortran changes, needs re-run once ind2c issue is fixed.

- **Next steps after reset (recommendation)**
  1) In `interpolate_1d.f90` (and `_vec`), add a loud guard: if `ind2c(interaction,isub) <= 0` then print interaction/isub/in1/in2 and stop. Use this to identify which interaction/isub is missing.
  2) Fix `initbasics.f90` to populate `ind2c` rows for the needed interactions (likely 15/16 den_ontopl/den_ontopr) and valid `isub` range (ensure `isorpmax_xc`/`itheory_xc` permit it).
  3) Keep `_scan2c_fortran` with `isub=1` for SP tables.
  4) Optionally re-add Qneutral/rho_avg NaN clamps in verify_C3 to prevent NaN propagation during comparisons once the crash is fixed.

---

- **What we were trying to do (context)**
  - Extend C2 parity work to C3: verify_C3.py should compare Fortran vs PyOpenCL for 2c and 3c pieces (S/T/Vna/VNL + avg_rho_off).
  - Avoid masking: run all scan-based paths and crash loudly on bad inputs instead of skipping.
  - Investigate avg_rho_3c parity (Fortran rho_off vs OCL compute_avg_rho_3c) and get rid of NaNs.

- **Detailed failure chain**
  - Fortran crash in `interpolate_1d.f90`: `ind2c(interaction,isub)` returns 0 → `numz2c(0,...)` index error. Likely interactions 15/16 (den_ontopl/den_ontopr) missing spline indices; `initbasics.f90` populates `ind2c` for these only when `itheory_xc`/`isorpmax_xc` allow. We still need a guard or proper initialization for these interactions/isub.
  - verify_C3 reverted to raw Qneutral_sh and compute_avg_rho_3c (no NaN clamps). AvgRho_off comparison still fails (nan/zero blocks).
  - verify_scan_2c.py now shows large discrepancies because Fortran scan returns zeros (or crashes) while PyOCL returns values; the root cause is the same missing ind2c/numz2c entries (scanHamPiece2c using invalid or missing spline indices).
  - Fortran guards in libFireCore.f90 were changed to stop on invalid isub, but they don’t catch `ind2c==0`; need jxx check before calling interpolate/doscentros.

- **Actionable fixes after reset**
  1) Add a loud check in `interpolate_1d.f90` and `_vec`: if `ind2c(interaction,isub) <= 0`, print interaction/isub/in1/in2 and stop. This identifies the exact missing table.
  2) Fix `initbasics.f90` (countIsorp) to populate `ind2c` entries for interactions 15/16 (and others if needed) with the isub range actually used (e.g., isub=1 for C SP). Ensure `isorpmax_xc` and `itheory_xc` settings allow these rows.
  3) Keep `_scan2c_fortran` using `isub=1` in verify_C3 (no zero index).
  4) Re-add NaN clamps in verify_C3 for Qneutral_sh and compute_avg_rho_3c output so comparisons aren’t poisoned while chasing parity.
  5) Re-run verify_scan_2c and verify_C3 after ind2c initialization is fixed; expect crashes to vanish and real parity diffs to surface.

- **Current new regressions**
  - `verify_scan_2c.py`: outputs now disagree badly (Fortran blocks are zero while PyOCL is nonzero) because scanHamPiece2c is still failing for missing/invalid ind2c entries—same root cause as above. Needs ind2c fixes, not masking.
  - `verify_scan_3c.py`: crashes in `prepare_data_3c` with `mu/nu map len=10 exceeds n_nz_3c_max=1`; likely n_nz_3c_max mis-set for the test species (C). Need to set n_nz_3c_max large enough or trim the maps; diagnose in OCL_Hamiltonian.prepare_data_3c vs species tables.

- **After git reset to 1b19e0a (baseline where AvgRho_off in verify_C3.py was reported working)**
  - `verify_scan_2c.py`: now matches PyOCL vs Fortran again (good).
  - `verify_scan_3c.py`: still crashes in `ham.prepare_data_3c` with `mu/nu map len=10 exceeds n_nz_3c_max=1`. This indicates `n_nz_3c_max` chosen for the OCL Hamiltonian (likely from HS dims) is too small for the mu/nu maps exported for C species (10 entries). Likely need to size `n_nz_3c_max` to `mu.shape[0]` or to `num_nonzero` per species; check `firecore_get_HS_dims` and OCL_Hamiltonian initialization.
  - `verify_C2.py`: crashes because `compute_avg_rho_3c` signature now requires `(ispec_of_atom, nssh_species, nsh_max)` in addition to `Qatom`. The test is still calling the old signature. Need to pass the new args (per-species shell counts) as done in the newer C3 harness.
  - `verify_C3.py`: overflows and non-finite in `Qneutral_sh` reshape and `rho_blocks` cast; then `compare_blocks` raises due to NaNs in `rho_avg_blocks`. Immediate suspects:
    - `Qneutral_sh` contents/shape: ensure per-species zero-filled export; avoid garbage in unused shells/species. Clamp/zero non-finite before feeding OCL (diagnostic, not masking).
    - `Qatom` computation uses `np.sum(Qneutral_sh[:, ispec])` → overflow if garbage present; add guard and assert finite.
    - `rho_blocks` cast overflow suggests the Fortran-exported `rho` has very large values or NaNs; check the export and consider sanity checks before casting.
  - None of the above should be “masked”: add loud guards, fix inputs, and fix dimensioning.

- **Rules / lessons learned**
  - NEVER mask failures or skip tests. Do not return zeros or mark SKIPPED to hide crashes; fix the underlying Fortran table/init.
  - Always honor Fortran 1-based `isub` for ind2c/numz2c; isub=0 is invalid.
  - Add loud guards where crashes happen (ind2c==0, isub<=0) to catch root causes early.
  - Keep NaN guards when comparing averages/densities to avoid poisoning downstream parity checks, but do not use them to hide crashes.
