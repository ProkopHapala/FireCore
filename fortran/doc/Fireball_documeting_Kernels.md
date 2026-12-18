



## USER

now we should make detailed physics documentation in @OCL_Hamiltonian.py and in @hamiltonian.cl 

this means that in each kernel or physics function we should weite physical meaning, relevant equations which the function or kernel implement, and reference to fotran file (.f90) from which it is reimplement, where to search for the reference)

this is rather large task, before we start to write to code search the relevant kernels, and write notes to each of them here in chet in ask mode

---

## GPT5-Codex

Inventory of physics-heavy routines needing documentation (with rough responsibilities & Fortran references):

### In [pyBall/FireballOCL/OCL_Hamiltonian.py](cci:7://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:0:0-0:0)
1. **[prepare_splines](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:106:4-249:118) / [_build_munu2c_map_sp](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:621:4-662:21) / [_build_munuPP_map_sp](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:576:4-619:25)**  
   - Purpose: load Fdata 2‑center tables, build spline buffers, and construct Ortega-order μ/ν index maps matching Fortran `make_munu*`.  
   - Physics: Slater-Koster decomposition for overlap/kinetic/Vna/Vnl interactions, projector mapping for pseudopotentials.  
   - Fortran references: `fortran/ASSEMBLERS/make_munu.f90`, `make_munuPP.f90`, `doscentros.f90`, `doscentrosPP.f90`.

2. **[assemble_2c](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:664:4-692:21) (driver)**  
   - Calls OpenCL kernel [assemble_2c](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:664:4-692:21) to reconstruct 4×4 2-center blocks from spline components; handles generic rotations vs SK forms.  
   - Fortran reference: `assemble_2c.f90` + `recover_2c.f90` + `rotatefb_matrix_sp.f90`.

3. **[assemble_pp](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:716:4-742:21) / [assemble_pp_device](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:694:4-714:23)**  
   - Evaluate PP projector overlaps `<φ|Ψ_PP>` (sVNL) mirroring Fortran `doscentrosPP` + `recover_PP`.  
   - Reference: `assemble_2c_PP.f90`, `doscentrosPP.f90`.

4. **[assemble_3c](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:744:4-768:22) driver & [prepare_data_3c](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:332:4-454:124) (mu/nu maps)**  
   - Samples 3-center grids (den3/bcna) and reconstructs Legendre expansion; matches `scanHamPiece3c.f90`, `den3*.f90`.  
   - Reference: `assemble_ca_3c.f90`, `scanHamPiece3c.f90`, `make_munu3c.f90`.

5. **[assemble_vca](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:251:4-322:36)**  
   - GPU path for charge-dependent V_Ca splitting (L/R/atom) using vna_ontop/vna_atom tables and dQ shell charges.  
   - Reference: `assemble_ca_2c.f90`, `assemble_ca.f90`, `calc_ca.f90`.

6. **[assemble_full](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:912:4-1210:33)**  
   - CPU aggregator for S/T/Vna/Vnl building, replicating Fireball SCF assembly structure.  
   - References: `assemble_mcweda.f90`, `assemble_2c.f90`, `assemble_2c_PP.f90`, `assemble_ca_2c.f90`.

7. **[assemble_ewaldsr_blocks](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:1212:4-1497:9) / [assemble_dip_blocks_per_slot](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:1499:4-1582:9)**  
   - Orchestrate overlap & dipole evaluations then run OpenCL Ewald SR kernels; replicates `assemble_ca_Ewald.f90`.  
   - Reference: `assemble_ewaldsr.f90`, `calc_EwaldSR.f90`.

8. **[compute_avg_rho_3c](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:483:4-574:43)**  
   - Launches OpenCL `compute_avg_rho` to reproduce Fortran `average_rho` (density decomp).  
   - Reference: `average_rho.f90`, `make_rho2c_seed.f90`.

9. **Helper physics routines (Python)**  
   - [build_bcxcx_on_py](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:1808:0-1859:22): CEPAL XC on-site (Fortran `build_ca_olsxc_on.f90`).  
   - [emit_ewald_2c_debug](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:1861:0-1911:16) / [emit_ewald_3c_debug](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:1913:0-1968:16): replicate Ewald printouts from `assemble_ca_Ewald.f90`.  
   - [enforce_sfire_symmetry](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:1970:0-2011:38): SFIRE overwrite (Fortran [apply_sfire_overwrite](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/Check_Fireball_wrt_Fotran.py:903:0-942:5) block).  
   - [accumulate_vca_blocks](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:2013:0-2044:27): scatter vna ontop/atom pieces (Fortran `assemble_ca_2c.f90` loops).

### In [pyBall/FireballOCL/cl/hamiltonian.cl](cci:7://file:///home/prokop/git/FireCore/pyBall/FireballOCL/cl/hamiltonian.cl:0:0-0:0)
OpenCL kernels needing documentation:

1. [build_olsxc_off_sp4](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:29:4-58:18) (Fortran `build_olsxc_off.f90`)  
2. [build_ca_olsxc_on_sp4](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:60:4-89:18) (`build_ca_olsxc_on.f90`)  
3. `ewaldsr_2c_atom_blocks`, `ewaldsr_2c_ontop_blocks`, `ewaldsr_3c_blocks` (`assemble_ca_ewald.f90`)  
4. `ewaldlr_2c_blocks` (`assemble_ca_ewald_lr.f90` / `sub_ewald.f90`)  
5. [assemble_3c](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:744:4-768:22), `scan_3c_points`, `scan_3c_raw_points` (`scanHamPiece3c.f90`, `assemble_ca_3c.f90`)  
6. `scan_2c_points` (2c probe; `scanHamPiece2c.f90`)  
7. [assemble_pp](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:716:4-742:21) (PP projector `doscentrosPP.f90`)  
8. [assemble_2c](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:664:4-692:21) (main 2c SK recovery; `assemble_2c.f90` + `recover_2c.f90`)  
9. `contract_vnl_shared`, `contract_vnl_pairs_sp`, `contract_vnl_sumk_sp` (Vnl contraction; `assemble_2c_PP.f90`, `calc_vnl.f90`)  
10. `gather_density_3c`, `compute_avg_rho`, `assemble_ca_3c`, `assemble_3c_PP`, [assemble_vca](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:251:4-322:36) (AvgRho & Vca GPU path; `average_rho.f90`, `assemble_ca_2c.f90`, `assemble_3c_PP.f90`)  
11. `assemble_ca_3c`, `assemble_3c_PP` (3c variants for Vca/Vnl).  
12. Any other kernels (e.g., `gather_density_3c`, `compute_avg_rho`, `assemble_3c_PP`, [assemble_vca](cci:1://file:///home/prokop/git/FireCore/pyBall/FireballOCL/OCL_Hamiltonian.py:251:4-322:36), etc.) also require explicit doc.

These notes identify which functions/kernels need the physics documentation, the equations they implement (e.g., Coulomb SR splitting, Slater-Koster rotations, Legendre projections, VNL contractions), and where to look in the Fortran source for reference. Next step (after confirmation) would be to draft per-function docstrings/comments that capture physical meaning + equation forms + `.f90` references.