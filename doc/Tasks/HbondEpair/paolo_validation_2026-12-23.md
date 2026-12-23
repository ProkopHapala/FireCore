# Paolo's reply + new parameters (tests/HBond_MD): what is answered, validation results

Date: 2026-12-23. Input: `tests/HBond_MD/` (reply, `final_dofs.dat`, `to_python.txt`, `AtomTypes.dat`, 10 monomers).
Reference code: branch fitREQH, commit `80aa968f5` (`tests/tFitREQ_PN/{10-opt.py,20-fit_RH.sh,20-dofs.sh}`).

## Parameters installed (bundle v2)
- `Paolos_Data/EpairTypes.dat`, `AtomTypes.dat`; the old ones are kept as `*_v1_2025-12.dat`. Global settings, monomers and charges are unchanged.
- N5/N6/N7 (pyrrole, imide, amide) have no lone-pair site (`ne=0`), only H on the real atom. `20-dofs.sh` skips them explicitly. This closes #30 (planar N).
- Paolo's `AtomTypes.dat` still has `C_3` Kpp=1.3; we keep our corrected 0.0. Tell him.

## Paolo's six checks
Scripts (in `tests/tMMFF/epair`): `test_paolo_validation.py` (1-5), `test_fp32_fp64_fixed_geometry.py` (6). Logs in `out_paolo_validation/`.
Reference library (not built in fitREQH/cpp/Build), run in `FireCore-fitREQH/cpp`, then `export FITREQ_PN_LIBDIR=$D`:
`g++ -std=c++20 -O2 -march=native -fno-strict-aliasing -fopenmp -fPIC -shared -w -Icommon -Icommon/math -Icommon/molecular -Icommon/dataStructures -Icommon/utils -Icommon/dynamics -Icommon/maps -Icommon/geometry -Ilibs/Molecular libs/Molecular/FitREQ_PN_lib.cpp -o $D/libFitREQ_PN_lib.so`

| check | result |
|---|---|
| 1 isolated water | **FAIL**: correction changes its energy by 1.25 meV, forces by 1.4e-3 eV/A; origin of the 8.7 eV strain found (below) |
| 2 site positions, 80 dimer types | PASS, max difference 4e-7 A |
| 3 radial/angular scans, 4400 geometries | PASS, max difference vdW 0.016, Coulomb 0.001, H2 0.0004, SR 0.0003 meV |
| 4 pyridine / HCN / other N and H sites | PASS |
| 5 forces incl. transmitted site forces, 8 dimers | PASS, max difference 4e-7 eV/A |
| 6 FP32 vs FP64, 5 relaxed dimers (Q3) | PASS, 3e-6 to 7e-6 eV/A, i.e. arithmetic does not limit convergence to 1e-4 |

Checks 2, 3 and 5 use the site positions of the fit. For the MD with spring-attached sites see the section on sites below.

## DFT table: bundle vs wB97M, fixed sites
`eval_scan_matrix.py --full`: 160 scan files (about half are the same dimer in swapped order), straight slice `z 00` only; 38 HF files skipped (no typed monomer).

| bundle | RMS median / mean / max [meV] | well depth, mean abs. error [meV] | H-bond distance, mean abs. error [A] |
|---|---|---|---|
| v1 | 22.5 / 25.9 / 81.2 | 7.7 | 0.022 |
| v2 | 22.3 / 25.7 / 83.0 | 7.4 | 0.022 |

RMS is over x0 < 5 A; well depth and distance over the 156 files with DFT binding > 50 meV. Water dimer: -191 vs DFT -193 meV at 2.00 A.
The largest RMS (HCOOH-A2..NH3, water..NH3) comes from the curve shape; their well depths agree within 3 meV.

## Spring-attached sites stay in the fitted geometry, except in the formic acid dimer
CORRECTION: an earlier version of this section said that spring sites are pulled in to 0.6-1.0 A and weaken H-bonds by 10-30 %. That was a bug in
`test_fp32_fp64_fixed_geometry.py`: it took the nearest atom as the host of a site, but in an H-bond the site is nearer to the partner atom, so donor and acceptor sites were swapped.
Hosts now come from the topology. Interaction energy at the same real atoms (site-host K=10 eV/A^2):

| dimer | fixed sites (= fit) [meV] | spring sites [meV] | max site displacement [A] |
|---|---|---|---|
| H2O-H2O | -210.5 | -210.9 | 0.010 |
| pyridine-H2O | -249.4 | -251.6 | 0.012 |
| HCN-HCN | -201.5 | -202.0 | 0.006 |
| HCONH2 dimer | -563.4 | -566.3 | 0.013 |
| HCOOH dimer | -517.4 | -643.4 | 0.537 |

Open: in the HCOOH dimer both O4 sites rotate by 26 deg about the O (length stays 1.20-1.22 A), which overbinds by 126 meV. Cause not examined. Rigid virtual sites are therefore not needed in general.

## Q4 explained: +8.7 eV in ice-builder water
8.58 of 8.72 eV is the pi-sigma term on O (Ksp=4.8, piC0=-0.612). The auxiliary pi vector starts along a lone-pair direction and is then flipped towards
the lab vector (1,1,1) (`flipPis`, python and C++), so its angle to the O-H bonds is wrong: cos=+0.333 instead of -0.612. With pi = -bisector the same water has
0.15 eV and max force component 0.9 instead of 15.5 eV/A. The sign matters only for piC0 != 0. The starting energy therefore depends on molecular orientation; not fixed yet.

## Isolated-molecule correction
In water it comes from the site beyond each O-H acting on the other H of the same molecule (2.56 A, 1-4 pair; we exclude only 1-2 and 1-3).
Largest: formamide 3.5 meV, 2.8e-2 eV/A. The fit is intermolecular only, so this is our modelling choice.

## Other tests with bundle v2
- 39 of 41 pass. `test_uff_pn_azimuth` fails identically with v1 (expects d=-1, finds d=+1).
- `test_replica_exchange` E4: v1 PASS (rex 0.15, plain 0.45, floor 0.26), v2 FAIL (0.22, 0.21, floor 0.29), both reproducible. Both v2 values are below the noise floor,
  so the gate does not discriminate; more seeds needed. E1, E2, E5 pass.
- The wB97M scans are at `~/Desktop/CARBSIS/PEOPLE/Paolo/HbondFit_small_mols_2025_08_15/confs/wb97m-split`; set `WB97M_SCAN_DIR` to it.
  With them `test_oracle_scan_parity`, `test_g43_channel_forces`, `test_f64_force_gates`, `test_g5_assemblies`, `test_g5_hcooh_ranking`, `test_hcooh_deformation` all pass.
- Not runnable here: `test_pbc_topology_contract` (needs `out_a6` fixtures).

## Still open
- Repeating the fit exactly: the merged input `all_nohalo.xyz` was not found (the scans it is probably built from are here, see DFT table). Exact method/basis not stated.
- Paolo calls the ranked models preliminary (RH; REH fits pending).
- Xylitol and nucleobases: no types or charges from Paolo; he considers the existing types an extrapolation (H8/O2 are carboxylic acid, not alcohol).
- Ice density (Q1): not rerun.
- HCOOH dimer: rotation of the O4 sites (see above).
