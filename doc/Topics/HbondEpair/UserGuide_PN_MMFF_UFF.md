---
type: UserGuide
title: Run MMFFsp3 / UFF with H-bond PN correction (CPU & GPU, ±PBC)
tags: [forcefield, h-bond, epair, PN, MMFF, UFF, OpenCL, PBC]
timestamp: 2026-12-04
---

# User guide — MMFFsp3 & UFF with H-bond (PN) correction

## What this is

The **PN / epair** correction adds charge-neutral dummy sites (lone pairs on O/N, sigma holes on
donor H) plus a fitted short-range law (**SR3 + H2**). It is **nonbonded-only**: the same PN
nonbond path attaches to either **MMFFsp3** or **UFF** bonded models (design axiom 1).

Production defaults (do not “fix” to legacy):

| knob | production | notes |
|---|---|---|
| `sr_model` | **3** | SR3 sech; `0` = PN off (LJ-like only) |
| `SRcut` | **4.0** Å | |
| `sEpairs` | **1.0** | |
| `Rdamp` | **0.0** | fitted point-Coulomb |
| `alphaMorse` / `kMorse` | **1.6** | |
| `EpairTypes.dat` | required for `sr_model=3` | `#54` fitted bundle |
| `nloc` (pyOpenCL PN) | **32** | fixed workgroup |

**Always run harnesses from `tests/tMMFF/epair/`** (relative paths / symlinks).

---

## Build / environment

```bash
# C++ libs used by ctypes (MMFF_lib, MMFFmulti, …) — use project helpers, not raw make
cd /path/to/FireCore
# typical: build ASAN or opt via existing scripts; see CODEMAP.md / cpp-build skill
cd tests/tMMFF/epair
# ensure data/ and common_resources/ symlinks exist (many scripts assume them)
```

Python: repo root on `PYTHONPATH` (scripts insert it). GPU: OpenCL NVIDIA/Intel; PN pyOpenCL path
selects NVIDIA when present.

---

## Path matrix (what works / caveats)

| Path | Host module | Bonded | PN nonbond | Full step ±PBC | Entry smoke | What the smoke establishes |
|---|---|---|---|---|---|---|
| **GPU pyOpenCL MMFFsp3+PN** | `pyBall.OCL.MolecularDynamics` | `getMMFFf4PN` | fused/split | **YES** (`run_step_PN`) | `relax_water_dimer_movie.py`, `relax_pbc_movies.py` | Finite E/F; visible relax with `dt=0.1` |
| **GPU C++ OpenCL MMFFsp3+PN** | `pyBall.MMFF_multi` | **legacy `getMMFFf4`** (not PN angle law) | `setPnGpuMode` | YES (XYZ with `lvs`) | `test_cpp_production_relax.py` | Finite forces + nonzero PN; **not** bonded parity vs pyOpenCL |
| **CPU MMFFsp3+PN** | `pyBall.MMFF` | `ffl` | `PNNonBond.h` | YES | `test_driver.py cpp_pbc` | Finite F under PBC |
| **GPU C++ OpenCL UFF+PN** | `pyBall.MMFF_multi` `bUFF=True` | `run_uff_ocl` | same PN | YES | `test_uff_pn_gpu_smoke.py` | Finite nonzero F; **outE is provisional** (see below) |
| **CPU UFF+PN** | `pyBall.MMFF` `bUFF=True` | `run_FIRE` | same | YES | `test_pn_eval_contract.py` | PN vs LJ increment on CPU; GPU early-stop / CPU↔GPU energy parity **not** covered |

Still unsupported on the bonded PN step path: **torsions**, **GridFF/surface**. Prefer **neutral**
cells for energy ranking (charged-cell PBC is not a priority).

### Known High issues (corrected or still open, 2026-12-04 review)

1. **UFF GPU `outE`:** `ibuff_energies` was never written by kernels → public energy returned 0.
   **Partial fix:** `eval_UFF_ocl` now reduces `0.5 * sum(fapos.w)` (bond kernel double-counts
   endpoint visits). Treat as nonzero/finite gate only until channel ownership matches CPU.
2. **UFF multi-replica `run()`:** every call re-packed all replicas from `W.ffu`, cloning replica 0.
   **Fixed:** pack+upload once (`bUFF_gpu_coords_resident`); subsequent `run()` advances GPU-resident state.
3. **C++ MMFFsp3 bonded under PN:** still `getMMFFf4`, not `getMMFFf4PN`. Warning printed at setup.
   Cross-host bonded+PN force parity remains **open**.

---

## 1. GPU pyOpenCL — MMFFsp3 + PN (primary research path)

Builder: `epair_system.build_system` / `toMMFFsp3_loc_PN` + `apply_epair_bundle`.
Driver: `MolecularDynamics.init_PN` → `run_step_PN` / `run_MD_PN`.

### Without PBC

```bash
cd tests/tMMFF/epair
python3 -u relax_water_dimer_movie.py          # production demo
python3 -u relax_pair_movie.py <scanfile.xyz> --x0 3.0 --nsteps 400
python3 -u make_all_xyz_movies.py              # monomers + scan pairs
```

Minimal API shape:

```python
from pyBall.OCL.MolecularDynamics import MolecularDynamics
# mm, info from epair_system.build_system(...) or build_from_fragment(...)
md = MolecularDynamics(nloc=32, enable_nonbond=True)
md.realloc(mm, nSystems=1)
md.setup_kernels()
bc = info['bconfig']
md.init_PN(sr_model=3, SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split',
           idum0=info['idum0'], ndum=info['ndum'], alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
mm.dt, mm.damp = 0.1, 0.1   # fixture setting for visible motion (default mm.dt=0.01 looks frozen)
md.pack_system(0, mm, bParams=True)
md.run_MD_PN(200)
```

Modes: `mode='split'` (production; real–real then `addEpairPN`) or `'fused'`.
`relax_pbc_movies.py` / `relax_pair_movie.py` set `dt=0.1` as a **fixture**, not a physics constant.

### With PBC

```bash
python3 -u relax_pbc_movies.py all 250 5
# or: python3 -u test_pbc_excl_compose.py   # smoke_run_step_PN_under_pbc
```

Host side: set `mm.nPBC`, `mm.lvec`, `mm.npbc`. The zero-image `neighCell` fill in
`relax_pbc_movies.enable_pbc` is for **unwrapped** molecules (all bonded pairs in the primary
cell). Molecules with bonds that already wrap faces need builder image-aware `neighCell` /
`Bond.ipbc` — do not blindly stamp the zero-shift index. Image-aware exclusions when bonds
cross faces (`setExclusion2(1)`). Host gate that rejected `nPBC≠0` on `run_step_PN` was
**lifted 2026-12-04**.

---

## 2. GPU C++ OpenCL — MMFFsp3 + PN (`MMFF_multi`)

```bash
cd tests/tMMFF/epair
python3 -u test_cpp_production_relax.py
```

Pattern:

```python
from pyBall import MMFF_multi as mmff
mmff.setPNLayout(True)
mmff.loadEpairTypes('Paolos_Data/EpairTypes.dat')  # before init for sr_model=3
mmff.setPnGpuMode(2)   # 2 = split
mmff.setExclusion2(1)
mmff.init(nSys_=2, xyz_name='Paolos_Data/mol_xyzs/H2O.xyz',
          bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0,
          sAtomTypes='Paolos_Data/AtomTypes.dat', ...)
mmff.getBuffs()
mmff.run(1, iParalel=2, Fconv=1e-12)   # GPU MMFF path
```

**PBC:** pass `nPBC=(1,0,0)` (etc.) and use an XYZ with an explicit `lvs` lattice line. Mol2
without lattice + forced nPBC has historically NaN'd in makeFFs — that is a fixture issue, not
“PBC unsupported”.

---

## 3. CPU — MMFFsp3 + PN (`pyBall.MMFF`)

```bash
python3 -u test_driver.py cpp_pbc
```

Pattern (production SR3 needs fitted bundle; smoke sometimes uses synthetic SR4):

```python
from pyBall import MMFF as mmff
mmff.setPNLayout(True)
mmff.loadEpairTypes('Paolos_Data/EpairTypes.dat')
mmff.setExclusion2(1)
mmff.init(xyz_name='.../H2O_pbc_cell.xyz',  # include "lvs ..." header for PBC
          bMMFF=True, bUFF=False, bEpairs=True, bPNLayout=True,
          nPBC=(1, 0, 0), gridStep=-1.0,
          sr_model=3, SRcut=4.0, sEpairs=1.0, Rdamp=0.0, alphaMorse=1.6,
          sAtomTypes='Paolos_Data/AtomTypes.dat', ...)
mmff.init_buffers(); mmff.getBuffs()
mmff.run(nsteps)   # or FIRE APIs exposed on this binding
```

Without PBC: `nPBC=(0,0,0)` and omit / ignore lattice.

---

## 4. GPU C++ OpenCL — UFF + PN

```bash
python3 -u test_uff_pn_gpu_smoke.py
python3 -u test_uff_pbc_excl.py          # PBC excl + oracle
```

```python
from pyBall import MMFF_multi as mmff
mmff.setPNLayout(True)
mmff.loadEpairTypes('Paolos_Data/EpairTypes.dat')
mmff.setPnGpuMode(2)
mmff.setExclusion2(1)
mmff.init(..., bMMFF=True, bEpairs=True, bUFF=True, nPBC=(0, 0, 0), ...)
mmff.getBuffs_UFF()
mmff.run(1, iParalel=3, dt=0.05, damping=0.1, Fconv=1e-4)  # iParalel=3 → run_uff_ocl
```

PBC: same `nPBC` + lattice rules; `run_uff_ocl` never had an nPBC reject gate.

---

## 5. CPU — UFF + PN

```bash
python3 -u test_pn_eval_contract.py
```

Use `bUFF=True`, `run_FIRE(...)` (do **not** use `run(dt=-1)` — pre-existing-unstable `cdamp=2`).
Compare `sr_model=3` vs `0` to confirm PN increment.

---

## Input data & typing

| asset | path |
|---|---|
| Paolo AtomTypes | `tests/tMMFF/epair/Paolos_Data/AtomTypes.dat` |
| Fitted EpairTypes | `tests/tMMFF/epair/Paolos_Data/EpairTypes.dat` |
| Typed monomers | `Paolos_Data/mol_xyzs/*.xyz` |
| Scale geometries | `Paolos_Data/mol_xyzs_scale/` (+ `jmol/` element-only) |
| Scan refs (wb97m) | sibling repo `FireCore-fitREQH/.../wb97m-split/` |

XYZ columns for Paolo mols: `type x y z q`. Element-only Jmol files strip types to H/C/N/O;
epair movies use He=lone pair, Li=sigma hole.

---

## Scale systems, movies, break scan

See [scale_campaign_2026-12-04.md](../../Tasks/HbondEpair/done/scale_campaign_2026-12-04.md).

```bash
python3 -u relax_pbc_movies.py prepare          # write mol_xyzs_scale
python3 -u relax_pbc_movies.py movies 250 5     # trajs → out_relax/movies_xyz/
python3 -u relax_basepair_break_scan.py CG      # COM break scan
python3 -u bench_kernels.py scale_matrix        # #48 timing → out_bench/
```

---

## Pitfalls

1. **`mm.dt` default 0.01** — with `force_limit≈0.9`, 120 steps move ~0.008 Å. Movie fixtures use `dt=0.1`.
2. **Forget `loadEpairTypes` before `sr_model=3`** — empty / wrong SR (#54).
3. **PBC without `lvs` / image-aware excl** — NaNs or wrong exclusions.
4. **UFF GPU `outE`** — do not treat as CPU-grade totals; use forces / atom `.w` reduction until channel ownership is fixed.
5. **C++ MMFF GPU bonded ≠ pyOpenCL PN bonded** until `getMMFFf4PN` is wired on C++ multi.
6. **Nucleobase typing** — heuristic; 4-coord C → `C_3`; ring N donor/acceptor still both `N3`. Break scan is a **restrained diagnostic**, not a free binding curve.
7. **`bench_kernels.scale_matrix`** times clear+NB+`getMMFFf4PN` only — not full `run_step_PN` (no finishForces/move).
8. **nloc must be 32** on pyOpenCL PN kernels.

---

## Deeper docs

- Topical audit: [../../topical_audit/hbond_epair_correction.md](../../topical_audit/hbond_epair_correction.md)
- Design axioms: [../../Tasks/HbondEpair/design_axioms_and_architecture.md](../../Tasks/HbondEpair/design_axioms_and_architecture.md)
- PBC status: [../../Tasks/HbondEpair/done/scale_systems_and_pbc_status.md](../../Tasks/HbondEpair/done/scale_systems_and_pbc_status.md)
- Validation report: [../../DevNotes/Hbond_epair_validation_report.md](../../DevNotes/Hbond_epair_validation_report.md)
- Harness README: [../../../tests/tMMFF/epair/README.md](../../../tests/tMMFF/epair/README.md)
