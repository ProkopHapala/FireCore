---
type: UserGuide
title: Run MMFFsp3 / UFF with H-bond PN correction (CPU & GPU, ±PBC)
tags: [forcefield, h-bond, epair, PN, MMFF, UFF, OpenCL, PBC]
timestamp: 2026-12-09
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
| **GPU C++ OpenCL MMFFsp3+PN** | `pyBall.MMFF_multi` | **`getMMFFf4PN`** (wired when `sr_model!=0`) | `setPnGpuMode` | YES (XYZ with `lvs`) | `test_cpp_production_relax.py`, `test_cpp_getmmff4pn_parity.py` | Bonded force parity vs pyOpenCL on H2O (max\|ΔF\|~1e-6) |
| **GPU pyOpenCL UFF+PN** (2026-12-23) | `pyBall.OCL.UFF_PN` (topology from the C++ builder via `export_uff_pn`) | `UFF.cl` eval*_UFF | split | no | `tests/HBond_MD/test_pyocl_vs_cpp.py` | Forces identical to C++, 300 K averages agree; no FIRE |
| **CPU MMFFsp3+PN** | `pyBall.MMFF` | `ffl` | `PNNonBond.h` | YES (PN gate hoisted before PBC branch since 2026-06-24; before that the PBC branch silently selected legacy LJ) | `test_uff_cpu_pbc_oracle.py` | CPU serial/OMP match explicit-image oracle (2e-10) |
| **GPU C++ OpenCL UFF+PN** | `pyBall.MMFF_multi` `bUFF=True` | `run_uff_ocl` **FIRE** (cvf) | same PN | YES | `test_uff_pn_gpu_smoke.py`, `test_uff_oute_parity.py`, `relax_scale_fire_movies.py` | outE ↔ CPU + FD; FIRE Fmax≲1e-2 on xylitol/AT/CG |
| **CPU UFF+PN** | `pyBall.MMFF` `bUFF=True` | `run_FIRE` | same | YES | `test_pn_eval_contract.py` | PN vs LJ increment on CPU; GPU early-stop / CPU↔GPU energy parity **not** covered |

Still unsupported on the production bonded PN step path: **GridFF/surface**. Prefer **neutral**
cells for energy ranking (charged-cell PBC is not a priority).

Topology policy: planar conjugated nitrogen (amide/peptide/pyrrole-like, three real sigma bonds and `npi>0`)
does **not** receive a localized epair dummy; that lone pair is represented as delocalized in the pi system.
Pyridine-like `nb=2` acceptors and ordinary non-conjugated epair hosts still use dummy sites.

### Known High issues (corrected 2026-12-04 — full trail in scale_campaign §6)

1. **UFF GPU `outE`:** bond `+=0.5*(E−Enb)` per endpoint; assemble **adds** `.w`; host `sum(fapos.w)`.
   Do **not** reintroduce host `0.5*sum` or assemble overwrite of `.w`.
   Gate: `python3 -u test_uff_oute_parity.py` [optional typed XYZ; one init per process].
2. **UFF replica independence:** `upload()` / `upload_uff_sys()` set residency; per-replica I/O must
   use packed `host_*_UFF` + device offsets (`i0a`…), never `ffu.neigh*+i0a`.
   Gate: `test_uff_first_call_distinct_poses.py` and `… --per-replica`.
3. **C++ MMFFsp3+PN bonded:** `getMMFFf4PN` when `sr_model!=0`. Typed C++/python topology parity now passes
   (`test_topology_typed.py`, 10/10 — bonded/topology scope only, not full-system scan transferability).
   `eval_force_MMFF` is state-neutral on both backends (kernel `dt=0` early-exit, no `cvf` round-trip) and the
   CPU branch (`iParalel=0`) includes the same PN-gated nonbonded evaluation; CPU-vs-GPU force-only parity is
   regression-tested (`test_mmff_eval_force_parity.py`, max|dF|~4e-6 float32 noise).
4. **UFF damped MD + force limits:** the production GPU path is chunked damped MD with host-side `<f|v>` checks,
   not true GPU-resident FIRE. Since the 2026-06-24 correctness campaign the integrator ABI is unified
   `MDpars=(dt, Flim, vdamp, cf)` for both UFF and MMFF kernels — **force cap and velocity damping are
   independent parameters** (previously MMFF silently reused damping as the force cap). Cap **NB pairs** with
   `FmaxNonBonded≈10`; keep **total** `Flim` large (~1000).
   Do **not** use `damp=0.99` or total Flim≈10 (freeze / melt bonds). The 2026-02-21 checkpoint fixed the legacy
   xylitol UFF PN-off GPU regression (finite forces), but PN-off remains only a diagnostic LJ baseline. Report:
   [gpu_relax_fire_campaign_2026-12-09.md](../../Tasks/HbondEpair/done/gpu_relax_fire_campaign_2026-12-09.md).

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
python3 -u relax_scale_fire_movies.py    # FIRE movies + log Fmax (xylitol/AT/CG)
```

```python
from pyBall import MMFF_multi as mmff
mmff.setPNLayout(True)
mmff.loadEpairTypes('Paolos_Data/EpairTypes.dat')
mmff.setPnGpuMode(2)
mmff.setExclusion2(1)
mmff.init(..., bMMFF=True, bEpairs=True, bUFF=True, nPBC=(0, 0, 0), ...)
mmff.getBuffs_UFF()
mmff.run(1, iParalel=3, dt=0.05, damping=0.1, Fconv=1e-4)  # iParalel=3 → run_uff_ocl (FIRE)
```

PBC: same `nPBC` + lattice rules; `run_uff_ocl` never had an nPBC reject gate.

View FIRE XYZ (Paolo types + `X` epairs) with MolViewer, not raw JSmol:

```bash
python -u -m pyBall.GUI.MolViewer -f out_relax/fire_movies/uff_AT_on.xyz
```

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

See [scale_campaign_2026-12-04.md](../../Tasks/HbondEpair/done/scale_campaign_2026-12-04.md)
and [gpu_relax_fire_campaign_2026-12-09.md](../../Tasks/HbondEpair/done/gpu_relax_fire_campaign_2026-12-09.md).

```bash
python3 -u relax_pbc_movies.py prepare          # write mol_xyzs_scale
python3 -u relax_pbc_movies.py movies 250 5     # trajs → out_relax/movies_xyz/
python3 -u relax_scale_fire_movies.py           # FIRE → out_relax/fire_movies/
python3 -u relax_basepair_break_scan.py CG      # COM break scan
python3 -u bench_kernels.py scale_matrix        # #48 timing → out_bench/
```

---

## Pitfalls

1. **`mm.dt` default 0.01** — with `force_limit≈0.9`, 120 steps move ~0.008 Å. Movie fixtures use `dt=0.1`.
2. **Forget `loadEpairTypes` before `sr_model=3`** — empty / wrong SR (#54).
3. **PBC without `lvs` / image-aware excl** — NaNs or wrong exclusions.
4. **UFF GPU `outE`** — channel-correct after bond half-write + assemble `.w` add; gate `test_uff_oute_parity.py`.
5. **C++ MMFF GPU bonded** uses `getMMFFf4PN` under PN; gates `test_cpp_getmmff4pn_parity.py` and `test_topology_typed.py`.
6. **Nucleobase typing** — heuristic; 4-coord C → `C_3`; ring N donor/acceptor still both `N3`. Break scan is a **restrained diagnostic**, not a free binding curve.
7. **`bench_kernels.scale_matrix`** times full `run_step_PN` wall (clean+NB+bonded+finishForces/move) plus NB device events.
8. **nloc must be 32** on pyOpenCL PN kernels.
9. **UFF PN-off** is only a legacy diagnostic LJ baseline.
10. **Correctness campaign 2026-06-24/25:** six defects outside the pair kernels fixed and regression-tested
   (13/13): `cleanForceMMFFf4` OOB writes, MDpars force-cap/damping collision, CPU periodic PN dispatch
   bypass, UFF `run_omp` cvf/reduction/bonded-gating bugs, NaN-as-convergence (now fail-loud), force-only
   state neutrality + CPU subtraction double-count. Details:
   [../../topical_audit/hbond_epair_correction.md](../../topical_audit/hbond_epair_correction.md). The old xylitol GPU blow-up was corrected in the 2026-02-21 checkpoint; do not “fix” residual instability with damp=0.99.
10. **Paolo-typed XYZ** — MolViewer (`pyBall.GUI.MolViewer`); JSmol needs element-only dumps.

---

## Deeper docs

- Topical audit: [../../topical_audit/hbond_epair_correction.md](../../topical_audit/hbond_epair_correction.md)
- FIRE/e2e campaign: [../../Tasks/HbondEpair/done/gpu_relax_fire_campaign_2026-12-09.md](../../Tasks/HbondEpair/done/gpu_relax_fire_campaign_2026-12-09.md)
- Design axioms: [../../Tasks/HbondEpair/design_axioms_and_architecture.md](../../Tasks/HbondEpair/design_axioms_and_architecture.md)
- PBC status: [../../Tasks/HbondEpair/done/scale_systems_and_pbc_status.md](../../Tasks/HbondEpair/done/scale_systems_and_pbc_status.md)
- Validation report: [../../DevNotes/Hbond_epair_validation_report.md](../../DevNotes/Hbond_epair_validation_report.md)
- Harness README: [../../../tests/tMMFF/epair/README.md](../../../tests/tMMFF/epair/README.md)
