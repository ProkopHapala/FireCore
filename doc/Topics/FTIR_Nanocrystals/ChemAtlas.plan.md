---
type: plan
title: Chemical motif atlas — FireCore vs CompChemUtils
description: Operational plan to generate high-symmetry Si/C NCs, tag local hydrides, and hand off QM Hessians
tags: [nanocrystal, ftir, atlas, dftb, pyscf]
timestamp: 2026-09-01
---

# Chemical motif atlas — concrete plan

Reframe of [`Matching_Exp_Atlas.md`](Matching_Exp_Atlas.md) (ChatGPT discussion). This file is the **working contract**. The chat dump stays as background; do not treat it as a runbook.

**Live snapshot (done / gaps / image links):** [`ChemAtlas_status.md`](ChemAtlas_status.md) · gallery [`browse_for_Katerina.html`](browse_for_Katerina.html) · motif spectra [`HydrideMotif_spectra.md`](HydrideMotif_spectra.md).

**Central question:** which local motifs (SiH / SiH₂ / SiH₃, {111}/{100}, edge/corner, later defects) produce which high-frequency fingerprints, including **coupling** on a facet, not isolated oscillators.

**Do not** generate thousands of random crystals until a ~10-crystal designed atlas is reviewed.

---

## 0. Repo split

| Repo | Owns | Does **not** own |
|------|------|------------------|
| **FireCore** `tests/tSiNCs/` | Geometry generation, SVG/HTML atlas, MMFF relax/Hessian/spectrum, motif tagging, PDOS projection, FF fit, XRD | DFT/DFTB+/cluster jobs |
| **CompChemUtils** `examples/tSiNCs/` | PySCF / DFTB+ / GPAW jobs (MetaCentrum bake), `vib_match.py` DFT↔DFTB↔FF mode matching | Nanocrystal generator |

**Data contract (folder of geometries):** FireCore writes XYZ/MOL2; CompChemUtils reads them, writes back `hessian.npy`, `frequencies_cm1.npy`, `modes.npy`, `relaxed.xyz`. FireCore never imports CompChemUtils.

Existing CompChemUtils path (reuse, do not reinvent): `examples/tSiNCs/generate_pyscf_vib_jobs.py` → baked jobs like `jobs_pyscf_vib_OUT_small_nc/` (already consumes `OUT_small_nc/**/init.xyz`).

---

## 1. Existing tools (how to use them)

### Generation + visual atlas (FireCore)

```bash
# Designed Wulff atlas (Si ≡ C; L0+L1 MMFF surface-nonbond relax)
node tests/tSiNCs/nanocrystals.mjs ensemble --atlas tests/tSiNCs/chem_atlas.json \
  --output-dir tests/tSiNCs/OUT_chem_atlas
PYTHONPATH=. python3 tests/tSiNCs/chem_atlas_report.py
# → tests/tSiNCs/OUT_chem_atlas/atlas/  (see ChemAtlas_MMFF_relax.md)

# Small spheres only (no relax)
node tests/tSiNCs/make_small_symmetric_nc.mjs
# → tests/tSiNCs/OUT_small_nc/{Si,C_diamond}/R*/init.{xyz,mol2}
```

Atlas folder layout (already used by HTML + file browsers):

```
OUT_chem_atlas/atlas/<tier>/<shape>/{C,Si}/   (cages: atlas/L0_ref/<id>/)
  init.xyz  init.mol2  gen_params.json
  relaxed.xyz  relaxed.mol2  02_relaxed.npz   (L0/L1 only)
  compare_111.svg  compare_100.svg  compare_001.svg
  crystal_init.json  crystal_relaxed.json
index.html   viewer.html   hydride_report.md
L1_dft/cube_C.mol2  L1_dft/cube_C_relaxed.mol2   (flat copies for MolecularBrowser)
```

Where to click: [`ChemAtlas_MMFF_relax.md`](ChemAtlas_MMFF_relax.md).

- SVG helpers: `web/common_js/nanocrystalSvg.js` (`writeCrystalCompareSvgs`, `atlasIndexHtml`, `installViewer`)
- 3D file:// viewer: `web/common_js/nanocrystalViewer.html` (embedded JSON)
- C++ browser: `./tests/tSiNCs/run_cpp_mol_browser.sh <dir>`
- Python Vispy + vibration plugin: `./tests/tSiNCs/run_vispy_mol_browser.sh <dir>`  
  Plugin already loads **either** NPZ `04_hessian` **or** CompChemUtils `frequencies_cm1.npy` + `modes.npy` (`pyBall/GUI/mol_browser_plugins/vibration_spectrum.py`).

### Classical Hessian / modes (FireCore)

```bash
python3 -m pyBall.nanocrystal_pipeline relax --init-mol2 PATH --out-npz 02_relaxed.npz --out-xyz relaxed.xyz --nonbond surface
python3 -m pyBall.nanocrystal_pipeline hessian --relaxed-xyz relaxed.xyz --out-npz 04_hessian.npz
python3 -m pyBall.nanocrystal_pipeline spectrum --hessian-npz 04_hessian.npz --out-npz 05_spectrum.npz
```

Reconstruct eigenvectors (not stored in `05_spectrum.npz`):

```python
from pyBall.nanocrystal_pipeline import solve_normal_modes_from_hessian_npz
d = solve_normal_modes_from_hessian_npz('04_hessian.npz')
# d['omegas_cm'], d['modes_cart']  # (3N, nmode) Cartesian
```

**Hessian source:** keep **one** source per atlas (`mmff` FD vs `topology` linear). Record it in `gen_params.json`. Do not mix.

### Hydride typing / FF fit (FireCore)

- `pyBall/FFfit_utils.assign_si_environment_types(symbols, bonds)` → `SiH` / `SiH2` / `SiH3` / `Si`
- `get_frequencies_cm1(H, masses, …)` — FF vs DFT frequency comparison
- CLI: `python3 tests/tSiNCs/test_FFfit.py --si-subtypes --cases all_Si`
- 1D spectra: `pyBall/FFfit_plots.plot_spectrum` (stick + Gaussian)

**Missing (to add in FireCore, not CompChemUtils):** bond-stretch PDOS \(W_{g n}\), Hessian projection onto Si–H stretch coordinates, 3D amplitude maps. Spec in §4.

### QM reference (CompChemUtils)

```bash
cd /home/prokop/git/CompChemUtils/examples/tSiNCs
python3 generate_pyscf_vib_jobs.py --geom-root /path/to/FireCore/tests/tSiNCs/OUT_chem_atlas \
  --out-dir jobs_pyscf_vib_chem_atlas
```

Mode matching between methods: `examples/tSiNCs/vib_match.py` (Hungarian on mass-weighted eigenvectors). **Use this**, do not reimplement.

DFTB SK (recommendation for the other agent, not FireCore):

| Role | Set | Notes |
|------|-----|--------|
| First Si–H try | **pbc-0-3** | Bulk Si; check Si–H pairs exist |
| Surface C/H / organosilicon | **matsci-0-3** | Published a-Si:H use |
| Cross-check | GFN1-xTB (Si-refit if available) | Not Slater–Koster |
| Always | **SCC = Yes** | Current some `make_dftb_calc` paths are non-SCC; IR needs charges |

PySCF baked jobs already use **PBE / def2-SVP / ccecp** — keep that; do not drop to STO-3G for science.

Size ladder (same motifs, smallest crystal that still contains them):

| Folder | N | Method (few-second energy; Hessian scales worse) |
|--------|--:|--------------------------------------------------|
| `L0_ref/` | 26 (cages) | PySCF PBE/def2-SVP |
| `L1_dft/` | 62–74 (`nLat=0.85`; cube/octa ± one XH₂) | PySCF; small hydride clusters (10–100 atoms) |
| `L2_dftb/` | 501–917 (`nLat=2`) | SCC-DFTB+; first size that looks like cube/octa |
| `L3_ff/` | 1575–2691 (`nLat=3`) | MMFF only |

**Wulff (not miller slabs):** Si and C are the same diamond lattice. Cuts are identical in units of `a`; only the lattice constant differs. `{100}` cube, `{111}` octahedron, `{100}+{111}` truncated octahedron, `{110}` rhombic dodecahedron. At L1 (`nLat=0.85`) truncated ≡ cube and rhombic ≡ octa — extra planes fall between diamond shells and cut zero atoms. Distinct trunc/rhomb need `nLat≥1.35` (N≳160), past DFT, so L1 keeps only cube+octa. Open MolecularBrowser on `L1_dft/` — flat `cube_C.mol2` / `cube_C_relaxed.mol2` / `cube_5ring_C.mol2`. Nested `shape/C/` folders have 0 images until you enter them. Do not use `diamond_primitive.cif`.

---

## 2. Phase 0 — generate + review (FireCore, **now**)

**Goal:** same Wulff polyhedra for Si and C (rescaled diamond), H-capped, three sizes.

| Shape | Faces | Hydride on faces | L1 `nLat=0.85` | L2 `nLat=2` | L3 `nLat=3` |
|-------|--------|------------------|---------------:|------------:|------------:|
| cube | {100} | XH₂ | 65 | 917 | 2691 |
| octahedron | {111} | XH (6 vertex XH₂) | 71 | 651 | 1689 |
| cube_5ring / octa_5ring | parent − one XH₂ | two 5-rings | 62 / 68 | — | — |
| cube_7ring / octa_7ring | parent + one XH₂ | two 7-rings | 68 / 74 | — | — |
| truncated_octahedron | {100}+{111} | mixed | *alias of cube* | 609 | 1575 |
| rhombic_dodecahedron | {110} | mostly XH | *alias of octa* | 501 | 1657 |
| cages | — | 4 XH + 6 XH₂ | adamantane / Si10H16 | — | — |

`nLat` = distance to the **primary** facet family in units of conventional `a`. Same `nLat` for Si and C ⇒ identical N and swapped CH↔SiH counts.

**L1 discretization:** extra `{100}` on the truncated octahedron clips the same 6 ⟨100⟩ vertices that distinguish octa from cube, so truncated ≡ cube. `{110}` at this nLat does not clip those vertices, so rhombic ≡ octa. The generator **fails** if two Wulff names produce the same heavy sites. Ring defects (one collapse / one insert) are L1-only for DFT.

Config: `tests/tSiNCs/chem_atlas.json`. Output: `tests/tSiNCs/OUT_chem_atlas/atlas/{L0_ref,L1_dft,L2_dftb,L3_ff}/<shape>/{C,Si}/`. MMFF pre-relax on L0+L1 only (`relax: 1`, `relax_nonbond: surface`); L2/L3 stay unrelaxed.

```bash
node tests/tSiNCs/nanocrystals.mjs ensemble --atlas tests/tSiNCs/chem_atlas.json \
  --output-dir tests/tSiNCs/OUT_chem_atlas
PYTHONPATH=. python3 tests/tSiNCs/chem_atlas_report.py
./tests/tSiNCs/run_cpp_mol_browser.sh tests/tSiNCs/OUT_chem_atlas/atlas
```

Review: `index.html` / `viewer.html`; MolecularBrowser sees `L0_ref`, `L1_dft`, `L2_dftb`, `L3_ff`, then shape, then C vs Si.

### Phase 0+1 status (geometries + L0/L1 MMFF relax)

See `OUT_chem_atlas/atlas/index.md` and `hydride_report.md`. Report: [`ChemAtlas_MMFF_relax.md`](ChemAtlas_MMFF_relax.md). Adamantane = 4 CH + 6 CH2; Si10H16 = 4 SiH + 6 SiH2. Cube is XH₂-rich; octahedron is XH-rich. **SiH₃/CH₃ still zero** (prune drops undercoordinated corners). Si ≡ C atom-for-atom on every Wulff pair. L0+L1 MMFF surface-NB converged (`fmax ~ 10⁻³`, min H···H ≥ 1.4 Å). Hessian/spectrum still open.

---

## 3. Phase 1 — classical spectra + tagging (FireCore, after geometry OK)

1. **Done.** Relax L0+L1 with MMFF **surface-only nonbond** — [`ChemAtlas_MMFF_relax.md`](ChemAtlas_MMFF_relax.md).
2. Hessian + `solve_normal_modes_from_hessian_npz`.
3. Tag atoms: hydride count **and** facet (Miller provenance if cut is planes; else local surface normal vs {111}/{100}/{110}).
4. Write compact `06_attribution.npz`: `omega_cm[nmode]`, `W[nmode, ntag]`, optional IR weights. **Do not** store full eigenvectors for large ensembles.
5. Plots: tagged 1D PDOS (2000–2180 Si–H; 2800–3000 C–H); 3D map = per-atom \(\sum_n |u_{i n}|^2\) in a frequency window (reuse Vispy plugin / `plotUtils`).

Coupling (user requirement, beyond independent bonds): project Hessian onto stretch coordinates \(q_b=\hat r\cdot(u_H-u_X)\), build \(H_{bb'}\) in that subspace, look at in-phase vs out-of-phase combinations on a {111} patch. Implementation lives in `pyBall/FTIR.py` or `FFfit_utils.py` (shared), thin script in `tests/tSiNCs/`.

IR intensity: start with bond-dipole \(p'\approx 0.16\,e\) (clustered Si–H); **not** fixed QEq charges. Later DFT \(\partial\mu/\partial r\). Raman later.

---

## 4. Phase 2 — same geometries, three methods (CompChemUtils + FireCore)

For each **tier-A/B** crystal:

| Method | Who | Artifacts |
|--------|-----|-----------|
| MMFF | FireCore pipeline | `04_hessian.npz`, modes via `solve_normal_modes_*` |
| DFTB+ SCC | CompChemUtils | `hessian.npy` (N,3,N,3) Ha/Bohr², `modes.npy`, `frequencies_cm1.npy` |
| PySCF PBE/def2-SVP | CompChemUtils bake | same npy contract as `jobs_pyscf_vib_OUT_small_nc` |

Compare with `vib_match.py` (overlap, not sorted frequencies). Report **hydride-stretch** error only, plus \(\Delta\nu\) on paired defects later.

FF refinement only if stretch **ordering** is wrong or within-class scatter ≳ 15–20 cm⁻¹. Global RMSE ~30 cm⁻¹ is not the metric.

---

## 5. Later (not this milestone)

- Paired defects: \(\Delta S = S_{\rm defect}-S_{\rm parent}\) (bridge insert/collapse)
- Random ensembles + \(w_c\) fit to Kusová (shared Gaussian components)
- Joint FTIR+XRD weights
- Oxygen / sp² CD samples — out of model

---

## 6. CompChemUtils agent handout

See [`/home/prokop/git/CompChemUtils/examples/tSiNCs/HANDOUT_chem_atlas.md`](../../../CompChemUtils/examples/tSiNCs/HANDOUT_chem_atlas.md) (written with this plan). Geometry root after Phase 0:

`FireCore/tests/tSiNCs/OUT_chem_atlas/atlas/<tier>/<shape>/{C,Si}/relaxed.xyz` (L0/L1) or `init.xyz` (L2/L3).

---

## 7. Implementation order

**Done:** Wulff generator + L0/L1 MMFF surface-nonbond pre-relax (`relax_nonbond: surface`). Miller `C_111`/`C_100` names retired.

**Stop until L1 relaxed geometries are reviewed** (compare SVGs / `*_relaxed.mol2`). Then CompChemUtils starts with `L0_ref/C_adamantane` and `L0_ref/Si_Si10H16` **`relaxed.xyz`**, then `L1_dft/octahedron/{C,Si}` and `L1_dft/cube/{C,Si}`, then the `_5ring` / `_7ring` pairs (ΔS vs parent). Do not PySCF anything in `L3_ff/`.
