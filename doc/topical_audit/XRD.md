---
type: TopicalAudit
title: Powder XRD / pair distribution of Si and diamond nanocrystals
description: Inventory of Debye powder XRD, pair histograms, and the Kusová strain-gradient science (effective crystalline size vs actual NC structure).
tags: [xrd, pdf, debye, nanocrystal, silicon, diamond]
timestamp: 2026-09-04
---

# Powder XRD and pair distribution (Si / diamond NCs)

**This file is the XRD inventory + science checklist.**  
**Product report (agents start here):** [`../Topics/FTIR_Nanocrystals/Atlas_Strain_PDF_XRD.md`](../Topics/FTIR_Nanocrystals/Atlas_Strain_PDF_XRD.md).  
Engine writeup: [`../Topics/FTIR_Nanocrystals/XRD_progress.md`](../Topics/FTIR_Nanocrystals/XRD_progress.md). Design chat: [`../Topics/FTIR_Nanocrystals/XrayDiffraction.chat.md`](../Topics/FTIR_Nanocrystals/XrayDiffraction.chat.md). Project briefing (FTIR + XRD): [`SiNCs.md`](SiNCs.md). Joint FTIR/XRD strategy: [`../Topics/FTIR_Nanocrystals/Matching_Exp_Atlas.md`](../Topics/FTIR_Nanocrystals/Matching_Exp_Atlas.md) §7.

Marks: `[x]` done and usable · `[*]` exists but is **not** the Kusová product (demo / diagnostic / wrong size) · `[~]` exists, needs a retune or a missing piece · `[ ]` planned, not coded.

---

## Summary — what Katerina actually wants (2026-09-03)

Experiment measures a **powder** diffractogram. That is the orientational average of \(|F(\mathbf{Q})|^2\), which for a finite cluster is exactly the **Debye transform of the pair-distance histogram** (the PDF, up to \(4\pi r^2\) and form factors):

\[
I(Q)=\sum_{i,j} f_i(Q)f_j(Q)\,\mathrm{sinc}(Q r_{ij})
\quad\leftrightarrow\quad
H(r)=\sum_{i<j}\delta(r-r_{ij}).
\]

They post-process \(I(Q)\) to an **effective crystalline size** (Scherrer-like). That number is **not** the geometric particle diameter, and it is **not** the radius of a discrete crystalline core sitting in amorphous stuff.

The physical picture we agreed:

- There is a **crystalline core** whose lattice is close to bulk Si (or diamond).
- Toward the H-passivated surface, and around defects (5/7-rings, bridges), bonds **gradually** stretch/compress. Local lattice constant is a **3D field** \(a(\mathbf{r})\), not a two-phase core/shell.
- Outer shells still look tetrahedral, but they no longer Bragg-cohere at the bulk \(Q_{hkl}\). A size fit then reports an *apparent* crystalline diameter **smaller** than the particle — that is the quantity to correlate with structure.

**Product:** maps on a few **representative large** crystals (L2 ~2 nm, L3 ~3 nm, not L1 DFT clusters): radial / slice \(a(\mathbf{r})\) or Si–Si nn vs \(r\), the PDF \(H(r)\) / \(\Delta g(r)\), powder \(I(Q)\), and the Scherrer size read from \(I(Q)\) vs geometric size vs a “coherent-core” radius (e.g. where \(|\Delta a/a|<\varepsilon\)).

FTIR on the same crystals still owns surface chemistry (SiH / SiH₂ / facets). XRD owns the **core strain gradient**.

---

## Method checklist

### A. Physics operator (powder)

- [x] **Debye equation on a finite cluster** (no PBC, no Scherrer approximation baked in). `XRDDebye` + `XRDDebye.cl`.
- [x] **Pair-distance histogram \(H_{ab}(r)\)** then sinc transform. This *is* the PDF channel experiment sees. Partial pair types H–H, H–X, X–X.
- [x] **Cromer–Mann \(f(Q)\)** for H, C, Si (`form_factors.py`). H is almost invisible; Si–Si (or C–C) dominates \(I(Q)\).
- [x] **Self-scattering** \(\sum_i f_i^2\) added in the Python tests (not inside the kernel).
- [ ] **Lorentz–polarisation** post-multiply on \(I(Q)\). Easy; not coded.
- [ ] **Instrumental Gaussian in \(Q\)** (diffractometer FWHM from Katerina). Not coded.
- [ ] **Cu Kα \(2\theta\) axis** on plots (\(Q=4\pi\sin\theta/\lambda\), \(\lambda=1.5406\) Å). Preview used \(Q\) only.
- [*] **3D FFT of a density grid** — discussed in the chat, correctly rejected for these sizes (\(N\sim10^2\)–\(10^4\)). Do not implement.
- [*] **Direct plane-wave \(F(\mathbf{Q})\) spherical average** — same chat; too many orientations. Debye is the powder operator.

### B. Thermal vs static strain

- [x] **Static distortion is automatic** if the histogram uses **relaxed** coordinates. Unrelaxed lattice cuts have zero strain gradient — they only show finite-size peak width.
- [x] **Constant-\(\sigma\) Gaussian in \(r\)** (`pair_histogram_gaussian`) — isotropic Debye–Waller analogue.
- [x] **Frozen-stiffness \(\sigma_{ij}=\sqrt{k_B T/k_{ij}}\)** from local 3×3 Hessian blocks. Lower bound (freezes the rest of the crystal). Distant pairs fall back to \(\sigma=0.02\) Å.
- [*] **Exact \(\sigma_{ij}\) via \(H^+\)** (`compute_sigma_exact`, batched `splu`). Usable at N=270 (~8 s); **too slow for N>500**. Not the Kusová path. Selected inversion / mode expansion listed in `XRD_progress.md`, not coded.
- [ ] **Thermal smear on L2/L3** after those crystals have a Hessian. L2/L3 atlas has **no** `04_hessian.npz`.

### C. Structures (what we can feed the operator)

- [x] **JS generator** — sphere / Miller / Wulff, H-cap, probabilistic `insertProb`/`collapseProb` bridges, deterministic L1 `5ring`/`7ring`, **`silyl100Prob` / `silyl111Prob`**, `fuseProb` + `fuseNHMin`. `Nanocrystals.js`, `chem_atlas.json`.
- [x] **L1 Wulff cube/octa ± 5/7-ring**, Si and C, **MMFF-relaxed** (~62–74 atoms, ~1 nm). Right for DFT/FTIR; **wrong size for powder XRD** (FWHM ~0.7 Å⁻¹, molecular blob).
- [x] **L2 / L3 Wulff xyz on disk** (cube 917 / 2691 atoms, octa 651 / 1689, …). **Unrelaxed** lattice cuts. Finite-size Bragg envelope only — **no** surface strain gradient until FIRE.
- [~] **L2 C MMFF own-min** (`run_mmff_ownmin_l2.py`) exists for FTIR. Not wired to Debye; not a strain-map product.
- [*] **C diamond spheres R=6/8/10** (`test_debye_histogram.py`, `test_large_crystal.py`). Engine demos, not Wulff, not Si, not strain maps.
- [x] **MMFF-relax L2 Si** (4 Wulff shapes) with surface nonbond — `tests/tXRD/run_atlas_strain_xrd.py` → `tests/tSiNCs/OUT_XRD/atlas_strain/L2/`. Pipeline must `MMFF.clear()` between crystals (else 2nd init corrupts NonBondNeighs / collapses).
- [ ] **MMFF-relax L3 Si** (same surface-NB policy) — not run yet (~3 nm, slower O(N²) surface NB).
- [x] **L1 cube/octa ± 5/7-ring** in strain/PDF/XRD overview (`OUT_XRD/atlas_strain/L1/`) — surface XH₂ collapse/insert; σδ jumps on 5-ring. Not bulk vacancy/interstitial.
- [x] **L2 passivation / silyl strain gallery** — [`OUT_passivation_strain/`](../../tests/tSiNCs/OUT_passivation_strain/index.html): surface-NB FIRE + PDF/XRD overlays. **{100}** `silyl100Prob` (cube/trunc SiH₂→SiH₃) and **{111}** `silyl111Prob` (octa/trunc SiH→Si–SiH₃; `fuseNHMin=3` joins silyls → SiH₂–SiH₂). Cube has no {111}.
- [ ] **Defect-density series on one L2 shape** (0, 2, 5, 10 surface 5/7-rings or graded `silyl111Prob`). Generators ready; not yet a single-shape density sweep in `run_atlas_strain_xrd.py`. One L1 ring is XRD-invisible on a 3 nm crystal.
- [ ] **Bulk Si vacancy / self-interstitial**. **Not generated.** 5-ring = collapse one *surface* XH₂; 7-ring = insert one *surface* XH₂. Do not pretend those are lattice vacancies.

### D. Strain-gradient maps (the new product)

- [*] **Bond-length coloring** exists as a viewer primitive (`VispyUtils.compute_bond_colors_by_length`; C++ MolecularBrowser length colormap). Not a radial \(a(r)\) science plot, not exported as a map.
- [x] **Per-bond \(\Delta \ell/\ell_0\)** vs bulk Si–Si 2.357 Å — `pyBall/XRD/strain_pdf.py` + 2×2 plots under `OUT_XRD/atlas_strain/` (XY ortho **with H** | PDF / 3D equal-aspect **with H** | XRD).
- [x] **Radial profile** \(\delta(r_{\mathrm{mid}})\) — `strain_radial.png` next to each plot.
- [~] **3D bond-strain map** shipped (equal aspect + H); true local \(a(\mathbf{r})\) voxel/slice still open.
- [ ] **Shell-resolved PDF** — \(H(r)\) using only pairs with both atoms inside radius \(R\), or pairs whose midpoint is in a shell. Shows which shells still Bragg-cohere.
- [ ] **\(\Delta g(r)=g-g_{\mathrm{parent}}\)** next to \(\Delta I(Q)\) (already recommended in Matching_Exp_Atlas §7; not plotted except a one-shot L1 numpy preview).
- [x] **Apparent size from \(I(Q)\)** — FWHM of (111) → Scherrer \(D\) on each L2 plot (cube ~22 Å, octa/TO ~19 Å, rhombic ~18 Å). Correlate to “coherent-core” radius still open.
- [ ] **Overlay on experimental \(2\theta\)** once the diffractogram file is in the repo (FTIR plots live under `SiH_CH_FTIRs_Kusova/`; **no XRD xy/xye found**).

### E. Ensemble / pipeline

- [x] **Sum histograms then one Debye** (`ensemble_histogram`, `ensemble_histogram_gaussian`). Correct for size/shape polydispersity.
- [*] **8 rotated copies of the same R=6 diamond** (`test_ensemble_exact.py`) — accumulation test, not a physical ensemble.
- [ ] **Wire Debye into `nanocrystal_pipeline` / `nanocrystals.mjs ensemble`** so FTIR and XRD share crystals.
- [ ] **Joint \(w_c\)** on FTIR + XRD (Matching_Exp_Atlas). Premature until X_c(Q) exists for relaxed L2/L3.

### F. Single-crystal 2D (not the powder experiment)

- [x] **WebGL 2.0 fragment-shader \(F(\mathbf{Q})\)** — `scripts/generate_xrd_webgl.py` embeds GLSL (not a standalone `.glsl` file). Rotating detector image + ball-and-stick overlay.
- [*] Useful for teaching Ewald / orientation. **Not** what they measure. Do not spend cycles here for the Kusová comparison.

---

## Implementations

| Language | Location | Status | Role |
|----------|----------|--------|------|
| Python | `pyBall/XRD/__init__.py` | **Active** | Exports `XRDDebye`, `load_xyz_atoms`, `get_form_factor_table`, `compute_sigma_from_sparse_blocks`, `compute_sigma_exact` |
| Python | `pyBall/XRD/debye_histogram.py` | **Active** | pyOpenCL host: histogram, Gaussian smear, Debye, ensemble accumulate, Hessian σ |
| Python | `pyBall/XRD/form_factors.py` | **Active** | Cromer–Mann H, C, Si |
| OpenCL | `cpp/common_resources/cl/XRDDebye.cl` | **Active, canonical** | `atomic_add_float` (CAS), `pair_histogram`, `pair_histogram_gaussian`, `debye_transform_q` |
| OpenCL | `web/common_resources/cl/XRDDebye.cl` | copy / resource mirror | Same kernel; Python loads the `cpp/` path |
| OpenCL | `tests/tQMMM_diacetylene/inputs/cl/XRDDebye.cl` | stray copy | Do not edit; not an XRD test |
| GLSL | embedded in `scripts/generate_xrd_webgl.py` (`GLSL_VERT`, `GLSL_FRAG_TEMPLATE`) | **Active** | Per-pixel structure factor for **single-crystal** 2D detector |
| Python | `scripts/generate_xrd_webgl.py` | **Active** | Writes standalone HTML from XYZ |
| Python | `pyBall/XRD/strain_pdf.py` | **Active** | Bond δ, Si–Si PDF, Debye wrapper, 2×2 plots (+H), multi-crystal PDF/XRD overlays (`silyl111` styles) |
| Python | `pyBall/XRD/README.md` | **Active** | Library folder index |
| Python | `tests/tXRD/run_atlas_strain_xrd.py` | **Active** | **Kusová product driver** — L1 atlas-relaxed ±rings + L2 surface-NB FIRE → `OUT_XRD/atlas_strain/` |
| Python | `tests/tXRD/test_debye_histogram.py` | **Active** | R=6 C diamond: static / const-σ / Hessian-σ |
| Python | `tests/tXRD/test_ensemble_exact.py` | **Active** | Histogram sum + exact σ demo |
| Python | `tests/tXRD/test_large_crystal.py` | **Active** | Generate–relax–Hessian–XRD for C spheres R=8, R=10 |
| JS | `web/molgui_webgpu/Nanocrystals.js` | **Active** | Geometry: cuts, H-cap, bridges, 5/7-ring, `silyl100Prob`/`silyl111Prob`, fuse. **No Debye in JS** |
| JS | `web/molgui_webgpu/MoleculeUtils.js` | **Active** | `attachSilylOnSiH` ({111}), `attachSilylOnSiH2` ({100}), `fuseSiH2ClashPairs` |
| JS | `web/molgui_webgpu/NanocrystalExport.js` | **Active** | NPZ export of those geometries |
| Node | `tests/tSiNCs/nanocrystals.mjs` | **Active** | Generate / atlas / ensemble CLI (`--silyl111Prob`, `--fuseNHMin`, …) |
| Node | `tests/tSiNCs/generate_passivation_strain_111.mjs` | **Active** | {111} silyl gallery → `OUT_passivation_strain/` |
| Node | `tests/tSiNCs/test_nanocrystal_defect_export.mjs` | **Active** | Defect NPZ regression |
| Python | `pyBall/nanocrystal_gen.py` | **Active** | Sphere cuts (used by `test_large_crystal.py`) |
| Python | `pyBall/nanocrystal_pipeline.py` | **Active** | Relax / Hessian / FTIR. Surface-NB + **`MMFF.clear()`** between crystals. **XRD not a pipeline stage** |
| Python | `pyBall/VispyUtils.py` `compute_bond_colors_by_length` | **Active** | Viewer colormap; strain maps use matplotlib, do not duplicate Debye |
| C++ | `cpp/apps/MolecularEditor/MolecularBrowser.cpp` | **Active** | Bond-length color on NPZ. No Debye |
| C++ | — | **None** | No C++ XRD host; kernel is Python/OpenCL only |

**Pitfall:** Sequential `MMFF.init` without `clear()` corrupts NonBondNeighs (2nd crystal collapses). Fixed in `nanocrystal_pipeline.relax()`.  
**Pitfall (fixed):** `load_xyz_atoms` now accepts atlas `N nbonds` first lines (`int(lines[0].split()[0])`).

**No CUDA / no WebGPU Debye.** Chat discussed them; production is OpenCL (+ numpy fallback).

---

## Results on disk (generated, mostly gitignored)

| Artifact | What it is | Kusová-relevant? |
|----------|------------|------------------|
| **`tests/tSiNCs/OUT_XRD/atlas_strain/index.html`** | Overview of L1 ±5/7-ring + L2 Wulff Si strain/PDF/XRD | **Yes — current product** |
| `tests/tSiNCs/OUT_XRD/atlas_strain/L2/*_Si/` | Surface-NB relaxed ~2 nm; 2×2 plots + radial δ | **Yes** |
| `tests/tSiNCs/OUT_XRD/atlas_strain/L1/*_Si/` | Atlas-relaxed ~1 nm ± rings; σδ fingerprint | FTIR size; XRD blob but useful for defect strain |
| **`tests/tSiNCs/OUT_passivation_strain/index.html`** | {100} + **{111} silyl** surface-NB relaxed; PDF/XRD overlays; ⟨δ⟩ tables | **Yes — passivation product** (not yet in `run_atlas_strain_xrd`) |
| `tests/tSiNCs/OUT_XRD/diamond_nc_R6_single_crystal.html` | WebGL single-crystal viewer | No (orientation demo) |
| `tests/tSiNCs/OUT_XRD/hessian_cache/diamond_R{8,10}.xyz` | Large C spheres from `test_large_crystal.py` | Size demo only |
| `tests/tSiNCs/OUT_XRD/preview_debye.json` | 2026-09-02 static numpy Debye (L2/L3 then **unrelaxed**) | Superseded by `atlas_strain/` for L2 |
| `tests/tSiNCs/OUT_chem_atlas/atlas/L2_dftb/*/init.xyz` | Unrelaxed ~2 nm Wulff | Geometry; L2 Si now also under `atlas_strain/L2/` |
| `tests/tSiNCs/OUT_chem_atlas/atlas/L3_ff/*/init.xyz` | Unrelaxed ~3 nm Wulff | Geometry ready; needs relax |
| `tests/tSiNCs/OUT_chem_atlas/atlas/L1_dft/**/relaxed.xyz` | ~1 nm, including 5/7-ring | FTIR + L1 strain maps |
| `tests/tSiNCs/SiH_CH_FTIRs_Kusova/` | Experimental **FTIR** plots | Not diffractograms |
| Experimental powder \(2\theta\) | **Not in the repo** | Blocking overlay |

L2 surface-NB Si (2026-09-04, from `summary.json`):

| Crystal | N | ⟨δ⟩ % | σδ % | (111) FWHM | D_Scherrer / Å |
|---------|--:|------:|-----:|-----------:|---------------:|
| cube | 917 | 0.70 | 0.91 | 0.26 | 21.6 |
| octahedron | 651 | 0.01 | 0.04 | 0.30 | 19.0 |
| truncated_octahedron | 609 | 0.12 | 0.45 | 0.30 | 19.0 |
| rhombic_dodecahedron | 501 | −0.02 | 0.06 | 0.32 | 17.6 |

**{111} silyl passivation** (2026-09-04, surface-NB FIRE, `OUT_passivation_strain/`):

| Crystal | N | ⟨δ⟩ % | σδ % | Chemistry |
|---------|--:|------:|-----:|-----------|
| octahedron_H | 651 | 0.01 | 0.04 | pristine {111} SiH |
| octahedron_silyl111 | 1203 | **1.36** | 0.79 | every {111} SiH → Si–SiH₃ (steric tensile) |
| octahedron_silyl111_fuse | 1039 | **0.60** | 1.61 | join neighbors → SiH₂–SiH₂ (`fuseNHMin=3`) |
| truncated_octahedron_silyl111 | 981 | 0.98 | 0.92 | {111} silyl; {100} SiH₂ kept |
| truncated_octahedron_silyl111_fuse | 875 | 0.53 | 1.47 | silyl–silyl join only |

Do **not** confuse with the earlier **{100}** `silyl100Prob` series (cube/trunc dihydride → SiH₃). Cube has **no** {111} faces.

---

## Docs, chats, audits

| File | Kind | Content |
|------|------|---------|
| **This file** | audit | Inventory + Kusová checklist |
| [`../Topics/FTIR_Nanocrystals/Atlas_Strain_PDF_XRD.md`](../Topics/FTIR_Nanocrystals/Atlas_Strain_PDF_XRD.md) | **report** | Agent entry — pipeline, results, pitfalls, prep defects |
| [`SiNCs.md`](SiNCs.md) §3.5, §7 | briefing | FTIR+XRD project; points here |
| [`Nanocrystal_Vibrations.md`](Nanocrystal_Vibrations.md) §3h | audit | Short file table |
| [`../Topics/FTIR_Nanocrystals/XRD_progress.md`](../Topics/FTIR_Nanocrystals/XRD_progress.md) | progress | 2026-06 GPU engine, thermal σ, WebGL, user guide |
| [`../Topics/FTIR_Nanocrystals/XrayDiffraction.chat.md`](../Topics/FTIR_Nanocrystals/XrayDiffraction.chat.md) | chat | Gemini/ChatGPT/DeepSeek/Kimi: Debye vs FFT vs 2D detector; Hessian σ in \(r\) |
| [`../Topics/FTIR_Nanocrystals/Matching_Exp_Atlas.md`](../Topics/FTIR_Nanocrystals/Matching_Exp_Atlas.md) §7 | strategy | Same \(w_c\) for FTIR+XRD; plot \(\Delta g(r)\) with \(\Delta I(Q)\) |
| [`../Topics/FTIR_Nanocrystals/ChemAtlas_status.md`](../Topics/FTIR_Nanocrystals/ChemAtlas_status.md) | checklist | Atlas milestones; XRD product now [~]/[x] |
| [`../Topics/FTIR_Nanocrystals/ChemAtlas_MMFF_relax.md`](../Topics/FTIR_Nanocrystals/ChemAtlas_MMFF_relax.md) | policy | Surface-NB collision groups (required for H steric) |
| [`../Topics/FTIR_Nanocrystals/ChemAtlas.plan.md`](../Topics/FTIR_Nanocrystals/ChemAtlas.plan.md) | plan | Mentions XRD / joint weights |
| [`../Topics/FTIR_Nanocrystals/README.md`](../Topics/FTIR_Nanocrystals/README.md) | index | Links report + audit |
| [`../../tests/tXRD/README.md`](../../tests/tXRD/README.md) | folder index | How to run product + engine tests |
| [`../../pyBall/XRD/README.md`](../../pyBall/XRD/README.md) | library index | `strain_pdf` + Debye |
| [`../../tests/tSiNCs/chem_atlas.json`](../../tests/tSiNCs/chem_atlas.json) | config | L1 ring_defects; L2/L3 sizes |

---

## What not to do

- Do **not** model a binary crystal/amorphous core–shell and call that the XRD fit.
- Do **not** claim a single L1 5/7-ring as an experimental powder fingerprint.
- Do **not** overlay L1 \(I(Q)\) on a 2–5 nm experimental diffractogram.
- Do **not** start a second Debye engine (JS, CUDA, grid-FFT) — extend `pyBall/XRD`.
- Do **not** treat WebGL 2D diffraction as the experimental comparison.

---

## Next compute (order)

1. ~~**Relax L2 Si** + strain/PDF/XRD 2×2 plots (+H).~~ Done — report [`Atlas_Strain_PDF_XRD.md`](../Topics/FTIR_Nanocrystals/Atlas_Strain_PDF_XRD.md).
2. ~~**{100} + {111} silyl passivation** surface-NB + maps.~~ Done — [`OUT_passivation_strain/`](../../tests/tSiNCs/OUT_passivation_strain/index.html). Next: **wire into** `run_atlas_strain_xrd.py` + graded `silyl111Prob` density series on one L2 shape.
3. **L3 Si** surface-NB + maps.
4. Scherrer \(D\) vs geometric \(D\) vs coherent-core radius (where \(|\delta|<\varepsilon\)).
5. Instrument Gaussian + LP + \(2\theta\); overlay when Katerina’s diffractogram file is added.
6. Same crystals → FTIR for joint \(w_c\) later.

---

## How to run

```bash
# Kusová product (L1 ±rings + L2 Wulff Si)
python3 tests/tXRD/run_atlas_strain_xrd.py --tier L1L2 --elem Si --skip-relax
# Engine demos only
python3 tests/tXRD/test_debye_histogram.py
python3 tests/tXRD/test_ensemble_exact.py
python3 scripts/generate_xrd_webgl.py \
  --xyz tests/tSiNCs/fixtures/vibration_parallel/structures/diamond_nc_R6_relaxed.xyz \
  --out tests/tSiNCs/OUT_XRD/diamond_nc_R6_single_crystal.html
```