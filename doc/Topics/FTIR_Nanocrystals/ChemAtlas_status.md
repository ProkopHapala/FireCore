# Chem atlas — what exists, what is missing, what to show

Snapshot **2026-09-02**. Working plan: [`ChemAtlas.plan.md`](ChemAtlas.plan.md). Relax policy: [`ChemAtlas_MMFF_relax.md`](ChemAtlas_MMFF_relax.md).

**One-line truth:** FireCore has a designed **30-crystal Wulff Si≡C geometry atlas** (L0–L3) with **L0+L1 MMFF-relaxed** shapes **and L0+L1 MMFF Hessians**. The three spectral questions ({100} vs {111}, XH vs XH₂, 5/7-ring ΔS) are plotted for MMFF/DFTB here: [`HydrideMotif_spectra.md`](HydrideMotif_spectra.md) · [`OUT_motif_spectra/index.html`](../../../tests/tSiNCs/OUT_motif_spectra/index.html). **PySCF PBE L1** of the same 12 cube/octa ± ring motifs: [`PySCF_L1_neighborhood_PDOS.md`](PySCF_L1_neighborhood_PDOS.md) · [`OUT_pyscf_jobs/stacked_C.png`](../../../tests/tSiNCs/OUT_pyscf_jobs/stacked_C.png). **DFTB+ L1 vs PySCF:** [`OUT_dftb_vs_pyscf_l1/index.html`](../../../tests/tSiNCs/OUT_dftb_vs_pyscf_l1/index.html) (all 24 DFTB jobs minima). **MMFF \(k\) vs PBE C:** one pack does not unify cube CH₂ vs octa CH ([`MMFF_C_CH_vs_CH2_kfit.md`](MMFF_C_CH_vs_CH2_kfit.md)). Frequencies: MMFF unscaled; PySCF Si **not at a minimum**. Older trees (spheres, L2 C octa/trunc/rhombic) do **not** isolate those three contrasts.

Galleries: [`browse_for_Katerina.html`](browse_for_Katerina.html) (morphology + experiment) · motif HTML above.

---

## Checklist

`[x]` done · `[~]` partial / baked but not finished · `[ ]` not done

### Phase 0 — generate + review (FireCore)

- [x] Wulff generator, Si ≡ C (same graph, only `a` differs)
- [x] L0 cages: adamantane / Si10H16 (N=26)
- [x] L1 cube {100} + octa {111} at `nLat=0.85` (N=65 / 71)
- [x] L1 5-ring (collapse XH₂) and 7-ring (insert XH₂)
- [x] L2 nLat=2 (N=501–917) and L3 nLat=3 (N=1575–2691) **geometries only**
- [x] Fail-loud if truncated/rhombic ≡ cube/octa at L1
- [x] Hydride counts: cube = XH₂-rich, octa = XH-rich; **XH₃ still zero**
- [x] Td-about-origin + Si≡C parity (`chem_atlas_report.py`)
- [x] SVG compare views + HTML `index.html` / `viewer.html`
- [x] PNG morphology galleries (`atlas/_visual/`)
- [x] L0+L1 MMFF **surface-only nonbond** relax (all 14 converged, min H···H ≥ 1.4 Å)
- [x] Explicit bonds in `.mol2`, `.xyz` (`nAtoms nBonds` + pairs), and `01_init.npz` / `02_relaxed.npz` (`bonds_ij`)
- [x] Packed heavies-then-H after 5/7-ring edits (no scrambled sticks)
- [ ] L2/L3 MMFF relax (intentionally skipped; O(N²) NB)
- [ ] SiH₃ / CH₃ corners (prune drops them)

### Phase 1 — classical spectra + tagging (FireCore)

- [x] Hessian on L0/L1 atlas (`04_hessian.npz`, MMFF FD from `relaxed.mol2`; not topology-linear)
- [x] Mode histogram (`05_spectrum.npz`) + `spectrum.png` per L0/L1 crystal
- [x] Typed X–H stretch PDOS: cube vs octa, XH vs XH₂, 5/7-ring ΔS — [`HydrideMotif_spectra.md`](HydrideMotif_spectra.md)
- [ ] `03_topology.npz` on atlas crystals (needed for topology-linear Hessian)
- [ ] `06_attribution.npz` (ω + hydride/facet tag weights, no full eigenvectors)
- [ ] Stretch-subspace coupling on a {111} patch
- [ ] Bond-dipole IR intensities (today: DOS only)
- [ ] Overlay atlas spectra on Kusová Si–H / C–H plots
- [x] Own-min MMFF \(k\) vs PBE L1 C cube vs octa (Morse + split XXX/XXH/HXH) — **does not unify**; [`MMFF_C_CH_vs_CH2_kfit.md`](MMFF_C_CH_vs_CH2_kfit.md)

### Phase 2 — same geometries, three methods

- [~] CompChemUtils **job dirs baked** (L0/L1 PySCF, L2 DFTB) — L1 PySCF canonical `/home/prokop/SIMULATIONS/SiNCs/pyscf_vib_results` (10/12 0-imag); plotted in `OUT_pyscf_jobs/` (rebuild vs tight Si)
- [x] Cage SK vs PBE spectra HTML (adamantane / Si10H16)
- [x] `OUT_dftb_vs_mmff` DFTB+ 3ob-3-1 vs MMFF on 3 L2 C crystals at **each method’s own minimum** — [`DFTB_vs_MMFF_L2.html`](DFTB_vs_MMFF_L2.html). 2026-09-02 MMFF-at-DFTB-geometry bake is INVALID ([`Hessian_at_own_minimum.md`](Hessian_at_own_minimum.md); `OUT_dftb_vs_mmff/WRONG_at_DFTB_geometry/`).
- [~] PySCF L1 cube/octa ± 5/7-ring neighborhood PDOS — [`PySCF_L1_neighborhood_PDOS.md`](PySCF_L1_neighborhood_PDOS.md). **10/12 0-imag** (`pyscf_vib_results`). Still saddles: `cube_C`, `octahedron_7ring_Si`. Plot style is the template going forward.
- [x] DFTB+ L1 of the same 12 crystals vs PySCF (`OUT_dftb_vs_pyscf_l1/`). All 24 DFTB jobs `n_imag=0`. C: mio tracks octa CH; 3ob compresses CH₂−CH. Si: pbc keeps SiH₂>SiH; matsci inverts cube.
- [ ] `vib_match.py` Hungarian overlap on hydride stretches
- [ ] Overlay atlas / PySCF PDOS on Kusová Si–H / C–H plots (blocked on `cube_C` / `octahedron_7ring_Si` + DOS≠IR)
- [ ] SCC-DFTB on L2 (pbc-0-3 Si, 3ob-3-1 C)

### Later (not this milestone)

- [ ] Ensemble mix \(w_c\) to Kusová T-series
- [x] Powder Debye + **L2 Si surface-NB strain/PDF/XRD** (+ L1 ±5/7-ring) — [`Atlas_Strain_PDF_XRD.md`](Atlas_Strain_PDF_XRD.md) · [`OUT_XRD/atlas_strain/index.html`](../../../tests/tSiNCs/OUT_XRD/atlas_strain/index.html) · [`XRD.md`](../../topical_audit/XRD.md). **Still open:** L3, graded silyl density in atlas driver, exp. \(2\theta\)
- [x] **{100}+{111} silyl passivation** surface-NB + maps — [`OUT_passivation_strain`](../../../tests/tSiNCs/OUT_passivation_strain/index.html) (`silyl111Prob` → Si–SiH₃; fuse → SiH₂–SiH₂)
- [ ] Oxygen / OxSiHᵧ
- [ ] Raman, sp² CD samples

### Engineering (viewers / NPZ)

- [x] C++ MolecularBrowser + Python Vispy + vibration plugin
- [x] Explicit `bonds_ij` in crystal NPZ (atlas backfilled 2026-09-01)
- [ ] Full 01→05 on `fixtures/si_1nm_passivation/` **on disk** (README exists; folders empty here)
- [ ] C++ vibration panel (Python Vispy only)
- [ ] Cross-viewer NPZ parity test

---

## What is on disk (chem atlas)

Root: `tests/tSiNCs/OUT_chem_atlas/atlas/` (gitignored).

| Count | Artifact |
|------:|----------|
| 30 | crystals with `init.xyz` / `init.mol2` / `01_init.npz` |
| 14 | L0+L1 `relaxed.*` + `02_relaxed.npz` |
| 14 | L0+L1 `04_hessian.npz` + `05_spectrum.npz` (MMFF FD; plots in `OUT_motif_spectra/`) |
| 0 | `03_topology.npz` (topology-linear Hessian still unused) |
| 152 | compare / rings SVGs |
| 4 | morphology PNGs in `_visual/` |

Hydride table: [`OUT_chem_atlas/atlas/hydride_report.md`](../../../tests/tSiNCs/OUT_chem_atlas/atlas/hydride_report.md).

---

## Browse bank (images / HTML, no C++ browser)

Paths are from **FireCore repo root**. Open HTML/SVG/PNG in a file manager or Firefox.

### A. Show Katerina first (geometry story)

| What | Open |
|------|------|
| **Clickable SVG atlas** | [`tests/tSiNCs/OUT_chem_atlas/atlas/index.html`](../../../tests/tSiNCs/OUT_chem_atlas/atlas/index.html) |
| **Motif FTIR questions** | [`HydrideMotif_spectra.md`](HydrideMotif_spectra.md) · [`OUT_motif_spectra/index.html`](../../../tests/tSiNCs/OUT_motif_spectra/index.html) |
| **3D in browser** (file:// JSON, no install) | [`…/atlas/viewer.html`](../../../tests/tSiNCs/OUT_chem_atlas/atlas/viewer.html) |
| **This pack** (embeds key PNGs) | [`browse_for_Katerina.html`](browse_for_Katerina.html) |
| Face-on grid | [`…/_visual/gallery_001.png`](../../../tests/tSiNCs/OUT_chem_atlas/atlas/_visual/gallery_001.png) |
| Iso grid (all sizes) | [`…/_visual/gallery_iso.png`](../../../tests/tSiNCs/OUT_chem_atlas/atlas/_visual/gallery_iso.png) |
| L1 cube vs octa 3D | [`…/_visual/gallery_3d_L1_cube_octa.png`](../../../tests/tSiNCs/OUT_chem_atlas/atlas/_visual/gallery_3d_L1_cube_octa.png) |
| L1 5-ring / 7-ring | [`…/_visual/gallery_L1_rings.png`](../../../tests/tSiNCs/OUT_chem_atlas/atlas/_visual/gallery_L1_rings.png) |
| Cube vs octa (C, init vs relax) | [`…/L1_dft/cube/C/compare_001.svg`](../../../tests/tSiNCs/OUT_chem_atlas/atlas/L1_dft/cube/C/compare_001.svg) · [`…/octahedron/C/compare_001.svg`](../../../tests/tSiNCs/OUT_chem_atlas/atlas/L1_dft/octahedron/C/compare_001.svg) |
| 5-ring topology (colored rings) | [`…/cube_5ring/C/rings_iso.svg`](../../../tests/tSiNCs/OUT_chem_atlas/atlas/L1_dft/cube_5ring/C/rings_iso.svg) |
| 7-ring | [`…/cube_7ring/C/rings_iso.svg`](../../../tests/tSiNCs/OUT_chem_atlas/atlas/L1_dft/cube_7ring/C/rings_iso.svg) |
| Same for Si | replace `/C/` → `/Si/` |

Story in pictures: cube = {100} **XH₂**; octa = {111} **XH**; 5-ring = remove one XH₂; 7-ring = add one XH₂; Si and C are the same graph.

### B. Experimental target (Kusová)

| What | Open |
|------|------|
| Si–H standards | [`tests/tSiNCs/SiH_CH_FTIRs_Kusova/SiH-standard-v01.png`](../../../tests/tSiNCs/SiH_CH_FTIRs_Kusova/SiH-standard-v01.png) |
| Linde / Messer / bubbler | [`MLinde-v01.png`](../../../tests/tSiNCs/SiH_CH_FTIRs_Kusova/MLinde-v01.png) · [`MMesser-v01.png`](../../../tests/tSiNCs/SiH_CH_FTIRs_Kusova/MMesser-v01.png) · [`M bubbler.png`](../../../tests/tSiNCs/SiH_CH_FTIRs_Kusova/M%20bubbler.png) |
| ND C–H | [`ND-fits-v01.png`](../../../tests/tSiNCs/SiH_CH_FTIRs_Kusova/ND-fits-v01.png) |

These are **experiment**. We do **not** yet have a matching simulated envelope from the Wulff atlas.

### C. Spectra that exist (not the Wulff atlas)

| What | Open |
|------|------|
| FFfit Si subtype spectra (best current classical vs DFT) | [`tests/tSiNCs/OUT_FFfit_plots/typing_comparison_all_Si_hierarchical_joint_v2/`](../../../tests/tSiNCs/OUT_FFfit_plots/typing_comparison_all_Si_hierarchical_joint_v2/) |
| FFfit write-up | [`tests/tSiNCs/SiNCs_FFfit_summary.md`](../../../tests/tSiNCs/SiNCs_FFfit_summary.md) |
| Cage SK vs PySCF (HTML) | [`/home/prokop/git/CompChemUtils/examples/tSiNCs/jobs_dftb_vib_cages/cage_sk_vs_pyscf_spectra.html`](/home/prokop/git/CompChemUtils/examples/tSiNCs/jobs_dftb_vib_cages/cage_sk_vs_pyscf_spectra.html) |
| Cage hydride PDOS | [`…/cage_hydride_pdos.html`](/home/prokop/git/CompChemUtils/examples/tSiNCs/jobs_dftb_vib_cages/cage_hydride_pdos.html) |
| Adamantane / Si10H16 overlays | [`CompChemUtils/…/results/adamantane/plots/overlay.png`](/home/prokop/git/CompChemUtils/examples/tSiNCs/results/adamantane/plots/overlay.png) · [`Si10_H/plots/overlay.png`](/home/prokop/git/CompChemUtils/examples/tSiNCs/results/Si10_H/plots/overlay.png) |
| DFTB+ 3ob-3-1 vs MMFF (3 L2 C crystals; DOS) | [`DFTB_vs_MMFF_L2.html`](DFTB_vs_MMFF_L2.html) · [`overlay_spectra.png`](../../../tests/tSiNCs/OUT_dftb_vs_mmff/dftb_only/overlay_spectra.png) |
| Powder XRD / strain maps | [`OUT_XRD/atlas_strain/`](../../../tests/tSiNCs/OUT_XRD/atlas_strain/index.html) · report [`Atlas_Strain_PDF_XRD.md`](Atlas_Strain_PDF_XRD.md) · [`XRD.md`](../../topical_audit/XRD.md) |
| Passivation / silyl ({100}+{111}) | [`OUT_passivation_strain/`](../../../tests/tSiNCs/OUT_passivation_strain/index.html) |

### D. Older / secondary galleries (do not lead with these)

| What | Open | Note |
|------|------|------|
| Miller/sphere C atlas (pre-Wulff) | [`tests/tSiNCs/OUT_nc_atlas/atlas/index.html`](../../../tests/tSiNCs/OUT_nc_atlas/atlas/index.html) | Used `diamond_primitive.cif`; retired for science |
| Small spheres table | [`tests/tSiNCs/OUT_small_nc/index.md`](../../../tests/tSiNCs/OUT_small_nc/index.md) | Geometries for FFfit / PySCF; no SVG gallery |
| AFM tip | `tests/tSiNCs/OUT_afm_tip/` | Not FTIR |

### E. Interactive (optional)

```bash
# Geometries (explicit bonds in mol2 / xyz / npz)
./tests/tSiNCs/run_cpp_mol_browser.sh tests/tSiNCs/OUT_chem_atlas/atlas/L1_dft
./tests/tSiNCs/run_vispy_mol_browser.sh tests/tSiNCs/OUT_chem_atlas/atlas/L1_dft

# Vibration arrows + FTIR plot — needs 04_hessian.npz next to the crystal.
# Chem atlas has none. Use a crystal that has 04_ (e.g. after Phase 1) or:
./tests/tSiNCs/run_vispy_mol_browser.sh tests/tSiNCs/fixtures/npz_viewer
```

Vispy **can** plot spectra from CompChemUtils `frequencies_cm1.npy` + `modes.npy` when those files exist beside the geometry. Atlas QM jobs are baked but **not computed**.

---

## Planned next (FireCore)

1. FFfit / PySCF on **these** L0/L1 `relaxed.mol2` so CH sits at 2815–2975 and the default-MMFF ~2245 cm⁻¹ cube band is calibrated.
2. `03_topology.npz` if we want topology-linear Hessian parity vs MMFF FD.
3. CompChemUtils: L0 PySCF on `relaxed.xyz`, then L1 parents, then 5/7-ring ΔS.
4. Do **not** grow a random ensemble until typed Wulff sub-peaks are frequency-calibrated.

---

## Talking points (Katerina)

- Designed **~10 motif classes**, not thousands of random NCs.
- Cube vs octa is a **hydride-type** contrast (XH₂ vs XH), Si and C **atom-for-atom**.
- 5/7-ring is a **controlled** extra X–X bond / extra XH₂ — topology is now explicit in xyz/npz.
- MMFF moved hydrogens; cages stayed bonded; L2/L3 are still lattice+H (too big for this MMFF pass).
- **Spectra now:** L1 MMFF stretch PDOS answers {100} vs {111}, XH vs XH₂ (cube Si matches Kusová **order** inside 2040–2140), and 5/7-ring as **breaking a coupled ~2245 cm⁻¹ {100} band**. Default MMFF is not frequency-calibrated; FFfit/PySCF on these mol2 files is next.
