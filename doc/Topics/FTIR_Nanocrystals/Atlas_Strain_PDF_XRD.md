---
type: Report
title: Atlas strain · PDF · powder XRD (Kusová product)
description: Surface-NB relaxed Wulff Si nanocrystals — bond-strain maps with H, Si–Si PDF, Debye I(Q), Scherrer size. Agent entry point for the XRD strain-gradient pipeline.
tags: [xrd, pdf, strain, nanocrystal, silicon, chem-atlas]
timestamp: 2026-09-04
---

# Atlas strain · PDF · powder XRD

**Audience:** other agents / humans picking up XRD after FTIR work.  
**SSOT checklist:** [`../../topical_audit/XRD.md`](../../topical_audit/XRD.md) · **Project briefing:** [`../../topical_audit/SiNCs.md`](../../topical_audit/SiNCs.md) §3.5.

## What exists (2026-09-04)

A **committed** pipeline that:

1. Takes chem-atlas Wulff Si (L1 atlas-relaxed ± 5/7-ring; L2 FIRE-relaxed from `init.mol2`).
2. Uses **surface nonbond** for steric H (collision-group policy: H + undercoordinated heavies, Exclusion2, bulk 4-coordinated X has REQs=0) — see [`ChemAtlas_MMFF_relax.md`](ChemAtlas_MMFF_relax.md).
3. Computes per Si–Si bond strain \(\delta=(\ell-\ell_0)/\ell_0\) vs bulk \(\ell_0=2.3572\) Å.
4. Builds Si–Si pair histogram (PDF) and powder Debye \(I(Q)\), reports (111) FWHM → Scherrer \(D\).
5. Writes a **2×2** figure (XY ortho **with H** | PDF / 3D equal-aspect **with H** | XRD) plus radial \(\delta(r_{\mathrm{mid}})\).

| Piece | Path |
|-------|------|
| Library | [`pyBall/XRD/strain_pdf.py`](../../../pyBall/XRD/strain_pdf.py) (`bond_strain`, `pair_histogram_XX`, `debye_I`, `plot_strain_pdf_xrd`) |
| Driver | [`tests/tXRD/run_atlas_strain_xrd.py`](../../../tests/tXRD/run_atlas_strain_xrd.py) |
| Overview HTML | [`tests/tSiNCs/OUT_XRD/atlas_strain/index.html`](../../../tests/tSiNCs/OUT_XRD/atlas_strain/index.html) |
| Per-crystal | `tests/tSiNCs/OUT_XRD/atlas_strain/{L1,L2}/<shape>_Si/` (`strain_pdf_xrd.png`, `strain_radial.png`, `02_relaxed.npz`, `summary.json`) |
| Folder index | [`tests/tXRD/README.md`](../../../tests/tXRD/README.md) · [`pyBall/XRD/README.md`](../../../pyBall/XRD/README.md) |

```bash
# L1 (atlas relaxed, ±5/7-ring) + L2 (reuse OUT cache or re-FIRE)
python3 tests/tXRD/run_atlas_strain_xrd.py --tier L1L2 --elem Si --skip-relax
# L2 only, re-relax with surface NB
python3 tests/tXRD/run_atlas_strain_xrd.py --tier L2 --elem Si
```

## Science result (short)

- **Cube {100}** shows clear mean expansion (L2 ⟨δ⟩ ≈ 0.7%) — facing H on dihydride faces clash (Pauli).
- **Octahedron {111}** is nearly unstrained (L2 ⟨δ⟩ ≈ 0.01%) — monohydride packing is softer.
- **L1 5-ring** (clip opposing H, join Si — surface reconstruction) **raises σδ** (~1%) without shifting mean much; powder FWHM stays molecular (~0.7 Å⁻¹). Do **not** treat one L1 ring as an experimental powder fingerprint.
- Apparent Scherrer \(D\) on L2 (~18–22 Å) is the finite-size / strain-coherence number to correlate with structure later.

### Passivation: {111} silyl (and {100} series)

Gallery: [`OUT_passivation_strain/index.html`](../../../tests/tSiNCs/OUT_passivation_strain/index.html). Generator: `tests/tSiNCs/generate_passivation_strain_111.mjs` (`--silyl111Prob`, `--fuseNHMin 3`).

| Chemistry | Operator | Faces | Result (surface-NB) |
|-----------|----------|-------|---------------------|
| pristine {111} SiH | — | octa | ⟨δ⟩ ≈ 0.01% |
| Si–SiH₃ | `silyl111Prob=1` | octa / trunc {111} | ⟨δ⟩ ≈ **1.36%** / 0.98% — tensile steric |
| SiH₂–SiH₂ bridges | then `fuseProb=1`, `fuseNHMin=3` | same | ⟨δ⟩ ≈ **0.60%** / 0.53% — join relieves mean strain |
| {100} SiH₃ (earlier) | `silyl100Prob` | cube / trunc SiH₂ | separate series; **not** the requested {111} chemistry |

Cube has **no** {111} faces. Pitfall: do not confuse `silyl100Prob` (dihydride) with `silyl111Prob` (monohydride).

## Related / next

| Track | Status | Link |
|-------|--------|------|
| L2 {100}+{111} silyl passivation (surface-NB + PDF/XRD) | **Done** | [`OUT_passivation_strain/index.html`](../../../tests/tSiNCs/OUT_passivation_strain/index.html) |
| Wire silyl series into `run_atlas_strain_xrd.py` + graded density | Open | [`XRD.md`](../../topical_audit/XRD.md) |
| L3 Si surface-NB + strain maps | Not run | [`XRD.md`](../../topical_audit/XRD.md) |
| Exp. \(2\theta\) overlay | No diffractogram file in repo | [`XRD.md`](../../topical_audit/XRD.md) |

5-ring / 7-ring in the **chem atlas L1** = collapse / insert one *surface* XH₂. That is **not** a bulk vacancy / interstitial. {111} silyl join (`fuseNHMin=3`) is the L2-scale analogue of neighboring silyl condensation → SiH₂–SiH₂.

## Agent pitfalls

1. **`MMFF.clear()` between crystals** — without it, the 2nd `init` in one process corrupts NonBondNeighs and the particle collapses. Fixed in `nanocrystal_pipeline.relax()`.
2. **Always draw H** on strain maps — steric H is the mechanism under study; heavy-only plots hide the driver.
3. **Equal aspect** on 3D (`set_box_aspect` + common radius limits) — matplotlib 3D defaults squash crystals.
4. **Reuse `pyBall/XRD`** — do not start a second Debye engine (JS/CUDA/FFT).
5. OpenCL Debye may fail to build in some envs; `debye_I(..., prefer_gpu=True)` falls back to numpy (loud print).
6. **`silyl100Prob` ≠ `silyl111Prob`** — {100} dihydride vs {111} monohydride; cube cannot exercise silyl111.

## Cross-references

| Doc | Role |
|-----|------|
| [`XRD.md`](../../topical_audit/XRD.md) | Inventory + checkboxes (SSOT) |
| [`SiNCs.md`](../../topical_audit/SiNCs.md) | FTIR+XRD briefing |
| [`ChemAtlas_MMFF_relax.md`](ChemAtlas_MMFF_relax.md) | Surface-NB collision groups |
| [`ChemAtlas_status.md`](ChemAtlas_status.md) | Atlas milestone checklist |
| [`Matching_Exp_Atlas.md`](Matching_Exp_Atlas.md) §7 | Joint FTIR/XRD \(w_c\) (later) |
| [`XRD_progress.md`](XRD_progress.md) | 2026-06 GPU engine writeup |
| [`CODEMAP.md`](../../../CODEMAP.md) | Repo map pointer |
| [`tests/tSiNCs/README.md`](../../../tests/tSiNCs/README.md) | Hub |
