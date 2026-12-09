# tXRD — powder Debye + atlas strain/PDF

GPU/numpy Debye for finite H-capped Si/C nanocrystals, plus the **Kusová strain-gradient product** on chem-atlas Wulff crystals.

| Doc | Role |
|-----|------|
| [`doc/topical_audit/XRD.md`](../../doc/topical_audit/XRD.md) | Science checklist + inventory (SSOT) |
| [`doc/Topics/FTIR_Nanocrystals/Atlas_Strain_PDF_XRD.md`](../../doc/Topics/FTIR_Nanocrystals/Atlas_Strain_PDF_XRD.md) | **Report** — what agents should know / how to run |
| [`doc/Topics/FTIR_Nanocrystals/XRD_progress.md`](../../doc/Topics/FTIR_Nanocrystals/XRD_progress.md) | 2026-06 GPU engine writeup |
| [`pyBall/XRD/README.md`](../../pyBall/XRD/README.md) | Library index |

## Atlas strain · PDF · XRD (preferred entry)

```bash
# L1 (±5/7-ring, atlas surface-NB relaxed) + L2 (reuse OUT or re-FIRE)
python3 tests/tXRD/run_atlas_strain_xrd.py --tier L1L2 --elem Si --skip-relax
python3 tests/tXRD/run_atlas_strain_xrd.py --tier L2 --elem Si   # re-relax L2 with --nonbond surface
```

Outputs: `tests/tSiNCs/OUT_XRD/atlas_strain/` — overview [`index.html`](../tSiNCs/OUT_XRD/atlas_strain/index.html), per-crystal `strain_pdf_xrd.png` (2×2: XY+H | PDF / 3D+H | XRD).

**Passivation product** (surface-NB relaxed): [`OUT_passivation_strain/index.html`](../tSiNCs/OUT_passivation_strain/index.html) — {100} `silyl100Prob` and **{111} `silyl111Prob`** (SiH→Si–SiH₃; fuse → SiH₂–SiH₂). Octa silyl111 ⟨δ⟩~1.36% → ~0.60% after join. Not yet wired into `run_atlas_strain_xrd.py`.

| File | Role |
|------|------|
| **`run_atlas_strain_xrd.py`** | Surface-NB relax (L2) or atlas relaxed (L1) → strain + PDF + Debye + HTML |
| `test_debye_histogram.py` | Engine demo — R=6 C NC static / const-σ / Hessian-σ |
| `test_ensemble_exact.py` | Histogram sum over rotated copies |
| `test_large_crystal.py` | Generate–relax–Hessian–XRD for C spheres R=8, R=10 |

```bash
python3 tests/tXRD/test_debye_histogram.py
```

Engine demos alone are **not** the Kusová product (wrong size / no Wulff / no H-steric strain maps).
