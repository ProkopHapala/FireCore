---
type: report
title: Chem atlas — MMFF surface-nonbond pre-relax
description: Where L0/L1 relaxed geometries live, collision-group policy, and what the last run produced
tags: [nanocrystal, atlas, mmff, nonbond, collision]
timestamp: 2026-09-01
---

# Chem atlas — MMFF surface-nonbond pre-relax

Generated geometries and MMFF pre-relax for the Wulff Si/C hydride atlas. QM is **not** in this tree (CompChemUtils). Regenerating `OUT_chem_atlas` overwrites the numbers below; this file records the **policy** and **where to look**.

Plan: [`ChemAtlas.plan.md`](ChemAtlas.plan.md). Config: [`tests/tSiNCs/chem_atlas.json`](../../../tests/tSiNCs/chem_atlas.json). Atlas `--nonbond surface` is LJ Exclusion2 on H + undercoordinated heavies. The PBE L1 k-fit historically ran **bonded-only**; turning that same surface NB on in the fitter helps cubes and hurts octahedra — [`MMFF_C_CH_vs_CH2_kfit.md`](MMFF_C_CH_vs_CH2_kfit.md).

---

## Where to find the results

Root (gitignored): **`tests/tSiNCs/OUT_chem_atlas/atlas/`**

| What | Path |
|------|------|
| HTML gallery | `atlas/index.html` · `atlas/index.md` |
| 3D JSON viewer | `atlas/viewer.html` |
| Hydride + relax table | `atlas/hydride_report.md` (written by `chem_atlas_report.py`) |
| Morphology PNGs | `atlas/_visual/gallery_*.png` |
| **Relaxed mol2 for MolecularBrowser** | `atlas/L1_dft/*_relaxed.mol2` and `atlas/L0_ref/*_relaxed.mol2` |
| Per-crystal bundle | `atlas/<tier>/<shape>/{C,Si}/` (cages: `atlas/L0_ref/<id>/`) |

Open MolecularBrowser on the **tier folder with the flat mol2 files**, not a nested empty `shape/C/` dir:

```bash
./tests/tSiNCs/run_cpp_mol_browser.sh tests/tSiNCs/OUT_chem_atlas/atlas/L1_dft
# or the whole atlas (tiers as folders):
./tests/tSiNCs/run_cpp_mol_browser.sh tests/tSiNCs/OUT_chem_atlas/atlas
```

L1 flat names: `cube_C.mol2`, `cube_C_relaxed.mol2`, `cube_5ring_C.mol2`, `cube_5ring_C_relaxed.mol2`, … same for Si and octahedron.

### Per-crystal files (L0 / L1)

```
atlas/L1_dft/cube/C/
  init.xyz  init.mol2          lattice-cut + H-cap (no H–H bonds)
  relaxed.xyz  relaxed.mol2    MMFF FIRE, surface nonbond
  02_relaxed.npz
  02_relaxed.status.json       fmax, n_steps, n_surf, n_bulk, nonbond
  compare_001.svg …            init (left) vs relaxed (right)
  gen_params.json              includes relax.nonbond / fconv
```

L2/L3 have `init.*` only (too large for this MMFF O(N²) milestone). `crystal_relaxed.json` there copies init.

**CompChemUtils** should take `relaxed.xyz` for L0/L1 and `init.xyz` for L2/L3.

---

## Policy (collision groups, not full-crystal LJ)

JS reference: `web/common_js/CollisionWorkgroups.js` `surfaceAtomIndices` — all **H** plus heavies with **&lt;4 heavy neighbors**. Bulk 4-coordinated X has `icolGroup = -1`.

CPU MMFF analog (`pyBall.nanocrystal_pipeline.mask_bulk_nonbond`):

- `--nonbond surface` (atlas default): zero `REQs` of 4-coordinated heavies; evaluate LJ only on the surface set.
- `setExclusion2(+1)`: skip 1–2 and 1–3 so geminal XH₂ H···H is **angle-only** (~1.78 Å), not LJ.
- H···H that are **not** 1–3 (adjacent CH₂ groups, 5-ring close contacts) get clamped LJ (`evalLJQs_ex2_atom` + `bClampNonBonded`). Unclamped r⁻¹² at 0.73 Å threw 5-ring cubes to hundreds of Å.
- `--nonbond off`: bonded+angles only. `--nonbond all`: full-crystal LJ (not used for the atlas).

H–H is **never** a covalent bond. `recalculateBonds` used to add them because geminal H···H sits inside the bond cutoff; C++ MMFF then exits (`H` cap with 2 bonds) and Exclusion2 would skip the steric pair. `stripHHBonds` + skip in `recalculateBonds`. Optional `capHHBonds` remains an explicit opt-in and is **off** in `chem_atlas.json`.

Init for relax is **mol2** (preserves the extra 5-ring X–X bond). Distance-inferred xyz would miss that bond.

---

## Last run (2026-09-01)

`relax_fconv = 0.01`, `relax_nstep = 8000`, FIRE, all 14 L0+L1 `converged=true`. Report fails if `fmax > 1` or min H···H &lt; 1.40 Å.

| id | N | fmax | steps | n_surf | n_bulk |
|----|--:|-----:|------:|-------:|-------:|
| L0_ref/C_adamantane | 26 | 2.8e-3 | 65 | 26 | 0 |
| L0_ref/Si_Si10H16 | 26 | 2.8e-3 | 112 | 26 | 0 |
| L1_dft/cube/{C,Si} | 65 | ~1.3e-3 | 141 / 156 | 60 | 5 |
| L1_dft/cube_5ring/{C,Si} | 62 | ~2.0e-3 | 367 / 341 | 57 | 5 |
| L1_dft/cube_7ring/{C,Si} | 68 | ~2.5e-3 | 496 / 505 | 63 | 5 |
| L1_dft/octahedron/{C,Si} | 71 | ~1.5e-3 | 98 / 60 | 66 | 5 |
| L1_dft/octahedron_5ring/{C,Si} | 68 | ~2e-3 | 143 / 197 | 63 | 5 |
| L1_dft/octahedron_7ring/{C,Si} | 74 | ~2e-3 | 205 / 301 | 69 | 5 |

Live table: `OUT_chem_atlas/atlas/hydride_report.md` after `PYTHONPATH=. python3 tests/tSiNCs/chem_atlas_report.py`.

Cages have no 4-coordinated core (`n_bulk=0`). L1 Wulff cuts have five interior X atoms.

On these 60–74 atom clusters MMFF **does move the cage** (C–C stays ~1.54 Å; hydrogens move more). Compare SVGs show init vs relaxed. Pinning heavies and relaxing only H is not done.

---

## Regen

```bash
node tests/tSiNCs/nanocrystals.mjs ensemble --atlas tests/tSiNCs/chem_atlas.json \
  --output-dir tests/tSiNCs/OUT_chem_atlas
PYTHONPATH=. python3 tests/tSiNCs/chem_atlas_report.py
./tests/tSiNCs/run_cpp_mol_browser.sh tests/tSiNCs/OUT_chem_atlas/atlas/L1_dft
```

Rebuild `MMFF_lib` if `setExclusion2` is missing from `libMMFF_lib.so` (`make -C cpp/Build-opt/libs/Molecular MMFF_lib`).

---

## Not in this output

- Hessian / FTIR (`04_hessian.npz`, `05_spectrum.npz`) — Phase 1 remaining.
- L2/L3 MMFF relax.
- DFT/DFTB — CompChemUtils on `relaxed.xyz` (L0/L1).
