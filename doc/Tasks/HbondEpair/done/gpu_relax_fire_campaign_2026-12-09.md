---
type: CampaignReport
title: GPU UFF / MMFFsp3 ± PN — FIRE relax, force limits, e2e status (2026-12-09)
tags: [forcefield, h-bond, epair, PN, MMFF, UFF, OpenCL, FIRE, validation]
timestamp: 2026-12-09
---

# GPU UFF / MMFFsp3 ± PN — FIRE campaign (2026-12-09)

**Verdict:** Production **PN-on** paths (MMFFsp3 and UFF) on C++ OpenCL multi-replica **relax to small Fmax** on xylitol / AT / CG under FIRE. **MMFF PN-off** also converges. **UFF PN-off (legacy LJ)** remains **unstable** under FIRE + smaller `dt` + NB force caps — a forcefield singularity issue, not “missing FIRE”.

Parent audit: [hbond_epair_correction.md](../../../topical_audit/hbond_epair_correction.md) · User guide: [UserGuide_PN_MMFF_UFF.md](../../../Topics/HbondEpair/UserGuide_PN_MMFF_UFF.md) · Harness: [tests/tMMFF/epair/README.md](../../../../tests/tMMFF/epair/README.md) · Prior scale: [scale_campaign_2026-12-04.md](scale_campaign_2026-12-04.md)

---

## What changed (engineering)

| change | where | why |
|---|---|---|
| **FIRE in `run_uff_ocl`** | `MolWorld_sp3_multi.h` | UFF GPU MD used fixed-`dt` + damping only; now same cvf/`evalVF_new` path as MMFF |
| Persist FIRE across `run()` chunks | `run_uff_ocl` | Rebinding FIRE every call reset optimizer state mid-movie |
| Keep `Flim` in `MDpars.y` after `evalVF_new` | `run_uff_ocl` | `evalVF_new` overwrites Quat4f; restore Flim so NB clamp still applies |
| **`FmaxNonBonded≈10`** pair clamp | `UFF.cl` / `ffu.FmaxNonBonded` | Cap singular NB pairs without melting bonds |
| **`Flim_default=1000`** (total) | `MolWorld_sp3_multi.h` | Tight total Flim≈10 was melting covalent bonds; NB is pair-capped instead |
| r² floor + Inf-safe clamp in UFF NB | `UFF.cl::getNonBond_ex2` | Legacy LJ → Inf → `Flim/√∞→0` hid blow-ups |
| Exclusion2 upload for UFF **off and on** | `upload_uff` / `upload_uff_sys` | Excl was PN-only → bonded pairs entered NB → Flim storms |
| Drop heavy `damp=0.99` in e2e bench | `bench_md_e2e.py` | Freeze ≠ relax |
| Single-replica FIRE movies + log Fmax | `relax_scale_fire_movies.py` | Visual + quantitative gate for xylitol/AT/CG |

---

## FIRE movie matrix (single replica)

Artifacts: `tests/tMMFF/epair/out_relax/fire_movies/`  
Regenerate: `cd tests/tMMFF/epair && python3 -u relax_scale_fire_movies.py`  
Defaults used: `nsteps=1500`, `every=10`, `dt=0.05`, `Fconv=1e-3`.

| tag | F0 | F1 | frames | ok |
|---|---:|---:|---:|:---:|
| mmff_AT_off | 25.88 | 9.8e-4 | 76 | YES |
| mmff_AT_on | 12.17 | 3.6e-3 | 121 | YES |
| mmff_CG_off | 30.35 | 9.8e-4 | 46 | YES |
| mmff_CG_on | 10.45 | 9.2e-4 | 112 | YES |
| mmff_xylitol_off | 14.01 | 4.6e-3 | 121 | YES |
| mmff_xylitol_on | 14.37 | 2.1e-3 | 121 | YES |
| uff_AT_on | 17.4 | 6.4e-3 | 121 | YES |
| uff_CG_on | 16.53 | 1.0e-2 | 121 | YES |
| uff_xylitol_on | 2.79 | 6.0e-3 | 121 | YES |
| uff_*_off | ~2–12 | ~1e8 | ~65–71 | **NO** |

**Viewer:** Paolo types (`C_3`, `O2`, `X`, …) break JSmol. Use:

```bash
python -u -m pyBall.GUI.MolViewer -f tests/tMMFF/epair/out_relax/fire_movies/mmff_xylitol_on.xyz
```

(`trj_normalize_enames` + epair dummies `X`/`He`/`Li`.) Element-only Jmol dumps are still TODO for this folder (other campaigns write `jmol/*_elem.xyz`).

---

## Test validity map

### Valid release / smoke gates (keep green)

| gate | establishes |
|---|---|
| `test_oracle_scan_parity.py` | GPU SR3 vs fitREQH oracle (rigid scans) |
| `test_pn_eval_contract.py` | CPU UFF/MMFF ± PN contract |
| `test_uff_pn_gpu_smoke.py` | C++ UFF+PN GPU finite E/F |
| `test_uff_oute_parity.py` | UFF GPU `outE` ↔ CPU + FD (energy channel ownership) |
| `test_uff_first_call_distinct_poses.py` [ `--per-replica` ] | UFF replica independence / residency |
| `test_multi_replica_distinct_poses.py` | MMFF multi-replica pose independence |
| `test_cpp_getmmff4pn_parity.py` | C++ `getMMFFf4PN` bonded ↔ pyOpenCL (water) |
| `test_cpp_production_relax.py` | C++ MMFF+PN production smoke |
| `test_pbc_excl_compose.py` / `test_pbc_oracle.py` | PBC compose + oracle |
| `relax_scale_fire_movies.py` (PN-on + MMFF-off) | FIRE → Fmax≲1e-2; movies sane |

### Valid but diagnostic (not science gates)

| tool | note |
|---|---|
| `relax_basepair_break_scan.py` | Restrained COM break; nucleobase charges heuristic |
| `bench_md_e2e.py` / `bench_kernels.py` | Throughput; not correctness |
| CG/AT scale XYZ | Connectivity types + heuristic q until Paolo RESP |

### Invalid / known-fail baselines (do not treat as regressions of PN)

| case | status |
|---|---|
| **UFF PN-off** FIRE/MD on H-bond geometries | Explodes (~1e8); same on CPU FIRE @ `dt=0.01` → **legacy LJ on close H···O/N**, not integrator |
| Tight **total** `Flim≈10` as “stability fix” | Melts bonds; rejected |
| Heavy **`damp=0.99`** | Freezes dynamics; rejected |

---

## Open issues (priority)

1. **UFF legacy LJ (PN-off) singularities** on H-bond contacts — needs FF-side soft-core / different NB law if an off baseline is required; FIRE/dt/Flim alone do not fix it.
2. **C++ MMFFsp3+PN** — combined objective + nontrivial π force parity vs pyOpenCL still open (bonded water PASS).
3. **C++ ↔ python PN topology parity** — typed sigma holes / conjugation / Ksp (`test_topology_typed.py`).
4. **Nucleobase RESP / ScanTypeMap** — CG/AT not science gates until Paolo tables.
5. **Planar-N epair (#30)** — parked.
6. **fire_movies/jmol element-only XYZ** — optional for JSmol users.
7. Full 198-pair scan matrix / force-channel parity (carried from prior campaigns).

---

## Doc / navigation

| doc | role |
|---|---|
| This file | FIRE / Flim / e2e campaign report |
| [hbond_epair_correction.md](../../../topical_audit/hbond_epair_correction.md) | Topical audit SSOT for open issues |
| [UserGuide_PN_MMFF_UFF.md](../../../Topics/HbondEpair/UserGuide_PN_MMFF_UFF.md) | How to run |
| [scale_campaign_2026-12-04.md](scale_campaign_2026-12-04.md) | #48 scale / PBC / UFF energy discovery trail |
| [CODEMAP.md](../../../../CODEMAP.md) | Repo map entry for `tests/tMMFF/epair/` |
