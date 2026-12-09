---
type: CampaignReport
title: "#48 scale systems, PBC step, benches, CG/AT movies & break scan (2026-12-04)"
tags: [HbondEpair, scale, PBC, benchmark, nucleobase]
timestamp: 2026-12-04
---

# Scale campaign results — 2026-12-04

**Follow-on (FIRE / Flim / e2e):** [gpu_relax_fire_campaign_2026-12-09.md](gpu_relax_fire_campaign_2026-12-09.md)

Companion prep: [scale_systems_prep.md](scale_systems_prep.md) · PBC audit: [scale_systems_and_pbc_status.md](scale_systems_and_pbc_status.md)  
User guide: [../../Topics/HbondEpair/UserGuide_PN_MMFF_UFF.md](../../Topics/HbondEpair/UserGuide_PN_MMFF_UFF.md)  
Harness: [../../../tests/tMMFF/epair/README.md](../../../tests/tMMFF/epair/README.md)

## 1. What was done

1. **Lifted false PBC rejects** on full PN step (Python `_pn_preflight_step`, C++
   `validatePNActiveForEval`). Kernels already had PBC; host gates were wrong. Smoke PASS:
   `test_pbc_excl_compose.smoke_run_step_PN_under_pbc`, `test_driver.cpp_pbc`.
2. **Built #48 typed scale geometries** under `Paolos_Data/mol_xyzs_scale/`:
   - Diacid ladder HOOC–(CH₂)ₙ–COOH, n=2,4,8,16 — PBC chain candidates
   - Xylitol remapped to Paolo types
   - **CG / AT from real repo XYZ** (not HCONH2 stand-ins):  
     `tests/tEFF/common_resources/xyz/CG.xyz`, `cpp/common_resources/xyz/adenine-thymine.xyz`  
     Types: connectivity heuristics in `epair_system._assign_paolo_nucleobase_types`
     (`C_R`/`C_2`/`C_3`, `N3`/`N4`, `O3`, `H5`/`H_`) — **not** Paolo H1–H8/N1–N7/O1–O4;
     charges = rough defaults then neutralized. Saved under
     `Paolos_Data/mol_xyzs_scale/{CG,AT}_pair.xyz` (+ that dir’s README).
     **Not a science gate** until Paolo typed+charged files (`questions_for_paolo.md` §3.1).
3. **Jmol element-only XYZ** + **relaxation trajectories** (`dt=0.1` after fixing frozen-movie bug
   from default `dt=0.01`)
4. **#48 scale_matrix** benches on GTX 1650 (nloc=32, DOF ≫ 10k via replicas)
5. **Relaxed COM break scans** for CG and AT (`relax_basepair_break_scan.py`)

## 2. Test systems

| tag | source geometry | n_real (elem) | +epairs (typ.) | nPBC in movies | role |
|---|---|---|---|---|---|
| diacid_n{2,4,8,16} | generated from HCOOH ends + CH₂ | 14…~40+ | ~1.5–2× | (1,0,0) | periodic H-bond chain scale |
| xylitol_paolo | `xylitol.xyz` remap | 22 | ~37 total | (0,0,0) | polyol Ass stress |
| CG_pair | `tests/tEFF/.../CG.xyz` | **29** | ~48 | (0,0,0) | WC G·C, multi H-bond |
| AT_pair | `adenine-thymine.xyz` | **30** | ~46 | (0,0,0) | WC A·T |
| H2O control | `mol_xyzs/H2O.xyz` | 3 | 7 | 0 / (1,0,0) | smoke / PBC / UFF contract |

Static: `Paolos_Data/mol_xyzs_scale/` and `…/jmol/*_elem.xyz`  
Movies: `out_relax/movies_xyz/` (+ `jmol/`) — see `INDEX_scale_movies.txt`

## 3. How to regenerate

```bash
cd tests/tMMFF/epair
python3 -u relax_pbc_movies.py prepare           # geometries only
python3 -u relax_pbc_movies.py movies 250 5      # relax trajs (sets dt=0.1)
python3 -u relax_basepair_break_scan.py both     # CG+AT break scans
python3 -u bench_kernels.py scale_matrix         # timing CSV+SUMMARY+plots
```

Break scan knobs: `python3 -u relax_basepair_break_scan.py CG [dRmax] [nR] [nrelax]`

## 4. Benchmark results (GTX 1650)

Artifacts: `out_bench/scale_matrix.csv`, `SCALE_MATRIX_SUMMARY.md`,
`plots/scale_matrix_wall_nb_vs_dof.png`, smoke `SUMMARY.md`.

### Highlights (#48 matrix, nloc=32, target DOF≈20k)

| system | nPBC | nSys@fill | DOF | wall med [ms] fused | NB evt [ms] fused |
|---|---|---|---|---|---|
| diacid_n2 | (1,0,0) | 1024 | 24576 | 0.91 | 0.42 |
| diacid_n16 | (1,0,0) | 512 | 33792 | 1.59 | 1.12 |
| xylitol | (0,0,0) | 1024 | 37888 | 1.00 | 0.50 |
| (matrix CG/AT rows) | (0,0,0) | 1024 | ~22k | ~0.68 | ~0.19 |

**Caveat:** matrix CG/AT rows were timed on an **earlier HCONH2-sized stand-in (natoms=22)**.
Real CG/AT now have 29/30 reals (~48/46 with epairs). Re-run `scale_matrix` for updated DOF
timings if quoting nucleobase scale. Diacid/xylitol rows are valid for those systems.

### Smoke / overhead (#49–#50)

- pack_full ~0.54 ms vs pack_apos ~0.027 ms (~20×) — `pack_static.csv`
- At small DOF, host/enqueue dominates; NB device time rises with PBC images and DOF
- fused vs split: similar at large DOF; split often preferred for production clarity

## 5. Relaxation / break-scan physics (sanity)

### Free relax movies (`dt=0.1`, 250 steps)

| system | Fmax start→end | notes |
|---|---|---|
| CG_pair | ~9.6 → 0.04 | WC geometry already docked; ~0.3 Å max\|dr\| |
| AT_pair | ~10 → 0.06 | similar |
| diacid_n2 PBC | ~14 → 0.24 | large energy drop; pose still worth visual check |

### COM break scan (pinned bases, adiabatic)

| pair | R0(COM) [Å] | ΔE to R0+4 Å [eV] | traj |
|---|---|---|---|
| CG | ~5.92 | **~+0.85** | `out_relax/break_scan/jmol/CG_break_scan_elem.xyz` |
| AT | ~6.60 | **~+0.45** | `…/AT_break_scan_elem.xyz` |

CG > AT binding depth is qualitatively right. Absolute eV are provisional (heuristic base
charges; Paolo RESP / #30 planar-N still open).

Plots/CSV: `out_relax/break_scan/{CG,AT}_break_scan.{png,csv}`

## 6. Review corrections (2026-12-04) — discovery trail (do not rediscover)

### Round 1 — clever-agent audit (scale / docs / obvious High bugs)

| Finding | Root cause | Fix | Gate |
|---|---|---|---|
| UFF GPU `outE` = 0 | `ibuff_energies` never written | Reduce from `fapos.w` | (superseded by R2) |
| UFF `run()` clones all replicas | re-pack from `W.ffu` every call | `bUFF_gpu_coords_resident` | (superseded by R2 first-call) |
| C++ MMFF still `getMMFFf4` under PN | setup bound legacy bonded kernel | `setup_getMMFFf4PN` when `sr_model!=0` | `test_cpp_getmmff4pn_parity.py` |
| Scale timer eval-only | timed clear+NB+bonded, no finish/move | time `run_step_PN` | `bench_kernels.py scale_matrix` |
| Fake CG/AT = HCONH2 | wrong geometry source | real `CG.xyz` / AT XYZ | scale prep |
| Thymine methyl `C_R` | 4-coord C typing | → `C_3` | builder |
| Break scan oversold | COM-pinned diagnostic | docstring | — |

### Round 2 — UFF release gates (GTX 1650 re-check)

| Finding | Root cause | Fix | Gate |
|---|---|---|---|
| First GPU call wiped uploaded poses | `!resident` → pack from `W.ffu` even after user `upload()` | **`upload()` / `upload_uff_sys()` set `bUFF_gpu_coords_resident=true`** | `test_uff_first_call_distinct_poses.py` |
| `outE` undercounts angles/PN | host did `0.5*sum(fapos.w)` while only bonds are double-visited; assemble **replaced** `.w` (lost bond+PN) | bond write `(E-Enb)*0.5` per endpoint; assemble **adds** `prev.w+E_local`; host `Etot=sum(fapos.w)` | `test_uff_oute_parity.py` (CLI fixture; nonfinite reject; FD) |
| Bench force check after NB profile | NB-only pass overwrote `aforce` before finite check; only replica 0 | check **before** NB profile; all replicas finite | `bench_kernels.scale_matrix` |

**Channel ownership (frozen — quote this, don’t reinvent):**

| Channel | Who writes `fapos.w` | Sum_ia equals |
|---|---|---|
| Bonds | each directed endpoint `+= 0.5*(E−Enb)` | `E_bonds` once |
| Angles | fint piece `E/3` × 3 sites → assemble add | `E_angles` once |
| Dihedrals / inv | `E/4` × 4 sites | once |
| PN / LJ NB | half-share pair energy | `E_nb` once |

### Round 2b — per-replica transfer (found after bulk upload passed)

Bulk `upload()` preserved poses; **`upload_uff_sys` / `download_uff_sys` were still wrong:**

| Bug | Symptom | Fix |
|---|---|---|
| Device offset omitted (upload at GPU index 0) | replica `isys>0` overwrote replica 0 | pass `i0a` / `i0b` / … as OpenCL offset |
| Params from `ffu.neigh*` + `+i0a` | read past single-system UFF object | upload from packed `host_neighs_UFF` / `host_*` |
| Download same offset bug | per-replica readback ≠ bulk | `download(..., i0a)` + bounds check |

Gate: `test_uff_first_call_distinct_poses.py --per-replica` (NaN-wipe host then `download_sys` must match bulk).

### Round 2c — what is NOT done

- **MMFFsp3 combined objective + nontrivial π forces** cross-host parity — water bonded-only PASS (`max|ΔF|~2e-6`); π-heavy systems open.
- HCOOH deformation monomer minimizer; diacid PBC H-bond pose quality; Paolo RESP/#30.

### Regression scripts (commit these)

| script | covers |
|---|---|
| `test_cpp_getmmff4pn_parity.py` | C++ `getMMFFf4PN` ↔ pyOpenCL bonded H2O |
| `test_multi_replica_distinct_poses.py` | MMFF (`bUFF=False`) distinct poses |
| `test_uff_first_call_distinct_poses.py` | UFF bulk + `--per-replica` first/second call |
| `test_uff_oute_parity.py` | UFF GPU↔CPU energy + FD (`[fixture.xyz]` one init/process) |

## 7. Open / next

- MMFF bonded+π(+NB) cross-host force parity on nontrivial π system
- Diacid PBC H-bond pose quality (visual + Fmax floor)
- **Paolo typed+charged A/T/C/G or AT/CG XYZ** (H1–H8… + Qresp) — checklist `questions_for_paolo.md`; heuristic typer is stopgap only
- #30 planar-N after Paolo
- Replica crosstalk log (nSys=1 vs 8 bit-identity) as in prep §2
- Quote production timings from `out_bench/SCALE_MATRIX_SUMMARY.md` (CG/AT ~0.52–0.54 ms @256 fused)

## 8. Doc integration

| layer | update |
|---|---|
| Topic user guide | `doc/Topics/HbondEpair/` (incl. High-bug caveats) |
| Topical audit | `doc/topical_audit/hbond_epair_correction.md` |
| Manifesto index | `doc/topical_audit/topical_audit.md` §2b |
| CODEMAP | tests/tMMFF/epair + Topics/HbondEpair |
| Harness README | `tests/tMMFF/epair/README.md` |
| Untracked release assets | `doc/Topics/HbondEpair/`, `cpp/common/molecular/PNNonBond.h` — include in commit |
