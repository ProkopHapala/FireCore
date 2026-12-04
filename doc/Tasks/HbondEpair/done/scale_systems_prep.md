# #48 scale systems & benchmarks — preparation checklist

**Status 2026-12-04:** Spec only. Water-dimer smoke + small PBC movies exist; **large systems and replica matrix are NOT prepared yet.** Do not treat `out_bench/scale_smoke.csv` as the #48 deliverable.

Related: `scale_systems_and_pbc_status.md` (PBC gate audit), `task_master.md` #48.

---

## 0. Deliverables (what “done” means)

| # | Deliverable | Path / form | Notes |
|---|-------------|-------------|--------|
| D1 | Typed geometries | `tests/tMMFF/epair/Paolos_Data/mol_xyzs_scale/` (new) | Paolo style: type + xyz + RESP charge per line |
| D2 | Single-replica PBC relax movies | `out_relax/movies_xyz/scale_*.xyz` | Visual check; **no** multi-replica in XYZ |
| D3 | Replica sanity check | log + short table in `out_bench/replica_sanity.md` | nSys≥8: replica 0 bit-identical to nSys=1; replica 1 perturbed stays independent |
| D4 | Large timing matrix | `out_bench/scale_matrix.csv` + **PNG plots** + summary table in this doc / chat | Not CSV alone |
| D5 | Wall-to-Fthresh rows | same CSV + plot | FIRE/relax until Fmax≤0.05 (or documented gate) |

**Out of scope for now:** charged-cell Coulomb convergence; #30 planar-N (Paolo talk).

---

## 1. Systems to prepare

### S1 — Aliphatic diacid HOOC–(CH₂)ₙ–COOH  (primary PBC + scale ladder)

**Why:** Tunable `N_atoms ≈ 2×COOH + n×CH₂`; both ends H-bond across PBC → **periodic H-bond chain** (user request: fatty-acid-like, COOH on both sides).

| n (CH₂) | Rough real atoms | With epairs (~×1.5–2) | Role |
|---------|------------------|------------------------|------|
| 0 | oxalic-like / short | ~15–25 | small PBC chain smoke |
| 2 | succinic | ~25–40 | mid |
| 4 | adipic | ~35–55 | mid |
| 8 | sebacic-like | ~55–90 | large |
| 16 | long fatty | ~100–160 | large / fill device |

**Typing (Paolo `AtomTypes.dat` — already present):**
- Carboxyl: `C_2`, `O4` (carbonyl), `O2` (OH), `H8` (acid H) — copy from `mol_xyzs/HCOOH.xyz`
- Methylene: `C_3` + `H_` (or `H_C1` if sigma-hole on alkyl H is desired; **default `H_`** until Paolo says otherwise)
- Charges: start from HCOOH RESP ends; aliphatic set near-neutral (document values). Prefer charge-balanced molecule (net ~0).

**Geometry generation:**
- Build linear all-trans chain; place acid groups in plane ready for head-to-tail H-bond.
- Cell: `lvs` with `a ≈ L_mol + 1.7 Å` (H-bond gap), `b=c ≈ 8–12 Å` (no side contacts).
- `nPBC=(1,0,0)` only for chain tests; confirm builder sets `Bond.ipbc` / image-aware excl on the **cross-face** contact if a covalent bond is not used (H-bond is nonbond — excl must *not* exclude the image acceptor–donor pair).

**Relax movie (1 replica):** start slightly stretched H-bond; expect O···O → ~2.6–2.8 Å, finite Fmax drop. Tag: `scale_diacid_n{N}_pbc.xyz`.

**Blockers:** none for types table; need generator script + charge convention approval if RESP unavailable.

---

### S2 — Nucleobase pairs CG and AT

**Why:** Multi-site H-bonds, planar / azimuth stress; realistic mid-size organic.

**Current inventory:** `Paolos_Data/mol_xyzs/` has **no** C/G/A/T.

**Geometries (2026-12-04 fix):** real nucleobase pairs from the repo — **not** HCONH2 fakes.
- CG ← `tests/tEFF/common_resources/xyz/CG.xyz` (fallback `cpp/.../guanine-cytosine.xyz`)
- AT ← `cpp/common_resources/xyz/adenine-thymine.xyz`
- Paolo types assigned by connectivity (`C_R`/`C_2`, `N3`/`N4`, `O3`, `H5`/`H_`); charges from file when present.
- Jmol: `mol_xyzs_scale/jmol/CG_pair_elem.xyz`, `AT_pair_elem.xyz`
- Movies: `out_relax/movies_xyz/jmol/scale_CG_pair_elem.xyz`, `scale_AT_pair_elem.xyz`
- Break scan: `out_relax/break_scan/jmol/{CG,AT}_break_scan_elem.xyz` — see [scale_campaign_2026-12-04.md](scale_campaign_2026-12-04.md)

**Still open for science gates:** Paolo RESP / ScanTypeMap for bases; planar-N (#30).

---

### S3 — Xylitol (secondary, already in repo)

- Geometry: `cpp/common_resources/xyz/xylitol.xyz`
- **Action:** remap labels → Paolo types (`C_3`, `O2`/`O_*`, `H8`/`H_O3`, `H_`); write `mol_xyzs_scale/xylitol_paolo.xyz`
- Role: dense OH / Ass stress; nPBC=0 primary; optional weak PBC box

---

### S4 — Water dimer (control only)

Keep for regression / fused-vs-split parity. **Not** a #48 scale claim.

---

## 2. Benchmark matrix (what to run)

### Dimensions
- **Systems:** S1 n∈{2,4,8[,16]}, S2 CG/AT (when typed), S3 xylitol, control dimer
- **nSys (replicas):** 1, 8, 32, 128, 512, … until device memory / queue time budget (GTX 1650 first)
- **nPBC:** `(0,0,0)` and `(1,0,0)` for S1; `(0,0,0)` for S2/S3 unless stack case
- **mode:** fused vs split
- **Metrics per row:** cold_s, setup_s, wall_med_ms, nb_event_med_ms, bonded_event_ms, move_event_ms, Fmax_after_N, steps_to_Fthresh (optional)

### Replica sanity (mandatory, separate from XYZ movies)
XYZ trajectories stay **nSys=1**. Separately:
1. Run nSys=1 and nSys=8 on identical initial coords → replica 0 forces bit-identical (or ≤1 ULP float32).
2. Perturb replica 1 only → replica 0 unchanged; replica 1 diverges.
3. Fail loud if packing mixes topologies or pads incorrectly.

Harness: extend `bench_kernels.py` + reuse contamination pattern from `test_driver.py cpp_contam`.

### Plots required (never “CSV only”)
Under `out_bench/plots/`:
1. `wall_vs_nSys.png` — wall_ms vs nSys (log x), one series per (system, mode, nPBC)
2. `nb_event_vs_nSys.png` — device NB event ms
3. `wall_vs_natoms.png` — at fixed nSys (e.g. 32), wall vs real+dummy atoms
4. `overhead_vs_nSys.png` — wall − nb_event (pyOpenCL path)
5. Summary Markdown table pasted into chat / `out_bench/SUMMARY.md` after each run

---

## 3. Visual movies vs replicas

| Artifact | nSys | Purpose |
|----------|------|---------|
| `scale_*.xyz` movies | **1** | Human visual: H-bond forms, no explode, PBC chain links |
| Timing / sanity | **many** | GPU fill + crosstalk check — **no** multi-replica XYZ dump |

---

## 4. Work order

1. **[this doc]** Spec frozen ✓
2. Generator for S1 diacid ladder + typed XYZ + lvs
3. Single-replica relax movies for S1 n=2,4,8; fix starts until Fmax converges reasonably
4. Remap xylitol → Paolo typed XYZ + movie
5. CG/AT: wait for typed inputs / Paolo (#30 may apply)
6. Replica sanity on mid S1
7. Large matrix → CSV **and** PNG **and** SUMMARY.md
8. Update `task_master` #48 when D1–D5 closed

---

## 5. Status 2026-12-04 evening

| Item | Status |
|------|--------|
| Diacid XYZ n=2,4,8,16 | DONE `mol_xyzs_scale/diacid_n*.xyz` |
| Xylitol Paolo remap | DONE `xylitol_paolo.xyz` |
| CG/AT | INTERIM 2×HCONH2 stand-in (not WC) |
| Scale movies | DONE `out_relax/movies_xyz/scale_*.xyz` (diacid Fmax rising — pose fix TODO) |
| `scale_matrix` DOF≫10k, nloc=32 | DONE plots+SUMMARY |
| Replica crosstalk log | OPEN |
| Real WC CG/AT | OPEN (Paolo / #30) |
