# Scale systems (#48) + PBC relaxation status — notes 2026-12-04

Central goal for Phase 7 is **large-scale timing of the full production PN path**
(bonded + nonbond + move), not a water-dimer smoke. System choice matters: we need
tunable atom counts, correct Paolo typing, and (for PBC) physically meaningful
periodicity (H-bond chains / base-pair stacks), not charged-cell electrostatics.

---

## 1. PBC + full step: what works where (corrected)

### Earlier wrong claim
During #45 we documented that `run_step_PN` must reject `nPBC≠0` and that
"nonbond-only is OK". That was **incorrect** as a product rule. User: PBC worked
before; full relaxation under PBC is required.

### Matrix (2026-12-04 audit)

| Path | Nonbond under PBC | Bonded under PBC | Full step / FIRE under PBC |
|------|-------------------|------------------|----------------------------|
| **GPU pyOpenCL PN nonbond** (`run_nonbondPN`) | YES — image enumeration + image-aware excl | n/a | n/a |
| **GPU pyOpenCL full PN step** (`run_step_PN` / `run_MD_PN`) | YES | YES — `getMMFFf4PN` already takes `neighCell`, `pbc_shifts`, `npbc` | YES — host gate lifted; smoke PASS (`smoke_run_step_PN_under_pbc`). Still rejects torsions + GridFF. |
| **CPU MMFFsp3+PN** (`MolWorld` / `ffl`) | YES — `PNNonBond.h` image loop | YES — `neighCell` + `pbc_shifts` | YES — `validatePNActiveForEval` bPBC gate lifted; `cpp_pbc` PASS (need `bExclusion2=1` + lattice XYZ). |
| **C++ OpenCL multi MMFFsp3+PN** | YES | YES | Gate lifted; use XYZ with `lvs` (mol2 sans lattice NaN'd in makeFFs — residual fixture issue, not “PBC unsupported”). |
| **CPU/GPU UFF+PN** (`ffu` / `run_uff_ocl`) | YES | YES | YES — `run_uff_ocl` never rejected nPBC. |

### Root causes of the false "PBC not OK" message (two host gates — not kernels)

| Gate | Where | Path affected | Status |
|------|-------|---------------|--------|
| Python `_pn_preflight_step` rejected `any(nPBC)` | `pyBall/OCL/MolecularDynamics.py` | GPU pyOpenCL `run_step_PN` / `run_MD_PN` | **Lifted 2026-12-04** (torsions/GridFF still blocked) |
| C++ `validatePNActiveForEval` rejected `bPBC` | `MolWorld_sp3.h` (stale v1 D8) | **CPU** `MolWorld::eval` / FIRE **and** C++ OpenCL multi (`MolWorld_sp3_multi` calls same validator) | **Lifted 2026-12-04** (surface/GridFF still blocked) |

Kernels (`getMMFFf4PN`, PN nonbond) and UFF `run_uff_ocl` already had PBC args / no reject.
Nonbond-only was **never** an acceptable substitute for full-step PBC.

### Still real limitations (not "charged cell")
- Builder must compose image-aware excl when bonds cross faces (**done** #45–#47).
- `run_step_PN` still rejects **torsions** and **GridFF/surface** (separate features).
- Signed excl encoding headroom: npbc ≤ 127 images (~(5,5,5) max) — fail-loud above.
- Neutral or charge-balanced cells for ranking energies; see §4.

### Regression after lift (2026-12-04)
- **PASS** pyOpenCL: `test_pbc_excl_compose.smoke_run_step_PN_under_pbc` — typed H2O, `nPBC=(1,0,0)`, `run_MD_PN(8)`, finite E/F.
- **PASS** CPU MMFFsp3: `test_driver.py cpp_pbc` — same H2O+lvs cell, `bExclusion2=1`, `run(5)`, finite F.
- **OPEN residual:** C++ OpenCL multi (`MMFFmulti`) with mol2 **without** lattice + forced `nPBC` NaN'd in makeFFs (huge intramolecular VDW in debug eval). Use XYZ with explicit `lvs`; do not treat as “PBC unsupported”.

---

## 2. #48 large sweep — central goal (not optional)

### What to measure
Cold build, setup (pack static once), steady enqueue, **device event time by pass**
(clear / nonbond fused|split / bonded / move), host transfers, wall-to-force-threshold.
Output under `tests/tMMFF/epair/out_bench/`. Cover:
- nPBC = 0 and one small nonzero window e.g. (1,0,0) or (1,1,0)
- fused vs split PN
- replica counts and atom counts that fill the device

Smoke (`bench_kernels.py scale_smoke`) is only a harness check. The **large matrix is required**.

### Preferred systems (tune N_atoms easily)

#### A. Bifunctional carboxylic acid / fatty-acid-like chain (primary PBC scale case)
- Molecule with **-COOH on both ends** (or HOOC–(CH₂)ₙ–COOH).
- In a short box along the chain axis, each end H-bonds to the image of the other →
  **periodic H-bond polymer / chain**. Atom count ≈ linear in n (CH₂ count).
- Start from typed **HCOOH** (Paolo `mol_xyzs/HCOOH.xyz` + `AtomTypes.dat` + `EpairTypes.dat`)
  and grow aliphatic linker with consistent Paolo types (C aliphatic, H_, carboxylic O/H).
- PBC: `nPBC=(1,0,0)` with box length ≈ molecule length + H-bond gap; verify
  `Bond.ipbc` / image-aware excl on the cross-face H-bond (builder #45).
- Scale ladder examples: n=0 (formic dimer-like), n=2,4,8,16 methylene → ~O(10)–O(100+) atoms
  before epairs; with epairs ~1.5–2×.

#### B. Nucleobase pairs CG / AT
- Complementary H-bond pairs; good for multi-site PN + azimuth/planar restraints.
- **2026-12-04:** real geometries from `tests/tEFF/.../CG.xyz` and
  `cpp/.../adenine-thymine.xyz`; connectivity→Paolo types in `epair_system.make_basepair_*`.
  Charges heuristic until Paolo RESP — **not** science parity gates yet. Movies + COM break
  scan: [scale_campaign_2026-12-04.md](scale_campaign_2026-12-04.md).

#### C. Xylitol
- Already in repo: `cpp/common_resources/xyz/xylitol.xyz` (+ copies under tests).
- Polyol: many OH acceptors/donors — good soft stress for Ass/epair restraints.
- **Same typing rule:** load through Paolo `AtomTypes.dat` / fitted charges / `EpairTypes.dat`.
  Current xylitol XYZ may use generic types — **inventory and remap before scale claims**.
- Prior local artifacts: `tests/tMMFF/xylitol_*.npz/png` (convergence scans) — reuse as
  geometry source, not as typed production truth.

### Paolo typing checklist (all #48 systems)
1. Geometry XYZ with **explicit type labels + RESP charges** (Paolo mol_xyzs style), or a
   frozen ScanTypeMap fragment map from reference labels → Paolo types.
2. `AtomTypes.dat` (Paolo) for builder; `EpairTypes.dat` before `sr_model=3`.
3. After build: `getPNTopology` — `idum0`/`ndum`, `srParams` finite, REQ.w = H_real on reals,
   excl image-encoded if nPBC≠0.
4. Fail loud if any atom type missing from fitted SR table or AtomTypes.

### Replica strategy
- Prefer **many replicas of one mid-size typed molecule** (fills GPU, constant topology)
  over one huge unique system for first large sweep.
- Then one PBC chain case (fatty diacid) × fewer replicas for bonded+PBC stress.

---

## 3. #30 planar-N (Paolo)
**Deferred until user talks with Paolo** (expected next day). Do not implement planar-N
azimuth/typing changes without that. Everything else proceeds without #30.

---

## 4. Charged-cell PBC — not a priority
Mentioned in design reviews as a **numerical caveat** (conditional convergence of
truncated Coulomb lattice sums), not as a deliverable. **Deprioritized / not on the
active list.** Prefer neutral or charge-balanced cells for energy ranking. Do not
block #48 or PBC relaxation on charged-cell convergence studies.

---

## 5. Bench results location (Phase 7 smoke — not the large #48 matrix)

All under `tests/tMMFF/epair/out_bench/` (gitignored via `out_*/`):

| File | What |
|------|------|
| `scale_smoke.csv` | #48 smoke: fused/split × nPBC=0\|(1,0,0) × nSys=1\|8 on water-dimer fixture (natoms=14) |
| `pack_static.csv` | #49 static pack vs apos-only |
| `pyocl_overhead.csv` | #50 wall vs NB device event |

**Large #48 sweep CSV is not written yet** — only the smoke harness. Re-run smoke: `python3 -u bench_kernels.py scale_smoke`. Full matrix still OPEN.

## 6. PBC relaxation movies (visual)

`python3 -u relax_pbc_movies.py [nsteps] [every]` → `out_relax/movies_xyz/pbc_*.xyz`

## 7. Active next
1. **Prep checklist SSOT:** `scale_systems_prep.md` — diacid HOOC–(CH₂)ₙ–COOH, CG/AT, xylitol, replica sanity, plot deliverables.
2. Generate S1 geometries + single-replica movies; remap xylitol; CG/AT wait for typed inputs.
3. Large matrix → CSV **+ PNG plots + SUMMARY.md** (bare CSV rejected).
4. Hygiene #53 when convenient; #30 stays parked.
