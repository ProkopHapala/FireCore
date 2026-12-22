# N5 — Temperature Replica Exchange: design (2026-12-22)

Per `next_steps_after_T4_experiment_2026-12-22.md` section N5. Design first, briefly — implementation follows.

## Why

N4 proved raw speed does not sample xylitol at 300 K: torsion correlations survive >200k steps,
replicas stay near their starting conformer. Temperature exchange is what converts the 39M
replica-steps/s into actual phase-space sampling.

## Key facts established by code reading (before any design decisions)

- The production tiled force evaluation **already accumulates total potential energy**: nonbonded
  pair loops add `fij.w` (halved for double-counting) into `aforce[i].w`; `evalMMFFf4` adds bonded
  energy onto the same `.w` slot (comment R2.2, multiplicity already correct: bonds/pi-pi once per
  bond via `iG<ing` guard, angular/pi-sigma once per node). Per-replica total energy = sum over all
  rows of `aforce.w` after one force evaluation. **No new energy kernel is needed for v1.**
- The replica MD kernel discards `.w` in its pair loops — but energy is only needed at swap attempts
  (every 100-1000 steps), so v1 uses a **tiled force pass at swap time** on the same buffers.
  Cost: one tiled eval over 8192 replicas ≈ 1/14.4M×8192 s vs 100 replica-mode steps ≈ 100×8192/39M s
  → ~2.8% overhead at swap-every-100-steps, 0.3% at 1000. Acceptable; in-kernel accumulation is a
  later optimization if needed.
- Temperatures are already per-replica via canonical `TDrive[i] = (T, gamma, -, seed)` → GPU
  `(c1, c2, bDrive, seed)` through `uploadTDrives()`. Swapping temperatures = permuting canonical
  T entries + re-upload + velocity rescale.

## Layout

- `nT = 8` temperatures, geometric spacing 300→1000 K (ratio ~1.19; acceptance target 20-40%).
- `nLadders = nSys/nT` ladders (1024 ladders at 8192 replicas).
- Replica index layout: `irep = ladder*nT + slot` — slot k of ladder l initially at temperature T[k].
- Temperature assignment array `temp_of_replica[nSys]` lives on the host; initially `T[irep % nT]`.

## Swap protocol (host-orchestrated, inside the run loop)

Every `Nswap` chunks:
1. Run one tiled force-evaluation pass (dt=0, force+energy only) on all replicas.
2. Download `aforce` (7.7 MB at 8192 replicas, ~1 ms — negligible), sum `.w` over rows → `E[irep]`.
3. For each ladder, attempt swaps of adjacent temperature slots in alternating odd/even order
   (standard replica exchange — avoids double-counting configurations):
   acceptance for swapping temperatures between replicas a (at Ta) and b (at Tb):
   `acc = min(1, exp( (1/kB/Ta - 1/kB/Tb) * (E_a - E_b) ))` — temperatures swap, coordinates stay.
4. Apply accepted swaps: permute `temp_of_replica`, re-upload TDrives (`uploadTDrives` recomputes
   c1/c2 per replica from canonical T), rescale velocities of swapped replicas by `sqrt(Tnew/Told)`
   via a trivial GPU kernel (one work-item per row, scale xyz of avel rows).
5. Dummies and pi rows are part of the system: their kinetic energy rescales identically (they are
   thermostatted DOFs), and the potential energy sum already includes all rows.

## Correctness prerequisites (in order — spec: energy check BEFORE any population claims)

1. **Energy validation** (`test_replica_exchange.py` TEST-E1): finite-difference check —
   `-dE/dx` along random directions vs force projection, relative error < 1e-3 on all replicas.
   A wrong energy silently corrupts populations; this must pass before anything else is believed.
2. **Harmonic springs** (TEST-E2): independent harmonic oscillators at each temperature keep their
   exact analytical variance `<x^2> = kB T / k` within statistical error, with swaps on.
3. **Acceptance rate** (TEST-E3): measured swap acceptance in the 20-40% range for xylitol ladder.
4. **Population convergence** (TEST-E4): torsion populations at 300 K agree between two runs started
   from different conformers; plain MD (no swaps) must FAIL the same test — that is the proof of benefit.

## What is explicitly NOT in v1

- In-kernel energy accumulation in the replica MD kernel (optimization, later).
- Non-adjacent or all-pairs swap schemes.
- Temperature ladder adaptation.

## Validation results (2026-12-22, implemented)

- **TEST-E1 PASS**: production tiled energy matches FD of forces, rel err 2.4e-4 (< 1e-3 spec).
  The energy accumulation was correct all along — an early failure was test methodology
  (run(1,dt=0) does NOT mean force-only: dt=0 is "keep existing dt"; atoms kept relaxing
  between measurements). evalEnergyTiled uses the dt=0-pass mechanism directly on MDpars.
- **State preservation exact**: evalEnergyTiled leaves positions/velocities bit-identical.
- **Ladder sizing measured**: sigma_E/kBT = 10.6 at 300K (~224 effective DOF — dummies and pi
  vectors count, exactly as the spec warned). Geometric 300-1000K needs nT=16 (ratio 1.078/step):
  measured acceptance 34.7-35.4% — inside the 20-40% target (E3 PASS). The naive nT=4 ladder
  gave 1.9% (dbeta*sigmaE = 3.5 — no overlap), confirming the spec's warning quantitatively.
- **E4 proof of benefit (30k steps, 128 replicas)**: 300K torsion populations from two different
  starting conformers differ by max 0.18/mean 0.09 with exchange vs max 0.64/mean 0.20 for plain
  MD — exchange converges populations ~3.5x better even at this short validation scale; plain MD
  stays trapped near starting conformers as N4 measured.
