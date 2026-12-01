# Agent_5 (Wave 1) — Corrected OpenCL baseline and real-only pass

Start after Gate 0. Own new `cpp/common_resources/cl/relax_nonbond_pn.cl`, `tests/tMMFF/epair/test_ex2_baseline.py` and `out_a5/`. Transfer the new source to A7 and give A8 the accepted snapshot. Leave `relax_multi.cl` and `relax_multi_mini.cl` read-only.

- Fix padded i-side reads and stores independently of cooperatively loaded j slots. Use `natoms` for the legacy j bound. Put a barrier after fill and before reuse, reached by every lane. Use legacy ABI and energy convention in the separately named `getNonBondSafe_ex2` comparator.
- In the canonical source expose the C5 real-only pass using the same corrected traversal and D5 real–real law. Use the real range for both endpoints and initialize all dummy destinations to zero, including when a reused force buffer is dirty. This range-only prerequisite owns no SR work. Fail during setup for invalid launch geometry through the A9 host contract.
- Verify against an independent scalar comparator implementing the actual device pair law. Exercise 31/32/33 and 63/64/65 atoms, multiple tiles and final replicas. Distinguish an invalid read/race from an observable force symptom. In the 33-atom case lane 32 is valid and lanes 33–63 are padded. Use an OpenCL memory/race checker where available or report its absence and show guarded access plus repeatability and oracle evidence. Prior invalid execution is unsuitable as an exact regression oracle.
- Verify real-only atom outputs, paired energy accounting under C5 and launch width. Record baseline timing smoke results for A11 and transfer source with tests and exact kernel metadata.

## Step-by-step details

1. **Build the separate corrected comparator** `getNonBondSafe_ex2` in `relax_nonbond_pn.cl` (review §3.1 is the spec):
   - Lanes with `iG>=natoms` currently read `REQs[iaa]`, `apos[iav]`, `excl[...]` before any bounds check — with x-size rounded up to 32 these read into the next replica / pi slots / past the allocation.
   - Guard all i-side reads and writes: guard i-side loads and evaluation with `iG<natoms`. If a safe clamped read is used, apply it only for positive atom counts. Guard the final write separately. Cooperative j loads and both barriers still have full lane participation. Never read out of bounds.
   - Re-enable the second `barrier(CLK_LOCAL_MEM_FENCE)` after the inner tile loop (currently commented out) so no lane overwrites `LATOMS/LCLJS` for the next tile while others still read. ALL lanes must reach both barriers — no early return before the tile loop.
   - Keep legacy ABI and energy convention exactly. Do not add any SR physics.
2. **Implement `getNonBondReal_ex2`** in the same new source per C5: legacy eight inputs plus dedicated `const int idum0` appended. Same corrected traversal; i-launch covers ALL atom slots; destinations `iG<idum0` compute real–real forces using D5 with the j-loop ending at `idum0`; destinations `iG>=idum0` (dummies) write exactly zero force+energy — unconditional overwrite, correct even when the force buffer is reused dirty. Share corrected traversal logic with the new comparator. Reuse compatible pair math or verify a small PN helper against the legacy law.
3. **Record legacy hazards** in the handoff for a separate maintenance task. Keep legacy source, build and dispatch intact.
4. **Independent oracle validation** `test_ex2_baseline.py`:
   - Implement a scalar numpy comparator transcribing the ACTUAL device pair law (the legacy kernel's getLJQH with its exact mixing and damping, and the D5 law if it differs) with provenance comment — this is your ground truth.
   - Hand-build small random systems (positions/types/REQs in numpy, uploaded directly), compare forces+energies per atom: float32 tolerances, report max errors.
   - Sizes: 31/32/33 and 63/64/65 atoms (workgroup boundaries), plus a multi-tile case (100+ atoms). In the 33-atom case lane 32 is VALID, lanes 33–63 padded — verify no contamination from padded lanes by filling neighboring memory with sentinel garbage.
   - Multi-replica batch (2–3 systems, distinct content): verify no cross-system contamination, especially the FINAL replica.
   - Dirty-buffer test for `getNonBondReal_ex2`: prefill aforce with NaN/garbage, run real-only pass, verify dummy slots are exactly zero afterward.
   - Race/invalid-read evidence: use an OpenCL memory/race checker if one is available on this machine (document what you tried); otherwise demonstrate correctness via guarded-access code inspection + repeatability (10 identical runs bit-identical) + oracle agreement. Note: pre-fix behavior is undefined — do NOT use it as an exact regression oracle; use the independent comparator instead.
5. **Energy accounting**: verify the real-only pass reproduces legacy baseline energies/forces on the real subset (same inputs, `idum0=natoms`: when D5 matches legacy, compare forces directly and compare legacy directed energy to twice the PN half-share energy. Otherwise compare each law to its own oracle). Document the directed-pair energy convention actually implemented, matching C5.
6. **Timing smoke**: cl-event time `getNonBondSafe_ex2` for ~100/500/2000-atom systems, ≥20 reps after warmup, save `out_a5/baseline_timings.json` (median+spread, device/driver recorded) — input for A11.
7. **Regression**: run whatever existing GPU harness exists (`tests/tMMFF/cpu_vs_gpu.sh` or nearest — check per AGENTS.md) and report.

## Acceptance gate
Oracle agreement within float32 tolerance at all sizes incl. padded lanes with sentinel memory; dummy slots exactly zero after real-only pass on dirty buffers; idum0=natoms passes the D5/legacy comparison in step 5; repeatability bit-identical; legacy kernel files unchanged. Full stdout in report.

## Handoff
Report: exact kernel signatures and barrier structure, energy/pair-counting convention evidence, validation tables, timing json, the accepted source revision hash (this snapshot transfers to A7 for editing and A8 read-only), artifacts.
