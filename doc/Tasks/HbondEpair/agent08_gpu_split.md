# Agent_8 (Wave 2) — Split OpenCL gather

Start after A2, A3 and A5 acceptance. Own `cpp/common_resources/cl/relax_epair.cl`, `tests/tMMFF/epair/test_gpu_split.py` and `out_a8/`. Use A5's accepted snapshot for the real-only pass. A7 is independent.

- Add the C5 SR-only entry point using A2's evaluator. Real destinations gather dummy sources. Dummy destinations gather eligible real sources, including active heavy atoms. Each valid destination adds its complete contribution after RR initialization, with event/queue ordering. Count energy as half per directed pair. Apply exactly the same eligibility as fused. No atomic writes.
- For tiled execution, pad the real and dummy destination spans independently so all lanes in a workgroup agree on the source span and barrier count. Check that the kernel and host formulas map every valid destination exactly once. Compare direct/cache-backed reads as a timing variant after parity. Skip empty ranges uniformly. Check excluded keys when traversing a source range starting at a nonzero index.
- Validate the composition of `getNonBondReal_ex2` and `addEpairPN_ex2` against independent expected results. Include dirty outputs, zero and mixed dummies, boundary tiles and batched replicas. The legacy all-atom baseline is only a feature-off comparison. Handoff group mapping, pass ordering, generated source and results to A9.

## Step-by-step details

1. **Read inputs first**: A5's accepted `relax_nonbond_pn.cl` snapshot (for the real-only pass you compose with — you do NOT edit it), A2's composition recipe + `EpairSR.cl`, master C3/C5 (esp. the launch-shape math). A7 is independent — do not wait for or depend on it.
2. **Implement `relax_epair.cl`** (new small program) with kernel `addEpairPN_ex2`:
   - Same C5 argument tuple as the fused kernel (reads only what it needs), contract v4: `(nDOFs, apos, aforce, REQs, excl, lvecs, nPBC, GFFParams, idum0, srParams, iSRcut2, sEpairs)`.
   - **Destination mapping** (C5): launch x = `round_up(idum0,L) + round_up(natoms-idum0,L)` with tile width L=32, y = nSystems. The first padded span `[0, round_up(idum0,L))` maps to REAL destinations `i=x`; the second span maps to DUMMY destinations `i=idum0 + (x - round_up(idum0,L))`. Guard each span before forming ANY i-side address; padded lanes still cooperate in tile loads and barriers.
   - **Source ranges** (stage only position and SR streams, with no real–real REQ fetch): real destinations gather dummy sources `[idum0, natoms)`; dummy destinations gather eligible real sources `[0, idum0)` — including active heavy atoms (realWeight can be nonzero for heavy atoms per D9, not just hydrogens).
   - **Workgroup uniformity**: because spans are multiples of L, every workgroup falls entirely within one destination span → uniform source range → uniform barrier count. Write the proof of this in the kernel comment and verify the math in the test.
   - **Accumulation semantics**: kernel ADDS (`+=`) to the existing aforce/aenergy — the real-only pass must have run first (document: in-order queue or explicit event dependency required; this is a host contract for A9).
   - **Energy**: half per directed visit per C5 — consistent with A6/A7 exactly; verify numerically.
   - **Exclusions**: rows are keyed by absolute atom ID of the destination; when the source range starts at a nonzero index (dummy sources start at idum0) the exclusion IDs are still absolute atom IDs — compare correctly. Seek past every earlier excluded ID before comparing the first source ID. Test a mixed exclusion at the start of the dummy span with multiple earlier real IDs in the row.
   - No atomic writes; dummy–dummy pairs never occur by construction (source ranges disjoint from destination class); zero-sized spans skipped uniformly (host may skip dispatch entirely — document).
   - Eligibility is exactly the exclusion rows (approved D3 — nothing more); implemented identically to fused — this is a contract-consistency requirement; if the frozen contract is ambiguous, STOP and report.
3. **Compose + compile** per A2's recipe (concatenate EpairSR.cl + relax_epair.cl, `-DSR_EVAL=getSR4_EF`); save composed source + build log.
4. **Validation** `test_gpu_split.py` — same hand-built buffer approach as A7 (mirror their fixtures where possible for cross-comparability):
   - **Composition test**: run `getNonBondReal_ex2` then `addEpairPN_ex2` on the same in-order queue; compare combined forces/energies vs the same numpy oracle style as A7 (independent transcription in your test is fine — same §1.3 formulas). Tolerances identical to A7.
   - **Dirty-output test**: prefill aforce with garbage/NaN → after real-only pass + SR pass, all outputs correct (real pass overwrites, SR pass adds).
   - **Ordering proof**: demonstrate that correct ordering is required and verified — e.g. run SR pass twice, show doubled increment (then discard) — checking additivity. Separately verify host command ordering via the event dependency or in-order queue trace.
   - Zero-dummy system (idum0=natoms): SR pass is a no-op or host-skipped — exactly zero change to outputs.
   - Boundary tiles: sizes where idum0 or ndum is exactly a multiple of 32, or off by one — the span-mapping edge cases; sentinel memory in padding.
   - Multi-replica batch with distinct content.
   - Optional timing variant: compare direct global reads vs local-memory-tiled reads as a performance experiment AFTER parity passes (numbers feed A11).
5. **Artifacts**: `out_a8/split_kernel_report.txt` — destination-mapping math + proof, ordering contract, validation tables; composed source + build logs.

## Acceptance gate
Composition matches oracle at float32 tolerances; exact pair counts and energy within tolerance vs enumeration; dirty-buffer test passes; boundary/span-mapping cases correct; eligibility consistent with fused (cross-check one identical fixture against A7's results if available — report the comparison).

## Handoff
Report: exact kernel signature, destination→lane mapping formulas, source-range tables, ordering/accumulation host contract (consumer = A9), validation tables, timing-variant numbers if measured, artifacts.
