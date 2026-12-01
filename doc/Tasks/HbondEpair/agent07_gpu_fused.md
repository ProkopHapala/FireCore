# Agent_7 (Wave 2) — Fused OpenCL gather

Start after A2, A3 and A5 acceptance. Own `cpp/common_resources/cl/relax_nonbond_pn.cl` after transfer, `tests/tMMFF/epair/test_gpu_fused.py` and `out_a7/`. Read A5's corrected baseline and preserve its real-only entry point for A8 and A9.

- Add the C5 fused entry point. Use A2's direct specialized evaluator and unmixed SR role parameters. Use the same D5 real–real law as A5’s PN pass. Preserve legacy entry point and build. Use C3 eligibility and pair counting. Keep a single owner per output and omit atomic writes.
- Test simple branching with guarded lanes as the correctness baseline. If specializing tile ranges, skip cooperative loads and barriers only for workgroup-uniform decisions. Straightforward tile segmentation must preserve sorted exclusion traversal and ensure all active lanes still see every required source. Leave optional tuning to a measured follow-up.
- Check SR-only increment, real-only, combined, cutoff/overlap, exclusions, both endpoints, energy counting, odd/multi-replica sizes and feature-off. Use hand-built buffers conforming to C3/C5 and retain source/options and comparison outputs. Handoff actual signatures and build evidence to A9.

## Step-by-step details

1. **Read inputs first**: A5's accepted relax_nonbond_pn.cl (corrected traversal + `getNonBondReal_ex2` — do not re-fix or restructure it), A2's `composition_recipe.md` + `EpairSR.cl`, master C3/C5 ABI. Capture the exact source revision you start from in your report.
2. **Implement `getNonBondPN_ex2`** in `relax_nonbond_pn.cl`:
   - Reuse the corrected ex2 traversal and launch invariants where practical; exact argument tuple per C5 (contract v4): `(nDOFs, apos, aforce, REQs, excl, lvecs, nPBC, GFFParams, idum0, srParams, iSRcut2, sEpairs)` — confirm types against C5 and report any deviation as a contract issue BEFORE implementing.
   - Pair classification by range comparison: destination class `iG>=idum0`, source class `ja>=idum0`. Mixed pair (exactly one dummy) → SR evaluation; both real → same D5 Morse law as the new real-only PN pass; both dummy → exact skip.
   - **Mixing-rule pitfall** (review §3.1): the legacy loop pre-mixes `REQK.x+=REQKi.x; REQK.yz*=REQKi.yz` unconditionally — SR amplitudes must come from UNMIXED `srParams` records (`A=sEpairs*eAmp0[e]*realW[a]`, `B=sEpairs*eAmp1[e]*realW[a]`, e = whichever endpoint is the dummy). Keep D5 real–real mixing separate from SR inputs. The LJ evaluator belongs only to A5’s legacy comparator.
   - SR evaluation call: `SR_EVAL(dp, A, B, iSRcut2)` — the compile-time macro, NEVER a runtime model branch. In the mixed branch, reject out-of-cutoff distances before any remaining mixed-parameter fetches. Keep SR fetches out of the real–real evaluator and hoist invariant destination data.
   - Energy: half per directed visit per C5; forces on each endpoint gathered by its own destination lane (no atomics, single writer per output).
   - **Correctness-first branching**: the simple correct version evaluates all tiles for all lanes with per-pair class resolution inside the inner loop; barriers stay unconditional and workgroup-uniform. Defer tile-class skipping until measured. Any later change must keep cooperative tile loads and barriers workgroup-uniform and preserve exclusion traversal.
   - Keep the shipped legacy entry point untouched and verify that the new `getNonBondSafe_ex2` and `getNonBondReal_ex2` still pass the relevant A5 checks. A5’s original harness expects only two kernels, so use its accepted snapshot for unchanged baseline reproduction and exercise the named entry points in the fused program explicitly.
3. **Compose + compile**: follow A2's recipe verbatim — concatenate `EpairSR.cl` + `relax_nonbond_pn.cl`, build with `-DSR_EVAL=getSR4_EF` (+ documented options). Save composed source + build log to `out_a7/`.
4. **Validation** `test_gpu_fused.py` — hand-built numpy buffers conforming to C3 layout (contiguous dummy tail, srParams records, exclusion rows), uploaded directly (no builder dependency):
   - **SR-only increment**: use a one-real/one-dummy system for pure SR, or subtract the zero-SR-scale output at fixed enabled topology for a mixed system; compare per-atom forces/energies vs a numpy oracle of the §1.3 formulas with the same pair enumeration. Tolerances: atol 1e-6 eV / 1e-5 eV/Å + rtol 1e-5 (float32); report actual max errors.
   - **Real-only regression**: zero dummies-case or zero srParams weights → matches A5's real-only results.
   - **Combined additivity**: SR-only output + real-only output == combined output on identical inputs (validates pair partitioning).
   - Dummy–dummy pairs exactly zero even at close approach; cutoff exactness at r=SRcut±ε; exclusions respected (excluded mixed pair contributes exactly zero).
   - Energy counting: require exact pair multiplicities and compare total energy to independent enumeration at float32 tolerance — the half-per-directed-visit rule verified numerically.
   - Sizes 31/32/33/63/64/65 atoms, multi-replica batch with distinct content, sentinel garbage in padding memory.
   - Feature-off: legacy kernel output bit-identical to A5 baseline on same inputs.
5. **Timing snapshot** (feeds A11 design, not a decision): event-time `getNonBondPN_ex2` vs `getNonBondSafe_ex2` for one mid-size system (~500 atoms), record in report.
6. **Artifacts**: `out_a7/fused_kernel_report.txt` — design decisions, pair-class logic summary, validation tables, timing snapshot; composed source + build logs.

## Acceptance gate
All correctness tests pass at float32 tolerances; exact pair counts and energy within tolerance vs enumeration; legacy entry points unchanged; composed source shows direct compile-time evaluator binding.

## Handoff
Report: actual kernel signature + argument order evidence, launch geometry used, eligibility/energy-counting implementation notes (must match A6/A8 — flag immediately if not), validation tables, timing snapshot, coordinator-edit requests for host bindings, artifacts.
