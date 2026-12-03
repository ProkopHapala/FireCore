# Agent_11 (Wave 5) — Benchmark parity-qualified variants

Start after accepted A10 verdicts. Own `tests/tMMFF/epair/bench_kernels.py` and `out_a11/`. Production files are read-only. Reserve the device for the timing run.

- Time the corrected legacy-physics comparator, fused PN, and the complete split pipeline of real-only plus add-SR. Compare enabled paths with identical pair sets, baseline terms and precision. Compare SR on/off at fixed enabled topology and record cold build separately. Run warm device event timings and synchronized end-to-end times including any extra launches, buffer work and amortized updates.
- Sweep realistic odd sizes, small × many replicas, dense water and dummy-sparse organic systems, larger systems, and different fractions of active weights. Include PBC only if independently approved and parity-qualified. Start with the accepted width. Extend the sweep to other workgroup/tile sizes only where bounds, local memory and device limits permit, and rerun parity for changed launch shapes before timing.
- Record device/driver, build options, repeats and spread, active lanes and workgroups, memory/traffic estimates, local/private memory and spills/cache/occupancy metrics where exposed. State which effects were measured. Recommend a default with measured crossover and evidence, or retain a single tested choice if the comparison remains inconclusive.

## Step-by-step details

You measure — you do not optimize production code. Reserve the GPU exclusively during timing runs (coordinate via user chat). Run the comparison only for variants with accepted A10 parity. Record failed variants as blocked.

1. **Harness** `bench_kernels.py`:
   - OpenCL event timing around each kernel invocation: warmup ≥ 10 iterations, then ≥ 50 timed repetitions; report median + spread (p10/p90), never just mean.
   - Separately: synchronized wall-clock end-to-end step time through the real host path (A9's entry points) — includes all launches, buffer operations, ordering overhead.
   - Record in EVERY output file: device name, driver version, build options, composed-source hash, workgroup sizes, date.
   - Cold-build timing separately: time one-time MD setup and model compilation per variant. Report setup packing separately. Check that steady-state steps issue no repacking, duplicate-position refreshes, SR parameter uploads or compilation.
2. **Variants** (match pair sets, baseline terms and precision between V1 and V2. V0 is the legacy workload reference):
   - V0: `getNonBondSafe_ex2`, the corrected comparator with legacy physics. Measure the actual feature-off route separately where the incumbent baseline is valid.
   - V1: fused `getNonBondPN_ex2`.
   - V2: split pipeline `getNonBondReal_ex2` + `addEpairPN_ex2` — timed BOTH as individual kernels and as the composed pipeline.
   - V3: enabled topology with SR scale zero, measured for each enabled variant on the same buffers as its full-scale run. This checks scale sensitivity. Runtime zero can leave SR arithmetic and memory traffic unchanged. Attribute structural versus arithmetic cost only with a parity-checked diagnostic variant that demonstrably elides SR arithmetic.
3. **System sweep**:
   - Small single molecule (~100 atoms), dummy-sparse organic, dense water box (dummy-rich — worst case for SR work), small systems × many replicas (fill the device), one large system (≥ 2000 atoms).
   - Include odd sizes (non-multiples of 32) in at least two cases.
   - If cheap, sweep dummy fraction, active-real fraction, cutoff hit rate and replica count. These change candidate counts and occupancy independently.
   - PBC case ONLY if independently approved and parity-qualified — otherwise skip and note.
4. **Launch-shape exploration** (secondary): start with the accepted width (x-tile 32). Only if bounds/local-memory/device limits permit, test alternative tile widths — and RERUN a correctness spot-check for any changed launch shape before timing it (shape changes can invalidate parity).
5. **Metrics beyond raw time**: active-lane utilization estimate for the split pass (valid lanes / launched lanes per span); memory-traffic estimates (compare per-group tile loads, SR parameter streams and output traffic per pass. Track cache reuse separately); local/private memory usage, spills, occupancy metrics where the platform exposes them (document what you could and could not measure).
6. **Analysis** `out_a11/bench_report.md`:
   - Fused-vs-split verdict per system-size class with numbers; measured crossover point if one exists.
   - Overhead of V1/V2/V3 vs V0 in percent, per system.
   - Bottleneck identification using the audit's questions: divergence cost vs double-read cost vs extra-launch overhead — which dominates where, with evidence.
   - Recommendation for production default — or explicit statement that the comparison is inconclusive (then recommend retaining a single tested choice).
   - Plots `out_a11/bench_*.png` (time vs size per variant; overhead % vs dummy fraction; pipeline breakdown) for USER visual review.

## Acceptance gate
Numbers reproducible across reruns (spread reported, reruns consistent); V3-overhead decomposition explained; every compared variant parity-qualified.

## Handoff
Report: verdict + recommendation, full timing tables, cold-build numbers, artifacts + plots for USER. This is the final evidence for the coordinator's production-strategy decision.
