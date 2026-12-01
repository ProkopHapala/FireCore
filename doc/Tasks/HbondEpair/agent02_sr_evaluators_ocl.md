# Agent_2 (Wave 1) — OpenCL radial source and specialization

Start after Gate 0. Own `cpp/common_resources/cl/EpairSR.cl`, `tests/tMMFF/epair/test_sr_ocl.py` and `out_a2/`. Read the master C2/C5, source review §1.3, `OCL.h::buildProgram` and `OpenCLBase.py` build interfaces. Leave both relax kernel files to their owners.

- Implement extractable or includable OpenCL inline energy/force evaluators for SR1–SR9. Expose one direct `SR_EVAL` mapping per compiled program. Share the actual evaluator source and compile definitions between C++ and PyOpenCL. Avoid a Python-only preprocessor as a production dependency. Document exact include or composition and build options for A7/A8/A9.
- Build a tiny GPU scan per model from that same source. Compare energy and force with the float64 oracle and test absolute/relative error, zeros, cutoff, origin, float32 saturation/underflow and special branch points. Apply the documented domain error behavior. Inspect the selected radial call for compile-time binding and retain the generated source/build log.
- Handoff the exact signature and options, reproducible GPU commands, errors and relevant compiler evidence. Additional production runtime model support needs a separate ABI/transport decision.

## Step-by-step details

1. **Implement `EpairSR.cl`** — OpenCL-C source, self-contained (only math builtins, no includes needed):
   - Per model k=1..9: `inline float4 getSR<k>_EF( float3 dp, float H, float R0, float iSRcut2 )` returning `(F_i.xyz, E)` — force on i-endpoint with `dp=rj-ri`, exactly the review §1.3 formulas in float32.
   - SR4 (the v1 production model): `inline float4 getSR4_EF( float3 dp, float A, float B, float iSRcut2 )` — `q=dot(dp,dp)*iSRcut2`, exact zero for `q>=1`, pure polynomial, no sqrt/pow.
   - Use the float32-safe forms from review §1.3, including the reciprocal exponential for SR3/9. Fold the host-computed SR5/8 normalization into H exactly once in both device and oracle inputs.
   - Document in the header comment the exact call contract consumers must use: `SR_EVAL( dp, A, B, iSRcut2 )` for SR4 — consumers bind the model at compile time via `-DSR_EVAL=getSR4_EF`.
2. **Composition contract** (this replaces any preprocessor): consumers concatenate `EpairSR.cl` + their kernel source (in that order) and build with `-DSR_EVAL=getSR<k>_EF`. Write the exact composition recipe + full `-D` option list into `out_a2/composition_recipe.md` — A7/A8/A9 follow it verbatim. If you end up needing `#include`, document include-path resolution independent of process cwd.
3. **GPU validation harness** `test_sr_ocl.py`:
   - Write a tiny scan kernel (embedded source string in the test): inputs are arrays of pair displacements dp + per-pair params; each work-item evaluates `SR_EVAL` once and writes one float4 result. Trivial kernel — the point is exercising the real composed source on device.
   - Compose + compile ONE variant per model k=1..9 (9 programs — demonstrates the specialization path end-to-end). Keep every composed source + build log in `out_a2/`.
   - Oracle: numpy float64 transcription of the §1.3 formulas in the test file, with provenance comment.
   - Scan: r ∈ [0.05, 2.0] Å, 200 points × 8 directions (same direction set as A1 for comparability), parameter combos `(H,R0) ∈ {(0.5,0.6), (-0.3,1.0)}`, SR4 `(A,B) ∈ {(1.0,0.5), (0.7,-0.4)}`, SRcut=1.5.
   - Compare GPU vs oracle with `atol + rtol*|ref|`: provisional E: atol 1e-6 eV, F: atol 1e-5 eV/Å, rtol 1e-5 both — float32; report ACTUAL max abs/rel errors per model and calibrate.
   - FD cross-check: central FD of GPU energies vs GPU forces. Start with h=1e-4 Å and bracket it to find a float32 convergence window. Use an FD-specific tolerance based on energy quantization and truncation, away from nonsmooth points.
4. **Edge cases on device**: exact cutoff zeros (r=SRcut, SRcut+1e-6); near-cutoff continuity; origin behavior per model (SR4 finite + zero force assert; cusp models test the explicit failure path for nonzero amplitude, plus exact zeros for zero amplitude); SR6 join; saturated-exp branches in float32 — document where float32 saturation/underflow diverges from float64 reference behavior (expected at large negative exponent args — quantify).
5. **Compile-time binding proof**: grep each composed source demonstrating there is NO runtime model switch — inspect preprocessed output or the call and its exact `-D` binding. Verify that omitting `-DSR_EVAL` fails the PN scan build loudly — this is desired behavior, document it.
6. **Both-host build check**: if a trivial existing C++ harness using OCL.h can build a test program (check `tests/` for one), compile the composed source through it once and report; otherwise document as residual risk for A9 and ensure the recipe is host-agnostic byte-level (same source bytes, same options).
7. **Artifacts**: `out_a2/sr_shapes_gpu.png` (E(r), F(r) per model, GPU vs oracle overlay) for USER visual review; `out_a2/sr_ocl_report.txt` with error tables.

## Acceptance gate
Per-model GPU-vs-oracle errors within calibrated float32 tolerances; FD cross-check passes; exact cutoff zeros; compile-time binding proven; composition recipe written. Full stdout in report.

## Handoff
Report: exact signatures + `-D` options + composition recipe (consumers = A7/A8/A9), calibrated tolerances with evidence, float32 saturation findings, artifact paths.
