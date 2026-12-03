# Agent_1 (Wave 1) — CPU SR evaluators

Start after Gate 0. Own `cpp/common/molecular/EpairSR.h`, `tests/tMMFF/epair/test_sr_cpu.cpp`, `run_sr_cpu.sh` in the same test directory, and `out_a1/`. Read the master C2/C4 and FitREQH radial helpers. The header has no dependency on topology or world state.

- Implement SR1–SR9 analytic energy and Cartesian force as shared inline evaluators. Keep a single energy expression per model. Resolve the model at the caller. Use the squared-distance SR4 specialization and host-precomputed SR5/8 normalization.
- Compare to compiled pinned FitREQH helpers, using an isolated build with separate dependencies from A4. Finite-difference the reference energy and your own energy to check model parity and derivative consistency independently. Cover amplitude signs and zeros, model domains, both normalization branches, saturated exponentials, the SR6 join, origin and cutoff. Run cusp-domain failure cases separately.
- Record absolute and relative residuals, worst cases, step-size behavior and a shape/force diagnostic. Handoff the exact API and test evidence to A6.

## Step-by-step details

1. **Implement `EpairSR.h`** — header-only, no dependency on topology or world state:
   - Per model k=1..9: `inline double getSR<k>_EF( const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut )` returning energy, writing Cartesian force `f = dp*(dE/dr)/r` (force on the i-endpoint with `dp=rj-ri`). ONE energy expression per model — no separate energy-only duplicate.
   - SR4 signature instead: `inline double getSR4_EF( const Vec3d& dp, Vec3d& f, double A, double B, double SRcut )`, m=n=2 specialization: compute `q=dot(dp,dp)/SRcut²`, early exact zero for `q>=1`, pure polynomial in q per review §1.3 final part — no sqrt, no pow.
   - SR5/SR8: normalization `M(a)` computed once in float64 host-side helpers `getSR5_Mnorm(R0,SRcut)` / `getSR8_Mnorm(R0,SRcut)` using the reference piecewise expressions; evaluators take the amplitude already folded — document this in the header comment.
   - SR3/SR9 sech forms: use the exact reference clipping/saturation constants; SR6 piecewise quintic with the reference join.
   - `checkSRparams(model, H, R0, SRcut)` setup validator: fail loud (`printf`+`exit`) on non-finite params, `SRcut<=0`, `R0<=0` for radial-scale models, `R0>=SRcut` for SR5/6/8.
   - Exact zero E and F for `r>=SRcut` in every model.
2. **Reference comparison build** — try compiling a test that includes the pinned `FitREQ_PN.h` directly (add its include paths in run_sr_cpu.sh). If it is not header-compilable standalone, extract the pinned radial helpers verbatim into a generated test fixture with a provenance comment (`// transcribed from FitREQ_PN.h@34bc2664 lines X-Y`) — report which path you used.
3. **Energy parity scan** in `test_sr_cpu.cpp`: distances r ∈ [0.05, 2.0] Å, 400 points, along 8 fixed directions (3 axes, 4 diagonals, one random-fixed). Parameter combos: `(H,R0) ∈ {(0.5,0.6), (-0.3,1.0), (0.0,0.8)}` and SR4 `(A,B) ∈ {(1.0,0.5), (0.7,-0.4), (0.0,0.0)}`, SRcut=1.5. Compare your E vs reference E per model: report max abs diff (target < 1e-12 eV since formulas are identical float64).
4. **Force validation — two independent checks**:
   - (a) central FD of YOUR OWN energy vs your analytic F — validates derivative consistency;
   - (b) central FD of the REFERENCE energy vs your analytic F — validates model parity independently of your energy code.
   Steps h = 1e-4, 1e-5, 1e-6 Å; report error vs h (look for the convergence plateau); pass when best-h relative error < 1e-5 with absolute floor 1e-9 eV/Å near zero force.
5. **Edge cases** (print results for each, assert where exact):
   - r = SRcut exactly and r = SRcut+1e-9: E==0 and f==0 exactly, all models.
   - r = SRcut−1e-9: continuity — E small, no NaN.
   - Origin: at r=0 assert SR4 finite E and exactly zero F. At r=1e-12 check approach to the analytic limit. For SR1/5/8, measure the one-sided slope at small positive r and test the agreed exact-overlap error in a separate process for nonzero amplitude. Zero amplitude returns exact zeros.
   - SR6: continuity of E and F across the piecewise join (evaluate at join±1e-9, diff < 1e-12).
   - SR5/SR8: both normalization branches of M(a).
   - Saturated-exp branch points of SR3/SR9: evaluate at and on both sides of the clipping threshold. Check against the reference stored constant, including its tiny discontinuity. Compare branch derivatives away from the threshold.
   - `checkSRparams` rejection: call with invalid params in a child process or before main tests, confirm it exits loudly (test manually, document output).
6. **Artifacts**: write `out_a1/sr_radial_scan.dat` (columns: model, r, E, Fx,Fy,Fz for the +x direction); plot `out_a1/sr_shapes.png` — two panels (E(r), force on i along +x, dE/dr) with all 9 models, for USER visual review; save full stdout to `out_a1/test_sr_cpu.log`. Print everything unbuffered.

## Acceptance gate
Energy parity < 1e-12 eV per model (or explicit documented explanation of any larger residual); both FD checks pass; exact cutoff zeros; SR4 origin behavior asserted; shapes plot produced. Paste full stdout in your report to the coordinator.

## Handoff
Report to coordinator: exact evaluator signatures + header include path (consumer = A6), which reference-build path was used, max residuals per model, FD step-size behavior table, edge-case findings (esp. cusp-model origin behavior — contract evidence), artifact paths.
