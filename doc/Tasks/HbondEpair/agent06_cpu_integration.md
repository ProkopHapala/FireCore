# Agent_6 (Wave 2) — CPU world and SR integration

Start after A1, A3 and A4 acceptance. Own `cpp/common/molecular/NBFF.h`, `MMFFsp3_loc.h` and `MolWorld_sp3.h` in the same directory, `cpp/common/math/Forces.h` only if a shared D5 helper is required, `cpp/libs/Molecular/MMFF_lib.cpp` and `pyBall/MMFF.py` for the CPU model configuration ABI after A3 transfer, `tests/tMMFF/epair/test_cpu_parity.cpp` and its test driver, and `out_a6/`.

- Wire model configuration, the D1 coefficient table, D4 host charges and eligibility through the supported public CPU evaluation/relaxation path. Apply charge handling once from the declared base source and verify reinitialization. Preserve disabled dispatch. Route enabled evaluations through direct exclusions and ensure no duplicate bonded nonbond subtraction. Reject unsupported modes at setup.
- Reuse A1 and A3. Use C3 SR records independently from REQH, D5 for real pairs and no dummy LJ/Coulomb. Account for both endpoints and pair energy once. Compare to A4's frozen SR oracle and independently finite-difference the selected production energy. Establish fixed-state energy, force/torque, disabled behavior and dispatcher evidence. Enforce the applicable C4 decision for real–real totals.
- Handoff configuration and entry points, activated combination of switches, energy diagnostics and reproducible evidence for A9/A10.

## Step-by-step details

1. **Read inputs first**: A1's `EpairSR.h` API, A3's layout arrays + ctypes exposure, A4's golden schema, review §1.2 (interaction semantics) and §2.2 (pair eligibility). Capture the pre-change baseline: build current master, run a small CPU evaluation on a test molecule, store forces/energies — the disabled-mode regression oracle.
2. **Configuration plumbing (additive)**: in NBFF/MMFFsp3_loc add `sr_model` (0=off), `SRcut`, `sEpairs` + setter(s) exposed through `MMFF_lib.cpp` ctypes and `pyBall/MMFF.py`. Default off. Setup validation fail-loud: finite params, SRcut>0, srParams present for active types, reject unsupported modes (e.g. periodic PN if out of scope per D8) with explicit error.
3. **Charges per approved D4 (contract v4)**: trivially simple — dummies carry exactly zero charge, NO charge transfer, host charges completely unchanged from the existing parameter files. Verify: dummy REQ.z == 0 exactly in exported data, and repeated initialization never modifies any charge (test: initialize twice, compare bitwise). If you find any existing code path transferring charge to epairs (e.g. `chargeToEpairs`), it must remain inactive in the PN path — report where it lives.
4. **Pair-class logic** in a new PN CPU function (for example `evalPNNonBond_ex2_atom`). Keep existing `evalLJQs_*`, pair helpers and their default dispatch untouched. Add the opt-in call at the supported world entry point and select the evaluator outside its pair loop:
   - **Linear-angle note (for future sigma holes, not v1 fixtures)**: legacy `evalAngleCosHalf` NaNs at exactly-linear angles (`fr /= 4*c*s` with `c=cos(theta/2)=0`). Never edit that legacy function. If the PN evaluator ever handles exactly-linear equilibrium angles (sigma holes), use a separately named evaluation whose derivative factor is the analytically-cancelled form `-(k/4)(s0/s - c0/c)` — regular for exactly-linear equilibrium (`c0=0`). v1 fixtures do not need this; record it so the fast-follow does not rediscover it.
   - both real (`<idum0`) → C2 Morse plus damped Coulomb, with positive `alpha` and the same configuration as OpenCL. Legacy feature-off keeps its own path;
   - exactly one dummy → SR-only: SR4 amplitudes `A=sEpairs*eAmp0[e]*realW[a]`, `B=sEpairs*eAmp1[e]*realW[a]` read from the C3 srParams records (NOT from REQH — the records are independent); NO LJ/Coulomb for that pair;
   - both dummy → skip exactly (zero contribution);
   - exclusions respected unchanged; eligible-pair rule per C3/D3 applied consistently.
   - Use destination-owned accumulation across CPU threads. Accumulate in local variables and write the destination once. Hoist per-i quantities and parameters out of the pair loop. Verify both endpoints with the net-force test.
5. **Bonded-subtraction consistency**: audit `bSubtractAngleNonBond`/`bSubtractBondNonBond` — with A3's rebuilt exclusions there must be no double subtraction for dummy-involving pairs. Either implement consistent subtraction or reject the combination loudly at setup. Document the decision with evidence.
6. **Validation** `test_cpu_parity.cpp` (+ python driver through real ctypes path):
   - **Frozen golden parity**: load A4 fixtures, place atoms AND dummies at the exact frozen golden coordinates, evaluate SR-channel energy per fixture → compare vs golden, target < 1e-9 eV absolute (float64). Report per-fixture per-component tables. Use the archived A4 values for frozen cross-fragment SR. Map reference types and host/site identity explicitly. Compare v4 combined totals against an independent Morse+damped-Coulomb+SR oracle on the actual PN pair set. A4’s archived totals contain point Coulomb and H2, so those totals are diagnostic only for production parity.
   - **Production FD forces**: finite-difference the PRODUCTION total energy (central, h=1e-4/1e-5) vs analytic forces on a production-built system — dummy coordinates are independent DOFs held fixed except when perturbed. Rel err < 1e-5 with abs floor.
   - Net force and torque ≈ roundoff (< 1e-10) on isolated fixtures.
   - Dummy–dummy exactly zero; cutoff exactness at r=SRcut±ε.
   - Disabled-mode regression: `sr_model=0` bit-identical to the captured pre-change baseline.
   - Enabled-topology-at-zero-scale test: SR scale 0 still excludes dummy LJ/Coulomb — verify the SR term is exactly zero and the PN pair mask is still active. If comparing to legacy disabled, account for different topology, effective charges and D5 as well as removed dummy-pair contributions.
7. **Artifacts**: `out_a6/cpu_parity_report.txt` — per-fixture per-component tables, FD step behavior, regression evidence. Print everything unbuffered.

## Acceptance gate
Frozen SR parity < 1e-9 eV on matched SR inputs. Apply the composition qualifier to full-energy comparisons; production FD forces pass; net force/torque at roundoff; disabled regression bit-identical.

## Handoff
Report: dispatchers covered, subtraction decision + evidence, charge-handling verification, parity tables, exact setter/entry-point names + activated switch combination (consumers = A9/A10), coordinator-edit requests if any, artifacts.
