# Agent_10 (Wave 4) — End-to-end parity

Start after A9 acceptance. Own `tests/tMMFF/epair/test_parity_e2e.py` and `out_a10/`. Production files are read-only. Use A4 fixtures and C4.

- Compare frozen reference SR against each backend on identical reconstructed positions and effective inputs. Check selected production terms separately and use D5 to decide which combined parity claims apply. Compare fused and split on identical states. Preserve legacy disabled regression and test enabled topology at SR scale zero separately.
- Use the real C++ CPU, C++ OpenCL and PyOpenCL entry points. Test pair-set/energy counting, total force and torque, finite-difference force with independent spring-cap coordinates, odd workgroup widths, multiple replicas, output reuse and unsupported routes. For optional relaxed comparisons, reconverge each perturbed state and report cap residuals and geometry separately from frozen parity.
- Produce a per-variant pass/fail verdict with worst errors, units, thresholds and rerunnable evidence. Supply minimal failing case and exact commands when blocked. Only accepted parity for a variant authorizes A11's production comparison.

## Step-by-step details

You are a VERIFICATION agent — production files are read-only. Failures are evidence, not things to fix. Use the coordinator’s device schedule. A11 follows accepted parity.

1. **Read inputs first**: A4 golden schema + fixtures, A6/A9 handoffs (entry points, switch combinations), master C4 acceptance contract. Reproduce every backend's build/run commands ONCE before writing the test matrix.
2. **Frozen-reference SR parity** (the core oracle test):
   - For each A4 fixture: build the system through the real production path, then OVERRIDE positions to the exact frozen golden coordinates — including exact dummy positions mapped by stable atom identity (frozen oracle: no spring relaxation). Update the actual device position buffers before the force-only evaluation. If the production path cannot place dummies exactly, document the method used (direct buffer write) — this is a test-harness manipulation, allowed.
   - Evaluate SR-channel energy on: CPU float64 (A6 path), C++ OpenCL fused, C++ OpenCL split, PyOpenCL fused, PyOpenCL split. Compare per-component vs goldens: float64 target 1e-9 eV abs; float32 per C4 provisional tolerances — report actual max errors per backend per fixture in a table.
   - SR forces vs the golden FD-force oracle: compare per-atom; report worst-atom errors with locations.
3. **Fused vs split consistency**: identical states through both variants on both hosts — forces/energies should agree within float32 accumulation noise; report max diffs; investigate beyond-roundoff discrepancies as defects.
4. **Production fixed-state validation** (spring caps as independent DOFs):
   - Build systems naturally through the production builder; fixed-state energy evaluation; FD of production total energy (central h=1e-4/1e-5) vs analytic forces — dummy coordinates are independent DOFs, perturbed independently. Per C4: record error vs step size, use the plateau.
   - Net force and torque on isolated systems ≈ roundoff.
   - Enabled-at-zero-scale vs disabled: check zero SR and the enabled pair mask independently. Attribute any legacy-disabled differences to the documented topology, charge, real–real or dummy exclusion changes.
   - Legacy disabled regression through real routes.
5. **Structural suite**: pair-set/energy counting on hand-enumerated tiny systems; exact zeros where defined (dummy–dummy, beyond cutoff); atom counts 31/32/33/63/64/65 at the supported width; multiple replicas including the last replica and a partial host batch if supported; output-buffer reuse across consecutive evaluations; unsupported-mode rejection errors.
6. **Spring-cap characterization** (separate from frozen parity): measure cap displacement magnitudes under typical SR forces (F/K ratio), effective transverse stiffness, angular deviation vs rigid-reconstruction direction. Report numbers — this quantifies the D6 approximation, it is NOT a pass/fail parity gate.
7. **Held-out physical sanity after fitted data**: once Paolo’s bundle arrives, compare water dimer or held-out dimer geometry and binding curve to the pinned reference. For this wave, report finite synthetic relaxation behavior separately from physical agreement.
8. **Verdict report** `out_a10/parity_report.md`: per-variant pass/fail per C4 item; tables with worst errors (values, units, locations, thresholds); failure evidence packs — input buffers dumped as npz + exact reproducing commands + minimal failing case.

## Acceptance gate (yours is evidence production)
Every C4 item addressed with numbers or an explicit blocker; verdict per backend-variant combination; zero unexamined failures.

## Handoff
Report: verdict summary table, evidence-pack inventory, confirmed contract violations if any, artifact paths. A11 benchmarks only the variants whose parity verdicts the coordinator accepts.
