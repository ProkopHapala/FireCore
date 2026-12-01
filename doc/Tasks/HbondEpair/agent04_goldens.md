# Agent_4 (Wave 1) — Independent FitREQH goldens

Start after Gate 0. Own `tests/tMMFF/epair/gen_goldens.py`, `goldens/` and `out_a4/` in that test directory. Read FitREQH at the pinned revision and leave that checkout read-only. Build in an owned temporary directory if needed. Read C1/C4 and the reference channel caveat in review §1.2.

- Select frozen fixtures and preserve source positions, reconstructed dummy positions/hosts, type coefficients, effective real charges, pair lists, model flags, units and scales. Include water and another available typed contact, plus unambiguous synthetic cases. Pin input hashes. Record absent fitted data as a blocker to the corresponding claim.
- Verify the energy-component mapping with SR-only and Hcorr-only reference runs. Export per-component totals and SR pairs. Generate SR-force goldens by finite differencing compiled reference energies with the required independently perturbed Cartesian coordinates. Include fragment swap and dummy–dummy zero cases.
- Publish a documented NPZ schema, provenance and reference regeneration recipe. Compare numeric arrays and metadata on regeneration. Require byte hashes only for an explicitly deterministic serialization. Handoff accepted files to A6/A10.

## Step-by-step details

1. **Fixture discovery**: search `FireCore-fitREQH/tests/tFitREQH`, `tFitREQ_PN` and nearby sample-data dirs for xyz/scan data. Select: F1 water dimer (mandatory), F2 a hydrogen-halide or organic contact if present, F3 one or two small synthetic pair cases you construct yourself with unambiguous types. Record exact source file paths, geometry provenance, and the reference commit (`git -C ~/git/FireCore-fitREQH rev-parse HEAD` — must be `34bc2664` or report deviation). Write findings to `out_a4/fixture_provenance.txt` before evaluating anything.
2. **Build the reference** read-only: compile the FitREQH lib in your own temp/build dir if needed (never write into the reference repo source tree); use the existing python ctypes interface (`pyBall/FitREQ_PN.py` or whatever the reference repo provides — verify actual names).
3. **Channel-mapping verification FIRST** (review §1.2 point 5 — the `getEs_components` labeling defect): run one configuration with ONLY SR-type interactions active and one with ONLY Hcorr active (zero out other channels by parameter choice); inspect which output buffer/component carries which energy. Document the verified mapping — all downstream golden labels depend on this. Put evidence in `out_a4/channel_mapping.txt`.
4. **Frozen-fixture evaluation** per fixture:
   - Positions: real atoms exactly as fixture; dummy positions EXACTLY reconstructed (`host + dir*Lepairs`, Lepairs as reference uses, expected 0.5 — verify) — no spring relaxation, these are frozen oracle coordinates.
   - Record ALL inputs in the golden: positions (incl. dummies), types, per-type coefficients, effective real charges actually used, host assignment per dummy, model flags (SR4, SRcut=1.5, m=n=2), scales (sEpairs/svdW/sCoul/sHcorr exactly as set), units. Per approved D4: configure the reference with ZERO dummy charges / charge transfer disabled — if the reference cannot disable it, document the residual charge effect as a composition exception.
   - Evaluate: per-component energies (Coul/vdW/Hcorr/Epair channels per the verified mapping), per-pair SR energies if accessible.
   - If fitted coefficient data is absent for a type you need — record as a BLOCKER in the report; do not invent values.
5. **SR-force oracle by finite difference**: central FD of the compiled SR component after freezing reference reconstruction. Pass perturbed coordinate arrays directly to the reference evaluator, bypassing any wrapper that calls `fillTempArrays()` again. This reference-harness helper has no role in the MD timestep. Perturb each Cartesian coordinate of each atom INCLUDING dummies as independent DOFs (h=1e-4 and 1e-5 Å — report both, use the plateau value). Store as the golden force array; document that this is a numerical oracle, not an analytic reference.
6. **Structural reference tests**: fragment-swap symmetry (swap the two rigid fragments' identities — total energy must match); dummy–dummy zero (construct a geometry with two dummies close together — their mutual contribution must be exactly zero); both documented with numbers.
7. **Write goldens**: one `.npz` per fixture + `goldens/README.md` documenting the schema (array names, shapes, units, meaning), provenance, reference settings, channel-mapping verdict, and the exact regeneration recipe (command + inputs). Rerun `gen_goldens.py` and compare arrays/metadata — must reproduce within tight tolerance (bitwise only if serialization is deterministic; document which).
8. **Artifacts**: print all summary numbers unbuffered; save `out_a4/golden_summary.txt` with per-fixture energy decomposition tables.

## Acceptance gate
Channel mapping verified with evidence (not assumed); goldens complete with schema doc; regeneration reproducible; symmetry and dummy-dummy-zero tests pass numerically; blockers (missing fitted data) explicitly listed.

## Handoff
Report: fixture inventory + provenance, exact reference settings, verified channel mapping, golden file list + schema, symmetry/zero evidence, blockers, artifact paths. Consumers = A6 (CPU parity target) and A10 (end-to-end).
