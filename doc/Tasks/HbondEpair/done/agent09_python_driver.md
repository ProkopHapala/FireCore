# Agent_9 (Wave 3) — C++ and Python OpenCL host integration

Start after A6, A7 and A8 acceptance. Own `cpp/common/OpenCL/OCL_MM.h`, `cpp/common/molecular/MolWorld_sp3_multi.h`, `pyBall/OCL/MolecularDynamics.py`, `tests/tMMFF/epair/test_driver.py` and `out_a9/`. Use existing build and buffer facilities. A6 owns CPU configuration semantics. A3 owns topology accessors.

- Bind C5 arguments and launches through actual public C++ and Python MMFF routes. Use the accepted fused, real-only and add-SR entry points and test selection of each. C++ must route through `setup_MMFFf4_ocl` and `run_ocl_opt` or the supported equivalent. Python must route through the actual supported MD/step entry point, including cases currently selecting legacy `getNonBond`. Explicitly reject unsupported PN settings at setup.
- Keep parameter storage resident. Pack per-system state and validate dimensions, roles, exclusions, coefficient buffers, and node/vector offsets. Build only required specializations. PyOpenCL's existing `load_program` short-circuits once `self.prg` is set, so keep the split program and kernel handles explicitly. C++ uses the same include or composition and build options. Ensure program caching and bindings respect context lifetimes and rebuild on source/option changes.
- Use ordered force initialization, SR addition when selected, bonded/recoil and integration. Verify designated energy totals before motion, clear state where needed and preserve disabled entry points. Run real device smoke tests through C++ and Python for both variants on nontrivial and two-replica inputs. Provide invocation, validated launch/ABI trace and outputs to A10 and A11. Stubs can help check argument order during development.

## Step-by-step details

1. **Read inputs first**: A6 handoff (CPU config semantics + setter names), A7/A8 handoffs (exact kernel signatures, arg order evidence, launch geometry, ordering contract), A2 composition recipe, A3 ctypes accessors. Also read the current kernel-arg plumbing: `OCL_MM.h::setup_getNonBond_ex2` and `MolWorld_sp3_multi.h::setup_MMFFf4_ocl/run_ocl_opt` and `MolecularDynamics.py` (`init_kernel_params`, kernel invocation sites incl. where legacy `getNonBond` is currently selected).
2. **C++ host (`OCL_MM.h`, `MolWorld_sp3_multi.h`)**:
   - Allocate/resident device buffer for `srParams` (float4, atom-stride) sized for the batch rectangle; populate on initialization or explicit change. Reuse resident dynamic position/force buffers. Perform all repacking and parameter upload at setup, then integrate in that same layout. Bind stable source ranges/indices once and check the step trace for any copy or repack. Pack per-system from that system's state (use A3's accessors). Validate the homogeneous rectangle: all replicas share `natoms, nnode, idum0` — fail loud otherwise.
   - Add separate PN setup and dispatch helpers that reuse existing queue/buffer facilities. Compile the small PN sources in their own program handles. Bind D5 with the dedicated C2 `GFFParams` value for new PN kernels. Keep legacy bindings unchanged. Add kernel entries and argument binding for `getNonBondReal_ex2`, `getNonBondPN_ex2` (fused) — args in the exact C5 order. Keep the split `addEpairPN_ex2` handle with its dedicated SR program and keep the legacy program separate.
   - Program build: compose per A2's recipe (concatenate EpairSR.cl + kernel source, `-DSR_EVAL=getSR4_EF` + documented options); cache keyed on (device/driver, source hashes, model, exponents, options); rebuild on change; respect context lifetimes.
   - Dispatch: `sr_mode` config — `'off'` → legacy path exactly as today; `'fused'` → getNonBondPN_ex2; `'split'` → getNonBondReal_ex2 then addEpairPN_ex2 with correct ordering, then bonded/recoil/integration unchanged. Reject unsupported PN configurations at setup with explicit errors (not silent fallback).
3. **Python host (`MolecularDynamics.py`)**:
   - Constructor/config: `sr_model=None` (exact current behavior — regression requirement) or the approved model id, `SRcut`, `sEpairs`, `sr_mode` (`'fused'|'split'`). Store as config; validate at setup.
   - Composition + caching: same recipe — NOTE PyOpenCL `load_program` short-circuits once `self.prg` is set, so manage PN program and kernel handles explicitly alongside the legacy program.
   - Kernel-arg assembly for the new entry points in exact C5 order; use A3's exposed arrays (idum0, srParams, exclusions); verify positions/forces use vector-stride (`nvec` incl. pi slots) while params use atom-stride — print the stride/offset table in the test.
   - Dispatch through an opt-in PN helper called from the actual MD/step entry point — including the path that currently selects legacy `getNonBond` — so enabled mode routes to fused/split correctly.
4. **Validation** `test_driver.py`:
   - **Build/cache**: sr_model set → composed program contains direct `getSR4_EF` binding (inspect source and build options). Verify cache reuse within a context, distinct program handles in separate contexts, and a rebuild when accepted build options change. Unsupported production model IDs fail at setup.
   - **Arg-order evidence**: build a stub kernel or use kernel-arg introspection to print actual argument list/order vs C5. Confirm the real binding with distinct sentinel inputs as well. Include the table in the report.
   - **Real-device smoke, BOTH hosts, BOTH variants**: small molecule with dummies (use builder-produced system through the REAL production path — no hand-built buffers here), run a few relaxation steps; assert: energies finite and stable, no NaN, forces nonzero and sane magnitude; print per-step energy traces.
   - Two-replica batch smoke.
   - Disabled regression: `sr_model=None` bit-identical forces to captured master baseline for the same input.
   - Heterogeneous replicas → explicit loud error.
   - Unsupported-mode rejection: verify each documented unsupported combination fails at setup with clear message.
5. **Artifacts**: `out_a9/driver_report.txt` — launch/ABI trace table (kernel, global/local sizes, arg order), cache behavior evidence, smoke traces, remaining gaps for A10.

## Acceptance gate
Both hosts × both variants run end-to-end on device through real entry points; disabled regression bit-identical; ordering contract honored (split composition correct); fail-loud behaviors demonstrated.

## Handoff
Report: public config API added, exact invocation sequence per mode per host, validated ABI trace, cache mechanism, any contract deviations discovered in A7/A8 outputs (interface mismatch = report, do not improvise), artifact paths. Consumers = A10 (parity) and A11 (benchmarks).
