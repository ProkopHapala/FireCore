---
type: TopicalAudit
title: Hydrogen-Bond Correction (epair/PN) — directional H-bonds in classical forcefields
tags: [forcefield, h-bond, epair, cross-language, nonbonded]
---

# Hydrogen-Bond Correction (epair/PN)

## Summary

Directional hydrogen bonds cannot be represented by spherical atomic charges alone. FireCore's
correction attaches **charge-neutral dummy sites** to molecule frames — **lone-pair epairs** on
acceptors (O/N) and **sigma holes** on donor hydrogens — interacting through a purely **spherical
short-range potential** (SR3 sech, fitted by Paolo Dapor against wb97m scan data in the sister repo
FireCore-fitREQH) plus an isotropic **H2 pseudo-charge amplification** embedded in the Morse
real-real channel. Because the correction is purely spherical and nonbonded, it is **independent
of the bonded model** (UFF vs MMFFsp3) — see design axiom 1 in the design document.

**READ FIRST — binding design axioms, architecture inventory, mandatory fixes:**
[doc/Tasks/HbondEpair/design_axioms_and_architecture.md](../Tasks/HbondEpair/design_axioms_and_architecture.md)

## Documentation web (all interlinked)

| document | role |
|---|---|
| **[UserGuide_PN_MMFF_UFF.md](../Topics/HbondEpair/UserGuide_PN_MMFF_UFF.md)** | **USER GUIDE** — run MMFFsp3/UFF ± PN on CPU & GPU, with/without PBC |
| [Topics/HbondEpair/README.md](../Topics/HbondEpair/README.md) | Topic index for guides |
| [design_axioms_and_architecture.md](../Tasks/HbondEpair/design_axioms_and_architecture.md) | **MAIN DESIGN DOCUMENT** — axioms, architecture inventory, mandatory fixes D1–D7 |
| [scale_campaign_2026-12-04.md](../Tasks/HbondEpair/done/scale_campaign_2026-12-04.md) | #48 scale systems, benches, movies, CG/AT break scan |
| **[gpu_relax_fire_campaign_2026-12-09.md](../Tasks/HbondEpair/done/gpu_relax_fire_campaign_2026-12-09.md)** | **GPU FIRE / Flim / e2e** — UFF+MMFF ± PN xylitol/AT/CG; test validity map |
| **[UFF_MMFFsp3_Hbond_GPU_Performance_Report.md](../Topics/HbondEpair/UFF_MMFFsp3_Hbond_GPU_Performance_Report.md)** | **PERFORMANCE REPORT** — kernel optimization campaign, nSys scaling to 16k, methodology, saturation analysis |
| [review_response_plan_2026-12-20.md](../Tasks/HbondEpair/review_response_plan_2026-12-20.md) | **External review rounds 1–4** — implementation correctness campaign, CLOSED |
| **[deferred_scientific_questions.md](../Tasks/HbondEpair/deferred_scientific_questions.md)** | **OPEN science questions** — ice density, xylitol RESP, fp32 floor, dummy-site strain |
| [PN_OpenCL_Audit_and_Design.md](../Topics/HbondEpair/PN_OpenCL_Audit_and_Design.md) | OpenCL correctness/perf audit — ptxas register table, BUG-1..8, OPT-1..13 plan/results |
| [scale_systems_and_pbc_status.md](../Tasks/HbondEpair/done/scale_systems_and_pbc_status.md) | PBC full-step status (host gates lifted) |
| [scale_systems_prep.md](../Tasks/HbondEpair/done/scale_systems_prep.md) | #48 system prep SSOT |
| [generalization_plan.md](../Tasks/HbondEpair/generalization_plan.md) | living campaign status — scan-matrix validation, converged HCOOH results, reproduction recipes |
| [production_completion_plan.md](../Tasks/HbondEpair/done/production_completion_plan.md) | original S1–S6 production milestones |
| [pbc_followup_design.md](../Tasks/HbondEpair/done/pbc_followup_design.md) | PBC support design |
| [production_qc_response_plan.md](../Tasks/HbondEpair/done/production_qc_response_plan.md) | QC response plan |
| [task_master.md](../Tasks/HbondEpair/done/task_master.md) + agent01–11 cards | orchestration decomposition / phase status |
| [Hbond_epair_implementation_review.md](../DevNotes/Hbond_epair_implementation_review.md) | mixing-semantics derivation, kernel review |
| [Hbond_epair_validation_report.md](../DevNotes/Hbond_epair_validation_report.md) | postmortem of the SR4→SR3 validation campaign |
| [Hbond_epair_production_QC.md](../DevNotes/Hbond_epair_production_QC.md) | external QC review blockers |
| [nonbonding_forcefields.md](nonbonding_forcefields.md) | parent topic — generic NBFF/LJ/Morse/Coulomb/H2 |
| [intramolecular_forcefields.md](intramolecular_forcefields.md) | parent topic — MMFFsp3/UFF bonded models the correction rides on |
| [../../../tests/tMMFF/epair/README.md](../../tests/tMMFF/epair/README.md) | Harness script index |

## Implementations

| piece | location | status | notes |
|---|---|---|---|
| Fitting reference (Paolo's fit) | FireCore-fitREQH `cpp/common/molecular/FitREQ.h` + `tests/tFitREQ_PN` | active (external) | evaluation-only oracle; per-system-group fitting keyed by scan labels |
| SR evaluators CPU (C++) | `cpp/common/molecular/EpairSR.h` | active | golden reference for kernels |
| GPU kernels | `cpp/common_resources/cl/EpairSR.cl`, `relax_epair.cl`, `relax_nonbond_pn.cl` | active | SR3 production model; SR4 legacy; composed byte-exactly per A2 recipe |
| GPU host integration | `cpp/common/OpenCL/OCL_MM.h` | active | composed programs, srParams buffer |
| Bonded evaluation incl. epairs | `cl/relax_multi.cl::evalMMFFf4` / `getMMFFf4PN` | active | D1 Ksp on epair slots; typed C++/python topology parity PASS (`test_topology_typed.py`) |
| **Topology construction (epair sites) — reference** | `pyBall/OCL/MMFF.py::toMMFFsp3_loc_PN` | active, oracle-validated | local pi-frame lone pairs, typed sigma holes, pi propagation, D1 epair Ksp, conjugation rule; planar conjugated N has **no localized epair** |
| C++ builder + PN export | `cpp/common/molecular/MMFFBuilder.h::autoConfEPi/addEpairsByPi/addSigmaHole/toMMFFsp3_loc_PN` | active, typed parity PASS | evaluator container + PN metadata in `MMFFsp3_loc.h`; typed XYZ `npi` authoritative; invalid epair geometry fails loudly |
| Python driver/orchestration | `pyBall/OCL/MolecularDynamics.py` (`init_PN`/`run_step_PN`) | active | pyOpenCL research path; C++ multi chunked damped-MD+PN is production for scale relax |
| Production C++ multi-driver | `cpp/libs_OCL/MMFFmulti_lib.cpp`, `MolWorld_sp3_multi.h` | **active** | PN + chunked damped MD on MMFF (`run_ocl_opt`) and UFF (`run_uff_ocl`+cvf); `FmaxNonBonded` pair clamp; Exclusion2 for LJ+PN; force-only MMFF evaluation preserves resident pose and `cvf` |
| UFF OpenCL NB | `cpp/common_resources/cl/UFF.cl`, `OCL_UFF.h` | active | PN split/fused; pair FmaxNB≈10; r² floor; image-aware Exclusion2; padded-lane guards; exact PBC image-count shift buffers |
| Parameter bundle | `tests/tMMFF/epair/Paolos_Data/` | active | `EpairTypes.dat`, `AtomTypes.dat`, `mol_xyzs/` (atom-code key), `ScanTypeMap.dat` (frozen) |
| Validation harness | `tests/tMMFF/epair/` | active | scan/oracle/PBC smokes, FIRE movies, e2e bench, CG/AT break scan |
| FIRE movies (xylitol/AT/CG) | `relax_scale_fire_movies.py` → `out_relax/fire_movies/` | active | log Fmax + XYZ; view with `pyBall.GUI.MolViewer` |
| Scale geometries | `tests/tMMFF/epair/Paolos_Data/mol_xyzs_scale/` | active | diacid n=2..16, xylitol_paolo, real CG/AT XYZ + jmol elem |
| UFF+PN CPU/GPU | `test_pn_eval_contract.py`, `test_uff_pn_gpu_smoke.py`, `test_uff_pbc_excl.py`, `test_uff_oute_parity.py` | active | axiom 1: same PN nonbond; energy/replica gates PASS |

## Parity status (verified)

- **GPU production vs compiled fitREQH oracle**: 6/6 starter pairs ≤0.001 meV shifted-curve residual
  (gates 0.5/2.0 meV) — `test_oracle_scan_parity.py`. Independent site construction on both sides —
  validates kernels, coefficients, and construction simultaneously.
- **Scan validation vs wb97m** (z00 minima): water −0.1914 vs −0.1927 eV; HCOOH–HCOOH −0.5761 vs
  −0.5601; HCONH2–H2O −0.1457 vs −0.1438; CH2O–H2O RMS 2.0 meV.
- **Relaxation**: water dimer implied binding −0.182 eV vs scan −0.19 eV.
- Monomer construction invariants: carbonyl lone pairs 120°, rotation covariance, permutation
  invariance — `test_build_monomers.py`.

## Scale / PBC status (2026-12-04)

- Full `run_step_PN` under PBC: **YES** (host gates lifted; see scale_systems_and_pbc_status.md).
- #48 matrix on GTX 1650: DOF≫10k via replicas; diacid/xylitol timings recorded. CG/AT matrix
  rows were pre-real-geometry (natoms=22 stand-in) — re-bench after quoting nucleobase scale.
- Scale timer is full `run_step_PN` wall (no extra NB before the timed step); NB events profiled separately after.
- CG/AT restrained break scan: ΔE(R0→R0+4Å) ≈ +0.85 eV (CG), +0.45 eV (AT); diagnostic only.
- Details: [scale_campaign_2026-12-04.md](../Tasks/HbondEpair/done/scale_campaign_2026-12-04.md).

## GPU kernel performance status (2026-12-20)

- **Scan throughput (xylitol, production split PN path, RTX 3090): peak UFF+PN 11.9M / MMFF+PN 13.7M
  replica-steps/s at saturation ~8k replicas** (0.084/0.073 µs per replica-step) — within the GridFF
  paper's 7-16M band while carrying the PN correction; epair costs ~2.2× vs legacy (part intrinsic:
  37 vs 22 sites). Legacy ceiling MMFF 29.3M / UFF 20.7M.
- Kernel-level (waterbox_4x4x4 PBC(1,1,1), interleaved A/B): split total **2.02×**, SR epair kernel
  **7.10×** (per-pair triclinic image culling), split real 1.35×; isolated/xylitol kernels 1.07-1.08×.
  Split mode is the production default; fused PBC unchanged.
- Methodology warnings: batch-step is launch-bound flat ~20-50 µs below nSys~512 — always report
  replica-steps/s at nSys >= 4096; few-percent kernel comparisons require in-process interleaved A/B.
- Full data, register/occupancy analysis, cvf-cadence experiment, remaining OPT-8/9/12:
  [UFF_MMFFsp3_Hbond_GPU_Performance_Report.md](../Topics/HbondEpair/UFF_MMFFsp3_Hbond_GPU_Performance_Report.md).

## External-review implementation campaign (2026-12-20) — CLOSED, production-ready

Four rounds of external peer review of the PN GPU implementation (UFF + MMFFsp3) — all implementation
defects fixed and regression-verified; the reviewer declared the acceptance checkpoint met. Full
round-by-round log: [review_response_plan_2026-12-20.md](../Tasks/HbondEpair/review_response_plan_2026-12-20.md).
Key corrections:

- **Convergence contracts (all production GPU paths):** worst-atom force metric captured post-constraints/
  pi-projection; same-geometry final state (dt=0 force-only pass before convergence exit — positions and
  forces now correspond to the SAME geometry, bit-exact verified); final-geometry verification
  `verifyFinalForces()` **decides** convergence — failure means honest NOT-CONVERGED, NaN hard-errors.
- **Path rejection:** `eval_MMFFf4_ocl` uses unified PN dispatch; `run_ocl_loc`/`run_omp_ocl` hard-error
  for PN (were silently wrong physics); `run_ocl_loc` false-convergence (fused kernels write no cvf/aforce)
  documented and guarded.
- **PBC exclusions:** post-encoding atom-major/image-minor ordering validated + canonicalized in
  `pack_system` (vectorized — no python-per-atom loops); duplicate-key detection fixed.
- **Harness overhead:** 3x `queue.finish()` per step removed (in-order queue guarantees ordering;
  558→465 µs/step measured even single-water); chunk cadence `nPerVFs` configurable via `setNPerVFs()`.
- **Regressions (all PASS):** `test_gpu_convergence_contract.py` (MMFF/UFF monomer+H-bonded dimer,
  subprocess isolation, bit-exact same-geometry), `test_pack_preflight.py` (7 guards),
  `test_uff_chunk_brake.py`, `test_pn_overwrite_nan.py`.
- **Ice validation artifacts:** relax movies + `validation_summary.png` in `tests/tMMFF/epair/out_viz/`;
  H-bond geometry of final frames independently reproduces reviewer's measurements (117/128 ideal,
  114/128 perturbed H-bonds >150°, H···O clustered 1.9-1.95 Å).

**OPEN — deferred scientific questions (NOT implementation defects, do not lose track):**
[deferred_scientific_questions.md](../Tasks/HbondEpair/deferred_scientific_questions.md) — ice equilibrium
density (E(V) monotonic, inconclusive), xylitol RESP provenance, fp32 convergence floor below 1e-4 eV/Å,
dummy-site angular strain in idealized water. Production calculations can proceed with validated
parameter sets while these are investigated.

## GPU FIRE / e2e status (2026-12-09)

- **MMFF ± PN** and **UFF+PN** single-replica FIRE: Fmax → ~1e-3…1e-2 on xylitol/AT/CG; XYZ + log-Fmax under `out_relax/fire_movies/`.
- **UFF PN-off (legacy LJ):** still explodes (~1e8) with FIRE + `dt=0.01` + NB pair clamp — **FF issue**, not integrator. Do not gate PN on this baseline.
- Integrator: UFF `run_uff_ocl` now uses cvf / `evalVF_new` FIRE (same ABI as MMFF); persist FIRE across chunks; `Flim` restored after evalVF.
- Stability policy: **pair** `FmaxNonBonded≈10`; **total** `Flim_default=1000` (tight total Flim melts bonds). Exclusion2 uploaded for LJ and PN.
- Full report + test validity map: [gpu_relax_fire_campaign_2026-12-09.md](../Tasks/HbondEpair/done/gpu_relax_fire_campaign_2026-12-09.md).

## GPU correctness checkpoint (2026-02-21)

Codex GPT 6.2 applied a follow-up correctness patch to the canonical GPU nonbonded kernels and host packing. The patch is **committed as `fa71f043`** and should be treated as a correctness checkpoint, not as a performance-validated final kernel rewrite.

**What changed:**

- `UFF.cl` and `relax_multi.cl` legacy nonbonded kernels now guard padded lanes before reading per-atom data, restore the second local-memory barrier needed before tile reuse, skip only the central self-image under PBC (nonzero self-images remain physical), use actual `nPBC` image extents instead of a fixed 3×3 loop, and use image-aware exclusion keys.
- `MMFFBuilder.h`/`UFFbuilder.h` pack image-aware 1–2 and composed 1–3 exclusion keys in atom-major/image-minor order; composed out-of-range images fail loudly in the strict production path.
- `OCL_UFF.h` now sizes `pbcshifts` from the actual image count (`npbc`) rather than deriving a stale/inconsistent count from `nPBC.x`.
- `eval_force_MMFF(iParalel=2)` now enqueues the configured nonbonded/PN task, evaluates at the resident GPU pose, uses `dt=0` without changing positions/velocities, and (after the 2026-06-24 campaign) no longer needs a `cvf` round-trip: the kernel's `dt=0` path skips dynamics accumulation entirely. The CPU branch (`iParalel=0`) now adds the same PN-gated nonbonded evaluation, so CPU/GPU force-only parity is testable (`test_mmff_eval_force_parity.py`).
- Planar conjugated nitrogen (amide/peptide/pyrrole-like `nb_real=3`, `npi>0`) no longer receives a localized epair dummy; that lone pair is treated as delocalized in the pi system. Pyridine-like `nb=2` acceptors and ordinary sp3 N/O epairs remain supported.
- UFF bond orders are inferred on a temporary real-atom graph (epair dummies removed) and copied back as diagnostics/parameters, avoiding the invalid uniform `1+min(npi)` promotion.

**Validation represented in the harness:** typed topology parity 10/10; UFF bond-order regression; UFF+PN GPU torsion; MMFF/UFF chunk remainder/brake; multireplica scan parity; CPU/GPU UFF parity; PBC exclusion regressions; `test_legacy_gpu_exclusions.py` compares padded legacy UFF/MMFF kernels (including B-spline variants) against explicit periodic sums. Codex-reported PN water-dimer GPU relaxations reached Fmax ≈0.007 eV/Å (MMFF) and ≈0.004 eV/Å (UFF) over 800 steps.

**Critical caveats:**

- `relax_multi.cl` is a canonical optimized kernel file. These edits are correctness-motivated but are **not yet performance-benchmarked**; do not claim zero performance cost.
- Production end-to-end periodic **PN relaxation through C++** remains a coverage gap even though periodic PN kernels passed oracle-style exclusion tests.
- PN with surface/GridFF remains unsupported on the production relaxation path. Validated paths are MMFFsp3 `iParalel=2` and UFF `iParalel=3`; alternate local GPU modes use legacy kernels.
- “FIRE” in older docs/scripts often means chunked damped MD with host-side `<f|v>` checks at synchronization boundaries, not a true GPU-resident FIRE implementation.


## Correctness campaign (2026-06-24/25) — six review fixes implemented

Follow-up review (SWE agent) found defects *outside* the SR3+H2 pair evaluation itself — in buffer
management, integrator parameter layout, dispatch ordering, and convergence reduction. All six are
now fixed and regression-tested; the PN pair kernels were NOT modified.

1. **`cleanForceMMFFf4` out-of-bounds writes** — kernel had no `iG>=nvec` guard while the host launch
   rounded the global size UP (`nvec + nloc - (nvec%nloc)`): intermediate replicas overwrote the next
   replica's force buffer, the final replica wrote past the allocation. Fixed with a kernel guard plus
   exact host rounding. Regression: `test_mmff_cleanforce_padding.py` (proven to catch the unguarded kernel).
2. **MDpars ABI collision (MMFF GPU)** — `updateAtomsMMFFf4` used `MDpars.z` for BOTH the velocity damping
   AND the force cap, so `cv` silently capped integration forces (measured: F=10 capped to 0.9 eV/Å).
   Unified ABI is now `(x=dt, y=Flim, z=vdamp, w=cf)` in both UFF and MMFF kernels, host writers, and
   `pyBall/OCL/MolecularDynamics.py`. Regression: `test_mmff_mdpars_abi.py`.
3. **CPU periodic PN dispatch** — `MolWorld_sp3`/`UFF` selected legacy LJ in the `bPBC` branch BEFORE
   checking PN, so CPU periodic runs evaluated the wrong potential. PN gate is now hoisted before the PBC
   branch (PN loops images internally). Root cause included `nPBC` never reaching the per-system forcefield
   objects — fixed in `makeMMFFs` and `MMFFsp3_loc::clone`. Regression: `test_uff_cpu_pbc_oracle.py`.
4. **UFF `run_omp` reduction** — cvf components were permuted (`ff`/`vf` swapped) vs the serial contract
   `(x=<f|v>, y=|v|^2, z=|f|^2)`; `Enb` raced (shared increment outside its reduction); and bonded terms
   were evaluated even when their `bDo*` flags were off (OMP-vs-serial max|dF|=1.6 eV/Å). All fixed;
   serial-vs-OMP parity is now exact (0.0) on the regression molecule.
5. **NaN-as-convergence** — nonfinite `f2` in the chunked relaxation reduction made broken atoms invisible
   to the convergence check, and `UFF.cl` silently zeroed nonfinite force magnitudes for integration.
   `run_uff_ocl` now fails loudly (exit with atom/iter identification); the silent zeroing is removed.
   Regression: `test_uff_gpu_nan_failoud.py`.
6. **Force-only state neutrality** — `eval_force_MMFF` no longer round-trips `cvf` (kernel `dt=0` early-exit
   skips dynamics); CPU branch nonbonded subtraction flags now come from `setNonBondStrategy(..., bExclusion2)`
   instead of legacy `setNonBond` (which forced `bSubtractAngleNonBond` on and double-counted 1-3 terms under
   exclusion2 — measured max|dF|≈10 eV/Å CPU-vs-GPU before the fix, 3.8e-6 after).

**Regression suite (16/16 pass, RTX 3090):** `test_uff_multireplica_scan_parity`, `test_uff_chunk_brake`,
`test_mmff_chunk_remainder`, `test_cpp_getmmff4pn_parity`, `test_mmff_mdpars_abi`,
`test_mmff_cleanforce_padding`, `test_uff_pn_gpu_torsion`, `test_uff_bond_orders`, `test_topology_typed`,
`test_uff_pn_build`, `test_uff_gpu_nan_failoud`, `test_mmff_gpu_nan_failoud`, `test_uff_cpu_pbc_oracle`,
`test_mmff_eval_force_parity`, `test_uff_pbc_e2e_relax` (end-to-end periodic GPU relaxation with bonded terms),
`test_uff_pn_force_validation` (FD force-energy consistency + conservation/equivariance invariants).

**Closure round 2 (2026-06-25):** end-to-end PBC GPU relaxation regression added; PN+surface/GridFF now
hard-rejected in `validatePNActiveForEval` (extended to `bGridFF`, and `run_uff_ocl` validates at all);
FD validation matrix confirms forces are exact energy derivatives (1e-10 level) and conservation laws hold
at machine precision for isolated systems. **New open issue found by the matrix:** positions are never
wrapped into the home cell under PBC — the finite-image model is not lattice-translation invariant
(measured 5.5 eV/A shift sensitivity, identical CPU/GPU) — matters only if atoms drift across boundaries;
wrapping must be implemented in both CPU eval and GPU kernels before long PBC MD.

**Follow-up (2026-06-25):** MMFF `evalVFs()` nonfinite detection turned out to be already covered by the
active `evalVF_new()` path (only dead legacy `evalVF` lacks it) — now regression-proven by
`test_mmff_gpu_nan_failoud.py`. The CPU `exclimg[512]` clearing removal is also done: bitwise-exact but
only 1.05× faster (bitmap was cache-hot; review arithmetic overestimated) — measured head-to-head, see
`HBond_Correction.check.md` resolution section. Remaining performance opportunities: fused-vs-split kernel
selection, GPU-side `cvf` reduction (P1, biggest expected win), redundant-clear elimination, exclusion-cursor
caching in the *fused GPU kernel*, class-specialized traversal — intentionally NOT in the correctness campaign.

## Open issues (priority order — details in the design document)

0. ~~**C++ OpenCL UFF energy / residency**~~ — **FIXED 2026-12-04** (see scale_campaign §6 discovery trail):
   bond half at write; assemble adds `.w`; host `sum(fapos.w)`; `upload*` sets residency;
   per-replica offsets use packed `host_*_UFF`. Gates: `test_uff_oute_parity.py`,
   `test_uff_first_call_distinct_poses.py` [ `--per-replica` ].
0b. **C++ OpenCL MMFFsp3** — `getMMFFf4PN` wired (`setup_getMMFFf4PN`); water bonded parity PASS.
   **Still open:** combined objective + nontrivial π force parity vs pyOpenCL.
0c. ~~**UFF GPU FIRE / MMFF±PN / UFF+PN scale relax**~~ — **DONE 2026-12-09** (fire movies YES).
0d. ~~**UFF PN-off (legacy LJ) blow-up**~~ — corrected in the 2026-02-21 GPU checkpoint for the
   xylitol regression by fixing launch coverage, padded lanes, exclusion/image logic, and force accumulation;
   the legacy off-baseline now completes the small GPU regression with finite forces. Continue to treat it as a
   legacy diagnostic baseline, not the production PN model.

1. ~~Ksp never assigned to epair slots~~ — FIXED in python PN builder (D1, 2026-12-03).
2. ~~Baseline HCOOH planar twist~~ — FIXED (2026-12-03): cause was Kpp aligning the hydroxyl O
   pseudo-pi (held at Asp=−37.7°) with the carbonyl pi; conjugation rule now sets piC0=0 for npi=0
   atoms next to a pi-system. HCOOH stays planar. C++ parity pending.
3. **Intramolecular epair forces small but nonzero** — HCOOH hydroxyl H moves 0.036 Å / dihedral
   2.2°; within budget → D3 exclusions unchanged; other monomers unqualified.
4. ~~**C++↔python builder parity**~~ — PASS for the typed regression set (`test_topology_typed.py`, 10/10).
   Typed XYZ table `npi` is authoritative; untyped input still uses topology inference.
5. ~~**Planar-N epair (#30)**~~ — resolved by design decision: planar conjugated amide/peptide/pyrrole-like N
   (`nb_real=3`, `npi>0`) has **no localized epair** because the lone pair is delocalized in the pi system.
6. **Nucleobase RESP / ScanTypeMap** — CG/AT use connectivity types + heuristic charges; not
   science gates until Paolo tables land.
7. Full 198-pair scan matrix run, per-channel/force parity; re-bench real CG/AT DOF.
8. Optional: `fire_movies/jmol/*_elem.xyz` for JSmol (MolViewer already understands Paolo+`X`).

## Questions batched for Paolo (in generalization_plan.md)

planar-N face/symmetry, missing typed HF input, H1–H8 export correspondence confirmation.
