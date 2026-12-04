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
| Bonded evaluation incl. epairs | `cl/relax_multi.cl::evalMMFFf4` | active | epair slots currently WITHOUT Ksp/Kpp — see open issue 1 |
| **Topology construction (epair sites) — reference** | `pyBall/OCL/MMFF.py::toMMFFsp3_loc_PN` | active, oracle-validated | local pi-frame lone pairs, typed sigma holes, pi propagation, D1 epair Ksp, conjugation rule |
| C++ builder + PN export | `cpp/common/molecular/MMFFBuilder.h::autoConfEPi/addEpairsByPi/addSigmaHole/toMMFFsp3_loc_PN` | active, parity unverified for typed bundle | evaluator container + PN metadata in `MMFFsp3_loc.h`; parity test `test_topology_typed.py` (D5) |
| Python driver/orchestration | `pyBall/OCL/MolecularDynamics.py` (`init_PN`/`run_step_PN`) | active | test orchestration; production C++ driver pending (D6) |
| Production C++ multi-driver | `cpp/libs_OCL/MMFFmulti_lib.cpp`, `MolWorld_sp3_multi.h` | partial | PN kernels integrated; full epair-aware relaxation unfinished |
| Parameter bundle | `tests/tMMFF/epair/Paolos_Data/` | active | `EpairTypes.dat`, `AtomTypes.dat`, `mol_xyzs/` (atom-code key), `ScanTypeMap.dat` (frozen) |
| Validation harness | `tests/tMMFF/epair/` | active | scan matrix, oracle parity, PBC smoke, scale movies, CG/AT break scan, benches |
| Scale geometries | `tests/tMMFF/epair/Paolos_Data/mol_xyzs_scale/` | active | diacid n=2..16, xylitol_paolo, real CG/AT XYZ + jmol elem |
| UFF+PN CPU/GPU | `test_pn_eval_contract.py`, `test_uff_pn_gpu_smoke.py`, `test_uff_pbc_excl.py` | active | axiom 1: same PN nonbond; D7 smokes PASS |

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

## Open issues (priority order — details in the design document)

0. ~~**C++ OpenCL UFF energy / residency**~~ — **FIXED 2026-12-04** (see scale_campaign §6 discovery trail):
   bond half at write; assemble adds `.w`; host `sum(fapos.w)`; `upload*` sets residency;
   per-replica offsets use packed `host_*_UFF`. Gates: `test_uff_oute_parity.py`,
   `test_uff_first_call_distinct_poses.py` [ `--per-replica` ].
0b. **C++ OpenCL MMFFsp3** — `getMMFFf4PN` wired (`setup_getMMFFf4PN`); water bonded parity PASS.
   **Still open:** combined objective + nontrivial π force parity vs pyOpenCL.

1. ~~Ksp never assigned to epair slots~~ — FIXED in python PN builder (D1, 2026-12-03).
2. ~~Baseline HCOOH planar twist~~ — FIXED (2026-12-03): cause was Kpp aligning the hydroxyl O
   pseudo-pi (held at Asp=−37.7°) with the carbonyl pi; conjugation rule now sets piC0=0 for npi=0
   atoms next to a pi-system. HCOOH stays planar. C++ parity pending.
3. **Intramolecular epair forces small but nonzero** — HCOOH hydroxyl H moves 0.036 Å / dihedral
   2.2°; within budget → D3 exclusions unchanged; other monomers unqualified.
4. **C++↔python builder parity** — C++ `MMFFBuilder.h` DOES construct epairs and has a PN export;
   it must match the oracle-validated python PN topology (typed sigma holes, conjugation rule,
   Ksp_Scale=3 divergence). Test `test_topology_typed.py` in progress.
5. **Planar-N epair (#30)** — perpendicular epair on amide/pyrrole N; parked until Paolo talk.
6. **Nucleobase RESP / ScanTypeMap** — CG/AT use connectivity types + heuristic charges; not
   science gates until Paolo tables land.
7. Full 198-pair scan matrix run, per-channel/force parity; re-bench real CG/AT DOF.

## Questions batched for Paolo (in generalization_plan.md)

planar-N face/symmetry, missing typed HF input, H1–H8 export correspondence confirmation.
