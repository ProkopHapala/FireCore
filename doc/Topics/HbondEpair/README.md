# H-bond epair / PN — topic guides

Directional hydrogen-bond correction (lone-pair + sigma-hole dummies, SR3+H2) riding on
classical bonded models (MMFFsp3 or UFF). Independent of bonded choice — same nonbond path.

## Start here

| document | role |
|---|---|
| **[UserGuide_PN_MMFF_UFF.md](UserGuide_PN_MMFF_UFF.md)** | **How to run** UFF and MMFFsp3 ± PN on CPU and GPU, with/without PBC |
| [../../topical_audit/hbond_epair_correction.md](../../topical_audit/hbond_epair_correction.md) | Topical audit — implementations, parity, open issues |
| **[../../Tasks/HbondEpair/deferred_scientific_questions.md](../../Tasks/HbondEpair/deferred_scientific_questions.md)** | **OPEN science questions** — ice density, xylitol RESP, fp32 floor, dummy strain (do not lose track) |
| [../../Tasks/HbondEpair/review_response_plan_2026-12-20.md](../../Tasks/HbondEpair/review_response_plan_2026-12-20.md) | External review rounds 1–4 — implementation campaign CLOSED, production-ready |
| [../../Tasks/HbondEpair/design_axioms_and_architecture.md](../../Tasks/HbondEpair/design_axioms_and_architecture.md) | Binding design axioms |
| [../../Tasks/HbondEpair/done/scale_campaign_2026-12-04.md](../../Tasks/HbondEpair/done/scale_campaign_2026-12-04.md) | #48 scale systems, benches, movies, CG/AT break scan |
| [../../Tasks/HbondEpair/done/gpu_relax_fire_campaign_2026-12-09.md](../../Tasks/HbondEpair/done/gpu_relax_fire_campaign_2026-12-09.md) | GPU FIRE / Flim / e2e — test validity for UFF+MMFF ± PN |
| [../../../tests/tMMFF/epair/README.md](../../../tests/tMMFF/epair/README.md) | Harness index — scripts to run from `tests/tMMFF/epair/` |

## Related

- Validation postmortem: [../../DevNotes/Hbond_epair_validation_report.md](../../DevNotes/Hbond_epair_validation_report.md)
- Parent NB topic: [../../topical_audit/nonbonding_forcefields.md](../../topical_audit/nonbonding_forcefields.md)
- Bonded parents: [../../topical_audit/intramolecular_forcefields.md](../../topical_audit/intramolecular_forcefields.md)
