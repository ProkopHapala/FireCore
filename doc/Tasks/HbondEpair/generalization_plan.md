---
type: DesignPlan
title: Generalization plan — any-molecule epair setup and multi-system scan validation
description: How to take the water-validated H-bond epair production model to arbitrary molecules/pairs — typing-driven activation semantics, machine-readable parameter bundle, generic driver, and the wb97m-split pair-matrix acceptance campaign
tags: [FitREQ_PN, epair, generalization, plan, scan-validation]
timestamp: 2026-12-02
status: design-approved-in-discussion, implementation-pending
---

# Generalization plan — any-molecule setup and pair-matrix validation

Preceded by: [production_completion_plan.md](production_completion_plan.md) (S1–S4/S6, water milestone),
postmortem in [../../DevNotes/Hbond_epair_validation_report.md](../../DevNotes/Hbond_epair_validation_report.md),
reviewer blockers in [../../DevNotes/Hbond_epair_production_QC.md](../../DevNotes/Hbond_epair_production_QC.md)
(items this plan absorbs are marked [QC]).

## Core semantics — typing-driven activation (user directive, this is the design axiom)

**Whether an atom participates in H-bond corrections is decided entirely by its TYPE, as assigned
in the input .xyz — never by global configuration, element, or molecule identity.**

1. Paolo's typed .xyz files already encode participation: H-bonding-active atoms carry fitted
   types (`O1`, `H7`, `N6`, ...); everything else carries generic types (`C_1`, `C_2`, `C_R`, `H_`, ...).
2. Generic types are **correction-inactive by design, not by omission**: carbons are definitely
   not zero-valued participants — they simply do not participate in hydrogen bonds, so they need
   no correction and use default parameters. A missing type in the correction table is therefore
   NOT an error and NOT a zero — it is the normal state of most atoms. This resolves the reviewer's
   "omission≠zero" concern at the semantics level: the type system itself is the activation record.
3. Normal C–H hydrogens are default **capping atoms without sigma holes**. Only when the input
   explicitly types a hydrogen as a fitted donor type (e.g. `H7` on an `N`/`O` host) does it become
   a node with a sigma-hole epair. `capping_atoms=set()` force-node-all is a water-fixture artifact;
   production generality means caps stay caps unless typed active.
4. Parameters live in a **machine-readable datafile** (part of the force-field tables, versioned
   in the repo) with defaults in code — never scraped from `Paolos_email.md` at runtime. The email
   table is provenance input to a one-time conversion, not a runtime dependency.

### Consequence for the loader

The current `apply_paolo_sr_params` raises `KeyError` on any type missing from the email table —
correct for water validation, wrong for production. New semantics: injection iterates over atoms,
looks up the type in the correction table, applies parameters if present, **silently leaves
defaults if absent**. Loud failure only for malformed table entries or type–epair inconsistencies
(e.g. a type declared H-bond-active but missing its epair parameters).

## Work breakdown

### G1 — Machine-readable parameter bundle [foundation, everything depends on it]

- **G1.1** Convert Paolo's fitted values into a versioned datafile. Preferred home: extend the
  type-table ecosystem rather than invent a parallel file — candidate: a dedicated
  `EpairTypes.dat` (or columns in Paolo's `AtomTypes.dat`, which already carries the `Hb` column
  for real types) covering: per real fitted type `H_SR` (= Hb, one parameter two roles: epair-SR
  mixing weight + H2 amplitude); per epair type `R_SR`, `H_SR`; plus the global fit configuration
  (`sr_model=3, SRcut=4.0, Lepairs=1.2, kMorse=1.6`) as a header/comment block so the bundle is
  self-describing. [QC: "versioned machine-readable bundle shared by production and oracle adapters"]
- **G1.2** Loader with strict validation BEFORE any mutation: exact counts, finite values, no
  duplicate keys, positive SR3 radii, signed amplitudes present where required, type references
  resolvable. Fail loudly with the offending record. [QC blocker 2]
- **G1.3** Code defaults: zero correction (inactive) for any type not in the table — matching the
  typing-driven semantics, so an unlisted type is valid-by-default rather than error-by-default.
- **G1.4** Remove the runtime email scrape from `paolo_sr.py`; keep the email only as provenance
  documentation. Record bundle hash/revision in validation outputs.
- Gate: bundle loads; water+ammonia reproduce current validated numbers exactly (regression).

### G2 — Generic molecule/system builder path

- **G2.1** Type-aware capping: replace the all-or-nothing `capping_atoms` control with
  typing-driven node/cap assignment — fitted H-donor types become nodes (sigma holes inserted);
  generic `H_` stays a cap. Verify neighbor-slot capacity on hosts with mixed active/inactive
  hydrogens (e.g. `HCONH2` — donor H active, carbonyl-side H inactive). [reviewer: binding implicit]
- **G2.2** Epair insertion per type table for ALL fitted types present (lone pairs on O/N hosts
  per `nepair`, sigma holes on donor H) — machinery exists; verify geometry constructors for N-type
  hosts (pyramidal vs planar lone-pair placement — check how reference reconstructs N lone pairs
  before assuming the O-water geometry generalizes; HF and sp-types as edge cases).
- **G2.3** Injection with the new semantics (G1.3): silent defaults, loud inconsistency errors.
- **G2.4** Generic driver script `run_epair_system.py`: load one or more typed xyz files, assemble
  (composition/positions from input or simple placement), build, inject, relax, report.
  No hardcoded donor/acceptor indices, no water assumptions.
- Gate: all ten supplied `mol_xyzs/*.xyz` build+inject+evaluate without error; spot-check
  dummy geometry visually on 2–3 species (xyz dump).

### G3 — Intramolecular epair policy for larger molecules [physics, must precede scan matrix]

For water everything intramolecular was ≤1-3 (excluded) or explicitly accepted small. For
C4H3NO2, C5H5N, HCONH2, HCOOH etc., epairs have intramolecular 1-4+ neighbors inside SRcut —
interactions the fitting oracle never sees (cross-fragment only). Options:
  (a) exclude ALL intramolecular epair interactions (molecule-ID based exclusion) — closest to fit;
  (b) keep 1-2/1-3 exclusion only (current) — production-side addition, unvalidated;
  (c) user/Paolo decision after measuring both on the scan matrix.
- **G3.1** Implement molecule-ID-aware exclusion extension (atoms carry fragment/molecule IDs;
  epair pairs within one molecule excluded beyond the bonded exclusions already present).
  Toggle-able, default per user decision.
- **G3.2** Measure the effect: compare (a) vs (b) intramolecular energies on several monomers at
  their scan geometries — quantify before deciding. Document in the validation report.
- Gate: explicit user decision recorded; implementation matches it.

### G4 — Generalized scan acceptance harness

- **G4.1** Generalize `eval_scan_H2O.py` → `eval_scan_pairs.py`: parse ANY `wb97m-split/*.xyz`
  pair file (donor/acceptor species + site variants A1/D1/A2 encoded in the filename), build both
  monomers from their typed xyz frames (the scan file itself carries typed+charged frames — types
  per atom in every frame, so monomer identity comes from the data, not hardcoding), evaluate the
  rigid scan with exact frame translation, compare against the `Etot` column.
- **G4.2** Generalize the fitref oracle the same way (`eval_scan_fitref.py` — it already loads
  arbitrary pair files through Paolo's sample loader; align frame handling).
- **G4.3** Predeclared acceptance gates [QC]: port residual (production vs fitref) tolerance
  ~0.02 meV RMS; fit-quality residual (fitref vs wb97m) reported separately with no fixed
  tolerance (model error, tracked per pair). FAIL loudly on any NaN, gate violation, or frame
  inconsistency — no "finite RMS passes" loophole.
- **G4.4** Batch driver: run the matrix — prioritization order:
  1. single-active-type pairs with full coverage and simple geometry: H2O, NH3, HF, HCN, CH2O homo/hetero pairs
  2. mixed active/inactive typing: HCONH2, HCOOH, CH2NH pairs (tests G2.1)
  3. large acceptors with intramolecular epair contacts: C4H3NO2, C4H5N, C5H5N pairs (tests G3)
  4. full 199-pair sweep as the final matrix (y and z orientations)
- **G4.5** Output: per-pair summary table (CSV) + plot grid; aggregate report committed as
  documentation (data files gitignored per policy).
- Gate: matrix report exists; port residual at or below water level for all pairs, or specific
  failures documented with per-pair evidence.

### G5 — Relaxation validation beyond water [after G4]

- Multi-molecule relaxation through the generic driver: hetero-dimers (e.g. H2O–HCONH2),
  verify binding energies/geometries against literature or scan minima as first approximation.
- Trimer/small-cluster sanity: no catastrophic overbinding, net force/torque sanity.
- Gate: user reviews structures visually (xyz movies).

## Explicitly out of scope here (lives in the QC-response plan)

Optimizer/dispatch correctness, C++ host alignment, energy/force reporting fixes, PBC topology,
performance. Generalization validation uses the explicit PN evaluation path already validated on
water; production-rollout readiness is the other plan's concern.

## Open questions for Paolo (batch into one email)

1. Confirm missing-type semantics matches our reading: generic types correction-inactive (his
   answer to "are carbons zero or unfitted" — user already answered but Paolo confirms the fit).
2. N-type lone-pair geometry: planar vs pyramidal reconstruction, and how many epairs per N type.
3. H1–H8 typing assignment confirmation (still provisional since the water milestone).
4. Intramolecular epair policy — was anything intramolecular ever in the fit training set?
5. Machine-readable parameter export (ask him for the canonical table so G1.1 transcribes
   authoritative data rather than email text).
