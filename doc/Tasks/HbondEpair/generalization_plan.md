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

**The explicit force-field type in a production XYZ determines eligibility for H-bond
corrections.** The selected model, pair rules, and exclusions then determine the contribution.

1. Paolo's typed .xyz files already encode participation: H-bonding-active atoms carry fitted
   types (`O1`, `H7`, `N6`, ...); everything else carries generic types (`C_1`, `C_2`, `C_R`, `H_`, ...).
2. Recognized generic types such as `C_1`, `C_2`, `C_R` and `H_` are **correction-inactive
   by design** for this bundle. They retain their typed base parameters and input RESP charges.
   Record eligibility in the bundle or paired type table so an absent fitted record for a
   declared active type and an unknown XYZ type both fail loudly. Pack inactive real atoms with
   exactly zero H2 and SR weights. Site creation and real-atom correction eligibility are
   separate properties of a type.
3. Normal C–H hydrogens are default **capping atoms without sigma holes**. Only when the input
   explicitly types a hydrogen as a fitted donor type (e.g. `H7` on an `N`/`O` host) does it become
   a node with a sigma-hole epair. `capping_atoms=set()` force-node-all is a water-fixture artifact;
   production generality means caps stay caps unless typed active.
4. Parameters live in a **machine-readable datafile** in the versioned force-field tables.
   Convenience defaults select the bundle. The bundle supplies the physics values to both hosts
   and the reference adapter. Keep the email as provenance for the one-time conversion.

### Consequence for the loader

The current `apply_paolo_sr_params` raises `KeyError` for any type missing from the email table.
Resolve all input labels and site references before allocating or modifying the PN state. Pack
complete correction records, including the zero lanes of known inactive types, so reinitialization
cannot retain values from a previous fit. Validate active types' required coefficients and each
site actually declared by the type.

## Work breakdown

### G1 — Machine-readable parameter bundle [foundation, everything depends on it]

- **G1.1** Convert Paolo's fitted values into a versioned datafile. Preferred home: extend the
  type-table ecosystem rather than invent a parallel file — candidate: a dedicated
  `EpairTypes.dat` (or columns in Paolo's `AtomTypes.dat`, which already carries the `Hb` column
  for real types) covering: per real fitted type `H_SR` (= Hb, one parameter two roles: epair-SR
  mixing weight + H2 amplitude); per epair type `R_SR`, `H_SR`; plus the global fit configuration
  (Morse, point Coulomb `Rdamp=0.0`, `kMorse=1.6`, H2, `sr_model=3`, `SRcut=4.0`,
  `Lepairs=1.2`, channel scales and units) as parsed metadata. Keep the fitted rigid-site geometry
  and production-only spring settings identifiable. [QC: "versioned machine-readable bundle shared by production and oracle adapters"]
- **G1.2** Loader with strict validation BEFORE any mutation: exact counts, finite values, no
  duplicate keys, positive SR3 radii, signed amplitudes present where required, type references
  resolvable. Fail loudly with the offending record. [QC blocker 2]
- **G1.3** Resolve known inactive types explicitly. Build the production records directly from
  this bundle so synthetic-table coverage cannot block a valid fitted type. Validate the full
  resolved type table used for base REQ, site and bonded parameters. Preserve RESP charges and
  the stored square-root well-depth convention through permutation.
- **G1.4** Remove the runtime email scrape from `paolo_sr.py`; keep the email only as provenance
  documentation. Record bundle hash/revision in validation outputs.
- Gate: water reproduces the validated inputs and scan within the established gate. Water and
  ammonia reproduce the existing host-side typed records, charge packing and site counts.
  Malformed input, an unknown XYZ type, and an active type with a missing coefficient fail
  before state changes.

### G2 — Generic molecule/system builder path

- **G2.1** Type-aware capping: replace the all-or-nothing `capping_atoms` control with
  typing-driven node/cap assignment — fitted H-donor types become nodes (sigma holes inserted);
  generic `H_` stays a cap. Verify neighbor-slot capacity on hosts with mixed active/inactive
  hydrogens (e.g. `HCONH2` — donor H active, carbonyl-side H inactive). [reviewer: binding implicit]
- **G2.2** Epair insertion per type table for ALL fitted types present (lone pairs on O/N hosts
  per `nepair`, sigma holes on donor H) — machinery exists; verify geometry constructors for N-type
  hosts (pyramidal vs planar lone-pair placement — check how reference reconstructs N lone pairs
  before assuming the O-water geometry generalizes; HF and sp-types as edge cases).
- **G2.3** Apply the G1.3 records by stable input identity. Verify node/cap/dummy permutation
  and inverse maps, reciprocal bonds, explicit donor host, site count and direction, and
  zero dummy charge. Use supplied monomer connectivity or perceive bonds once per isolated
  monomer, before placement. Preserve typed atom identity separately from element labels.
- **G2.4** Generic driver script `run_epair_system.py`: load one or more typed xyz files, assemble
  (composition/positions from input or simple placement), build, inject, relax, report.
  Keep the CLI thin and reuse its setup code for G4. Enable relaxation through R1/R2 and R5
  qualification. Use explicit fragment membership and preserve the original atom order for output.
- Gate: all ten supplied `mol_xyzs/*.xyz` build+inject+evaluate without error; spot-check
  dummy geometry visually on 2–3 species (xyz dump). Include automated geometry and packing
  checks for planar and pyramidal sites where present, and verify generic C–H remains a cap.

### G3 — Characterize the approved intramolecular epair policy on larger molecules

[D3 in the master contract](task_master.md) already allows intramolecular
SR beyond reciprocal 1–2 and 1–3 exclusions. The FitREQH intermolecular oracle measures
cross-fragment interactions. Larger molecules such as C4H3NO2, C5H5N, HCONH2 and HCOOH
can have 1–4+ mixed contacts inside SRcut, so quantify the extra production terms.
- **G3.1** Compare cross-fragment parity at frozen coordinates, including the same dummy
  positions. Enumerate cross-fragment terms in the validation oracle. If measuring the
  production interaction by subtraction, use identical per-site coordinates, effective parameters
  and intramonomer exclusions in the dimer and isolated calls. Match sites by identity and
  check cancellation with a high-precision pair sum. Apply the same decomposition to forces.
- **G3.2** Measure intramolecular SR and H2 energies and forces separately on several isolated
  monomers, including distorted conformers. For a strong SR contact, quantify its effect on
  assembly minima and rankings. If the contact needs protection, propose a reciprocal setup-time
  exclusion with evidence. A blanket same-molecule exclusion is a separate physics change
  requiring approval. Keep fragment bookkeeping in the harness and existing exclusion rows in the kernel.
- Gate: demonstrate a known excluded 1–3 pair and an included 1–4 pair. Document the magnitude
  and effect of the latter before G5. Rigid cross-fragment parity can proceed in parallel.

### G4 — Generalized scan acceptance harness

- **G4.1** Generalize `eval_scan_H2O.py` → `eval_scan_pairs.py` for validated `wb97m-split`
  scan files. Use the filename for species and site variant and each frame's `n0` for the
  fragment boundary. Scan labels are reference labels (water uses `O_3/H_O`), so map each
  fragment atom to a fitted XYZ identity using verified monomer order or an explicit mapping
  with topology, element, charge and geometry checks. Preserve the reference frame's
  coordinates and establish the charge source for each comparison. Reject incomplete or
  ambiguous mappings rather than globally renaming generic types. Reuse a translation only
  within a group where rigidity and that translation have been verified. Reconstruct the
  sites at the supplied geometry when orientation or internal coordinates change.
- **G4.2** Generalize `eval_scan_fitref.py` through Paolo's sample loader. Drive both evaluators
  from the same input bundle and verified geometry/charge conventions. Align by file, slice
  and frame identity, detect duplicates, and store the effective inputs after initialization.
  Verify reference SR and H2 channel labels with channel-isolation probes before making
  per-term comparisons.
- **G4.3** Carry over R0.2 for water (0.02 meV RMS, `x0 < 5 Å`, same 20 Å reference).
  Predeclare portable float32 tolerances for the larger/repulsive fixtures using an independent
  double-precision pair sum, with absolute and scale-dependent bounds and per-frame maximum
  errors. Record the energy reference for each slice. Report DFT fit residuals separately and
  label held-out data when known. Nonfinite results, gate failures and frame inconsistencies
  give a nonzero exit.
- **G4.4** Batch driver: run the matrix — prioritization order:
  1. simple geometries: H2O and NH3 first, followed by HF, HCN and CH2O where fitted inputs and
     mapping are verified. HF needs its own input provenance because it is absent from the ten supplied XYZs.
  2. mixed active/inactive typing: HCONH2, HCOOH, CH2NH pairs (tests G2.1)
  3. large acceptors with intramolecular epair contacts: C4H3NO2, C4H5N, C5H5N pairs (tests G3)
  4. full revision-pinned manifest of orientation files and slices. The audited checkout has
     198 pair/site names and 396 y/z scan files, plus one generated epair XYZ to exclude.
- **G4.5** Output: per-pair summary table (CSV) + plot grid; aggregate report committed as
  documentation (data files gitignored per policy).
- Gate: every required manifest entry passes its declared port checks. Report unavailable
  data and failed entries explicitly, with provenance and a reproducer. The exploratory run
  can continue through the matrix and still return a failing aggregate status.

### G5 — Relaxation validation beyond water [after G3/G4 and R1/R2/R5]

- Multi-molecule relaxation through the generic driver: hetero-dimers (e.g. H2O–HCONH2),
  verify binding energies/geometries against literature or scan minima as first approximation.
- Trimer/small-cluster sanity: no catastrophic overbinding, net force/torque sanity.
- Gate: full objective and projected force pass the optimizer convergence criteria on the
  final coordinates. Report relaxed binding energies against consistent monomer references,
  structure and ranking stability under a step-size/threshold sweep, and force/torque for
  isolated unrestrained cases. Review XYZ movies alongside numerical results.

## Explicitly out of scope here (lives in the QC-response plan)

Optimizer/dispatch correctness, C++ host alignment, energy/force reporting fixes, PBC topology,
performance. Frozen scans can use the explicit PN evaluation path already validated on water
with R0/R4 input and scan checks. G5 uses the qualified production PN optimizer.

## Open questions for Paolo (batch into one email)

1. Confirm missing-type semantics matches our reading: generic types correction-inactive (his
   answer to "are carbons zero or unfitted" — user already answered but Paolo confirms the fit).
2. N-type lone-pair geometry: planar vs pyramidal reconstruction, and how many epairs per N type.
3. H1–H8 typing assignment confirmation (still provisional since the water milestone).
4. Intramolecular epair policy — was anything intramolecular ever in the fit training set?
5. Machine-readable parameter export (ask him for the canonical table so G1.1 transcribes
   authoritative data rather than email text).
