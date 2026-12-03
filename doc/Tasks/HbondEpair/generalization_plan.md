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

See the [converged HCOOH results](#converged-hcooh-results) and the [remaining frozen-map follow-ups](#required-follow-ups-after-reviewing-319d74e8).

**READ FIRST (2026-12-03)**: [design_axioms_and_architecture.md](design_axioms_and_architecture.md) —
binding design axioms (bonded/nonbonded independence, conjugation rule, verbatim typing, epair pi-coupling
mandate), architecture inventory (what exists where, incl. the python-builder duplication debt), and the
prioritized mandatory-fix list D1–D7. Current top priorities from it:
1. **D1**: Ksp/Kpp never assigned to epair slots — lone pairs azimuthally free (measured). MUST FIX.
2. **D3/D4**: hydroxyl npi=0 contradicts the conjugation rule for carboxylic -OH (forcefield-author
   decision needed) + baseline HCOOH planar twist (−41.7°) isolation.
3. **D5/D6**: epair construction is python-only — port to C++ builder; production C++ driver after validation.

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

## Implementation status (session wrap-up, before the independent review below)

- **G1 DONE** — `tests/tMMFF/epair/Paolos_Data/EpairTypes.dat` versioned bundle (19 fitted types,
  values verified exact against `Paolos_email_2.md` — provenance re-checked post-implementation);
  `paolo_sr.py` rewritten: `load_epair_bundle()` + strict loader (exact counts, finite values,
  no duplicates, positive radii, KeyError on unknown/missing-coefficient types, exact-zero lanes
  for correction-inactive generic types C_1/C_2/C_R/H_); email scrape removed. Gate passed:
  water scan regression exact (0.0077 meV RMS vs oracle), relaxation endpoint exact (+0.084302 eV).
- **G2 DONE** — `epair_system.py` (`load_fragment`, `build_system`, `inject_bundle`),
  `test_build_monomers.py` **10/10 PASS** (all Paolo monomers build, inject, sites at exactly
  Lepair=1.2, chemically correct lone-pair geometry), `run_epair_system.py` generic driver.
  `MMFF.py` fixes: epair directions normalized before placement (reference `addAndReorderEpairs`
  parity — `_getSomeOrtho` returned non-unit vectors), typing-driven donor-H capping exemption
  (opt-in flag `epair_typed_donor_nodes`, zero legacy impact). CAVEAT documented: planar-N (N7)
  lone pairs are constructed perpendicular (pi-type, chemically correct) but the per-node angular
  equilibrium (~120° sp2) pulls them toward the plane — restraint-vs-construction conflict;
  rigid scans unaffected (epairs frozen at construction = fit geometry), relaxation of such
  species questionable pending Paolo's answer on N lone-pair geometry.
- **G4.1/G4.4 partial DONE** — `epair_scan.py` generalized harness: automatic species identity via
  **charge fingerprints** (scan frames carry reference labels; mapping to Paolo types derived
  automatically, verified correct on 8 species: carbonyl O→O3/O4, amide N→N7, acid H→H8, nitrile
  N→N2, pyridine N→N3, sp-H→H2, carbonyl-H correctly inactive). `eval_scan_pairs.py` per-pair
  driver, `eval_scan_matrix.py` batch driver (consolidated CSV to `out_scan/matrix_summary_*.csv`),
  `eval_scan_angular.py` angular-slice sweep. z00-scan results so far (model min vs wb97m min,
  eV @ A): H2O-H2O −0.1914/−0.1927 @2.00/2.00 (regression exact); H2O-NH3 −0.0955/−0.0978;
  NH3-NH3 −0.1161/−0.1345; H2O-HCN −0.2547/−0.2626 @2.00/2.00; HCN-H2O −0.1439/−0.1470
  (RMS 6.9 meV — best pair); C5H5N-H2O −0.2442/−0.2338 @2.05/2.05 (large acceptor works);
  H2O-HCONH2 −0.2216/−0.2178; HCONH2-H2O −0.1068/−0.1438 (37 meV underbind — open);
  H2O-HCOOH −0.3618/−0.3519; NH3-HCOOH −0.4994/−0.4686; **HCOOH-HCOOH −0.3852/−0.5601 — major
  outlier (175 meV underbind), possibly cyclic double-H-bond geometry; needs fitref-oracle
  separation (G4.2) and/or Paolo question**. Water angular sweep (19 slices): perfect ±angle
  symmetry for this water fixture, minimum positions reported within 0.05–0.15 Å of DFT,
  and weaker absolute binding at perpendicular approach (y±90: −0.0999 vs −0.1355).
  Relative to the near-linear minimum, these values imply a larger angular loss of binding
  in the model. Separate the port residual from the fit residual before interpreting it. Plots:
  `tests/tMMFF/epair/out_scan/angular_*.png` (regenerable).
- **NOT DONE**: G4.2 fitref-oracle generalization (water-hardcoded in eval_scan_fitref.py —
  injection table keyed by reference labels, needs mapping-driven injection); G4.3 float64
  oracle tolerances; G3 intramolecular characterization; G5 relaxation validation beyond water
  (blocked partly by planar-N conflict); full 198-pair matrix run.

## Post-review implementation (2026-12-03, second session)

**The carbonyl local-frame fix is implemented and validated** (commit after `abf3a1ed`):
- `toMMFFsp3_loc_PN` restructured: configuration geometry pass → iterative pi-direction
  propagation (reference `setPiLoop`/`setPiByNeigh` — seeds nb≥2 npi>0 hosts, terminal nb==1
  pi atoms inherit) → epair jobs with `makeConfGeomPi` local-frame rule for nb==1 npi==1 hosts.
  pipos vector tail for these hosts now carries the propagated pi_dir (was arbitrary ortho).
- **Anomalies closed**: HCOOH–HCOOH scan minimum −0.3852 → **−0.5761 eV** (reviewer CPU prototype
  −0.576125 — GPU matches to 4 digits; wb97m −0.5601; pair RMS 195→31 meV). HCONH2–H2O −0.1068 →
  **−0.1457 eV** (prototype −0.145730; wb97m −0.1438; RMS 3.1 meV — best pair of the matrix).
- Water/NH3/HCN/C5H5N bit-identical (nb≥2 hosts unaffected — correct blast radius).
- **Angular validation of the fix** (HCONH2–H2O 19-slice sweep): minimum depth tracks DFT at all
  orientations — z00 −0.1457/−0.1438, perpendicular ±90 −0.0975/−0.0984 nearly exact, correct
  ±asymmetry for the asymmetric acceptor; mid-angle (20–60°) underbinding 7–12 meV remains as
  candidate fit-level residual. Angular loss profile matches DFT (48 vs 46 meV). Plot:
  `tests/tMMFF/epair/out_scan/angular_HCONH2-A1_H2O-D1-y.png`.
- Review hardening landed: `test_build_monomers` now **asserts** carbonyl 120° angles and rotation
  covariance of every site under random input rotation (the test that would have caught the bug);
  loader rejects non-integer sr_model exactly; `build_system` loads the bundle before topology
  construction and passes bundle Lepairs explicitly; `epair_node_exemption` save/restored;
  scan harness validates full frames (acceptor exactly fixed, donor rigidly translating, constant
  labels/charges/n0, finite coordinates — enforced per frame); matrix driver exits nonzero on any
  pair failure; per-pair curve files carry the slice tag.
- **Post-fix pair matrix additions** (z00): CH2O–H2O −0.1268/−0.1270 eV — **RMS 2.0 meV, best pair
  of the entire matrix** (pure carbonyl-acceptor test); NH3–HCONH2 −0.2923/−0.2919 nearly exact;
  H2O–HCONH2 −0.2206/−0.2178. H2O–CH2O correctly fails loud (no such scan file — formaldehyde
  has no donor H; matrix exits nonzero as designed).
- **Remaining review items**: GPU context reuse across pairs (performance only, not correctness);
  reference per-channel/force decomposition in the oracle test (curve parity at 0.001 meV already
  constrains the total; channel-level would aid debugging if a failure appears); G5 role-specific
  bonded restraints (detailed guidance in the review below).

## USER DIRECTIVES (2026-12-03) — binding decisions, do not lose

**D-G3 (intramolecular epair policy)**: user confirms fitting computes only cross-fragment
interactions; the general forcefield does not distinguish fragments — exclusions 1-2/1-3,
1-4 ARE computed. Constant energy offsets do not matter (compare energy DIFFERENCES in parity,
never absolute). **The real problem is FORCES**: strong intramolecular epair/H2 interactions
with steep gradients can bend molecular geometry. Canonical worst case: HCOOH — carbonyl =O-e
lone pairs sit close to the H-O hydrogen intramolecularly with opposite H-bond pseudocharges
(strong e···H attraction), resisted only by angular stiffness of C=O-e, C-O-H, O-C=O.
**MANDATORY TEST (user: "extremely important, NOTE IT BEFORE WE FORGET")**: relax monomer
geometry WITH and WITHOUT the intramolecular H-bond/SR effect (zeroing the H-bond correction
amplitude / epair SR lanes — for a monomer this is exactly the intramolecular ablation),
measure how much the geometry bends for REALISTIC angular stiffness, and **plot the relaxed
geometries directly, with and without**. If distortion is too strong for realistic stiffness,
add the offending pairs to exclusions — but SELECTIVELY (only the H-bond-critical pairs,
NOT a blanket all-1-4 exclusion).

**D-N (planar conjugated nitrogen)**: user inclination — the perpendicular epair on planar
conjugated N (amide HCONH2, pyrrole C4H5N/C4H3NO2) should probably be REMOVED (lone pair is
delocalized in the pi-system, not a localized acceptor). BUT uncertain how Paolo fitted it —
keep OPEN for discussion with Paolo — **the symmetry breaking (single-face epair) is the core
problem to raise with him**. Pyridine N (in-plane sp2 lone pair) and aliphatic pyramidal N
are fine — solve those first.

**D-misc answers (user, 2026-12-03)**:
- Torsions: Paolo fitted ONLY H-bonds, nothing else. MMFF deliberately has no torsions —
  pi-pi alignment plays that role. NOT in scope for this campaign.
- HF/HCl/HBr: SHOULD have one epair or sigma hole each (linear s-H-F-e arrangement) —
  but low priority here.
- Water 104.5-vs-109.5 angular equilibrium split: tiny effect, explicitly not important.
- 12 meV relaxation gap: small error, worth noting, not a priority.
- **TYPE ASSIGNMENT MUST COME DIRECTLY FROM XYZ LABELS**: atom types are the first-column
  labels of the .xyz file and MUST be preserved as-is. Topology-based type assignment is a
  fallback for UNLABELED input only — never override explicit labels. (User is emphatic:
  the charge-fingerprint remapping machinery implemented in epair_scan is the wrong design
  wherever explicit labels exist.)

**D-types resolution (implemented in `319d74e8`)**: Paolo's fit scripts
(`01-set_inputs.sh`, `01-init_dofs.sh`) establish the group-specific inputs and selected labels.
Paolo's typed `mol_xyzs` establish the exported atom code. The scripts do not by themselves
establish which run produced the released coefficient table or which scans were held out.
Paolo fits PER SYSTEM-GROUP, keyed by scan-file reference labels (H_N, O_3...); the same reference
label legitimately yields different fitted values per species context (H_N->H1 ammonia, H6 formamide...);
the email's H1-H8/N1-N7/O1-O4 are the exported species-resolved "big set" production types, and the
mol_xyzs files ARE the authoritative atom-code key ("without the atom code, the parameters are useless").
Therefore species-context-dependent correspondence is real and unavoidable — but it must be explicit
frozen DATA, not runtime inference. Implemented:
- `Paolos_Data/ScanTypeMap.dat` — frozen, versioned per-species scan-label -> production-type table
  (36 entries, generated once by `gen_scan_type_map.py` with full charge/geometry evidence; any
  regeneration diff is a reviewable event)
- `epair_scan.load_species_mapping` rewired: frozen table is the AUTHORITATIVE typing source (missing
  entry = hard error); the charge/geometry matching is retained purely as fail-loud cross-validation
  that scan data and monomer xyz have not drifted
- Verified numerically transparent: oracle parity 4/4 PASS at <=0.001 meV (unchanged), scan curves
  bit-identical (HCONH2-H2O -0.1457 @2.05, RMS 3.10 meV).

**D-G3 preliminary evidence**: the HCOOH monomer intramolecular total (−0.999432 eV)
is close to the observed offset (−0.99945 eV per monomer). This total alone cannot
identify the individual channels. The distortion and O–H rotation probes are implemented.
Their displacement and force summaries require the corrections below before deciding
which contacts, if any, need exclusions.

## Review-completion implementation (2026-12-03, third session)

- **G4.2 starter oracle test implemented** — `fitref_oracle.py` + `fitref_eval_subprocess.py` +
  `test_oracle_scan_parity.py`. Reference evaluation runs subprocess-isolated (both repos ship
  a `pyBall` package). Injection is keyed by reference label and now takes fitted names
  from the frozen map. It rejects a shared reference label with different fitted types
  across fragments.
  Predeclared gates RMS≤0.5/max≤2.0 meV. **RESULT: all 4 starter pairs PASS at ≤0.001 meV**
  shifted-curve residual (H2O-H2O, HCOOH-HCOOH, HCONH2-H2O, CH2O-H2O). This verifies
  sampled total-energy differences through both end-to-end paths. Mixed-label,
  force and per-channel coverage remain open.
- **G3 evidence surfaced quantitatively**: absolute GPU-oracle offsets are perfectly constant
  within each pair (std 0.000 meV) but species-dependent: water +2.57, CH2O-H2O +1.29 meV vs
  HCOOH-HCOOH **−1998.9**, HCONH2-H2O **−1399.8 meV**. Constant under rigid translation ⇒
  a separation-independent difference in these rigid scans. FireCore includes intra-fragment
  nonbonded interactions under D3, while the fitting oracle evaluates intermolecular
  interactions. Use controlled ablations to attribute any offset or force to SR or H2.
  Shifted curves answer the rigid interaction-energy question.
- Permutation smoke test implemented (one seeded permutation per monomer). Identical lone
  pairs may swap. Strengthen matching by host and site role and test targeted neighbor
  permutations before generalizing the result to all orderings.
- Sigma-hole parent validation DONE (12 sigma holes across monomers: donor-type H declaring
  epair sites, exactly one real heavy-atom parent).
- H2 dispatch verified: kernel hardcodes iHbond=2 semantics (`sH=1-min(REQ.w,0)`, REQ.w=Hb_i·Hb_j
  premixed, dummies zero), data-driven — correctness now empirically confirmed by the oracle
  parity. Loader hardened to reject ihbond≠2 and Rdamp≠0 exactly (same strictness as sr_model).
- Atom-map persistence DONE: per-pair JSON in `out_scan/atommap_*.json` with scan-file hash,
  per-atom label→type assignment, fragment membership.

## Converged HCOOH results

The corrected G3 probe minimizes four variants of the same production PN energy on the
GTX 1650. The base, SR-only, H2-only and full replicas share the topology, charges,
springs and rigid exclusions. Parameters are packed once. L-BFGS and a local
force-based refinement move coordinates only. The gate requires every atom/dummy
and projected π residual to be below 0.001 eV/Å and 0.001 eV/rad, respectively.
For the planar diagnostic, the atom criterion applies to allowed displacements.
The geometry comparison removes rigid motion by aligning the heavy atoms.

| Start and angular stiffness | Largest heavy-atom shift (Å) | Hydroxyl H shift (Å) | Change in O=C–O–H angle |
|---|---:|---:|---:|
| Supplied geometry, 1× | 0.00046 | 0.03636 | 2.20° dihedral |
| O–H initially rotated 180°, 1× | 0.00045 | 0.03583 | 2.16° dihedral |
| Supplied geometry, 0.5× | 0.00288 | 0.05800 | 3.17° dihedral |
| Supplied geometry, 2× | 0.00068 | 0.02868 | 1.79° dihedral |
| Nuclei constrained to the input plane, 1× | 0.00230 | 0.01044 | 0.35° C–O–H bend |

The stiffness sweep scales the existing sigma angular parameters as a sensitivity
test. It does not refit them. The 1× unconstrained dihedral changes from −41.74° in the
base to −39.55° with both corrections. The input is planar. Most of the twist is already
present in the baseline PN bonded and ordinary nonbonded model. Keep this as a separate
monomer-geometry issue before relying on flexible HCOOH assemblies. The current carbonyl
site springs also leave the common azimuth around C=O weakly determined. Site directions
can move considerably while the real atoms hardly move. Check this freedom in assembly
orientation tests before qualifying G5.

The corrected frozen O–H scan reads the hydroxyl H8 row, tracks only carbonyl O4 sites
for the contact distance, and computes force-vector differences at identical geometries.
Over a full turn, the corrected maximum H8 force is 0.01976 eV/Å and the largest
combined torque is 12.65 meV/rad. The combined correction spans −0.249 to +19.131 meV.
The force-projected torque agrees with finite differences along the rebuilt path.
**Keep the D3 exclusions for HCOOH.** The changes fall within the existing deformation
budget. These results do not qualify other monomers.

### Reproduce on a fresh machine

The numerical results above were obtained with OpenCL on a GTX 1650. The Python
probes need NumPy, SciPy, PyOpenCL and Matplotlib. Start in the FireCore checkout
root. Check `cl.get_platforms()` from the process that will run the tests. If the
host sees NVIDIA but a sandboxed process returns `PLATFORM_NOT_FOUND_KHR`, run on
the host or expose the GPU devices to the sandbox. The error occurs at platform
discovery, before any kernel build. The PN device code uses single precision and
one writer per force destination.

```bash
set -e
cd tests/tMMFF
out="$PWD/epair/out_relax/g3_hcooh_review"
python3 -u epair/test_intramolecular_hbond_distortion.py --out "$out"
python3 -u epair/test_intramolecular_hbond_distortion.py --out "$out" --rotation 180
python3 -u epair/test_intramolecular_hbond_distortion.py --out "$out" --angle-scale 0.5
python3 -u epair/test_intramolecular_hbond_distortion.py --out "$out" --angle-scale 2
python3 -u epair/test_intramolecular_hbond_distortion.py --out "$out" --planar-nuclei
python3 -u epair/probe_intramolecular_torsion.py --out "$out"
```

Expect five `G3 PASS` lines, plus the frozen scan's reported force, torque and energy
range above. Each minimization writes a two-view overlay and an NPZ with positions,
alignment, labels, site hosts, atom mapping, and force residuals. The rotation probe
writes `HCOOH_frozen_rotation.dat` and its plot. The
[local output directory](../../../tests/tMMFF/epair/out_relax/g3_hcooh_review)
is gitignored and regenerated by these commands. The source inputs are
`Paolos_Data/mol_xyzs/HCOOH.xyz`, `AtomTypes.dat` and `EpairTypes.dat`. At review their
SHA-256 prefixes were `1a50853ed57d`, `dbba96ba8db99` and `4d97dcbd2a7c`,
respectively. The frozen `ScanTypeMap.dat` prefix was `d0a98b6bbc2d`.

The shifted-energy oracle also requires the sibling `FireCore-fitREQH` checkout at
`34bc2664ac547926759403f627cc0b829b711adb`, including `tests/tFitREQ_PN/wb97m-split`
and the compiled `cpp/Build/libs/Molecular/libFitREQ_PN_lib.so`. Build the reference
using its normal build, or use the standalone compile flags in
[`gen_goldens.py`](../../../tests/tMMFF/epair/gen_goldens.py#L178) with the library
output at that path. The current reference subprocess expects the sibling folders
to be named `FireCore` and `FireCore-fitREQH`. The snippet below overrides the legacy
absolute scan directory without modifying checked-in source. Run it from
`FireCore/tests/tMMFF` after the commands above.

```bash
python3 -u - <<'PY'
from pathlib import Path
import sys

root = Path.cwd().parents[1]
sys.path.insert(0, str(Path.cwd() / 'epair'))
import test_oracle_scan_parity as suite

suite.SCAN_DIR = str(root.parent / 'FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split')
raise SystemExit(suite.main())
PY
```

Expect `ORACLE_PARITY PASS (6/6)`, including `NH3:HCONH2` and `C4H3NO2:C4H5N`.
The observed maximum displayed residual was 0.001 meV against the harness's
0.5 meV RMS and 2.0 meV maximum gates. This is shifted rigid total-energy
parity. Per-channel and force parity across the matrix remain open.

The FitREQH oracle now uses an evaluation-only copy with fitted labels, a bundle-driven
model and explicitly zero dummy-charge DOFs. All six starter cases pass on the GTX 1650,
including the two pairs with conflicting legacy labels. The frozen-map loader also now
rejects duplicate keys, nonfinite charges and malformed row lengths. Freezing the bond
transport permutation and expanding the matrix manifest remain open.

### Commit handoff and unresolved physics

- Include the **new** [`intramolecular_probe.py`](../../../tests/tMMFF/epair/intramolecular_probe.py)
  along with the edited probes, oracle wrapper/subprocess and its test, map loader,
  and this plan. Both G3 scripts import the helper. It was an untracked source file
  during the review. The log, plot and NPZ outputs are regenerated locally.
- Keep HCOOH D3 unchanged. To diagnose the baseline twist, start from the same
  planar input with SR and H2 disabled. Compare forces and energy changes under
  controlled O–H rotations by ordinary nonbonded, σ-angle, π–σ and π–π terms.
  The measured twist establishes that the base model can prefer a nonplanar
  geometry. Its responsible term has yet to be isolated. Also check how the
  nearly free carbonyl-site azimuth changes dimer orientation and ranking.
  The planar diagnostic is a sensitivity test. It adds no production constraint
  or general torsion term.
- Preserve production XYZ labels. The oracle collision and malformed map rows
  are fixed. The scan loader still computes a runtime charge-based permutation
  for bond transfer, so a fully frozen atom correspondence remains open.
  The audit checked 396 files: 320 passed first-frame mapping, 76 lack the typed
  HF input, and 108 of the 320 contained legacy-label collisions. The six passing
  oracle cases are a starter suite. Full manifest coverage, atom-map provenance,
  planar-N face behavior, and G5 assembly validation remain open.

## Required follow-ups after reviewing `319d74e8`

The four starter GPU↔FitREQH scans passed again on the GTX 1650. The largest displayed
shifted residual was 0.001 meV (the code gates RMS at 0.5 meV and maximum at 2.0 meV).
Retain this regression and the carbonyl π-frame construction.

1. **Freeze atom identity as well as type spelling (G1/G2/G4.1).** Preserve production
   XYZ labels verbatim. Keep `ScanTypeMap.dat` in the legacy-scan import path. It selects
   fitted types, yet `load_species_mapping` still uses greedy charge matching to choose
   the permutation that transports bonds from the monomer. Store the accepted bijection
   for each distinct fragment ordering under a revision-pinned manifest. At load time
   verify labels, connectivity, geometry and charges against it. The generator can propose
   mappings across both roles and site variants. Any equivalent graph mappings must
   preserve types and site roles. Validate map rows strictly: a temporary map probe with
   a duplicate key, NaN and a trailing field was accepted and the earlier row was
   overwritten. Require exact arity, unique keys, known types, and finite values. The
   charge column is currently an unused representative, and some labels cover atoms with
   different charges. Remove it or store per-atom charge evidence with the permutation.
   Have the generator write a candidate or check the committed file before explicit
   replacement. `load_fragment` still perceives bonds on isolated XYZs. Keep that
   operation distinct from typing, and save or qualify the resulting graph for pinned
   fixtures. [Map loader](../../../tests/tMMFF/epair/paolo_sr.py#L34) ·
   [Runtime mapping](../../../tests/tMMFF/epair/epair_scan.py#L88) ·
   [Generator](../../../tests/tMMFF/epair/gen_scan_type_map.py#L25)
2. **Remove the oracle label collision at the input boundary (G4.2/G4.3).** A first-frame
   audit of 396 orientation files validated the map for all 320 files with supplied
   typed monomers. The other 76 require HF. Of the 320 mapped files, 108 reuse at least
   one reference label for different fitted types across fragments. For example,
   `C4H3NO2-A1_C4H5N-D1-y.xyz` has `H_N → H5/H4`. Export an evaluation-only typed copy of
   the checked frames, retaining atom order, coordinates, RESP and `n0`. Use the compiled
   FitREQH adapter with the production type and site tables, or give it explicit fitted
   type IDs and coordinates. Run the independent reference builder for site parity and
   its explicit-coordinate evaluator for kernel parity. Feed both from the same bundle.
   The current subprocess hardcodes model scalars and loads a fitting DOF file. Verify
   effective coefficients and zero dummy charges after setup. Compare cross-fragment
   energy differences by channel and compare forces on selected frames. Include an
   `H_N` collision and a type/charge mismatch as regressions. Use the actual chosen
   slice for mapping. [Current oracle](../../../tests/tMMFF/epair/fitref_oracle.py#L50) ·
   [Subprocess settings](../../../tests/tMMFF/epair/fitref_eval_subprocess.py#L24) ·
   [Explicit reference adapter](../../../tests/tMMFF/epair/gen_goldens.py#L63)
3. **Make the mandatory G3 comparison a convergence test.** On the GTX 1650 the current
   HCOOH test printed `PASS` with terminal atom residuals of **0.61742 and 0.61650 eV/Å**
   in the full and ablated runs. Its small 600-step displacement is inconclusive.
   Require both runs to pass atom and projected π residual gates and check finite
   values. Align by stable atom identity, remove rigid body motion and report internal
   bond/angle changes and geometry overlays. Use `orig2atom` before indexing packed
   arrays. Hydroxyl H8 is input atom 4 and builder atom 3, so the current rotation
   probe's `F[iH8]` is for the formyl hydrogen. Its nearest-site distance can also select
   the hydroxyl hydrogen's own dummy. Measure the intended carbonyl-site/H8 contacts and
   subtract force **vectors** at identical positions before taking norms. For the
   conformer scan use finite differences of channel energy along the rebuild path,
   which includes motion of the affected sites. Use H2-only and SR-only ablations to
   locate any distortion. Keep D3 and add a selective reciprocal exclusion if an
   identified contact is shown to matter at realistic stiffness. This geometry probe
   requires no bonded torsion term.
   [Distortion test](../../../tests/tMMFF/epair/test_intramolecular_hbond_distortion.py#L37) ·
   [Rotation probe](../../../tests/tMMFF/epair/probe_intramolecular_torsion.py#L39)
4. **Separate dataset coverage from relaxation scope (G4.4/G5).** The matrix CLI
   constructs only `A1/D1-y` names. The snapshot contains 198 files with the first
   fragment labeled acceptor and 198 with it labeled donor. Use a manifest of full
   filenames and slices and use `n0` for fragment order. Record the full file/site/slice
   identity in every artifact path. The current atom-map JSON filename omits site and
   slice, and the curve names still omit site/orientation. Record data and bundle
   revisions and validate unique frame keys and finite energies, charges and distances
   before writing. Reuse OpenCL contexts and upload static topology at setup. Preserve
   single-precision, one-writer gather. Continue rigid coverage with the current
   planar-N reference geometry. Keep planar-N removal or face symmetrization pending
   Paolo's answer, and add mirrored approaches and neighbor-order tests. Torsions,
   halide setup and small water angular refinements remain outside the immediate work.
   [Matrix driver](../../../tests/tMMFF/epair/eval_scan_matrix.py) ·
   [Scan outputs](../../../tests/tMMFF/epair/eval_scan_pairs.py#L44)

## Independent review of `abf3a1ed`

**The two largest underbinding anomalies are caused by carbonyl site construction.** The
review reused the existing [compiled FitREQH adapter](../../../tests/tMMFF/epair/gen_goldens.py)
against reference `34bc2664`. Both sides used the same fitted labels, effective RESP charges,
neutral dummies and fixed atom coordinates. The adapter evaluated cross-fragment energies
on each builder's own site coordinates, then on a prototype with only the carbonyl site
directions replaced. All curves were shifted at the final separation.

| z00 scan | FireCore sites | FitREQH sites | Prototype carbonyl frame | wb97m |
|---|---:|---:|---:|---:|
| HCOOH–HCOOH minimum (eV) | −0.385214 | −0.576125 | −0.576125 | −0.560111 |
| HCONH2–H2O minimum (eV) | −0.106836 | −0.145730 | −0.145730 | −0.143769 |
| H2O–H2O minimum (eV) | −0.191395 | −0.191395 | −0.191395 | −0.192708 |

The carbonyl sites differ by up to 1.44 Å after matching equivalent sites on each host.
The formic-acid discrepancy at the DFT minimum is about 222 meV in **SR alone**.
The other three channels agree within 0.0003 meV over these scans. At that geometry the
two opposed H···O contacts are 2.00 and 1.69 Å, so the sampled configuration is cyclic.
A rigid rotation test moved one rebuilt FireCore carbonyl site by 0.876 Å relative to the
rotated original site set. Normalizing the old directions fixes their length and leaves
their global-axis dependence intact. The reference builder derives these directions from
the bonded π frame in `addEpairsByPi` and `makeConfGeomPi`. The prototype used the
normalized local bond direction `u` and in-plane direction `l = normalize(pi_dir × u)`,
then placed the pair along `−u/2 ± sqrt(3)/2*l`. It reproduced both reference minima
within 5e−8 eV. These comparisons used the CPU reference evaluator with a temporary
prototype. Device parity is a separate acceptance step.
[FireCore placement](../../../pyBall/OCL/MMFF.py#L769) ·
[Generic geometry](../../../pyBall/OCL/MMFF.py#L1184)

**Keep the reusable pieces and close these contracts before treating G1/G2 as release-ready.**

- **Bundle and builder.** Explicit fitted labels, neutral dummy records, and bond perception
  before assembly are sound foundations. Load and validate the bundle before constructing
  topology. Pass the configured `Lepairs` into setup and verify supported model metadata,
  including exact SR model and H2 options. Today the loader accepts, for example, SR model
  `3.5` via integer truncation, the builder uses its own length default, and H2 mode is
  parsed without controlling dispatch. Resolve the real correction and site definitions
  explicitly, construct records from those definitions instead of requiring a synthetic
  type-table lookup, and make the donor-node choice local to the build. The current
  `epair_node_exemption` instance flag can persist into a later legacy build. Validate
  bond topology, role and degree, especially a single valid parent for each sigma hole.
  The ten-monomer test verifies that construction runs and prints geometry. Make it assert
  expected graph, site count, host, distance and direction, charge and permutation invariants.
  [Bundle loader](../../../tests/tMMFF/epair/paolo_sr.py#L72) ·
  [System builder](../../../tests/tMMFF/epair/epair_system.py#L54) ·
  [Monomer test](../../../tests/tMMFF/epair/test_build_monomers.py#L17)
- **Geometry and port acceptance.** Port the reference local-frame rule as a setup-time
  geometry operation driven by topology and site role. Qualify unordered site sets against
  FitREQH and test proper rotations, translations, reorderings, and degenerate frames. Use
  the existing compiled adapter for two checks: evaluate identical explicit sites to
  isolate kernels and coefficients, then evaluate each builder's native sites to qualify
  construction. Use the same frozen cross-fragment pair set in both comparisons, preserve
  D3 for production, and retain channel, absolute-energy and force checks before any
  dissociation shift. Start with water, both carbonyl failures, and a planar-N case.
  [FitREQH adapter](../../../tests/tMMFF/epair/gen_goldens.py#L54)
- **Scan evidence and scale.** I checked 396 scan files and 260,515 frames in the local
  snapshot. Within each slice the first fragment is fixed and the second translates
  rigidly to 7.2e−15 Å, with constant labels, charges and `n0`. Keep that optimization
  behind the full-frame check. The current harness tests only one donor bond and
  repeats static uploads every frame. Charge fingerprints help propose mappings, but
  equal charges and labels need not prove atom equivalence. Require a bijection checked
  against the monomer graph and geometry, and persist the accepted atom map. Check identity
  and finite values per frame. Use a pinned file/site/slice manifest with distinct outputs
  and nonzero aggregate failure. The matrix currently catches exceptions and can exit
  successfully, the per-pair files lose the site/slice in their names, and each
  `evaluate_pair` call creates a new context despite the reuse claim. Reuse one context
  and specialized kernels, pack once per homogeneous topology, and stream coordinates or
  batch compatible frames. [Matcher](../../../tests/tMMFF/epair/epair_scan.py#L55) ·
  [Scan evaluator](../../../tests/tMMFF/epair/eval_scan_pairs.py#L39) ·
  [Matrix driver](../../../tests/tMMFF/epair/eval_scan_matrix.py)

**G5 needs role-specific bonded restraints.** The N7 formamide site matches the FitREQH
construction on the checked scan. On the isolated monomer it makes three angles of
approximately 90.12° with real bonds. The production type applies the same 111.2°
equilibrium to every pair of neighbors, contributing about 1.50 eV from these three
site angles at the fitted geometry. This is a geometry/restraint inconsistency. It
does not identify the source of every high-force relaxation frame. Keep the real–real
bonded parameters. Define site-containing angular equilibria and, where needed, a
local-plane restraint from site roles and the geometry template. For planar N, site
directions orthogonal to the real bonds admit both normals. Test whether a particular
face is part of the fitted convention before introducing a signed restraint. For
carbonyls, constrain the azimuth in the local plane as well as the polar angles.
Pack the small fixed set of restraint records at setup, then evaluate analytic forces
with the existing node/recoil gather. Check isolated-monomer stationary forces,
rotation covariance, finite differences and assembly ranking sensitivity before G5.
Retain an explicit torsion support gate for flexible molecules. The intermolecular
FitREQH oracle cannot qualify FireCore's bonded torsion model.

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

Begin with the qualified in-plane and pyramidal sites. Keep the planar-N decision open
and apply the current scope decisions above when reading earlier restraint proposals.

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

## 2026-12-03 evening — D1 implemented: epair pi-coupling; carbonyl azimuth pinned; twist driver investigation

### D1 (mandatory fix) — IMPLEMENTED in `pyBall/OCL/MMFF.py::toMMFFsp3_loc_PN`

Dummy slots inserted into host neighbor slots now receive `Ksp[host,k] = host_type.Ksp` when the
host carries a pi orbital (npi>0), zero otherwise. Kernel needed no change: `evalMMFFf4` evaluates
`evalAngCos(hpi,h,Ksp,par.w)` for ANY slot with Ksp>0 — equilibrium par.w=sin(Asp) is per-host
(sp2 carbonyl O4: Asp=0 → orthogonality → lone pairs held in the sigma plane).

Verified:
- HCOOH rebuild: carbonyl O4 Ksp row now [1.6,1.6,1.6] (both epair slots coupled); hydroxyl O2
  epairs remain uncoupled because npi=0 (parameterization — see below); sigma holes unaffected.
- **Azimuth escape valve closed**: pre-fix the azimuth scan in the converged distortion test
  rotated carbonyl sites 350° in SR/full channels to escape intramolecular SR; post-fix scan
  reports 0° in all channels — the restraint pins construction azimuth as the minimum.
- Oracle parity 6/6 PASS unchanged (scan comparison is rigid → intramolecular restraints cancel).
- test_build_monomers 10/10 PASS.
- test_intramolecular_hbond_distortion G3 PASS — with site displacement still 0.29-0.31 Å BUT
  post-hoc decomposition shows internal epair-host geometry (|r|, along/perp vs C=O axis) is
  invariant to 4 decimals across channels; the figure is a rigid-alignment artifact of comparing
  twisted non-rigid frames. Nuclear deformation unchanged: heavy 0.0005 Å, H 0.036 Å.
- polish_minima cap raised 12→60 iterations: the stiffer pi-coupled landscape converges too
  slowly otherwise (SR channel marginal at atom=0.00097 vs gate 0.001 — watch this).
  NOTE: cap patch applied via shell — revisit if the marginal convergence becomes flaky.

### Twist driver investigation — KEY FACTS (isolation experiment NOT finished)

1. **Out-of-plane torque exists at the planar input itself** (single full evaluation, planar
   HCOOH): H8 Fz=−0.71 eV/Å, hydroxyl O +1.23, C −0.52 — a pure torque twisting the -OH out of
   plane. Present in the control parameterization with SR/H2 active; base-forcefield origin.
2. **Paolo's bundle bonded parameters are nonbonded-fit-only and mistrust the carbonyl pi system**:
   O4(carbonyl) Kpp=0.0 → NO C=O pi-pi alignment at all (Kpp is sqrt-product, either-side zero kills).
   Canonical FireCore `cpp/common_resources/AtomTypes.dat` O_2: Ksp=5.6 Kpp=0.9 (strong coupling).
   Canonical Ksp=5.6 vs Paolo 1.6 across types. CONCLUSION: for flexible production MD the bonded
   parameters should come from the canonical table, Paolo's bundle contributing only nonbonded
   (REQs/SR/H2) — consistent with the bonded/nonbonded independence axiom. DECISION FOR USER.
3. **Carbonyl oxygen pi vector is azimuthally soft even with D1**: terminal O pi is restrained
   only by orthogonality to the single C=O bond (a circle of free directions). Measured in the
   converged minima: cos(pi_O4, plane-normal) = −0.95 base, but −0.82 in SR/full — the SR pressure
   tilts the pi vector and the pi-coupled epair frame follows. With Kpp=0 nothing ties oxygen pi
   to carbon pi. Fixing Kpp (canonical 0.9) should pin it — UNTESTED (single-shot probe at planar
   geometry showed no force change, because Kpp acts on pi-vs-pi alignment which is already
   aligned at planar input — the test must be a full relaxation, not single evaluation).
4. **Hydroxyl npi=1 flip (conjugation rule) single-shot probe INCONCLUSIVE/misleading**: z-forces
   at planar input got WORSE (−2.0 vs −0.71) — but the pi DOFs were not relaxed and epair
   construction geometry changes with npi, so single-shot forces are not meaningful. Requires
   full minimization experiment. ALSO: sp2 hydroxyl needs Asp/Ass parameter review (Paolo's
   O2 row is sp3-parameterized: Ass=104.51, Asp=−37.745) — forcefield-author decision.
5. Open question: what is the `Kep` column (1.0 for O types) in AtomTypes.dat — possibly the
   intended epair-restraint stiffness in fitREQH's own builder? Check FireCore-fitREQH
   MMFFBuilder.h epair restraint assignment before finalizing whether epair slots should use
   Ksp or Kep. ASK USER — he knows his forcefield.

### Next-session experiment plan (twist isolation, cheap→expensive)

1. Ablate intramolecular nonbonded at planar input: zero charges / zero LJ selectively, measure
   H8 Fz — identifies electrostatic vs steric driver of the planar torque.
2. Full minimization with O4.Kpp=0.9 (canonical) — measure final dihedral; expect reduced twist
   and pinned pi vector (cos pi-planeN ≈ ±1).
3. Full minimization with hydroxyl npi=1 (+ reviewed Ass/Asp) — the conjugation-rule test.
4. Only after the planar baseline is correct: re-examine D3 exclusion policy — the pre-D1
   deformation measurements were polluted by the azimuth escape valve; current measurements
   (escape closed) show nuclear deformation still small (H 0.036 Å).
