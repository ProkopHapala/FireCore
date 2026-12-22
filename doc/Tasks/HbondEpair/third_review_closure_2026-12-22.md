# Third-review closure: Kpp force-field fix, strict Boltzmann validation, corrected sampling conclusions

Date: 2026-12-22. Commits: `4bfaa5fc` (Kpp), `64dc210c` (picking + strict Boltzmann + torsion extraction).

## 1. The Kpp data error and the force-field rule

**Rule (user, confirmed):** pi-pi terms represent conjugation. O/N lone pairs adjacent to a pi system
planarize and keep a (weaker) Kpp — intentional, replaces missing torsion/dihedral terms. Aliphatic sp3
carbon never has a pi orbital, so no saturated bond may carry a pi-pi term.

**Bug:** `tests/tMMFF/epair/Paolos_Data/AtomTypes.dat` gave `C_3` (sp3 carbon) Kpp=1.3 — a copy of the
`C_R` (aromatic) value, present since Paolo's bundle was first committed. The builder combines endpoint
Kpp by geometric mean without checking pi orbitals, so every saturated C-C bond received a ~3.9 eV
two-well pi-pi term and every C-O/N bond ~2.2 eV — barriers far above kT even at 1000 K, locking torsions
of all flexible saturated molecules in their starting states.

**Fix:** C_3 Kpp=0.0 (single-field change, verified). Atom-level guard added in both builders
(C++ `MMFFBuilder.h`, python mirror): a bond receiving nonzero Kpp where an endpoint has neither pi
orbitals nor lone pairs aborts with a precise error — negative-tested with the broken table.

**Validation (`test_kpp_conjugation.py` PASS):**
- xylitol: all Kpp zero — changed bonds O0-C1, C1-C2, C2-O3, C2-C4, C4-O5, C4-C6, C6-O7, C6-C8, C8-O9
- CG/AT positive control: conjugated bonds retain terms; AT thymine methyl C13-C20 correctly zeroed
  (sp3 methyl on a pi system rotates freely — correct per the rule)

## 2. Strict Boltzmann validation (review task 2) — PASS

64 ladders x 16 temperatures, 100k steps, neighboring-pair validation with error bars from whole ladders.

**Estimator caution (measured):** direct slope estimators of ln(Pa/Pb) vs E (logistic regression,
Poisson-weighted histogram fits) are artifact-dominated at achievable per-ladder sample sizes — on
EXACT-canonical control samples (plain single-T MD, correct by construction) the weighted-histogram slope
reads 0.726 at n=100/ensemble — statistically indistinguishable from what it reads on the rex data (0.72).
An estimator that fails its own canonical control cannot validate anything. The correct exact relation is
the Zwanzig reweighting identity `<E>_b = <E w>_a/<w>_a`, `w = exp(-(beta_b-beta_a)E)`, exact for canonical
marginals, bin-free, dominated by well-sampled overlap regions.

**Result:** grand mean residual +0.0001 +- 0.0021 eV over all 15 neighboring pairs (both reweighting
directions averaged); chi2/dof = 0.95, p = 0.51 — marginals statistically exact across the whole 300-1000 K
ladder. Independent confirmation: rex marginal at 1000 K vs plain-canonical reference — mean within
0.047 eV, std ratio 1.002; the apparent 923-vs-900K mean offset is exactly the 23 K temperature
difference times the heat capacity. Diagnostic slope fits are printed but excluded from the verdict.

## 3. Corrected sampling conclusions (review task 3) — N4/E4 rerun

**Torsion extraction fixed:** the old lists addressed xyz-order indices against reordered C++/harness rows —
only 15/51 "torsions" followed real bonds, and Paolo labels H8/H_ were miscounted as heavy. Now positions
are matched bit-exactly to the xyz at load, the bond graph is the real one, every torsion link is asserted
a real bond: xylitol has **12 real heavy torsions**.

**N4 rerun (corrected torsions, per-channel mean-centering, 1024 replicas, 300 K):**
- 2000 steps/replica: slowest-torsion autocorrelation min C = 0.77 — NOT CONVERGED
- 20000 steps/replica: min C = 0.82 — NOT CONVERGED; first/second-half population difference 0.16

The conclusion that raw speed alone cannot sample xylitol at 300 K stands — but the interpretation changes:
with the Kpp artifact removed, saturated-bond torsion barriers are only nonbonded (~0.1 eV ~ 4 kT at 300 K),
so the residual locking is most plausibly the real intramolecular H-bond network of the sugar alcohol in
vacuum, not a force-field artifact. (Reviewer measurement: at 1000 K torsion memory after 40k steps drops
from 0.32 pre-fix to 0.006 post-fix — high-T rotation is now free.) The practical conclusion is unchanged
and strengthened: replica exchange is required, and it works — E4 with correct torsions: rex seed-population
agreement 0.52 at the estimator noise floor 0.57 (converged within noise), plain MD 1.20 (clearly not).

## 4. Picking bugs (review task 4) — fixed, tested

- Pick-switch: switching directly between picked atoms left the first constrained forever — the previously
  overridden row is now restored before applying the new override.
- UFF branch unpick wholesale-erased all constraint rows of system 0 on every run() entry — now only the
  picked row is released. (The equivalent MMFF-branch erase was fixed in the previous batch.)
- `test_picking_constraints.py` PASS: 18/18 checks both modes via the new `test_pick_atom` harness binding.

## 5. Impact on earlier results for flexible saturated molecules (review task 5)

**Affected:** every energy/relaxation/conformer result obtained with Paolo's type table for molecules with
sp3 C-C/C-O/C-N bonds — these carried false two-well pi-pi terms of amplitude ~3.9 eV (C-C) / ~2.2 eV (C-O/N)
per bond. Specifically:
- **diacid scaling set** (`diacid_n2..n16`): the alkyl chains are fully saturated — every chain bond carried
  a false term. The scaling CAMPAIGN timings are unaffected (performance does not depend on the energy
  values), but any relaxed geometry or energy in those runs is dominated by artifact and must be discarded.
- **xylitol relaxations/benchmarks:** same — pre-fix relaxed conformers minimized false pi-pi terms.
- **AT/CG nucleobase pairs:** conjugated regions were correct; methyl groups on pi systems (thymine C13-C20)
  carried a false term — affects methyl orientations only.
- **CG/AT/H2O N6 regression** numbers were measured post-fix and stand.

**Post-fix caution (user + reviewer):** with Kpp=0, saturated bonds have no explicit torsion term — barriers
come from nonbonded interactions alone. Real barriers are ~0.1 eV; before trusting conformer populations,
conformer energies and rotation barriers must be validated against DFT (open task — see below).
Separately, the RETAINED conjugated terms (2-4 eV on phenol/aniline/amide bonds) keep groups planar as
intended but are far stiffer than real rotation barriers (~0.15 eV phenol, ~0.8 eV amide) — cis/trans
flips will essentially never occur in MD. That is a calibration question for Paolo, not a bug.

## Open follow-ups

1. DFT validation of saturated-bond conformer energies/barriers (xylitol, diacid_n2) before production
   free-energy populations are trusted scientifically.
2. Tell Paolo about the C_3 Kpp table error (comment is in the fixed file).
3. The engine itself is validated: strict Boltzmann exact, constraints/picking correct, NaN loud,
   thermostat correct, forces bit-consistent across chunking.
