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

**Correction (final review):** the first C++ guard (`4bfaa5fc`) read the neighbour's lone pairs from `conf.ne`, which is zeroed once
lone-pair dummies are inserted. It therefore aborted on HCOOH, phenol and N1-type aniline, i.e. exactly the intended O/N conjugation.
Now it uses the type table (`jtyp.nepair`), like the i-side.

**Behaviour test (`test_conjugation_planarity.py` PASS), 300 K, X-H groups started twisted by 55 deg, median out-of-plane angle:**
- planar (3-12 deg): HCOOH, acetamide, phenol, aniline (N4 and N1), pyrrole
- free (42-48 deg): methanol, ethanol, methylamine
The python builder gives the same Kpp on all nine molecules.

**Validation (`test_kpp_conjugation.py` PASS):**
- xylitol: all Kpp zero — changed bonds O0-C1, C1-C2, C2-O3, C2-C4, C4-O5, C4-C6, C6-O7, C6-C8, C8-O9
- CG/AT positive control: conjugated bonds retain terms; AT thymine methyl C13-C20 correctly zeroed
  (sp3 methyl on a pi system rotates freely — correct per the rule)

## 2. Strict Boltzmann validation (review task 2) - PASS

64 ladders x 16 temperatures (300-1000 K), 300k steps, first 100k discarded, all 15 neighbouring pairs, error bars from whole ladders.
Both estimators must pass:

- **Pooled maximum-likelihood slope** of ln(Pa/Pb) vs E relative to exact: **1.002 +- 0.004**; three more seeds: 1.001 +- 0.002, 1.000 +- 0.003, 1.002 +- 0.004.
- **Reweighting identity** `<E>_b = <E w>_a/<w>_a`: chi2 24.7/15, p = 0.055, grand mean -0.003 eV.
- **Negative control** (old false pi-pi terms put back): slope 0.921 +- 0.008, detected. The reweighting test alone misses it (p = 0.18).

**Correction:** an earlier version of this section said slope estimators are artifact-dominated and dropped them from the verdict. That holds only
for binned fits done per ladder with ~100 samples (nearly empty tail bins). The pooled ML slope is unbiased and is the more sensitive test.

**Practical rule:** starting from 1000 K conformers the cold slots need ~100k steps to equilibrate (slope 0.97-0.98 before that). Discard them in production.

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
so the residual locking comes from intramolecular electrostatics (H-bonds). Measured, slowest-torsion memory after 40k steps at 300 K:
0.64 with charges, 0.05 with all charges set to zero. (Reviewer measurement: at 1000 K torsion memory after 40k steps drops
from 0.32 pre-fix to 0.006 post-fix — high-T rotation is now free.) The practical conclusion is unchanged
and strengthened: replica exchange is required, and it works — E4 with correct torsions: rex seed-population
difference 0.15 (noise floor 0.26), plain MD 0.45, with 32 cold replicas (the first version used 4, noise floor 0.57).

## 4. Picking bugs (review task 4) — fixed, tested

- Pick-switch: switching directly between picked atoms left the first constrained forever — the previously
  overridden row is now restored before applying the new override.
- UFF branch unpick wholesale-erased all constraint rows of system 0 on every run() entry — now only the
  picked row is released. (The equivalent MMFF-branch erase was fixed in the previous batch.)
- Final review: picking an atom that itself carries a user constraint destroyed that constraint. `picked2GPU` now saves the overridden row and puts it back
  (one code path for MMFF and UFF, also safe when `iSystemCur` changes).
- `test_picking_constraints.py` PASS in both modes, including this case.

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
4. Tests that need files not in this repo: `test_g5_hcooh_ranking`, `test_hcooh_deformation`, `test_g43_channel_forces`, `test_f64_force_gates`
   (hard-coded `/home/prokophapala/...` reference scans), `test_parity_e2e` (fixtures exported by `run_cpu_parity.py`, same path problem).
5. `test_gpu_fused` compares with bit hashes of the first kernel version and cannot pass any more; `test_gpu_fused_vs_split` covers the same kernels.
6. `test_topology` (first-wave layout: untyped water, 0.5 A dummies, no donor-H dummies) no longer matches the production layout; `test_topology_typed` (10/10 PASS) replaces it.
