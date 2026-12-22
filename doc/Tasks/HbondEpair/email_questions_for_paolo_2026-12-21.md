# Questions for Paolo — FitREQH / epair H-bond model production deployment

*FireCore implementation status, 2026-12-21: the GPU implementation (UFF and MMFFsp3 + PN correction)
has just closed a four-round external correctness review — kernels, PBC exclusions, convergence
contracts and multi-replica relaxation are validated and production-ready. We are now blocked purely
on parameter provenance for quantitative science. Below is everything we still need, in priority order.
The single most valuable deliverable is §1 — per-molecule typed+charged example files.*

---

## 1. Per-molecule typed+charged example files (top priority)

One `.xyz` per molecule, single geometry, with **final numbered types** (as in your big
`AtomTypes.dat` — `H1`–`H8`, `N1`–`N7`, `O1`–`O4`) and the **per-atom RESP/fitted charge in the
5th column**, e.g.:

```
3
water, fitted typing + charges
O1    x y z   -0.xxxx
H7    x y z   +0.xxxx
H7    x y z   +0.xxxx
```

Most wanted, in order:

1. **Nucleobases A, T, C, G** (or AT/CG pair geometries) — we currently have *nothing* typed by you
   for these; our stopgap uses heuristic `N3`/`O3`/`H5` guesses with rough charges, which is not a
   substitute.
2. **Xylitol** (or any fitted polyol) — hydroxyl-rich chemistry is exactly where intra- vs
   intermolecular H-bond competition matters; heuristic charges are not good enough for quantitative
   validation.
3. The training/test monomers: **H2O, NH3, HCOOH, HCONH2, CH2O, pyridine, pyrrole, maleic
   anhydride** — plus any of **C4H3NO2, C4H5N, CH2NH, HCN, HF, HCl, HBr** you have.

These files answer typing and charges in one shot, unambiguously, and drop straight into our
validation harness as fixtures (frozen-geometry parity against your reference implementation —
we can verify end-to-end within minutes of receiving them).

## 2. The global fit configuration for the emailed parameter set

The amplitudes couple nonlinearly to these globals — the same numbers are quantitatively wrong
under any other configuration:

- `Lepairs` (dummy–host lever arm; we know you optimized it — final value? and is the same lever
  arm used for sigma-hole sites on donor H?)
- SR4 cutoff `SRcut` (the scan script had 1.5 Å — is that the final value? same for all types?)
- global scales: `sEpairs`, `sCoul`, `svdW`, `sHcorr` — and whether the H2/Hcorr real–real term is
  active in production
- base vdW: Morse exponent (`kMorse`/α = 1.7 in the scan script?) and the Coulomb damping form
  (undamped point Coulomb?)
- epair attachment stiffness in production MD (was a specific `Kepair` ever validated, or is the
  correction intended for fixed-geometry/rigid use?)
- confirmation: dummy/epair charges are exactly zero (SR only, no Coulomb on dummies), sigma holes
  on donor H are part of the production model as fitted

## 3. Type assignment rules

- Chemical meaning of **H1–H8** — which is water-H, hydroxyl-H, amine-H, amide-H, …? Our current
  guess assigns H8 to hydroxyl H and H7 to water — please confirm or correct. Same for N1–N7 and
  O1–O4 (both O1/O2 are annotated `# O_3` in the file). §1 example files mostly answer this, but a
  one-line-per-type gloss removes all doubt.
- Are types assigned purely by local bonding (element + hybridization + neighbors), or can they be
  role-dependent?

## 4. Nitrogen lone-pair geometry

Planar vs pyramidal reconstruction for N types, and how many epairs each N type carries. Our current
design decision: planar *conjugated* N (amide/peptide/pyrrole-like, `npi>0`) gets **no localized
epair** because the lone pair is delocalized into the pi system. Does the fit share this treatment?
This directly affects nucleobase H-bonding (e.g. glycosidic/amino N in A/C/G).

## 5. Fit semantics confirmations (quick yes/no)

- Generic/unfitted types are correction-inactive (zero epair amplitudes) — matches your intent?
  (i.e. carbons carry no SR correction, only fitted polar types)
- Was anything **intramolecular** ever in the fit training set, or is the correction purely
  intermolecular as deployed?
- H1–H8 export correspondence: does the machine-readable table you sent exactly match the fit's
  internal type ordering (no transcription permutation)? If you can export the canonical table
  machine-readably, we transcribe authoritative data rather than email text.

## 6. Reference-data provenance (lowest priority — for extending the set)

- Which method/basis produced the scan reference energies (wb97m? which basis?) — in case we need
  to fit additional molecules later (e.g. polyols if xylitol was not in the set).

---

### Context you may want (one paragraph)

Ice validation with the corrected implementation now looks physically credible: ideal ice-Ic
relaxes to 128/128 proper H-bonds (H···O 1.94 Å mean, O-H···O angle 163° mean, 117/128 above 150°),
and a 0.25 Å-disordered network recovers to within 0.01 eV/water of the ideal structure. One
scientific caution we are investigating on our side: the relaxed ice energy–volume curve is so far
monotonic toward low density with no minimum near experimental ice density — but convergence is not
yet uniform enough across volumes to attribute this to the fit; we will come back with a properly
converged curve before drawing conclusions.

*Prokop + FireCore agents, 2026-12-21. Internal provenance: tests/tMMFF/epair/Paolos_Data/questions_for_paolo.md, doc/Tasks/HbondEpair/deferred_scientific_questions.md.*
