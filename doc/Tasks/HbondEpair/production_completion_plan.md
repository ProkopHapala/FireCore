# Production completion plan — FitREQ_PN with Paolo's real configuration

Written 2025-12-01 after Paolo's email_2 (SR3, SRcut=4.0, Lepairs=1.2, kMorse=1.6, Hcorr=H2, Morse)
and the mol_xyzs typed+charged molecule files. State: SR3 GPU path implemented and running
(binding −0.107 eV vs experimental −0.22), but unvalidated and with missing physics terms.

## Problem definitions (what is missing, precisely)

### P1 — Sigma holes on hydrogens [largest physics gap]
The donor-end of the directional H-bond correction does not exist in our systems.
The builder machinery DOES exist (`MMFFBuilder::addSigmaHole/addSigmaHoles` in C++,
bSigmaHoles branch in the python builder) but it fires only for *node* atoms with
nbond==1 and ne==0 — and hydrogens are caps by default (`capping_atoms={'H'}` in
`pyBall/OCL/MMFF.py`). Per user direction: the intended route is to make the selected
hydrogens **nodes instead of caps** (`capping_atoms=set()` — the force-node-all mode
already used for aromatics), after which the existing insertion applies. Node atoms have
up to 4 neighbor slots, but type-level parameters (`npi`, `ne`, sigma-hole flags,
the `ePairType` wiring to typed `E_H7` instead of generic `E_h`) may need adjustment —
verify on water first. Effect of the gap: half of the directional H-bond correction is
absent — the acceptor-end (lone-pair epair × donor-H real) exists, the donor-end
(sigma-hole epair × acceptor real atom) does not.

### P2 — H2 isotropic H-bond correction [part of Paolo's base model]
Reference semantics (FitREQ_PN.h lines 1452-1495, 1716-1726): the real–real pair energy is

```
E = eps*(fH1*fR - fH2*fA) + Coulomb + [iHbond==2]: eps*sHcorr*H*fH2*fA
```
with Morse `fA=exp(-alpha(r-R0))`, `fR=fA^2`, `fH2=2`, `H = w_i*w_j` (product of the type H
weights — opposite signs for donor–acceptor → attractive). So H2 is an **extra exponential
attractive term sharing ALL Morse mixing parameters** — inside the existing Morse evaluation
it is literally one more exponential already computed there. Our production real–real path
(Morse D5 in the PN kernels) does not have it. The `.w` weights needed for the amplitude are
already uploaded in `srParams.z` — no new parameter channel needed.

### P3 — SR3 kernel mixing is implemented but unvalidated
The compile-time SR_MIX_SR3 switch (H = w_e·w_real, R0 = x_epair unscaled) was written by
semantics inspection, not oracle-tested. The PBC oracle harness (`test_pbc_oracle.py`)
implements all radial laws in python and can validate it — needs the SR3 mixing mirrored
in the oracle + a run.

### P4 — Input pipeline is hacky
Current movie driver reads the old mol2 (UFF-ish types O_3/H_), then overrides types and
charges by hand. Paolo's `mol_xyzs/*.xyz` files carry explicit types+charges per atom —
a native loader removes all ambiguity and the override hacks. Requires Paolo's
`AtomTypes.dat` loaded as the type table (canonical one lacks O1/H7/E_H7).

### P5 — CPU evaluator SR3 + H2 missing
`MMFFsp3_loc.h` rejects sr_model!=4. Needed for the CPU/GPU parity chain.

### P6 — Intramolecular epair exclusion policy [defer]
Fitting oracle covers cross-fragment pairs only. For water all intramolecular epair pairs
are within 1–3 (excluded automatically if `_make_excl_pn` handles dummy bonds — verify in P1).
Beyond-1-3 intramolecular epair interactions in larger molecules need a molecule-ID exclusion
policy — not needed for the water dimer milestone; defer with a documented note.

## Inventory (what exists to build on)

| piece | location | state |
|---|---|---|
| dummy insertion machinery (positions, spring bLs/bKs, neighbor slots, epairHost, contiguous tail) | `pyBall/OCL/MMFF.py::toMMFFsp3_loc_PN` | working for lone pairs; sigma-hole branch exists but nodes-only + generic type |
| typed epair types E_H1..8/E_O*/E_N* | Paolo's `AtomTypes.dat` (epair column of each real type) | file in hand, not loaded anywhere |
| `.w` donor/acceptor weights on GPU | `srParams.z` per real atom | already uploaded — H2 mixing needs nothing new |
| Morse D5 evaluation in kernels | `relax_nonbond_pn.cl::getRealRealD5_pn` | computes exp and exp² — H2 term is ~3 extra lines |
| python SR oracle (all radial laws) | `tests/tMMFF/epair/test_pbc_oracle.py` | SR3 needs mixing mirror only |
| kernel SR3 evaluator | `EpairSR.cl::getSR3_EF` | implemented since the campaign, validated in isolation |
| Paolo's xyz molecules | `tests/tMMFF/epair/Paolos_Data/mol_xyzs/` (10 molecules) | parsed by nothing yet |
| reference scan energies | fitREQH `wb97m-split/*.xyz` (Etot per geometry) | quantitative end-to-end oracle, unused so far |

## Implementation plan — 6 independently committable steps

**STATUS 2026-12-02: S1–S4 and S6 COMPLETE; S5 (CPU evaluator) open.** Outcomes differed from
plan expectations in one important way: after S6 initially showed ~25% scan underbinding, the
root cause turned out to be wrong `init_PN` defaults (Rdamp=1.0, alphaMorse=1.5 legacy values)
rather than missing physics — fixed, production now matches Paolo's evaluator to RMS 0.68 meV.
Additionally sigma holes required angular restraints not anticipated in the plan (Kss=6.0 on
H types + kernel singularity fix). Full narrative, mechanisms and open issues:
[../../DevNotes/Hbond_epair_validation_report.md](../../DevNotes/Hbond_epair_validation_report.md).

- S1 DONE — SR3 oracle-validated ~5e-6, all 4 mode/model combinations
- S2 DONE — native typed+charged xyz input pipeline, override hacks removed
- S3 DONE — sigma holes via node-hydrogens, ndum=8; required exactly-180° kernel singularity fix
- S4 DONE — H2 correction, oracle-validated; algebraic form = attractive-branch amplification
- S5 OPEN — `MMFFsp3_loc.h` still rejects sr_model≠4, no H2; CPU↔GPU parity chain broken
- S6 DONE — scan acceptance PASS: production −0.1914 eV @ 2.00 Å vs wb97m −0.1927 eV @ 2.00 Å

**S1. Validate SR3 kernel mixing** (secures the base before building on it).
Mirror SR3 mixing in the python oracle, run kernel-vs-oracle for fused+split.
Small, pure validation. *Gate: kernel-oracle agreement at the usual 1e-6 level.*

**S2. Native input pipeline.**
Loader for Paolo's xyz (type,x,y,z,Q) → AtomicSystem-compatible object with explicit
per-atom types and charges; MMFF builder configured to load Paolo's AtomTypes.dat.
Water dimer constructed this route; delete the type/charge override hacks from the movie
driver. *Gate: identical energies to current hacked run at same geometry.*

**S3. Sigma holes via node-hydrogens (P1).**
Build water with `capping_atoms=set()` so H's become nodes; verify/adjust the type-level
parameters (npi/ne, the `ePairType` check in the insertion branch) so the existing
node-based sigma-hole insertion fires and uses the typed epair (`H7→E_H7`, not generic
`E_h`) at `Lepair=1.2`. Verify bonded behavior of node-H (nbond=1 → no angular terms),
exclusion coverage of the new dummy pairs, and that the C++ `addSigmaHoles` semantics
(direction outward along the bond, per-host length bug noted in the review — check the
length actually passed) are mirrored. Rerun movie.
*Gate: ndum=8 for the water dimer (4 lone pairs + 4 sigma holes); dummy-host distances
1.2 Å stable; binding energy increases substantially.*

**S4. H2 isotropic correction (P2).**
Per user note H1/H2 are just modified amplitudes of the attractive/repulsive Morse
branches — the correction is the extra `eps*sHcorr*(w_i*w_j)*2*exp(-alpha(r-R0))` term
inside the existing Morse evaluation. Add in the fused evaluator + split real pass +
python oracle (+CPU in S5), amplitude weights already uploaded in srParams.z, `sHcorr=1`.
Validate by energy decomposition vs oracle. *Gate: oracle parity; movie binding approaches
reference-scan magnitude.*

**S5. CPU evaluator SR3+H2** in `MMFFsp3_loc.h`; restore the CPU/GPU parity chain.

**S6. Quantitative end-to-end check vs Paolo's scan oracle.**
Evaluate the H2O dimer at the exact scan geometries from `wb97m-split/H2O-A1_H2O-D1-y.xyz`
and compare energies against the reference `Etot` column — the first true quantitative
validation of the whole stack. Also rerun the relaxation movie; compare binding/O–O with
experiment (~−0.22 eV, 2.98 Å).

Order rationale: S1 first because everything builds on the kernel mixing being right;
S2 before S3 because sigma-hole typing depends on Paolo's type table being loaded;
S6 is the acceptance test. P6 deferred explicitly (document in ledger).

## Risks / open questions
- Node-hydrogen side effects: making H a node changes nnode/ncap layout, bonded kernel
  coverage (nodes carry angular terms — H has none at nbond=1, verify no NaN), and the
  nnode-divergence question inherited from A9/A10. Verify energies unchanged with sigma
  holes disabled before enabling them.
- C++ `addSigmaHoles` computes a per-host length but fails to pass it to the callee
  (noted in the implementation review) — check whether the python branch has the same bug.
- Whether sigma holes should interact with *their own host molecule* at all beyond 1–3
  (part of the deferred P6; for water everything is ≤1–3 so the milestone is unaffected).
- Reference Etot units/sign conventions in the scan files need decoding when S6 starts
  (values like `.321825` — likely Hartree interaction energies).
