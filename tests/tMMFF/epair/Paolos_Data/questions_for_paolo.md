# Questions for Paolo — what we need to deploy the FitREQH parameters in production

Context: we received your email with the "big" parameter set (H1–H8, N1–N7, O1–O4 with `.H` real weights and `E_*` `.R`/`.H` epair amplitudes) plus the new `ElementTypes.dat`/`AtomTypes.dat`. The FireCore implementation (GPU kernels + host) is complete and validated against the fitREQH reference semantics, so we are now blocked purely on *provenance of the fit configuration* — the amplitudes are only valid together with the exact setup they were fitted in.

Below: what we found in the fitREQH branch, what we could not find, and exactly what we need.

---

## 1. What we found locally (please correct anything wrong)

From `tests/tFitREQ_PN/` in the fitREQH branch:

| item | evidence | value |
|---|---|---|
| SR model | `01-run_serial.sh`: `EPs=('SR4')` | **SR4**, exponents m=n=2 |
| SR4 cutoff | same file: `SR4cuts='1.5'` (commented scan: 1.0/1.5/2.0) | **1.5 Å** in that script — is this the final value? |
| lever arm `Lepairs` | same file: `Lepairss='0.5'` (commented scan 0.0–2.0); but `FitREQ_PN.h` line 508 default is **1.0 Å** | ambiguous — see questions |
| base model | same file | Morse, kMorse/alpha = 1.7, point Coulomb |
| mixing rules | `FitREQH` review of `FitREQ_PN.h` | SR4: `A = sEpairs·REQ[e].x·REQ[a].w`, `B = sEpairs·REQ[e].w·REQ[a].w`, both epair x/w are **energy amplitudes** (no spread radius in SR4; radial scale = global SRcut) |
| interaction selection | porting notes | epair×real only; epair×epair skipped; dummy–dummy zero |
| scan-time water charges | `wb97m-split/H2O-A1_H2O-D1-y.xyz` 5th column | O = **−0.67931**, H = **+0.339655** — but these are scan-input charges, not necessarily the final fitted/RESP ones |
| scan-time typing | same file | `O_3`, `H_O` — the *old* type names, not the numbered H1–H8/O1–O4 |
| sign conventions | your AtomTypes.dat comments | H_SR positive for H/E_H types, negative for N/O acceptors — consistent with the email values |

Also confirmed from the branch: the scan systems are donor/acceptor role scans (`H2O-A1`, `H2O-D1`, … along y/z), and the fitted DOFs are per-type (R,E,Q,H components) per `dofSelection_H2O.dat` — in that file no Q component was fitted for water, suggesting charges were **fixed** during at least that fit.

## 2. What we could NOT find locally

- No fit output/result files exist in the branch — nothing matching the emailed numbers (searched e.g. `0.595195513569`). So the **final fit configuration** (lever arm, cutoff, scaling factors) that produced the emailed parameters is unknown to us.
- No mapping from the numbered types **H1–H8** (and O1–O4, N1–N7) to chemical meaning. In the scan data the types are still the old names (`H_O`, `O_3`...). Which numbered type is water's H? Which is hydroxyl/amine/carbonyl H? Same for O1 vs O2 (both annotated `# O_3`) and N1–N7.
- No per-type RESP/fitted charges for production. We will **not** use generic or arbitrary charges — we need the actual charge values the model was fitted with.
- Whether sigma-hole sites (`E_H*`) on hydrogens are part of the production model as fitted (we assume yes — placed at `Lepairs` beyond the H, opposite the X–H bond — please confirm), and whether they use the same lever arm as lone-pair epairs.
- Confirmation that dummy/epair **charges are exactly zero** in the fitted model (only SR interaction, no Coulomb on dummies).

## 3. What we need from you — the complete list

### 3.1 Per-molecule example files (the most valuable single deliverable)

**2026-12-04 update — nucleobases:** We still have **no** Paolo typed+charged AT/CG (or A/T/C/G)
files. Repo stopgap: `mol_xyzs_scale/{CG,AT}_pair.xyz` from real WC geometries +
`epair_system._assign_paolo_nucleobase_types` (heuristic `N3`/`O3`/`H5`…, rough Q). That is
**not** a substitute for your H1–H8 / N1–N7 / O1–O4 + RESP files. Please send those first if
possible — one file per base or AT/CG pair in the format below.

One `.xyz` file per molecule, single geometry, with **explicit final types** and **per-atom RESP/fitted charge in the 5th column**, e.g. for water:

```
3
# comment
O_3   x y z   Qresp
H7    x y z   Qresp
H7    x y z   Qresp
```

(exact type names as they appear in the big AtomTypes.dat — i.e. the numbered types like `H7`, `O1`, not generic `H`/`O`). Molecules we most care about — the training/test set:

**H2O, NH3, HCOOH, HCONH2, CH2O (formaldehyde), pyridine, pyrrole, maleic anhydride**, plus whatever else was in the fit set

**2026-12-20 addition — xylitol:** we currently use a locally generated `xylitol_paolo.xyz` (heuristic types
O2/H8, heuristic charges neutralized to zero net) — explicitly **not** Paolo RESP. Hydroxyl-rich
polyols are the exact chemistry where intramolecular vs intermolecular H-bond competition matters,
so heuristic charges are not good enough for quantitative validation. Please include **xylitol**
(or any polyol you fitted) in the per-molecule typed+charged files above. Same question applies to
the H1–H8 chemical mapping: our guess assigns H8 to hydroxyl H — confirm or correct. (we saw scan names for **C4H3NO2, C4H5N, CH2NH, HCN, HF, HCl, HBr** — include any you have).

These files answer typing + charges in one shot, unambiguously, and serve directly as our validation fixtures.

### 3.2 The global fit configuration used for the emailed parameters

- `Lepairs` (dummy–host distance; we know you optimized it — what is the final value?)
- `SRcut` for SR4 (same for all types? value?)
- global scales: `sEpairs`, `sCoul`, `svdW`, `sHcorr` (and whether the Hcorr real–real term is active in production)
- base vdW: Morse with alpha/kMorse = ? and the Coulomb damping form
- spring stiffness for the epair attachment in production MD (Kepair — was a specific value validated?)
- confirmation: epair charges exactly zero; sigma holes on donor H active with typed `E_H*` sites

### 3.3 Type assignment rules

- The chemical meaning of H1–H8 (which is water-H, hydroxyl-H, amine-H, amide-H, carbonyl-adjacent, …). Same for N1–N7 and O1–O4 — or better: the assignment is already answered by 3.1 if the example files cover all types.
- Are types assigned purely by local bonding (element + hybridization + neighbors), or can they be role-dependent?

### 3.4 Reference-data provenance (lower priority, for extending the set)

- Which method/basis produced the scan reference energies (wb97m? which basis?) — in case we need to fit additional molecules later.

---

## Why we ask instead of guessing

The SR amplitudes couple nonlinearly to lever arm, cutoff, and charges: the same dimer geometry produces different epair-involved pair distances for different `Lepairs`, so amplitudes fitted at one lever arm are quantitatively wrong at another. Likewise the H-bond geometry/energetics at equilibrium is dominated by the electrostatics, so charges must be exactly those of the fit. We would rather have one precise answer set than silently produce wrong physics — our oracle harnesses (frozen-geometry parity vs your reference implementation) are ready and will verify the integration end-to-end within minutes once we can type and charge the test molecules correctly.

*Prepared 2025-12-01, FireCore prokop branch, HbondEpair/FitREQ_PN integration campaign.*
