# Paolo correspondence validation — HBond_MD bundle (2026-12-23)

Validation of the production GPU engine against Paolo Nicoliny's final H-bond model using the independent
float64 reference (`FireCore-fitREQH` repo, `libFitREQ_PN_lib.so`, built from `cpp/libs/Molecular/FitREQ_PN_lib.cpp`).
Bundle: `tests/HBond_MD/` (final_dofs.dat, to_python.txt config, 10 typed+charged monomers, reply letter).
Harness: `tests/tMMFF/epair/test_paolo_validation.py` + `test_fp32_fp64_fixed_geometry.py`, reference oracle `fitref_oracle.py`.
Artifacts: `tests/tMMFF/epair/out_paolo_validation/` (channels.dat, img_channel_parity.png).

## Verdicts

| # | check | result | numbers |
|---|-------|--------|---------|
| 1 | isolated molecule: correction zero intramolecularly | **FAIL (design deviation, not engine bug)** | H2O +1.25 meV, HCONH2 +3.53, C4H3NO2 +3.18, HCN -0.95, NH3 +0.70, HCOOH -0.29 meV; C5H5N/CH2NH/C4H5N/CH2O exactly zero |
| 2+3 | frozen dimer scans, energies per channel | **PASS** | 80 site-pairs x 55 geometries = 4400 frames; max site-position diff 4.3e-7 A (tol 1e-3); max per-channel energy error 0.0161 meV vdW, 0.001 Coul, 0.0004 H2, 0.0003 SR (tol 0.1 meV) |
| 4 | N/H site geometry | **PASS** | lone pairs at r=1.2000 A exactly; pyridine N in-plane (0.00 deg), HCN collinear (180.0), NH3 symmetric 114.2 deg; C4H5N/C4H3NO2/HCONH2 nitrogens correctly have NO lone-pair site (final_dofs v2: N5/N6/N7 ne=0) |
| 5 | Cartesian forces on real atoms + chain rule vs FD of Paolo energy | **PASS** | 8 diverse dimers: max |MD-FD| = 0.7-3.5e-7 eV/A (tol 1e-3); control: dropping site forces would err 0.05-0.24 eV/A |
| 6 | fp32 vs fp64 at fixed geometry | **PASS** | max |F32-F64| 3-7e-6 eV/A, dE ~1e-5 eV — fp32 noise floor far below the 1e-4 eV/A convergence target |

The engine implements Paolo's intermolecular model exactly (1e-7 eV/A forces, 0.016 meV energies) **when the
auxiliary sites sit at their constructed positions**. Deviations come from two scope decisions in how the
correction is deployed in production MD, not from implementation errors.

## Finding A — the correction acts intramolecularly (check 1 FAIL)

Paolo's fit is purely intermolecular: the correction must be exactly zero for an isolated molecule, and his
letter states intramolecular application is an extension requiring an explicit 1-2/1-3/1-4 exclusion spec.
Our engine applies it to nonbonded same-molecule pairs (meV-scale in the 10 monomers). This is deliberate —
xylitol's internal H-bond network needs it — but it is unvalidated, and the exclusion topology (which
same-molecule pairs count) has never been specified or checked. **Open decision for Prokop/Paolo.**

## Finding B — ice-water strain decomposition (Paolo's Q4 reproduced)

Ice-builder water (O-H 0.9572 A, tetrahedral 109.47 deg) carries +8.72 eV of intramolecular strain,
decomposed per-term: pi-sigma alignment on oxygen **+8.58 eV** dominates everything (O angles +0.136,
O-H bonds +0.007, site-host +0.001, H angles +0.001). Even Paolo's own relaxed H2O input carries +0.795 eV.
The pi-alignment stiffness fights the molecular geometry intramolecularly — consistent with Finding A and
with Paolo's position that auxiliary-site angular stiffness was never part of the fit.

## Finding C — stiff-particle sites drift off their construction geometry (the central production risk)

> **CORRECTION 2026-12-23: Finding C is wrong, except for HCOOH..HCOOH.** The test took the nearest atom as the host of a site; in an H-bond the site is
> nearer to the partner atom, so donor and acceptor sites were swapped. With hosts from the topology (`test_fp32_fp64_fixed_geometry.py` fixed) the sites stay
> within 0.013 A and the interaction energy changes by 0.4-2.8 meV (<= 1 %) for the first four dimers. Only HCOOH..HCOOH deviates: O4 sites rotate by 26 deg,
> -517.4 -> -643.4 meV (stronger, not weaker). The table, the virtual-site recommendation and open points 2 and 4 below rest on the wrong numbers.
> Correct table: `paolo_validation_2026-12-23.md`.

Paolo's fit assumes sites at fixed Lepairs=1.2 A reconstructed from the host frame (virtual sites); site
positions have no independent DOF in the fit. Production MD integrates them as independent particles held
by stiff springs. Measured consequence (`test_fp32_fp64_fixed_geometry.py`, relaxed dimers, same real atoms):

| dimer | site drift max [A] | collapsed length [A] | interaction energy change | all in SR |
|-------|--------------------|----------------------|---------------------------|-----------|
| H2O..H2O | 0.387 | 0.82-0.87 | -210.5 -> -182.3 meV (+28) | -86.1 -> -57.8 |
| C5H5N..H2O | 0.386 | 0.83-0.85 | -249.4 -> -185.7 meV (+64) | -156.3 -> -92.6 |
| HCN..HCN | 0.215 | 0.99 | -201.5 -> -182.0 meV (+20) | -95.1 -> -75.6 |
| HCONH2..HCONH2 | 0.469 | 0.74 | -563.4 -> -441.4 meV (+122) | -264.8 -> -142.8 |
| HCOOH..HCOOH | 0.702 | 0.61-0.62 | -517.4 -> -363.6 meV (+154) | -320.3 -> -166.6 |

Spring relaxation lets the mutually-attracted sites collapse toward each other (length 1.2 -> 0.6-0.9 A,
rotations up to 26 deg), weakening the SR attraction by 10-30%. **The relaxed production model is not the
fitted model.** Note: the drift above is measured in energy-minimization relaxation; in finite-T MD the
springs restrain it partially, but the systematic bias direction is the same.

Resolution path Paolo recommends: virtual sites — reconstruct site positions from the host frame each step
and transmit forces by the chain rule. Check 5 proves the production per-particle forces are exactly
consistent with that reconstruction (the test applies J^T F_site manually and matches FD to 1e-7 eV/A),
so a virtual-site kernel needs no new physics — only the reconstruction + chain-rule transmission instead
of the spring integrator. This is the single most important design decision now open.

## What the bundle answers (email questions of 2026-12-21)

- Final fitted parameters: yes — final_dofs.dat v2, integrated as `Paolos_Data/EpairTypes.dat` (v1 archived).
  Key change: N5/N6/N7 (amide/pyrrole/nitro N) have NO lone-pair site (ne=0), verified correct in check 4.
- Global config: yes — ihbond=2, SR3-sech model (iepairs=3), lepairs=1.2, kmorse=1.6, srcut=4, undamped Coulomb.
  Loader `paolo_sr.py` validates these strictly.
- Typing + RESP charges of the 10 monomers: yes — typed xyzs in `tests/HBond_MD/mol_xyzs/`.
- Interaction semantics: yes — real-real get vdW+Coulomb+H1/H2; real-auxiliary ONLY the anisotropic SR;
  aux-aux nothing. SR is epair-site<->real-atom (not lp<->sigma-hole). Verified numerically in checks 2+3.
- Ice density: reframed — not a fit target; a transferability test.

## What remains unanswered / open

1. **Xylitol and nucleobase typing+charges** — nothing from Paolo for the production targets; the 10 monomers
   are the validation set only. Xylitol typing remains our own extrapolation.
2. **Virtual sites vs stiff particles** — decision needed (Finding C). Virtual-site reconstruction is the
   fitted model; stiff-particle MD is an unvalidated approximation with measured 10-30% SR error after relaxation.
3. **Intramolecular exclusion spec** — 1-2/1-3/1-4 rules for same-molecule correction pairs (Finding A).
   Needed for xylitol regardless of the virtual-site decision.
4. **Kepair/angular stiffness** — never part of the fit; the +8.6 eV ice-water pi-sigma strain is an artifact
   of intramolecular deployment. If virtual sites are adopted, these stiffnesses vanish from the model entirely.
5. **fp32 noise floor** is fine (check 6) — no action needed.
