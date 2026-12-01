---
type: ValidationReport
title: H-bond epair production validation — scan acceptance, angular restraints, and debugging postmortem
description: Comprehensive report of the water-dimer validation campaign (production GPU vs Paolo's FitREQ_PN fitting evaluator vs wb97m reference), the two major bugs found (Coulomb damping/Morse-exponent defaults, missing angular restraints on sigma holes), the force-assembly mechanics needed to debug them, open issues, and how-to-run pointers
tags: [FitREQ_PN, epair, sigma-hole, hydrogen-bond, validation, postmortem, OpenCL]
timestamp: 2026-12-02
status: validated-production-model, open-issues-listed
---

# H-bond epair validation report — scan acceptance & angular restraints

See the [production quality review](Hbond_epair_production_QC.md) for the assembly release blockers and independently recomputed scan metrics.

This is the closing report of the production-validation campaign for the FitREQ_PN hydrogen-bond
correction (epairs = lone-pair and sigma-hole charge-shift dummies) in FireCore's OpenCL MD.
It documents what was broken, how each bug was found, the exact mechanisms a future agent needs
to debug this pipeline, and what remains open. Write-up is intended to be sufficient for
review by an agent with no prior context on the campaign.

**Validated end state (water dimer, Paolo's production fit configuration SR3/SRcut=4.0/Lepairs=1.2/kMorse=1.6/H2):**

| test | result | reference |
|---|---|---|
| rigid scan z00 minimum (production GPU) | −0.1914 eV @ x0=2.00 Å | wb97m −0.1927 eV @ 2.00 Å |
| **port residual: production vs Paolo's fitref** | **RMS 0.0077 meV, max 0.0147 meV over x0<5 Å** | recomputed 2026-12-02 from the archived curves, aligned at the identical x0=20 Å point — see note below |
| model error: fitref vs wb97m (same window) | RMS 34.8 meV, max 134.2 meV | fit quality, NOT implementation — concentrated at short range/tail, shared identically by both evaluators |
| historical water relaxation | nonbonded energy −0.1946 eV, O–O 3.003 Å | The reported energy omitted bonded terms and monomer references. See the R2 follow-up below. |
| sigma-hole geometry after relaxation | e–H–O = 179.8–180.0° | (fit assumes exactly linear) |
| lone-pair geometry | X–O–X = 109.5–109.8°, X–O–H = 109.7–109.9° | tetrahedral |

> **Correction (R0.1, per the production QC review):** this table previously quoted "RMS 0.68 meV"
> for the port residual — an artifact of the imprecise shift alignment in `plot_scan_comparison.py`.
> Recomputed from `out_scan/scan_z00_comparison.dat` and `out_scan/scan_z00_fitref.dat` with exact
> frame matching (37 identical x0 coordinates) and each curve shifted by its own value at the
> identical x0=20 Å point, the true port residual is **0.0077 meV RMS** — float32-level agreement.
> The two residual classes must be reported separately: port residual (implementation correctness,
> ~0.008 meV) vs model error (fit quality vs DFT, ~35 meV, identical in both evaluators).

Review evidence (regenerable, gitignored): `tests/tMMFF/epair/out_scan/scan_z00_final.png`
(three-way curve + meV residual panel), `out_relax/water_dimer_relax_split.xyz` (81-frame movie,
lone pairs as `X`, sigma holes as `He`), `out_scan/scan_z00_comparison.dat` (raw curve data).

---

## 1. Problem 1 — rigid scan underbinding (~25%) — root cause: wrong default damping/exponent, NOT the fit

### Symptom

The production rigid scan of the water dimer (donor translated toward acceptor along the H-bond
axis, z00 orientation slice of Paolo's scan dataset) reproduced the wb97m reference curve shape
everywhere but with a nearly constant amplitude ratio of ~0.75–0.8: minimum −0.148 eV @ 2.10 Å
vs reference −0.193 eV @ 2.00 Å. A uniform multiplicative deficit in the attractive region.

### Investigation chain (in order — each step eliminated a hypothesis)

1. **Fit quality vs implementation error separation** — the decisive experiment. Paolo's own
   fitting evaluator (`FitREQ_PN.h` ctypes library, evaluation-only, no refitting) was driven
   with his production parameters on the same scan frames:
   **fitref reproduces wb97m almost exactly** (−0.1917 eV @ 2.00, ratio 1.08±0.20).
   Script: `tests/tMMFF/epair/eval_scan_fitref.py`. Conclusion: the fit is fine; the deficit
   is in our production evaluator. Harness caveats: the library must be rebuilt from source
   (stale `.so` had undefined `clearSamples`), and `fit.loadDOFSelection('data/dofSelection_run.dat')`
   must be called before use or the lib segfaults (cwd-relative path).
2. **Channel isolation** — zeroing `sEpairs`/`sHcorr` in *both* evaluators showed the deficit is
   identical with and without the SR epair channel: the SR channel was already correct; the entire
   deficit lived in the real–real baseline (Coulomb + Morse vdW).
3. **Epair geometry elimination** — production dummy positions are bit-identical to the reference
   reconstruction (probe: `tests/tMMFF/epair/probe_epair_geometry.py`; lone pairs ±0.98 out-of-plane
   z-lever 1.2 Å, sigma holes 1.2 Å beyond each H). Not the cause.
4. **Distance-resolved diff shape** — the deficit onsets at the repulsive wall edge and peaks in the
   attractive well: a Morse-parameter signature, not an additive offset and not a missing-pair signature.
5. **Root cause** — `MolecularDynamics.init_PN()` (`pyBall/OCL/MolecularDynamics.py` line 770)
   carried legacy development defaults **`Rdamp=1.0`, `alphaMorse=1.5`**, and neither the scan harness
   nor the movie driver overrode them:
   - `Rdamp=1.0` damps Coulomb to `1/sqrt(r²+1)` instead of exact `1/r` — 5–12% weaker electrostatics
     exactly at H-bond distances (r≈2–3 Å), and Coulomb is the dominant attractive term
     (−0.18 eV of the −0.19 eV total at the minimum, per the reference channel decomposition:
     vdW +0.063, Coul −0.180, Hcorr −0.006, Epairs −0.069).
   - `alphaMorse=1.5` vs Paolo's kMorse=1.6 — wrong Morse exponent, narrower/weaker attractive well.

### Fix and verification

`init_PN` defaults are now the production configuration
(`sr_model=3, SRcut=4.0, sEpairs=1.0, alphaMorse=1.6, Rdamp=0.0`). After the fix:
production scan matches fitref to **RMS ~1e-5 eV** (float32 noise) across the whole curve,
and relaxation improved from −0.162 eV/3.02 Å to −0.198 eV/2.98 Å (before angular restraints).
All oracle/validation harnesses pass explicit fixture parameters and were unaffected.

### Lessons

- **Configuration defaults are physics.** A default that was "fine for development" silently
  invalidated production physics; nothing crashed. When a kernel takes scalar physics parameters,
  the production values must either be the defaults or be asserted at init.
- **Channel isolation in BOTH evaluators** is the fastest way to localize a deficit to one energy
  channel without reading any kernel code.
- **The scan tail is a trap**: curves are zero-shifted at dissociation, so constant offsets are
  invisible — use unshifted comparisons or the distance-resolved diff shape.

---

## 2. Problem 2 — sigma holes swinging to ~150° instead of linear 180°

### Symptom

After the scan fix, relaxation converged well but the sigma-hole dummies sat at e–H–O angles of
138–163° — the only restraint on them was the radial bond spring (Kepair=10 eV/Å², rest 1.2 Å).
Nothing maintained the linear geometry the fit assumes.

### Root causes (two independent ones)

1. **Missing angular parameters**: angular terms in this force field are per-node
   (one stiffness+equilibrium for all neighbor pairs of a node, evaluated for every pair of the
   node's neighbors including dummies). Paolo's H types carried `Ass=180` but `Kss=0` — zero
   stiffness, no restraint. Lone pairs needed nothing: O1 already carries `Kss=5.99`, which is why
   they were always tetrahedral (X–O–X 109.6–109.8° even before this fix).
2. **Exactly-180° singularity in the kernel**: `evalAngleCosHalf`
   (`cpp/common_resources/cl/relax_multi.cl` line 120) divides by `4·cos(a/2)·sin(a/2) = 2·sin(a)`;
   at exactly linear construction geometry this is 0/0 → NaN in the first bonded step once any
   stiffness is nonzero. Fixed two ways: the angular evaluation is skipped entirely when stiffness
   is exactly zero (exact no-op, line 558 guard), and the division is epsilon-regularized
   (`+1e-8`, line 131).

   **Precision note (R0.3, per the QC review):** the epsilon regularization modifies the force
   denominator at finite angles too — negligibly (~1e-8 relative against an O(1) denominator)
   but strictly nonzero — and the zero-stiffness guard covers only the guarded call site in
   `getMMFFf4` (other callers of the shared helper, e.g. the `_bak` kernel, are unguarded).
   Legacy systems with Kss=0 are unaffected only because they never enter the evaluation at all.
   A measured legacy-force comparison on relevant paths is required before claiming preservation —
   this is tracked as part of QC-response R5.2/R2, which also evaluates replacing the
   regularization by direct differentiation of the simplified half-angle energy for linear equilibria.

### Fix

`tests/tMMFF/epair/Paolos_Data/AtomTypes.dat`: Kss=6.0 for all H types (typical H–X–H angular
stiffness scale; the sp1 carbon type already used 180°+Kss=3.88 as precedent). Angular parameters
reach the kernel as `apars[ia] = (cos(ang0/2), sin(ang0/2), 4·Kss, sin(Asp))` — note the **factor 4**
convention (ssK=24 for Kss=6). FD-verified exact at 150–179°.

### Verification

- Recoil force in `fneigh` on a 20°-displaced sigma hole: measured |F|=1.7365 eV/Å —
  exactly the numpy FD prediction; exactly zero at 180° construction.
  Probe: `tests/tMMFF/epair/probe_sigma_angle_force.py`.
- Relaxed water dimer: sigma angles 179.8–180.0°, reported nonbonded energy −0.1946 eV.
  The binding is slightly *shallower* than the pre-restraint −0.198 eV — physically correct:
  holes can no longer swing to over-optimize attraction beyond the fitted geometry, so production
  dynamics now matches the fitting constraint.

---

## 3. Force-assembly mechanics — what you must know to debug this pipeline

These are the non-obvious mechanisms that cost the most debugging time. See also
[GPU_nonbonded_host_pitfalls.md](GPU_nonbonded_host_pitfalls.md) for kernel-ordering,
buffer-layout, and readback-lag pitfalls — that doc is a prerequisite.

### 3.1 Recoil forces: two-stage assembly through `fneigh` (Newton's 3rd law without atomics)

To avoid racy scatter-writes, `getMMFFf4` (relax_multi.cl line 403) does **not** write forces onto
neighbor atoms directly. Instead each node atom writes recoil forces into its own slots of the
`fneigh` array (`fneigh[(iG + iS·nnode·2)·4 + ib]`, slots per node per neighbor, second half of the
array is for pi-orbitals). In a **later** kernel — `updateAtomsMMFFf4` (line 1093) — each atom
*gathers* its recoil contributions back via `bkNeighs` (back-neighbor indices, packed `ia*4+ib`,
built on CPU by `MMFF.make_back_neighs()` in `pyBall/OCL/MMFF.py`).

**Consequences for debugging:**
- After `run_getMMFFf4()` alone, `aforce` on capping atoms and dummies contains **nothing** —
  their forces exist only inside `fneigh` until the update kernel runs. A force probe must either
  run `run_updateAtomsMMFFf4()` (and accept that it also moves atoms / clamps forces) or read
  `fneigh` slots directly — the latter is the clean oracle and is what
  `probe_sigma_angle_force.py` does.
- `b_cap_neighs=False` in `make_back_neighs` does NOT disable recoil gathering — it only skips
  neigh-bookkeeping for caps. The back-neighbor entries are built regardless.

### 3.2 The Flimit clamp is applied BEFORE storing to `aforce`

In `updateAtomsMMFFf4` the force magnitude is clamped to `MDparams.z` (Flimit) and **then** stored
(`aforce[iav] = fe` — despite the misleading comment "store force before limit"). Probing forces
through `aforce` after update therefore reads clamped values (a dead giveaway: exactly 0.1 in
both probes regardless of displacement). The clamp does not affect equilibrium positions (net force
zero is invariant), only the dynamics path — but it makes magnitude verification through `aforce`
impossible. Use `fneigh` or set Flimit high.

### 3.3 Bonded energy is accumulated but NEVER written

`getMMFFf4` accumulates a local `E` (bonds, angles, pi terms) and then discards it —
`fapos[iav] += (float4){fa, 0}` writes force with zero energy channel. **There is no bonded-energy
readout in this kernel at all.** Energy-based validation of bonded terms is impossible without
kernel modification; use force-based FD oracles instead. Nonbonded kernels do write energy into
`aforce.w` — that is how the scan harness measures energies (it runs `run_nonbondPN` only,
no bonded kernel).

### 3.4 Angular evaluation includes dummy neighbors; exclusions are 1-2/1-3 only

- The angular pair loop iterates all neighbor pairs of each node — dummy neighbors included
  automatically. Sigma holes are restrained through their **host H node's** angle X–H–O.
- Exclusions cover 1-2 and 1-3 pairs. Intramolecular 1-4 pairs involving dummies
  (e.g. sigma-hole vs the *other* H of the same water, ~2.5 Å, inside SRcut) are **active** —
  this is per user decision and contributes real physics, but note the fitting oracle
  (FitREQ_PN `evalEnergyComponents`) evaluates **intermolecular (cross-fragment) pairs only**,
  so intramolecular epair terms are strictly a production-side addition. For the water dimer they
  net only +0.0157 eV; for larger molecules the beyond-1-3 intramolecular epair policy is
  undefined — see open issues.

### 3.5 H2 correction rides the Morse evaluation; REQ.w is the Hb channel

The isotropic H-bond correction (Paolo's iHbond=2) is implemented inside the D5 Morse+Coulomb pair
law in `cpp/common_resources/cl/relax_nonbond_pn.cl` lines 32–47:
`E_Morse = eps·(u² − 2·u·sH)` with `u=exp(−alpha·(r−R0))` and `sH = 1 − min(H,0)` where
`H = Hb_i·Hb_j` is premixed into `REQ.w` at upload. The correction is algebraically exactly an
amplification of the attractive Morse branch, active only for H<0 (donor Hb positive × acceptor Hb
negative). Dummies carry Hb=0 → sH=1 → uncorrected, automatically. Legacy kernels document `REQ.w`
as intentionally unused — in the PN kernels it is architecturally the Hb channel, same as in the
reference REQH layout. Oracle-validated (kernel-vs-python ~5e-6 in all 4 mode/model combinations).

### 3.6 SR3 epair channel

`EpairSR.cl` line 70 `getSR3_EF`: `E = H·sech(r/R0)·S(r/SRcut)` with cubic smooth cutoff
`S(x)=1−3x²+2x³`, mixing `H = REQ[e].w·REQ[a].w`, `R0 = REQ[e].x` — radius of the epair ONLY
(no additive mixing with the real-atom radius). Algebraically identical to the reference
(`FitREQ_PN.h`); validated against Paolo's evaluator to meV accuracy in the full-system scan.

---

## 4. Open issues, suspicious items, future work

Ordered by importance. Items marked [VERIFY] are unverified suspicions, not confirmed bugs.

1. **C++ host still carries the legacy D5 defaults** — `OCL_MM.h` line 59
   `GFFparams_pn{1.0f, 1.5f, ...}` (Rdamp=1.0, alphaMorse=1.5). It is overwritten from
   `ffl.Rdamp/ffl.alphaMorse` at line 1830, so correctness depends on what the C++ MMFF defaults
   are — [VERIFY] and align with the fixed python defaults (0.0/1.6). The scan validation was done
   through the python host only; the C++ multi-world host has not been re-validated since the fix.
2. **CPU evaluator lacks SR3+H2** (plan item S5) — `MMFFsp3_loc.h` still rejects sr_model≠4, so the
   CPU↔GPU parity chain is broken for the production model. This is validation infrastructure,
   not production physics, but it blocks the standard parity workflow.
3. **Intramolecular epair exclusion policy undefined beyond 1-3** (plan item P6, deferred) —
   for molecules larger than water, intramolecular dummy interactions beyond 1-3 are active in
   production but absent in fitting. **Policy note:** this is NOT an open decision — the master
   contract D3 (`doc/Tasks/HbondEpair/task_master.md`) already approved it: intramolecular SR is
   allowed with exactly the standard 1-2/1-3 exclusion mechanism, no molecule-ID machinery
   anywhere in the ABI. What remains open is *characterization* — quantifying the magnitude and
   effect of these terms on larger monomers (generalization plan G3). For water the effect is
   +0.0157 eV, small but not zero.
4. **Scan model error is fit quality, not implementation** — quantified 2026-12-02: fitref vs
   wb97m RMS 34.8 meV, max 134.2 meV over x0<5 Å, concentrated at short range; additionally the
   tail beyond ~4 Å goes slightly positive (~+2 meV at 10–20 Å) while wb97m stays slightly
   negative. Both evaluators share these residuals identically (port residual is only 0.0077 meV),
   so this is purely the fit's own error vs DFT. Relevant if the model is refit — NOT a production
   implementation issue.
5. **Bonded energy never written** (sec 3.3) — consider writing `E` into `fapos[iav].w` (or a
   dedicated energy buffer) so bonded energy validation and total-energy reporting become possible.
   Currently total-energy printouts in relaxation are nonbonded-only plus whatever other kernels add.
6. **Flimit clamp-before-store** (sec 3.2) — either fix the comment or store pre-clamp forces;
   the current state misleads every first-time reader.
7. **1e-7/1e-8 epsilon regularizations in evalAngleCosHalf** — FD-verified exact at 150–179°, but
   behavior extremely close to 180° (within ~1e-4 rad) is regularized rather than exact. Harmless
   for dynamics (force →0 there anyway) but documented here for completeness.
8. **Kss=6.0 for H types is chosen, not fitted** — the value mirrors typical H–X–H angular
   stiffness; Paolo fitted epair parameters with dummies at fixed ideal geometry, so no angular
   stiffness can be extracted from his data. If the restraint proves too stiff/soft in production
   dynamics (e.g. sigma-hole vibrational frequencies unrealistic), revisit.
9. **Dummy masses/dynamics** — epairs move as free particles on radial+angular springs; their mass
   and the FIRE integration of light fast dummies in production MD has not been characterized.
   [VERIFY] stability at production timesteps.
10. **Python builder anomaly note in GPU_nonbonded_host_pitfalls.md sec 5 is outdated** — the
    builder now correctly produces ndum=8 (4 lone pairs + 4 sigma holes) for the water dimer with
    `capping_atoms=set()`. The pitfall text still describes the old ndum=2 bug; kept as history but
    should not alarm future readers.

## 5. How to run (entry points)

All scripts live in `tests/tMMFF/epair/` (see its README.md for the full index); run from that
directory. Scan reference data live in the sibling repo checkout
`/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split/`.

| script | purpose |
|---|---|
| `relax_water_dimer_movie.py` | production relaxation of the water dimer, writes xyz movie + convergence plot — **the main demo** |
| `eval_scan_H2O.py` | rigid-scan acceptance test: production GPU vs wb97m reference, prints verdict + writes curve dat |
| `eval_scan_fitref.py` | same scan through Paolo's own fitting evaluator (fit-quality oracle, evaluation-only) |
| `plot_scan_comparison.py` | three-way plot production/fitref/wb97m + meV residual panel |
| `test_pbc_oracle.py` | kernel-vs-python-oracle parity for SR3/SR4/H2 in fused/split modes (the core correctness test) |
| `probe_sigma_angle_force.py` | recoil-force oracle probe for angular restraints via `fneigh` |
| `probe_epair_geometry.py` | verifies production dummy placement vs reference reconstruction |
| `paolo_sr.py` | shared module: Paolo xyz/AtomTypes.dat loaders, parameter injection — imported by the drivers |

Key input files: `tests/tMMFF/epair/Paolos_Data/mol_xyzs/H2O.xyz` (typed+charged molecule),
`tests/tMMFF/epair/Paolos_Data/AtomTypes.dat` (type table incl. O1/H7/E_H7 types and the Kss
angular stiffnesses). Production config: `md.init_PN(sr_model=3, SRcut=4.0, sEpairs=1.0,
mode='split'|'fused', idum0=..., ndum=..., Rdamp=0.0, alphaMorse=1.6)` — **the defaults are
now correct; do not silently override them back**.

## R2 follow-up — water relaxation and convergence

The historical −0.1946 eV is the dimer's nonbonded energy. The later +0.084 eV is its
total at a comparable endpoint. An independent double-precision CPU reconstruction,
using the builder's parameters and exact half-angle energies, gave +0.08459 eV total
after 400 damped steps, split into −0.19432 eV nonbonded and +0.27890 eV bonded. It found
four active π–σ terms. Referencing monomers frozen at the dimer geometry gave −196.40 meV
of interaction energy. Referencing separately relaxed monomers gave −193.64 meV at
that endpoint, including +2.76 meV of deformation. The oxygen angle terms vary with geometry.

The archived GPU log has samples only through step 19 and combines pre-move forces
with post-move positions. The CPU reconstruction exhibited uphill potential-energy
steps under the damped update. A tighter CPU minimization reached +0.07258 eV, about
12 meV below the 400-step endpoint. These are CPU checks of the energy interpretation.

The PN path now uses a shared force finalizer for evaluation and movement. It gathers
recoil, adds harmonic Cartesian restraints and z walls with their energy, and projects
π forces onto the tangent plane. The move clips only its local force and uses a separate
velocity-damping parameter. The movie evaluates at each saved geometry and gates the
final result on separate atom and π residuals. The PN linear-equilibrium angle evaluates
the analytic antiparallel limit. The sigma-angle, restraint, wall and π projection probe
passed on the NVIDIA GeForce GTX 1650. Both 400-step SR3 water runs passed, with final
energies +0.084302 eV (split) and +0.084307 eV (fused). Both reported atom and π residuals
of 0.00336 eV/Å and 0.00172 eV/rad, respectively, and O–O distance 3.0033 Å.

## 6. Crosslinks

- Prerequisite pitfalls doc: [GPU_nonbonded_host_pitfalls.md](GPU_nonbonded_host_pitfalls.md)
- Pre-implementation source audit: [Hbond_epair_implementation_review.md](Hbond_epair_implementation_review.md)
- Task plan with problem definitions P1–P6: [../Tasks/HbondEpair/production_completion_plan.md](../Tasks/HbondEpair/production_completion_plan.md)
- **Forward plans (2026-12-02):** [../Tasks/HbondEpair/generalization_plan.md](../Tasks/HbondEpair/generalization_plan.md) — any-molecule typing-driven setup + 199-pair scan matrix; [../Tasks/HbondEpair/production_qc_response_plan.md](../Tasks/HbondEpair/production_qc_response_plan.md) — remediation of the production quality review blockers
- Independent review: [Hbond_epair_production_QC.md](Hbond_epair_production_QC.md) — recomputed scan metrics (port residual 0.0077 meV RMS, correcting the 0.68 meV alignment artifact in this report), release blockers for the assembly optimizer
- Multi-agent campaign notes: [../Tasks/HbondEpair/task_master.md](../Tasks/HbondEpair/task_master.md) and `agent*.md` in the same folder
- Reference fitting implementation (sibling repo): `/home/prokophapala/git/FireCore-fitREQH/cpp/common/molecular/FitREQ_PN.h`, scan data `tests/tFitREQ_PN/wb97m-split/`
- Topical audit entry: [../topical_audit/nonbonding_forcefields.md](../topical_audit/nonbonding_forcefields.md) — section on epair/H-bond corrections
- FitREQ background: [FitREQ.md](FitREQ.md), [FitREQ_Paolo.guide.md](FitREQ_Paolo.guide.md), [ToDo_Fit_Hbond_GPU.progress.md](ToDo_Fit_Hbond_GPU.progress.md)
