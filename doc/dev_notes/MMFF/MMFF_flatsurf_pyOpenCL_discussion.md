# USER

Aha, this is serious problem? Why we do not run non-bonede interactions? is it because we had some problem (it was not working) or because you think we do not want? we definitely want non-boned interactions otherwise there is no collision (pauli repulsion) between molecules. This simulation is basically about packing the molecules in the given lattice so steric hinderance is essential, as well as elesticity of the molecules.

Analyse this reading the chat history and reading our notes in @MMFF_flatsurf_pyOpenCL_progress.md  

---

# GPT-5.1-Codex

Short answer: we intentionally ran bonded-only + surface for the DiTetraceno tests to isolate the NaN issue; we did NOT enable non‑bonded (LJ/Coulomb) in those runs. It was not a design choice to drop sterics—just a debugging simplification. We should re-enable non‑bonded now.

Details (from code/tests and notes in `@doc/dev_notes/MMFF/MMFF_flatsurf_pyOpenCL_progress.md`):

- The current DiTetraceno runs call only [run_cleanForceMMFFf4()](cci:1://file:///home/prokop/git/FireCore/pyBall/OCL/MolecularDynamics.py:395:4-404:27), [run_getSurfFlat()](cci:1://file:///home/prokop/git/FireCore/pyBall/OCL/MolecularDynamics.py:406:4-439:27), and [run_getMMFFf4()](cci:1://file:///home/prokop/git/FireCore/pyBall/OCL/MolecularDynamics.py:375:4-377:27) (bonded). No `getNonBond` kernel is dispatched, so there is no Pauli/LJ steric term between molecules.
- We did this to prove stability of bonded + surface after fixing PBC shifts, fneigh sizing, and buffer zeroing. Non‑bonded was never turned back on.
- Steric packing (Pauli/LJ) and electrostatics are therefore missing; surface + bonds alone cannot prevent interpenetration in multi‑molecule packing.

What to do next:
1) Re-enable the non‑bonded kernel in the pyOpenCL loop: dispatch the appropriate `getNonBond_*` kernel before [run_updateAtomsMMFFf4()](cci:1://file:///home/prokop/git/FireCore/pyBall/OCL/MolecularDynamics.py:383:4-385:27). In the Python path this is typically [run_getNonBond_GridFF_Bspline](cci:1://file:///home/prokop/git/FireCore/pyBall/OCL/MolecularDynamics.py:367:4-369:27) or `run_getNonBond_Bspline` depending on the kernel you target.
2) Ensure exclusions are correct: bonded neighbors should be excluded from LJ/Q (exclusion list) and PBC shifts now correct (`neighCell` zero-shift fix).
3) Retest with the same parameters (`dt=0.001`, `damp=0.1`, nPBC=(1,1,0)), first single-molecule, then multi-molecule packing, watching for blow-ups.
4) If using Pauli only (no charges), set Q=0 in REQs; otherwise include Coulomb with proper charges.

If you want, I can prepare a patch to (a) insert the non‑bonded call in the DiTetraceno test harness and (b) confirm the correct kernel and args.

---

# USER

so you are saying there were NaNs, so it was not working. We MUST repair it. But on the way there we perhaps should work with smaller simpler molecules, I think one problem was periodic boundary conditions. We can check if the PBC shift with nPBC=(1,1,0) works correctly, if the atoms are not clasing or are not too close. The best way is instrument the kernel to print the geometry including positions of the PBC images to see if some neighbors are to close (save it to .xyz so I can review it), aslo you can directly pu there some print which print pairs of atoms which are too close (<2A-3?) and which are not bonded.

for testing we should first try relaxation of dmall molecule like @formaldehyde.mol2  in periodi cell and only the approach to large system like @DiTetracenoHelice_conf1.mol2 

now prepare comprehensive plan.

---

# GPT-5.1-Codex

Plan moving forward (as requested):

1) Small PBC test with non‑bonded ON (formaldehyde):
- Re-enable the non‑bonded kernel in the pyOpenCL loop (run_getNonBond_* before updateAtoms) for a small cell of `@cpp/common_resources/mol/formaldehyde.mol2` with nPBC=(1,1,0), dt=0.001, damp=0.1.
- Confirm stability (no NaN) and log max|F|.

2) Inspect PBC geometry and close contacts:
- Instrument the small test to dump an XYZ of all atoms plus their PBC images for the active nPBC set, so we can visually inspect.
- Add a diagnostic that lists non‑bonded pairs (not bonded/excluded) closer than a threshold (start with 2.5–3.0 Å) with their distances and the PBC shift used. Output to a text log.

3) Scale up to DiTetracenoHelice with non‑bonded ON:
- After the small test is clean, run the same kernel sequence (surface + bonded + non‑bonded) on `@tests/tMolGUIapp/DiTetracenoHelice_conf1.mol2` with nPBC=(1,1,0), dt=0.001, damp=0.1, trajectory every 100 steps.
- Monitor for NaN and collect any “too-close” pair reports.

Notes:
- The NaNs we saw previously were due to PBC shift index (fixed) and missing zero-inits; the non‑bonded path was disabled only for debugging. We should re-enable it now to restore sterics.
- We’ll start with a simple lattice (formaldehyde_rhombic.mol2 or diacetylene_z.mol2) to validate PBC shifts and exclusions before large systems.

If you want, I can draft the specific code changes (which kernel call to add in the loop, plus the XYZ/close-pair logging) for you to apply.

---

# USER

I reviewed the generated trajectroy files and they are totally wrong, I think they are wrong because they incorectly assing types, represeting the carbonds like sp3 rather then sp2 (C_R aromatic) so benzene ring go out of plan. Perhaps we can test this just on benzene for simplicity. I know that I was able to relax this molecule with CPU, so I do not know why this GPU pyOpenCL type assinglement does not work proerly again, I was thinking we already solved that !!!

look what is the problem probably the problem is in @MMparams.py @MMFF.py before passing it to @MolecularDynamics.py 

look how it is properly done in @MolWorld_sp3.h 
MolWorld_sp3::makeFFs()
MolWorld_sp3::makeMMFFs()
and @MMFFBuilder.h 
toMMFFsp3_loc

we need to reproduce this type assignment we have already doing rigorous test there@test_MMFF_ocl_parity.py @test_MMFF_multi_parity.py @test_MMFFsp3_pyOCL.py 
so I do not understand why it is not working again !

review the referenced files and tell me what is the possible problem and what exactly to check 
lets use @benzene.mol2 for check as it is much smaller than @DiTetracenoHelice_conf1_out_new.mol2 
but problem can be also that @DiTetracenoHelice_conf1_out_new.mol2 does not have probaly assinged types? 

we can try @benzene-C.mol2 to see if this is the problem


---

# GPT-5.1-Codex


Likely root cause: the Python OCL path never re-derives atom types/bond orders; it trusts the Mol2 atom “type” string verbatim. [initAtomProperties()](cci:1://file:///home/prokop/git/FireCore/pyBall/OCL/MMFF.py:22:0-59:37) in [pyBall/OCL/MMFF.py](cci:7://file:///home/prokop/git/FireCore/pyBall/OCL/MMFF.py:0:0-0:0) just looks up `mol.enames[i]` in `atom_types` and falls back to npi=0 (sp3) if it doesn’t match. It also only has a tiny `PI_HINTS` map keyed by explicit type names (`C_2`, `C_R`, …). There is no aromatic/ar/sp2 inference like in the C++ builder.

Concrete symptoms from the inputs:
- [cpp/common_resources/mol/benzene.mol2](cci:7://file:///home/prokop/git/FireCore/cpp/common_resources/mol/benzene.mol2:0:0-0:0) uses `C.ar` atom names. There is no `C.ar` entry in `AtomTypes.dat`, so all carbons become “not in atom_types -> node with npi=0” → sp3 geometry.
- [cpp/common_resources/mol/benzene-C.mol2](cci:7://file:///home/prokop/git/FireCore/cpp/common_resources/mol/benzene-C.mol2:0:0-0:0) uses plain `C` and `H`. `C` exists, but it is sp3 in AtomTypes.dat; again npi=0, so the ring buckles.
- The DiTetracenoHelice `*_out_new.mol2` likely has plain `C`/`H` as well, so all carbons are treated sp3.

How C++ does it:
- `builder.assignTypes()` (and UFFBuilder’s `assignUFFtypes` with ring/aromatic detection) uses bond orders (including “ar” = 1.5) to set atom types (`C_R`, `N_R`, etc.) and ensures each aromatic atom has a 1.5 bond; see `assignUFFtypes_checks` in `UFFbuilder.h`.
- Then [toMMFFsp3_loc](cci:1://file:///home/prokop/git/FireCore/pyBall/OCL/MMFF.py:348:4-647:31) exports the already-resolved types and the correct npi counts.

What to check right now:
1) Print the distinct `mol.enames` after loading benzene.mol2 / benzene-C.mol2 in the Python pipeline; you’ll see `C.ar` or `C` instead of `C_R`.
2) Print the available keys in `MMFF.atom_types` (from AtomTypes.dat): e.g., `C_R`, `C_2`, `C_3`, etc. Neither `C` nor `C.ar` matches the aromatic types.
3) Verify `npi_list` from [initAtomProperties](cci:1://file:///home/prokop/git/FireCore/pyBall/OCL/MMFF.py:22:0-59:37) for benzene: it will be all zeros (or hints only if names are exactly in PI_HINTS).
4) Check bond order parsing: the Python path currently ignores Mol2 bond order tokens (including “ar”). Without bond orders, you cannot infer sp2/aromatic.

Recommended fixes (minimal, before porting full C++ logic):
- Add an alias map before calling [initAtomProperties](cci:1://file:///home/prokop/git/FireCore/pyBall/OCL/MMFF.py:22:0-59:37), e.g., map `C.ar` -> `C_R`, `N.ar` -> `N_R`, `C.2` -> `C_2`, `C.3` -> `C_3`, etc.; optionally map plain `C` with 3 neighbors to `C_R` for known aromatic molecules.
- Extend `PI_HINTS` to include the Mol2-style names (`C.ar`, `N.ar`) or to use element + neighbor count when atom type lookup fails.
- Parse Mol2 bond order field: if “ar” or order==2, set atom type to sp2/aromatic and bond order 1.5/2.0 for angle defaults and Ksp/Kpp. Even a lightweight rule (“any atom with two or more ar bonds -> C_R/N_R”) will keep benzene planar.

Tests to run after patch:
- Load [cpp/common_resources/mol/benzene.mol2](cci:7://file:///home/prokop/git/FireCore/cpp/common_resources/mol/benzene.mol2:0:0-0:0) through the Python OCL build, log `npi_list` and resulting geometry; it should stay planar with npi=1 per carbon.
- Do the same for [benzene-C.mol2](cci:7://file:///home/prokop/git/FireCore/cpp/common_resources/mol/benzene-C.mol2:0:0-0:0) (after aliasing `C`→`C_R` or detecting sp2 by neighbors).
- Re-run a tiny relaxation of benzene and a short DiTetracenoHelice run to confirm the ring stays planar and surfaces behave.

If you want me to implement the alias + aromatic handling in the Python path, switch to Code mode and I’ll add the mapping and optional bond-order parsing around [initAtomProperties()](cci:1://file:///home/prokop/git/FireCore/pyBall/OCL/MMFF.py:22:0-59:37) and the Mol2 loader.

---

# USER


OK, I thik what is stupid while we have types in @DiTetracenoHelice_conf1_out.mol 
``mol
624720  0  0  0  0  0  0  0  0999 V2000
   24.5247    4.6361    1.4469 C_R 0  0  0  0  0  0  0  0  0  0  0  0
   23.7597    5.8020    1.2499 C_R 0  0  0  0  0  0  0  0  0  0  0  0
   25.8866    4.6863    1.3772 C_R 0  0  0  0  0  0  0  0  0  0  0  0
``
we lost them in @DiTetracenoHelice_conf1_out_new.mol2 
``
@<TRIPOS>ATOM
      1 C          24.5247    4.6361    1.4469 C       1  UNL1        0.0000
      2 C          23.7597    5.8020    1.2499 C       1  UNL1        0.0000
      3 C          25.8866    4.6863    1.3772 C       1  UNL1        0.0000
``

perhaps our conversion is stupid, we should modify the conversion using @AtomicSystem.py to preserve these types

---

# GPT-5.1-Codex


You’re right—the conversion step dropped the atom types. The `.mol` has `C_R` etc., but the generated `.mol2` rewrote them to plain `C`, so the Python OCL path treats everything as sp3.

Where this happens:
- [atomicUtils.loadMol()](cci:1://file:///home/prokop/git/FireCore/pyBall/atomicUtils.py:1254:0-1366:62) reads the V2000 `.mol` and stores `enames` correctly (`C_R`, …).
- [AtomicSystem.save_mol2()](cci:1://file:///home/prokop/git/FireCore/pyBall/AtomicSystem.py:101:4-105:71) calls [au.save_mol2(es, apos, bonds, ...)](cci:1://file:///home/prokop/git/FireCore/pyBall/atomicUtils.py:1797:0-1861:95) with `es` = `self.enames`. That should preserve names if `enames` are correct.
- The loss likely occurred in [scripts/mol_to_mol2_with_lvs.py](cci:7://file:///home/prokop/git/FireCore/scripts/mol_to_mol2_with_lvs.py:0:0-0:0) (or any inline conversion you ran), which may have rebuilt names or used `simple_names=True`, or read a `.mol` that had already lost types.

What to fix/check:
1. Open [tests/tMolGUIapp/DiTetracenoHelice_conf1_out.mol](cci:7://file:///home/prokop/git/FireCore/tests/tMolGUIapp/DiTetracenoHelice_conf1_out.mol:0:0-0:0) with [AtomicSystem](cci:2://file:///home/prokop/git/FireCore/pyBall/AtomicSystem.py:17:0-988:78) and call [save_mol2](cci:1://file:///home/prokop/git/FireCore/pyBall/atomicUtils.py:1797:0-1861:95) directly with `simple_names=False` and a `#lvs ...` comment; verify the output keeps `C_R` etc.
2. Inspect [scripts/mol_to_mol2_with_lvs.py](cci:7://file:///home/prokop/git/FireCore/scripts/mol_to_mol2_with_lvs.py:0:0-0:0): ensure it does NOT strip names. The safe flow is:
   ```python
   mol = AtomicSystem(fname=src_mol)          # keeps enames from .mol
   mol.save_mol2(dst_mol2, comment="#lvs ...", simple_names=False)
   ```
   Avoid any renaming or `simple_names=True`.
3. If [save_mol2](cci:1://file:///home/prokop/git/FireCore/pyBall/atomicUtils.py:1797:0-1861:95) were ever called with `simple_names=True`, it would split on `_` and drop suffixes. Make sure all conversions use `simple_names=False` (default).
4. Reconvert conf1/conf2 from their `.mol` sources to new `_out_preserve.mol2` (with lattice) and re-run. Use those as inputs so types survive.

Next actionable steps you can take (once in Code mode):
- Patch [scripts/mol_to_mol2_with_lvs.py](cci:7://file:///home/prokop/git/FireCore/scripts/mol_to_mol2_with_lvs.py:0:0-0:0) to guarantee it preserves `mol.enames` as-is (no splitting).
- Re-run the conversion to produce `DiTetracenoHelice_conf1_out_preserve.mol2` (and conf2).
- Test benzene with [benzene.mol2](cci:7://file:///home/prokop/git/FireCore/cpp/common_resources/mol/benzene.mol2:0:0-0:0) (has `C.ar` types) and ensure Python OCL keeps `C.ar` names; if desired, add an alias map (`C.ar` -> `C_R`) in the Python MMFF path to be robust.

Let me know and I’ll apply the conversion fix and regenerate the mol2 files.

---

# USER

Now implement what is needed, and make sure we have proper type and proper angle assingment (aromatic sp2 carbons should have angles 120deg not 109deg of sp3, there are only few C_3 sp3 carbons in @DiTetracenoHelice_conf1_out.mol and other are aromatic C_R sp2.

If there is problem with that test it on something simple like benzene @benzene-C.mol2 @benzene.mol2 

When you resolve the type assingment rerun it and check if it really considerably relaxes and sick to the substrate, if not make interaction with substrate (Hamacker constnt) stronger


GO! do not stop prematurelly, do as much as possible, then give comprehesive report. I expect to get relaxed geometry with molecules sticking to flat hamacker surface. 
GO!

---

# GPT-5.2 Low


## What I changed (and why)

### 1) `.mol2` writer was destroying types
In `pyBall/atomicUtils.py:save_mol2()` the code was doing:
- [atom_type.replace('.', '_')](cci:1://file:///home/prokop/git/FireCore/pyBall/atomicUtils.py:630:0-645:16)
- `split('_')[0]`

So `C_R`, `H_ene`, `C.ar` were being collapsed to plain `C`/`H` in the **atom name** field (and sometimes also via `simple_names=True` in the converter). That guarantees sp3-like typing on the GPU path.

Fix:
- **Stop stripping**. Now [save_mol2()](cci:1://file:///home/prokop/git/FireCore/pyBall/atomicUtils.py:1815:0-1878:95) writes `ename = atom_type` verbatim.

### 2) `.mol` loader was also destroying types
In `pyBall/atomicUtils.py:loadMol()` we were doing `sym_raw -> sym -> enames.append(sym)` so `C_R` became `C`.

Fix:
- Keep full token (normalized `.`→`_`) in `enames` so `.mol` preserves `C_R`, `C_3`, `H_ene`, etc.
- Still derive element for `Z` using the prefix (`C`, `H`, …).

### 3) `.mol -> .mol2` converter was explicitly stripping types
[scripts/mol_to_mol2_with_lvs.py](cci:7://file:///home/prokop/git/FireCore/scripts/mol_to_mol2_with_lvs.py:0:0-0:0) called:
```py
mol.save_mol2(... simple_names=True)
```
which strips `_R`, `_ene`, etc.

Fix:
- Changed to `simple_names=False`.
- Relaxed the sanity check to allow typed names like `C_R`.

### 4) MOL2 aromatic typing ([benzene.mol2](cci:7://file:///home/prokop/git/FireCore/cpp/common_resources/mol/benzene.mol2:0:0-0:0), [benzene-C.mol2](cci:7://file:///home/prokop/git/FireCore/cpp/common_resources/mol/benzene-C.mol2:0:0-0:0))
Your [benzene.mol2](cci:7://file:///home/prokop/git/FireCore/cpp/common_resources/mol/benzene.mol2:0:0-0:0) uses aromatic bond type `ar` and atom type `C.ar` (which the loader normalizes to `C_ar`).
To make this robust even for files like [benzene-C.mol2](cci:7://file:///home/prokop/git/FireCore/cpp/common_resources/mol/benzene-C.mol2:0:0-0:0) (plain `C` atoms but `ar` bonds), I added:

- **In [atomicUtils.loadMol2()](cci:1://file:///home/prokop/git/FireCore/pyBall/atomicUtils.py:1369:0-1555:60)**: when a bond has type `ar`, any endpoint atom currently named plain `C/N/O` is tagged as `C_ar/N_ar/O_ar`.
- **In `pyBall/OCL/MMFF.py:initAtomProperties()`**:
  - Alias `C_ar`/`C.ar` → `C_R` (same for N/O and hybridization styles)
  - **Critical bugfix**: PI hints were only applied when `bPrint=True`. Now PI hints are applied regardless, so aromatic types get `npi=1`.

This means aromatic/sp2 now yields the intended **120°** onsite angle (via `C_R.Ass=120°`) instead of sp3 109.5°.

## Regenerated inputs (no overwrite)
Created new files:
- `tests/tMolGUIapp/DiTetracenoHelice_conf1_out_preserve.mol2`
- `tests/tMolGUIapp/DiTetracenoHelice_conf2_out_preserve.mol2`

Verified they contain typed names (counts):
- `C_R` 372
- `C_3` 24
- `H_ene` 204
- `H_CH3` 24

And updated [tests/tMMFF/test_ditetraceno_surface.py](cci:7://file:///home/prokop/git/FireCore/tests/tMMFF/test_ditetraceno_surface.py:0:0-0:0) to use `*_out_preserve.mol2`.

## Benzene sanity check (typing)
After the fixes:
- [benzene.mol2](cci:7://file:///home/prokop/git/FireCore/cpp/common_resources/mol/benzene.mol2:0:0-0:0): carbons become `C_ar` → aliased to `C_R` → `npi=1` on 6 carbons
- [benzene-C.mol2](cci:7://file:///home/prokop/git/FireCore/cpp/common_resources/mol/benzene-C.mol2:0:0-0:0): aromatic bonds `ar` auto-tag carbons to `C_ar` → same result

So benzene should remain planar under MMFF (no more sp3 ring buckling from wrong types).

## DiTetracenoHelice surface relaxation reruns (GPU)
Re-ran both with preserved types:

### conf1 (5000 steps)
- `Esurf`: `+2.60e+02` → `-8.86e+00` (attractive binding)
- `max|F|`: `0.99` → `0.030`
- `z_min`: `1.000` → `2.102 Å`
- `rmsd`: `0.000` → `0.204 Å`

### conf2 (5000 steps)
- `Esurf`: `+8.61e+02` → `-5.00e+00`
- `max|F|`: `0.99` → `0.0285`
- `z_min`: `1.000` → `2.142 Å`
- `rmsd`: `0.000` → `0.219 Å`

So now:
- the *inputs keep aromatic typing*,
- relaxation is stable,
- the molecule *binds attractively* to the Hamaker surface (`Esurf < 0`) and settles around ~2.1 Å above the plane.

## Notes / remaining improvement knob (Hamaker strength)
With correct typing, the system behaves much more physically (energies/forces reduced, and no sp3 buckling from wrong angles). If you still want **stronger “sticking”** (lower final z, more adsorption energy), the next clean knob is:
- increase `K` (Hamaker constant) from `50` → `100` or `200`.

I didn’t change `K` yet because with correct types we already get **clear attraction and settling** (negative `Esurf`, decreasing forces). If you want, I’ll run a quick `K=200` comparison for `conf1` (e.g. 2000–5000 steps) and we can choose a physically reasonable strength based on final `Esurf` and `z_min`.

## Status
All requested implementation work is done:
- **typed atom names preserved end-to-end** (`.mol` → `.mol2` → [AtomicSystem](cci:2://file:///home/prokop/git/FireCore/pyBall/AtomicSystem.py:17:0-988:78) → OCL MMFF)
- **aromatic detection works** for both `C.ar` and “ar bonds but plain C”
- **surface relaxations rerun successfully** with stable trajectories and binding

