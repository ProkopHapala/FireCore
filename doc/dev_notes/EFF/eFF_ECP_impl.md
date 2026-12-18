# Enhanced Core Potential (ECP) Implementation Strategy for eFF

This document outlines the strategy for integrating Enhanced Core Potentials (ECPs) into our existing Electron Force Field (eFF) implementation. The primary goal is to achieve consistency with the LAMMPS eFF reference where applicable, while leveraging our current code structure and aiming for computational efficiency, particularly for future GPU porting.

## 1. Core Idea: Unified Atom Parameter Definition

The central concept is to define each atom type using a consistent set of 8 parameters. These parameters will be stored in a static array, for example, named `atom_params_definition` (accessible within the `EFF` class), indexed by the true atomic number (Z) of the element.

The 8 parameters for each atom type are interpreted as follows:

1.  `Z_nucleus`: The true nuclear charge (e.g., 6.0 for Carbon).
2.  `R_eff`: Effective radius.
    *   If the atom is an ECP type: This is the ECP core radius (analogous to `s_core` or `eradius` in LAMMPS ECP descriptions).
    *   If the atom is a non-ECP type (i.e., simple core or bare nucleus): This single radius value will serve as both the electrostatic radius (`sQ`) for atom-electron Coulomb interactions and the Pauli radius (`sP`) for simple core-electron Pauli interactions. This simplifies the parameterization for non-ECP atoms.
3.  `Z_core_eff`: Effective core charge parameter.
    *   If the atom is an ECP type: This represents the number of core electrons explicitly replaced by the ECP (e.g., 2 for Carbon, 10 for Aluminum).
    *   If the atom is a non-ECP type: This is the `cP` parameter, typically representing the amplitude or number of electron pairs for the simple core Pauli model and for calculating core-electron Coulomb interactions if `bCoreCoul` is active.
4.  `PA`: ECP Pauli parameter A. A key aspect of the dispatch logic:
    *   If `PA > 0.0`, the atom is treated as an ECP type.
    *   If `PA <= 0.0` (or some other non-positive convention), the atom is treated as a non-ECP type (simple core or bare nucleus).
5.  `PB`: ECP Pauli parameter B.
6.  `PC`: ECP Pauli parameter C.
7.  `PD`: ECP Pauli parameter D. Used in conjunction with `PA` to determine ECP sub-type:
    *   If `PA > 0.0` AND `PD > 0.0`, it's a p-type ECP.
    *   If `PA > 0.0` AND `PD <= 0.0` (or some other non-positive convention), it's an s-type ECP.
8.  `PE`: ECP Pauli parameter E.

This 8-parameter definition (`atom_params_definition`) will be the primary source of truth for atom properties.

## 2. Runtime Parameter Derivation for Efficiency

For optimal performance during calculations, especially targeting GPUs, we will derive runtime parameters from `atom_params_definition` and store them in two `Quat4d` (effectively double4) arrays per atom: `aPars` and `aPar2`.

*   **`aPars[ia]` (for atom `ia`)**: This primary array will hold frequently accessed and dispatch-critical information.
    *   `aPars[ia].x (Q_runtime)`:
        *   For ECP atoms: `Z_nucleus - Z_core_eff` (this is the effective charge of the pseudo-atom).
        *   For non-ECP atoms: `Z_nucleus` (the true nuclear charge).
    *   `aPars[ia].y (TypeFlag_or_sQ_nonECP)`:
        *   For ECP atoms: A distinct negative flag to quickly identify the ECP sub-type. For example:
            *   -1.0 for s-type ECP (when `PA > 0` and `PD <= 0`).
            *   -2.0 for p-type ECP (when `PA > 0` and `PD > 0`).
        *   For non-ECP atoms: `R_eff` (from `atom_params_definition`). This value is used as `sQ` (electrostatic radius for AE Coulomb). It must be >= 0.
    *   `aPars[ia].z (Radius_runtime)`:
        *   For ECP atoms: `R_eff` (from `atom_params_definition`). This is the ECP core radius used for AE Coulomb and ECP Pauli functions.
        *   For non-ECP atoms: `R_eff` (from `atom_params_definition`). This is used as `sP` (Pauli radius for simple core AE Pauli).
    *   `aPars[ia].w (Param_A_ECP_or_cP_nonECP)`:
        *   For ECP atoms: `PA` (the ECP Pauli parameter A from `atom_params_definition`).
        *   For non-ECP atoms: `Z_core_eff` (from `atom_params_definition`). This is used as `cP` (simple core Pauli amplitude/pairs and for core-electron Coulomb).

*   **`aPar2[ia]` (for atom `ia`)**: This auxiliary array is allocated only if ECPs are active in the system (`bUseECPs` is true). It stores the remaining ECP Pauli parameters.
    *   `aPar2[ia].x = PB`
    *   `aPar2[ia].y = PC`
    *   `aPar2[ia].z = PD`
    *   `aPar2[ia].w = PE`

A global boolean flag, `bUseECPs` within the `EFF` class, will be set during initialization if any atom type in the system is configured as an ECP type (i.e., has `PA > 0.0`). The `aPar2` array will only be allocated if `bUseECPs` is true.

## 3. Initialization Process

The initialization will involve these steps:

1.  The static `atom_params_definition` array (e.g., `EFF::default_AtomParams`) must be populated with the 8 parameters for all elements relevant to the simulation.
2.  During system setup (e.g., after loading atom identities and before the first evaluation):
    a.  Iterate through all atoms to check their types against `atom_params_definition`. If any atom type has `PA > 0.0`, set `bUseECPs = true`.
    b.  If `bUseECPs` is true, allocate the `aPar2` array.
    c.  For each atom `ia` with true atomic number `iZ`:
        i.  Retrieve the 8 base parameters (`Z_nuc_def`, `R_eff_def`, `Zcore_eff_def`, `PA_def`, `PB_def`, `PC_def`, `PD_def`, `PE_def`) from `atom_params_definition[iZ]`.
        ii. If `PA_def > 0.0` (ECP atom):
            *   `aPars[ia].x = Z_nuc_def - Zcore_eff_def` (effective charge).
            *   `aPars[ia].y = (PD_def > 0.0) ? -2.0 : -1.0` (ECP type flag).
            *   `aPars[ia].z = R_eff_def` (ECP core radius).
            *   `aPars[ia].w = PA_def`.
            *   If `aPar2` is allocated: `aPar2[ia]` gets `PB_def, PC_def, PD_def, PE_def`.
        iii. Else (non-ECP atom):
            *   `aPars[ia].x = Z_nuc_def`.
            *   `aPars[ia].y = R_eff_def` (as sQ, must be >= 0).
            *   `aPars[ia].z = R_eff_def` (as sP).
            *   `aPars[ia].w = Zcore_eff_def` (as cP).
            *   If `aPar2` is allocated, `aPar2[ia]` is zeroed or marked as unused.

## 4. Evaluation Function Modifications

A new ECP-aware atom-electron evaluation function, `evalAE_ECP()`, will be introduced. The main `eval()` function will dispatch to either `evalAE()` (original) or `evalAE_ECP()` based on the `bUseECPs` flag.

### 4.1. `evalAE_ECP()` - Atom-Electron Interactions (ECP-aware)

This function will handle all atom-electron interactions when ECPs are active.
For each atom `i` and electron `j`:
1.  **Dispatch based on `aPars[i].y`**:
    *   **If `aPars[i].y < 0.0` (Atom `i` is ECP):**
        *   **Coulomb Interaction**: Calculated using `addCoulombGauss`.
            *   Charge 1: `aPars[i].x` (Q_runtime for ECP).
            *   Radius 1: `aPars[i].z` (Radius_runtime for ECP, i.e., ECP core radius).
            *   Charge 2: `QE` (electron charge).
            *   Radius 2: `esize[j]` (electron size).
        *   **Pauli Interaction**:
            *   If `aPars[i].y == -1.0` (s-type ECP): Call `LAMMPS_NS::PauliCoreElec`.
                *   Parameters: `rc` (atom-electron distance), `esize[j]`, `aPars[i].w` (PA), `aPar2[i].x` (PB), `aPar2[i].y` (PC).
            *   If `aPars[i].y == -2.0` (p-type ECP): Call `LAMMPS_NS::PauliCorePElec`.
                *   Parameters: `rc`, `esize[j]`, `aPars[i].w` (PA), `aPar2[i].x` (PB), `aPar2[i].y` (PC), `aPar2[i].z` (PD), `aPar2[i].w` (PE).
            *   **Unit Conversion**: Energies from `PauliCoreElec`/`PElec` (Hartrees) must be converted to eV using a `Hartree_to_eV` constant. Forces derived from these energies must also be scaled.
    *   **Else (Atom `i` is non-ECP - simple core or bare nucleus):**
        *   The logic from the original `evalAE()` is applied.
        *   **Coulomb Interaction**: `addCoulombGauss` with `aPars[i].x` (Z_nucleus), `aPars[i].y` (sQ from `R_eff_def`), `esize[j]`.
        *   **Pauli Interaction (Simple Core)**: If `aPars[i].w > 0.0` (cP > 0), use `addPauliGauss_New` with `esize[j]`, `aPars[i].z` (sP from `R_eff_def`), and `aPars[i].w` (cP).
        *   **Core-Electron Coulomb (Simple Core)**: If `bCoreCoul` is true and `aPars[i].w > 0.0` (cP > 0), use `addCoulombGauss` for interaction between electron `j` and the simple core's electrons (charge `aPars[i].w * 2.0 * QE`, radius `aPars[i].z`).

### 4.2. `evalAA()` - Atom-Atom Interactions

This function will be modified to correctly handle interactions involving ECP atoms.
For each atom pair `i`, `j`:
1.  **Dispatch based on `aPars[i].y` and `aPars[j].y`**:
    *   **ECP-ECP Interaction**:
        *   Coulomb: Use `addCoulombGauss`.
            *   Atom i: Charge `aPars[i].x` (Q_runtime ECP), Radius `aPars[i].z` (Radius_runtime ECP).
            *   Atom j: Charge `aPars[j].x` (Q_runtime ECP), Radius `aPars[j].z` (Radius_runtime ECP).
    *   **ECP-NonECP Interaction**:
        *   Coulomb: Use `addCoulombGauss`.
            *   For ECP atom: Charge `aPars[ECP].x`, Radius `aPars[ECP].z`.
            *   For Non-ECP atom:
                *   Charge: `aPars[NonECP].x` (Z_nucleus). If `bCoreCoul` is true and NonECP is a simple core (`aPars[NonECP].w > 0`), this charge is screened by subtracting `aPars[NonECP].w * 2.0`.
                *   Radius: `aPars[NonECP].y` (sQ from `R_eff_def`). If `R_eff_def` is very small (e.g., for a bare nucleus), a minimal radius might be used for numerical stability with `addCoulombGauss`.
    *   **NonECP-NonECP Interaction**:
        *   Use the original `addAtomicForceQ` logic.
        *   Charges are `aPars[i].x` and `aPars[j].x`. If `bCoreCoul` is true and atoms are simple cores (`aPars.w > 0`), screen these charges by their respective `aPars.w * 2.0`.

### 4.3. `evalEE()` - Electron-Electron Interactions

This function remains unchanged. ECPs primarily modify atom-electron and atom-atom terms.

### 4.4. `evalCoreCorrection()`

This function calculates kinetic and Coulombic energy terms for *non-ECP atoms with a simple core model*.
1.  It should only be called if `bEvalCoreCorrect` is true.
2.  Inside, it should only process atom `i` if it's a "simple core" type (i.e., `aPars[i].y >= 0.0` to exclude ECPs, AND `aPars[i].w > 0.0` to identify it as having a simple core defined by `cP`).
3.  Parameters used:
    *   Core electron size: `aPars[i].z` (sP_simple_core, derived from `R_eff_def`).
    *   Number of core electron pairs/amplitude: `aPars[i].w` (cP_simple_core, derived from `Z_core_eff_def`).
    *   Nuclear charge for nucleus-core electron interaction: `aPars[i].x` (Z_nucleus).

## 5. Main `eval()` Dispatch Logic

The main `eval()` function in the `EFF` class will be updated:

```

// Inside EFF::eval() clearForce_noAlias(); Etot = 0; if (bEvalKinetic) Etot += evalKinetic(); if (bEvalEE) Etot += evalEE();

if (bUseECPs) { // Global flag indicating if any ECP atom types are in use if (bEvalAE) Etot += evalAE_ECP(); // Use ECP-aware version } else { if (bEvalAE) Etot += evalAE(); // Original version }

if (bEvalAA) Etot += evalAA(); // evalAA is now ECP-aware if (bEvalCoreCorect) Etot += evalCoreCorrection(); // evalCoreCorrection is now ECP-aware return Etot;

```

## 6. File Input/Output (`loadFromFile_fgo`)

The current `loadFromFile_fgo` function reads 4 parameters (`Q, sQ, sP, cP`) per atom line.
*   If the `.fgo` file format is to be extended to directly specify the 8 ECP parameters for ECP-type atoms, `loadFromFile_fgo` will need significant modification to parse these 8 parameters. It would then directly call the initialization logic (section 3) to populate `aPars` and `aPar2`.
*   Alternatively, if `.fgo` files continue to use the 4-parameter format (or just atom types/charges), the ECP nature of atoms would be determined by looking up their type in the `atom_params_definition` array during the initialization step (section 3), which itself would be populated either from hardcoded defaults or a separate parameter file.

## 7. Unit Conversion for ECP Pauli Terms

A critical step is ensuring unit consistency.
*   The Pauli ECP functions (`PauliCoreElec`, `PauliCorePElec`) sourced from LAMMPS are expected to return energy in **Hartrees** and forces in **Hartrees/Bohr**.
*   Our existing eFF implementation (e.g., `addCoulombGauss`) typically uses **eV** for energy and **eV/Angstrom** for forces.
*   A conversion factor, `Hartree_to_eV` (approximately 27.211386), must be applied to energies obtained from the ECP Pauli functions.
*   Forces derived from these ECP Pauli energies must also be scaled by `Hartree_to_eV`. If the LAMMPS functions implicitly assume distances in Bohr for their force calculation, an additional Bohr_to_Angstrom conversion for the force components might be needed, though typically distances are passed in Angstroms and the force unit itself reflects the energy unit per distance unit. This needs careful verification against the LAMMPS source or documentation for `frc` and `fre2` units.

This strategy aims for a clear, maintainable, and efficient implementation of ECPs within the eFF framework.