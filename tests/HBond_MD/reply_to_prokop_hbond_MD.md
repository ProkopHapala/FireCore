# H-bond corrections in FireCore: clarification of the fitting model and MD validation

23 December 2026

Thanks for the work on the MD implementation. I went through the questions and the deferred scientific issues. There are a few aspects of the fitting procedure that I think need to be clarified before we interpret the results for ice, xylitol and nucleobases.

## 1. Scope of the fit and treatment of auxiliary sites

The fundamental point is that we are fitting **intermolecular interaction energies**, not a complete force field for flexible molecules. The reference geometries are fixed, and we calculate the interactions between the two monomers. No intramolecular stretching, bending or torsional parameters are fitted.

In particular, the auxiliary sites do not have independent degrees of freedom in the fit. Their directions are constructed from the molecular geometry by the builder, and their positions are set in `FitREQ_PN.h` as

```cpp
atoms->apos[iE] = atoms->apos[iX] + dirs[i]*Lepairs;
```

All sites (both lone-pair sites on acceptor atoms and sites extending donor bonds beyond the hydrogen) are placed at the same host–site distance, `Lepairs`, within a given model.

There is no attachment energy in the fitted intermolecular potential. In particular, we have **never optimized or validated `Kepair`, a dummy–host bond stiffness, or an auxiliary-site angular stiffness**.

For rigid molecules, the auxiliary sites simply move with the molecule. For flexible molecules, a direct extension of the fitted model would be to use geometrical virtual sites, reconstructing their positions from the instantaneous local molecular geometry and distributing their forces back to the real atoms using the chain rule.

If we instead treat the auxiliary sites as independent particles attached through stretching and angular potentials, that is an additional modeling choice. Finite stiffness allows them to deviate from the geometry used in the fit. The associated force constants would need to be chosen and validated separately. It would be useful to clarify which approach is used in the current MD implementation.

### Isolated water (deferred question Q4)

The reported +8.7 eV of intramolecular energy and maximum force of 16.9 eV/Å in an isolated water molecule are surprising, especially given the relatively small deviations of the real-atom geometry from its equilibrium values.

In the fitting code, the H-bond correction for an isolated molecule is zero: we only evaluate interactions between distinct monomers. Consequently, the large intramolecular forces cannot be explained by any attachment or angular stiffness optimized in our fit.

I agree that the individual bonded and auxiliary-site contributions should be examined. Pre-relaxing monomers before constructing the crystal may help, but should not substitute for identifying the origin of the large strain. In particular, we should check whether any preferred geometry or auxiliary-site bond length in the MD force field is inconsistent with the geometrical construction used in the fitting code.

## 2. Interactions included in the model

The fitting implementation distinguishes real atoms from auxiliary sites as follows:

| Pair of sites on different monomers | vdW | Coulomb | Isotropic H1/H2 correction | Anisotropic SR correction |
|---|---|---|---|---|
| Real atom – real atom | Yes | Yes | If enabled and H product is negative | No |
| Real atom – auxiliary site | No | No | No | If enabled and parameters are nonzero |
| Auxiliary site – auxiliary site | No | No | No | No |

The SR correction is **not** an interaction between a lone-pair site and a hydrogen-associated auxiliary site. It is an interaction between an auxiliary site on one molecule and a real atom on the other. Both directions are included in the intermolecular sum.

Auxiliary sites are intended to have zero charge; the RESP charges of the real atoms must be preserved without redistribution. They also have no ordinary vdW interaction.

In the names of the fitted models:

- `dummy`: the parameters of both lone-pair sites and hydrogen-associated auxiliary sites can be fitted.
- `epair`: only the lone-pair site parameters are fitted. Hydrogen-associated sites may still be constructed by the builder, but their default SR amplitudes are zero.
- `EP=nil`: the SR contribution is switched off.
- `HB=nil`: the isotropic correction is switched off, irrespective of nonzero default values of the real-atom H parameters.

Note that an H-associated auxiliary site is not restricted to an N–H or O–H bond: the H of HCN is also represented in the fit.

## 3. Global parameters and provenance of the fit

The auxiliary-site displacement and the radial length parameter in the SR potential are different quantities. For example, `E_O1.R` is the radial parameter of the interaction involving an O1 auxiliary site, not its distance from the oxygen.

| Quantity | Treatment in the present fitting campaign |
|---|---|
| `Lepairs` | Fixed within a fit; grid 0.8–1.5 Å in steps of 0.1 Å |
| `SRcut` | Fixed within a fit; grid 3, 4, 5, 6, 7 Å |
| `kMorse` | Fixed within a fit; grid of Morse exponents, including 1.5, 1.6, 1.7, 1.8 Å⁻¹ |
| Isotropic functional form | H1, H2 or nil |
| Anisotropic functional form | SR1, SR2, SR3 or nil |
| Real-atom H parameters | Optimized when applicable |
| Auxiliary-site R and H parameters | Optimized when applicable |
| Real-atom vdW radii and well depths | Fixed in RH fits (stage 20); optimized in REH fits (stage 30) |
| RESP charges | Read from the input XYZ, not optimized in these fits |
| Auxiliary-site attachment stiffness | Not part of the fit |

In particular, we are not currently fitting SR4, and 1.5 Å is not the SR cutoff used in the current campaign.

The current scripts use ordinary point-charge Coulomb interactions (`iCoul=1`), and the scaling factors `svdW`, `sCoul`, `sHcorr` and `sEpairs` are all 1.0.

For orientation, here are the best Morse models in the stage-20 rankings examined so far:

| Atomtypeset | vdW | HB | EP | Site | SRcut (Å) | Lepairs (Å) |
|---|---|---|---|---|---:|---:|
| small | Morse k=1.6 | H2 | SR3 | dummy | 3 | 1.1 |
| medium | Morse k=1.6 | H2 | SR3 | dummy | 4 | 1.2 |
| big | Morse k=1.6 | H2 | SR3 | dummy | 4 | 1.2 |
| full | Morse k=1.6 | H2 | SR3 | dummy | 4 | 1.2 |

These are preliminary RH results, not final production parameters. The REH fits are still pending. The exact model/configuration associated with the previously emailed parameters needs to be identified separately; please do not infer it from this table.

For deployment, we should export the complete model together with its configuration and atomtypeset, rather than transcribing numerical values from email. The parameter ordering should be taken from the corresponding `dofSelection.dat` and `final_dofs.dat`. Note also that the internal E component of REQH is the square root of the well depth, which is geometrically mixed via multiplication of the two E components.

## 4. Atom typing and nitrogen lone pairs

The atom-type assignment diagrams specify the environments represented by each numbered type. Numbering is specific to the atomtypeset; we should not assume that a numbered label has the same meaning in different sets.

For **big**, the relevant assignments are:

### Nitrogen

| Type | Reference environment | npi | ne (LP sites) |
|---|---|---:|---:|
| N1 | Ammonia | 0 | 1 |
| N2 | Nitrile (HCN) | 2 | 1 |
| N3 | Pyridine | 1 | 1 |
| N4 | Imine (methanimine) | 1 | 1 |
| N5 | Pyrrole | 1 | 0 |
| N6 | Imide (maleimide) | 1 | 0 |
| N7 | Amide (formamide) | 1 | 0 |

A blanket rule that nitrogen with `npi > 0` has no localized lone-pair site is therefore incorrect. It would exclude N2, N3 and N4. In pyridine, for example, the lone pair is in the molecular plane and is not part of the aromatic π system.

The number of LP sites is specified by `ne` in `AtomTypes.dat`; `npi` helps determine their geometry.

### Hydrogen and oxygen

| Type | Reference environment |
|---|---|
| H1 | N–H in ammonia |
| H2 | C–H in hydrogen cyanide |
| H3 | N–H in methanimine |
| H4 | N–H in pyrrole |
| H5 | N–H in maleimide |
| H6 | N–H in formamide |
| H7 | O–H in water |
| H8 | O–H in formic acid |
| O1 | Water oxygen |
| O2 | Hydroxyl oxygen in formic acid |
| O3 | Carbonyl oxygen in formaldehyde, formamide and maleimide |
| O4 | Carbonyl oxygen in formic acid |

H8 is specifically the carboxylic-acid hydrogen in this dataset, not a generic alcoholic hydroxyl hydrogen. O1 and O2 are both based on the UFF O_3 type but represent different chemical environments. The C4H3NO2 compound is maleimide, not maleic anhydride.

Types are assigned according to chemical environment, not according to whether the atom acts as a donor or acceptor in a particular dimer configuration. Generic, unfitted types have zero correction parameters in the current input table (and no active SR site parameters); this is a parameterization choice, not a general rule that only O–H and N–H groups can participate.

## 5. Typed monomers, charges and transferability

I can provide typed and charged examples from the reference dataset. The fifth XYZ column contains the per-atom RESP charges used in the interaction calculation. These charges are inputs, not parameters obtained by fitting the H-bond correction.

Nucleobases and xylitol are a separate issue. Their typing using the existing fitted types would involve extrapolating beyond the chemical environments represented in our current dataset. For instance, an alcoholic hydroxyl group is neither a water molecule nor a carboxylic acid. Choosing O1/H7 or O2/H8 for xylitol is therefore a transferability assumption that should be tested. Obtaining RESP charges for a new molecule does not resolve that assumption.

The fit also contains no intramolecular H-bond reference energies. Applying the correction between nonbonded atoms within the same molecule is a reasonable extension, but the treatment of 1–2, 1–3 and 1–4 pairs, as well as possible double counting with the underlying bonded and torsional force field, must be specified and validated.

The currently used input is `all_nohalo.xyz` from `confs_wb97m`. The precise electronic-structure method/basis and charge-generation protocol should be taken from the original reference-data generation scripts rather than inferred from the directory name.

## 6. Ice equilibrium density (deferred question Q1)

I agree with the concerns about nonuniform convergence across volumes, possible lattice reconstruction, proton configurations and periodic electrostatics.

However, proper convergence alone would not establish that the absence of an energy minimum near the experimental ice density is a problem with the H-bond fit.

We first need to demonstrate that the MD calculation implements the same intermolecular potential as the fitting calculation. Even after establishing that correspondence, ice density is a condensed-phase property not included in the fit. It depends on the entire nonbonded model, molecular flexibility, the electrostatic boundary conditions and the limitations of the pairwise fixed-charge description. The comparison also needs to account for crystal polymorph, temperature and the distinction between a static energy minimum and an experimental finite-temperature density.

The existing E(V) results are interesting, but I would treat this as a test of the combined force field and its transferability, not yet as an isolated measure of H-bond correction quality.

## 7. Suggested validation sequence

Before quantitative simulations of the more complex systems, I would start with a small set of checks using the reference molecular geometries, the exact fitted model and identical parameters:

1. **Isolated water:** identify the individual intramolecular terms and confirm whether introducing the correction changes its energy or forces. In a purely intermolecular application it should not.
2. **Frozen water dimer:** compare the MD and `FitREQ_PN` interaction energies, as well as the auxiliary-site coordinates. For the MD calculation, remove the monomer self energies at the same geometries.
3. **Radial and angular dimer scans:** compare the separate vdW, Coulomb, isotropic H-correction and SR energies, not just their sum.
4. **Pyridine–water and HCN-containing dimers:** verify planar/linear nitrogen site geometry and the hydrogen-associated sites.
5. **Cartesian forces:** finite-difference the same energy as a function of real-atom coordinates, reconstructing the virtual sites after each displacement. Check the analytical forces, including the forces transmitted through the site geometry. The fitting parameter gradients alone do not validate MD forces.
6. **FP32 versus FP64 (Q3):** compare forces at exactly the same geometry to isolate precision from the physical change in forces and the optimizer. I agree with the proposed fixed-geometry test.

The existing reference dataset should be sufficient for the initial comparisons. We can use representative configurations and the corresponding FireCore-computed energies for a single, fully specified model.

Once this correspondence is established, we can investigate separately the issues of flexible auxiliary-site attachments (if used), intramolecular interactions, condensed-phase behavior and transferability to new molecules.

---

The comments above concern the fitting implementation and the intended model. They are not a review of the new GPU/MD code itself. I do not want to imply that the implementation is necessarily incorrect; rather, I want to make sure that we are validating the same physical model before assigning discrepancies to the fitted parameters.
