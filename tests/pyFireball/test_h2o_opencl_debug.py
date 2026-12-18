#!/usr/bin/env python3
"""
Systematic analysis of OpenCL orbital projection for H2O.

Goals:
1. Document orbital structure (H=1 orb, O=4 orbs)
2. Show coefficient remapping issue (Fortran vs OpenCL order)
3. Test current OpenCL implementation vs Fortran reference
4. Identify exact bugs before fixing
"""

import sys
import os
import numpy as np
sys.path.append(os.path.join(os.path.dirname(__file__), "..", ".."))

from pyBall import FireCore as fc
from pyBall.atomicUtils import load_xyz
from pyBall.FireballOCL.STM_utils import plot_orbital_on_plane

print("=" * 80)
print("H2O OPENCL ORBITAL PROJECTION - SYSTEMATIC DEBUG")
print("=" * 80)

# Load H2O
mol_path = '/home/prokop/git/FireCore/cpp/common_resources/xyz/H2O.xyz'
atomPos, atomTypes, enames, qs, comment = load_xyz(mol_path)
print(f"\nMolecule: H2O")
print(f"Atoms: {enames}")
print(f"Positions:\n{atomPos}")

# Initialize Fireball
fc.setVerbosity(0)
fc.initialize(atomType=atomTypes, atomPos=atomPos, verbosity=0)
fc.SCF(positions=atomPos, nmax_scf=200)

# Get dimensions and orbital structure
dims = fc.get_HS_dims()
sparse = fc.get_HS_neighs(dims)
print(f"\n{'='*80}")
print("ORBITAL STRUCTURE ANALYSIS")
print(f"{'='*80}")
print(f"Total orbitals: {dims.norbitals}")
print(f"numorb_max: {dims.numorb_max}")
print(f"nsh_max: {dims.nsh_max}")

# Analyze per-atom orbital counts
print(f"\nPer-atom orbital structure:")
print(f"{'Atom':>4} {'Z':>3} {'Type':>5} {'nssh':>5} {'lssh':>15} {'num_orb':>8} {'degelec':>8}")
for ia in range(dims.natoms):
    Z = atomTypes[ia]
    # Find species index for this atom
    ispec = np.where(sparse.nzx[:dims.nspecies] == Z)[0]
    if len(ispec) == 0:
        print(f"  Warning: species Z={Z} not found")
        continue
    ispec = ispec[0]
    nssh = sparse.nssh[ispec]
    lssh = sparse.lssh[ispec, :nssh]
    num_orb = sparse.num_orb[ispec]
    degelec = sparse.degelec[ia]
    print(f"{ia:>4} {Z:>3} {enames[ia]:>5} {nssh:>5} {str(lssh):>15} {num_orb:>8} {degelec:>8}")

# Get MO coefficients (eigenvectors)
norb = dims.norbitals
eigen = fc.get_eigen(ikp=1, norb=norb)
wfcoef = np.zeros((norb, norb), dtype=np.float64)
fc.get_wfcoef(wfcoef=wfcoef, ikp=1)

# Analyze coefficient structure for each atom
print(f"\n{'='*80}")
print("MO COEFFICIENT STRUCTURE (MO 4 = HOMO)")
print(f"{'='*80}")
mo_idx = 4  # HOMO (1-based in Fortran, but 0-based in array)
print(f"\nMO {mo_idx} (HOMO) coefficients by atom:")
print(f"{'Atom':>4} {'Type':>5} {'Orbital range':>15} {'Coefficients':>30}")
for ia in range(dims.natoms):
    Z = atomTypes[ia]
    degelec = sparse.degelec[ia]
    # Find num_orb for this atom
    ispec = np.where(sparse.nzx[:dims.nspecies] == Z)[0][0]
    num_orb = sparse.num_orb[ispec]
    orb_start = degelec
    orb_end = degelec + num_orb
    coeffs = wfcoef[orb_start:orb_end, mo_idx-1]  # mo_idx is 1-based
    print(f"{ia:>4} {enames[ia]:>5} [{orb_start:>2}:{orb_end:>2}] {str(np.round(coeffs, 4)):>30}")

# Now document the coefficient order issue
print(f"\n{'='*80}")
print("COEFFICIENT ORDERING ISSUE")
print(f"{'='*80}")
print(f"Fortran stores coefficients in order: [s, py, pz, px] (spherical harmonics m=-1,0,+1)")
print(f"OpenCL kernel expects order: [s, px, py, pz] (Cartesian x,y,z)")
print(f"Remapping: [0, 3, 1, 2] maps Fortran -> OpenCL")
print(f"  Fortran index 0 (s)  -> OpenCL index 0 (s)")
print(f"  Fortran index 1 (py) -> OpenCL index 3 (pz)")
print(f"  Fortran index 2 (pz) -> OpenCL index 1 (px)")  
print(f"  Fortran index 3 (px) -> OpenCL index 2 (py)")

# Current kernel issues
print(f"\n{'='*80}")
print("CURRENT OpenCL KERNEL ISSUES (Grid.cl lines 658-666)")
print(f"{'='*80}")
print(f"Issue 1: No angular dependence - just using radial part rp for all p-orbitals")
print(f"Issue 2: Wrong coefficient order - not remapping from Fortran to OpenCL")
print(f"Issue 3: Grid.py line 156 sets ALL atoms to norb=4, but H only has 1 orbital")

print(f"\nCorrect formula for psi at point r:")
print(f"  psi(r) = sum over atoms i [ sum over orbitals mu [ C[i,mu] * phi_mu(r - r_i) ] ]")
print(f"  where phi_s = R_s(r) * Y_00")
print(f"        phi_px = R_p(r) * Y_1,+1 = R_p(r) * x/r")
print(f"        phi_py = R_p(r) * Y_1,-1 = R_p(r) * y/r")  
print(f"        phi_pz = R_p(r) * Y_1,0  = R_p(r) * z/r")

# Test: plot Fortran reference
print(f"\n{'='*80}")
print("GENERATING FORTRAN REFERENCE PLOTS")
print(f"{'='*80}")
for mo_idx in [2, 3, 4]:  # HOMO-2, HOMO-1, HOMO
    label = f"MO{mo_idx}"
    if mo_idx == 4:
        label = "HOMO"
    elif mo_idx == 3:
        label = "HOMO-1"
    elif mo_idx == 2:
        label = "HOMO-2"
    
    print(f"  Plotting {label} (MO {mo_idx})...")
    mo_2d = plot_orbital_on_plane(
        atomPos, atomTypes, mo_idx,
        z=1.0, size=8.0, nx=60, ny=60,
        export_dir="export",
        filename=f"h2o_{label.lower().replace('-', '_')}_fortran_ref",
        overlay_atoms=True,
        label=f"{label} Fortran"
    )

print(f"\n{'='*80}")
print("NEXT STEPS FOR OpenCL IMPLEMENTATION")
print(f"{'='*80}")
print(f"1. Fix Grid.py to use correct norb_per_atom from Fireball (not always 4)")
print(f"2. Fix Grid.cl kernel to include angular dependence: dri.xyz/r for p-orbitals")
print(f"3. Remap coefficients: Fortran [s,py,pz,px] -> OpenCL [s,px,py,pz]")
print(f"4. Test OpenCL output matches Fortran reference")
print(f"\nDone with analysis.")
