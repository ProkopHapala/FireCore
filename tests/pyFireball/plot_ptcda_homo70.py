#!/usr/bin/env python3
"""
Plot PTCDA HOMO (MO 70) using reusable function from STM_utils.
"""

import os
import sys

sys.path.append(os.path.join(os.path.dirname(__file__), "..", ".."))

from pyBall.AtomicSystem import AtomicSystem
from pyBall import FireCore as fc
from pyBall.FireballOCL.STM_utils import plot_orbital_on_plane

# Load molecule
mol_path = '../../cpp/common_resources/xyz/PTCDA.xyz'
mol = AtomicSystem(fname=mol_path)
print(f"Loaded {len(mol.apos)} atoms")

# Initialize Fireball
fc.setVerbosity(0)
fc.initialize(atomType=mol.atypes, atomPos=mol.apos, verbosity=0)

# Get dimensions
dims = fc.get_HS_dims()
norb = dims.norbitals
nelec = dims.nelec
homo_idx = nelec // 2
print(f"norb={norb}, nelec={nelec}, HOMO index (1-based)={homo_idx}")

# Run SCF
print("Running SCF...")
forces, energies = fc.evalForce(mol.apos, nmax_scf=200)
print(f"SCF done. Etot={energies[0]:.6f} eV")

# Get eigenvalues
eigen = fc.get_eigen(ikp=1, norb=norb)
E_mo = eigen[homo_idx - 1]
print(f"HOMO (MO {homo_idx}) energy: {E_mo:.4f} eV")

# Plot HOMO using reusable function
print("Plotting HOMO on plane...")
mo_2d = plot_orbital_on_plane(
    mol.apos, mol.atypes, homo_idx,
    z=1.0, size=20.0, nx=200, ny=200,
    export_dir="export",
    filename="ptcda_homo70_fortran",
    overlay_atoms=True
)

print(f"MO value range: [{mo_2d.min():.3e}, {mo_2d.max():.3e}]")
print("Done.")
