#!/usr/bin/env python3
"""
Test HCOOH Fortran orbital projection using reusable function from STM_utils.
"""

import sys
import os
import numpy as np
sys.path.append(os.path.join(os.path.dirname(__file__), "..", ".."))

from pyBall import FireCore as fc
from pyBall.atomicUtils import load_xyz
from pyBall.FireballOCL.STM_utils import plot_orbital_on_plane

# Load HCOOH molecule
mol_path = '/home/prokop/git/FireCore/cpp/common_resources/xyz/HCOOH.xyz'
atomPos, atomTypes, enames, qs, comment = load_xyz(mol_path)

print("=" * 80)
print("HCOOH FORTRAN ORBITAL PROJECTION TEST")
print("=" * 80)
print(f"Number of atoms: {len(atomTypes)}")
print(f"Atom types (Z): {atomTypes}")

# Initialize Fireball
fc.setVerbosity(0)
fc.initialize(atomType=atomTypes, atomPos=atomPos, verbosity=0)
fc.SCF(positions=atomPos, nmax_scf=200)

# Get dimensions
dims = fc.get_HS_dims()
norb = dims.norbitals
nelec = dims.nelec
homo_idx = nelec // 2
print(f"norb={norb}, nelec={nelec}, HOMO index (1-based)={homo_idx}")

# Plot HOMO-4 to LUMO+4 at z=1.0 Å (above molecular plane to see pi-orbitals)
print("\nPlotting HOMO-4 to LUMO+4 at z=1.0 Å...")
for offset in range(-4, 5):
    mo_idx = homo_idx + offset
    if mo_idx < 1 or mo_idx > norb:
        continue
    label = f"HOMO{offset}" if offset < 0 else ("HOMO" if offset == 0 else f"LUMO+{offset}")
    print(f"  Plotting MO {mo_idx} ({label})...")
    mo_2d = plot_orbital_on_plane(
        atomPos, atomTypes, mo_idx,
        z=1.0, size=10.0, nx=80, ny=80,
        export_dir="export",
        filename=f"hcooh_{label.lower().replace('+', '_')}_fortran",
        overlay_atoms=True
    )
    print(f"    Range: [{mo_2d.min():.6e}, {mo_2d.max():.6e}]")

print("\nDone. All HCOOH orbitals plotted.")
