#!/usr/bin/env python3
"""Minimal test for dens2points to debug the broadcasting error."""
import sys
import os
sys.path.insert(0, '/home/prokop/git/FireCore')

import numpy as np
from pyBall import FireCore as fc
from pyBall import elements

# Simple H2 molecule
apos = np.array([[0.0, 0.0, -0.35], [0.0, 0.0, 0.35]])
enames = ['H', 'H']

# Convert to atomic numbers
atypes = np.array([elements.ELEMENT_DICT[e][0] for e in enames], dtype=np.int32)

# Initialize FireCore
fc.setVerbosity(0)
fc.initialize(atomType=atypes, atomPos=apos)
fc.evalForce(apos, nmax_scf=200)

# Create grid points
n = 100
z_height = 2.0
origin = apos.mean(axis=0)
size = 4.0
grid_origin = origin - np.array([size / 2, size / 2, 0.0])

xs = np.linspace(grid_origin[0], grid_origin[0] + size, n)
ys = np.linspace(grid_origin[1], grid_origin[1] + size, n)
X, Y = np.meshgrid(xs, ys)
Z = np.zeros_like(X) + (origin[2] + z_height)
points = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)

print(f"points shape: {points.shape}")
print(f"points dtype: {points.dtype}")
print(f"points contiguous: {points.flags['C_CONTIGUOUS']}")
print(f"points astype float64 contiguous: {points.astype(np.float64).flags['C_CONTIGUOUS']}")

try:
    dens_flat = fc.dens2points(points.astype(np.float64))
    print(f"dens_flat type: {type(dens_flat)}")
    print(f"dens_flat shape: {dens_flat.shape if hasattr(dens_flat, 'shape') else 'N/A'}")
    print(f"dens_flat dtype: {dens_flat.dtype if hasattr(dens_flat, 'dtype') else 'N/A'}")
    dens_2d = np.asarray(dens_flat, dtype=np.float64).reshape(n, n)
    print(f"dens_2d shape: {dens_2d.shape}")
    print(f"dens_2d min/max: {dens_2d.min():.6f} / {dens_2d.max():.6f}")
    print("SUCCESS")
except Exception as e:
    import traceback
    traceback.print_exc()
    print(f"FAILED: {e}")

# Also test orb2points for comparison
print("\n--- Testing orb2points for comparison ---")
try:
    psi_flat = fc.orb2points(points.astype(np.float64), iMO=1, ikpoint=1)
    print(f"psi_flat type: {type(psi_flat)}")
    print(f"psi_flat shape: {psi_flat.shape if hasattr(psi_flat, 'shape') else 'N/A'}")
    psi_2d = np.asarray(psi_flat, dtype=np.float64).reshape(n, n)
    print(f"psi_2d shape: {psi_2d.shape}")
    print("SUCCESS")
except Exception as e:
    import traceback
    traceback.print_exc()
    print(f"FAILED: {e}")
