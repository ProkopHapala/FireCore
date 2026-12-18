#!/usr/bin/env python3
"""
Compare OpenCL orbital projection vs Fortran reference for H2O.

This script:
1. Runs Fireball SCF to get MO coefficients
2. Projects orbitals using Fortran orb2points (reference)
3. Projects orbitals using OpenCL with fixed kernel and remapped coefficients
4. Compares results quantitatively and visually
"""

import sys
import os
import numpy as np
import matplotlib.pyplot as plt
sys.path.append(os.path.join(os.path.dirname(__file__), "..", ".."))

from pyBall import FireCore as fc
from pyBall.atomicUtils import load_xyz
from pyBall.FireballOCL.STM_utils import plot_orbital_on_plane
from pyBall.FireballOCL.Grid import GridProjector
from pyBall.FireballOCL.FdataParser import FdataParser

print("=" * 80)
print("H2O OpenCL vs Fortran Orbital Projection Comparison")
print("=" * 80)

# Load H2O
mol_path = '/home/prokop/git/FireCore/cpp/common_resources/xyz/H2O.xyz'
atomPos, atomTypes, enames, qs, comment = load_xyz(mol_path)
print(f"\nMolecule: H2O")
print(f"Atoms: {list(enames)}")

# Initialize Fireball
fc.setVerbosity(0)
fc.initialize(atomType=atomTypes, atomPos=atomPos, verbosity=0)
fc.SCF(positions=atomPos, nmax_scf=200)

# Get dimensions and orbital structure
dims = fc.get_HS_dims()
sparse = fc.get_HS_neighs(dims)

print(f"\n{'='*80}")
print("ORBITAL STRUCTURE")
print(f"{'='*80}")
norb_total = dims.norbitals
print(f"Total orbitals: {norb_total}")

# Build norb_per array and coefficient mapping
natoms = dims.natoms
norb_per = np.zeros(natoms, dtype=np.int32)
atom_coeff_offs = np.zeros(natoms, dtype=np.int32)

for ia in range(natoms):
    Z = atomTypes[ia]
    ispec = np.where(sparse.nzx[:dims.nspecies] == Z)[0][0]
    norb_per[ia] = sparse.num_orb[ispec]
    atom_coeff_offs[ia] = sparse.degelec[ia]
    
print(f"\nPer-atom orbitals: {norb_per}")
print(f"Coefficient offsets: {atom_coeff_offs}")

# Get MO coefficients and eigenvalues
eigen = fc.get_eigen(ikp=1, norb=norb_total)
wfcoef_full = np.zeros((norb_total, norb_total), dtype=np.float64)
fc.get_wfcoef(wfcoef=wfcoef_full, ikp=1)

print(f"\nEigenvalues (eV): {np.round(eigen, 3)}")

# Extract coefficients per atom for a specific MO
def extract_coeffs_per_atom(mo_idx_0based):
    """Extract MO coefficients per atom from Fortran wfcoef array.
    
    Returns coeffs in shape (natoms, numorb_max) in Fortran order [s, py, pz, px].
    """
    numorb_max = max(norb_per)
    coeffs = np.zeros((natoms, numorb_max), dtype=np.float64)
    for ia in range(natoms):
        i0 = atom_coeff_offs[ia]
        no = norb_per[ia]
        coeffs[ia, :no] = wfcoef_full[i0:i0+no, mo_idx_0based]
    return coeffs

# Test MO 2 (HOMO-2, 0-based index 2) = oxygen 2s-like
mo_idx_0based = 2  # HOMO-2 (0-based)
mo_idx_fortran = mo_idx_0based + 1  # 1-based for Fortran

print(f"\n{'='*80}")
print(f"TESTING MO {mo_idx_fortran} (HOMO-2)")
print(f"{'='*80}")

# Get coefficients in Fortran order
coeffs_fortran_order = extract_coeffs_per_atom(mo_idx_0based)
print(f"\nCoefficients (Fortran order [s, py, pz, px]):")
for ia in range(natoms):
    print(f"  Atom {ia} ({enames[ia]}): {np.round(coeffs_fortran_order[ia, :norb_per[ia]], 6)}")
    
print(f"\nDEBUG: Full coeffs_fortran_order array:")
print(coeffs_fortran_order)

# Remapping: Fortran [s, py, pz, px] -> OpenCL [s, px, py, pz]
_ORT_SPP_TO_STD = np.array([0, 3, 1, 2], dtype=np.int32)
coeffs_opencl_order = coeffs_fortran_order.copy()
for ia in range(natoms):
    if norb_per[ia] == 4:
        coeffs_opencl_order[ia, :4] = coeffs_fortran_order[ia, :4][_ORT_SPP_TO_STD]

print(f"\nCoefficients (OpenCL order [s, px, py, pz]):")
for ia in range(natoms):
    print(f"  Atom {ia} ({enames[ia]}): {np.round(coeffs_opencl_order[ia, :norb_per[ia]], 6)}")
    
# DEBUG: Print full coefficient arrays
print(f"\nDEBUG: Full coeffs_opencl_order array:")
print(coeffs_opencl_order)

# Setup OpenCL grid projector (use local Fdata like test_grid_projection.py)
print(f"\n{'='*80}")
print("OpenCL SETUP")
print(f"{'='*80}")

# Use local test Fdata (contains basis/*.wf1 for H, C, O, N, S)
fdata_dir = os.path.join(os.path.dirname(__file__), "Fdata", "basis")
print(f"Fdata dir: {fdata_dir}")

projector = GridProjector(fdata_dir, verbosity=1)
projector.load_basis(species_nz=sorted(set(atomTypes)))

# Build atoms dict
atoms_dict = {
    'pos': atomPos.astype(np.float32),
    'type': atomTypes.astype(np.int32),
    'Rcut': np.array([6.0 if z == 8 else 4.0 for z in atomTypes], dtype=np.float32)  # O=6Å, H=4Å
}

# Grid spec - centered on molecule, 8x8x8 Å with proper 3D grid
# Need multiple z-layers for block-based task generation to work
atom_center = atomPos.mean(axis=0)
grid_origin = atom_center - np.array([4.0, 4.0, 4.0])  # 8x8x8 box centered on molecule

grid_spec = {
    'origin': grid_origin,
    'dA': np.array([8.0/60, 0.0, 0.0]),
    'dB': np.array([0.0, 8.0/60, 0.0]),
    'dC': np.array([0.0, 0.0, 8.0/60]),
    'ngrid': np.array([60, 60, 60], dtype=np.int32)  # Full 3D grid for task generation
}

print(f"Grid origin: {grid_origin}")
print(f"Grid ngrid: {grid_spec['ngrid']}")
print(f"Atom center: {atom_center}")

# DEBUG: Check coefficient flattening manually
numorb_max = max(norb_per)
coeffs_flat_debug = np.zeros(natoms * numorb_max, dtype=np.float32)
for ia in range(natoms):
    i0 = ia * numorb_max
    no = norb_per[ia]
    coeffs_flat_debug[i0:i0+no] = coeffs_opencl_order[ia, :no]
print(f"\nDEBUG: Manually flattened coefficients (numorb_max={numorb_max}):")
print(coeffs_flat_debug)
print(f"  Atom 0 (O) coeff_base=0: {coeffs_flat_debug[0:4]}")
print(f"  Atom 1 (H) coeff_base=4: {coeffs_flat_debug[4:5]}")
print(f"  Atom 2 (H) coeff_base=8: {coeffs_flat_debug[8:9]}")

# DEBUG: Check atom_data setup
print(f"\nDEBUG: Setting up atoms_dict:")
print(f"  atomTypes (Z): {atomTypes}")
print(f"  nz_map: {projector.basis_meta['nz_map']}")
for ia in range(natoms):
    Z = int(atomTypes[ia])
    type_idx = projector.basis_meta['nz_map'][Z]
    print(f"  Atom {ia}: Z={Z} -> type_idx={type_idx}, pos={atoms_dict['pos'][ia]}")

# Run OpenCL projection
print(f"\nRunning OpenCL projection...")
try:
    psi_opencl_3d = projector.project_orbital(
        coeffs=coeffs_opencl_order.astype(np.float32),
        norb_per=norb_per,
        atoms_dict=atoms_dict,
        grid_spec=grid_spec,
        nMaxAtom=64
    )
    # Analyze full 3D result
    print(f"OpenCL 3D result shape: {psi_opencl_3d.shape}")
    print(f"OpenCL 3D full range: [{psi_opencl_3d.min():.6f}, {psi_opencl_3d.max():.6f}]")
    
    # Find z-slice with maximum absolute value
    max_per_z = np.max(np.abs(psi_opencl_3d), axis=(0,1))
    iz_max = np.argmax(max_per_z)
    print(f"OpenCL max abs value per z-slice (first 10): {max_per_z[:10]}")
    print(f"OpenCL max abs at iz={iz_max}: {max_per_z[iz_max]:.6f}")
    
    # For MO 4 (HOMO-1, in-plane lone pair/sigma), max is at z=0 (molecular plane)
    z_target = atom_center[2]  # z=0, molecular plane
    iz = int((z_target - grid_origin[2]) / grid_spec['dC'][2])
    iz = max(0, min(iz, grid_spec['ngrid'][2] - 1))  # Clamp to valid range
    psi_opencl = psi_opencl_3d[:, :, iz:iz+1]  # Keep as (nx, ny, 1) for comparison
    print(f"OpenCL z-slice at z={z_target:.2f}Å (iz={iz}): [{psi_opencl.min():.6f}, {psi_opencl.max():.6f}]")
except Exception as e:
    print(f"OpenCL projection failed: {e}")
    import traceback
    traceback.print_exc()
    psi_opencl = None

# Run Fortran projection for comparison
print(f"\nRunning Fortran projection...")

# Create grid points for Fortran (matching OpenCL grid at molecular plane z=0)
nx, ny, nz = grid_spec['ngrid']
X = np.linspace(grid_origin[0] + grid_spec['dA'][0]*0.5, 
                grid_origin[0] + grid_spec['dA'][0]*(nx-0.5), nx)
Y = np.linspace(grid_origin[1] + grid_spec['dB'][1]*0.5,
                grid_origin[1] + grid_spec['dB'][1]*(ny-0.5), ny)
Z_fort = np.array([atom_center[2]])  # z=0, molecular plane

XX, YY, ZZ = np.meshgrid(X, Y, Z_fort, indexing='ij')
points = np.stack([XX.ravel(), YY.ravel(), ZZ.ravel()], axis=1)

print(f"Grid points shape: {points.shape}")
print(f"Grid point range X: [{points[:,0].min():.3f}, {points[:,0].max():.3f}]")
print(f"Grid point range Y: [{points[:,1].min():.3f}, {points[:,1].max():.3f}]")
print(f"Grid point Z: {points[0,2]:.3f}")

# Evaluate with Fortran (note: -points because Fortran expects vector TO origin)
# NOTE: Fortran orb2points uses 0-based MO indexing (iMO=0 is first MO)
psi_fortran_flat = fc.orb2points(-points, iMO=mo_idx_0based, ikpoint=1)  # 0-based
psi_fortran = psi_fortran_flat.reshape(nx, ny, 1)  # Keep as (60, 60, 1) for comparison

print(f"Fortran result shape: {psi_fortran.shape}")
print(f"Fortran range: [{psi_fortran.min():.6f}, {psi_fortran.max():.6f}]")

# Compare results
if psi_opencl is not None:
    print(f"\n{'='*80}")
    print("COMPARISON")
    print(f"{'='*80}")
    
    # Flatten for comparison
    ocl_flat = psi_opencl.ravel()
    for_flat = psi_fortran.ravel()
    
    # Compute differences
    diff = ocl_flat - for_flat
    rel_diff = np.abs(diff) / (np.abs(for_flat) + 1e-10)
    
    print(f"Max absolute difference: {np.max(np.abs(diff)):.6e}")
    print(f"Mean absolute difference: {np.mean(np.abs(diff)):.6e}")
    print(f"Max relative difference: {np.max(rel_diff):.6e}")
    print(f"Mean relative difference: {np.mean(rel_diff):.6e}")
    
    # Correlation
    corr = np.corrcoef(ocl_flat, for_flat)[0, 1]
    print(f"Correlation: {corr:.6f}")
    
    # Create comparison plots
    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    
    im0 = axes[0, 0].imshow(psi_fortran[:, :, 0].T, origin='lower', cmap='RdBu_r')
    axes[0, 0].set_title(f'Fortran MO {mo_idx_fortran}')
    plt.colorbar(im0, ax=axes[0, 0])
    
    im1 = axes[0, 1].imshow(psi_opencl[:, :, 0].T, origin='lower', cmap='RdBu_r')
    axes[0, 1].set_title(f'OpenCL MO {mo_idx_fortran}')
    plt.colorbar(im1, ax=axes[0, 1])
    
    im2 = axes[0, 2].imshow(diff.reshape(nx, ny).T, origin='lower', cmap='RdBu_r')
    axes[0, 2].set_title(f'Difference (OCL - Fort)')
    plt.colorbar(im2, ax=axes[0, 2])
    
    # Scatter plot
    axes[1, 0].scatter(for_flat, ocl_flat, alpha=0.1, s=1)
    axes[1, 0].plot([for_flat.min(), for_flat.max()], [for_flat.min(), for_flat.max()], 'r--')
    axes[1, 0].set_xlabel('Fortran')
    axes[1, 0].set_ylabel('OpenCL')
    axes[1, 0].set_title(f'Correlation: {corr:.4f}')
    
    # Histogram of differences
    axes[1, 1].hist(diff, bins=50, alpha=0.7)
    axes[1, 1].set_xlabel('Difference (OCL - Fort)')
    axes[1, 1].set_title('Difference Distribution')
    
    # Relative error
    axes[1, 2].hist(rel_diff, bins=50, alpha=0.7)
    axes[1, 2].set_xlabel('Relative Error')
    axes[1, 2].set_title(f'Rel Error (max={np.max(rel_diff):.3e})')
    
    plt.tight_layout()
    plt.savefig('export/h2o_opencl_vs_fortran_comparison.png', dpi=150)
    print(f"\nComparison plot saved to export/h2o_opencl_vs_fortran_comparison.png")

print(f"\n{'='*80}")
print("DONE")
print(f"{'='*80}")
