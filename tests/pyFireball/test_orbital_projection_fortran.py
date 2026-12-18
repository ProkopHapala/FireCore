#!/usr/bin/env python3
"""
Reference implementation of orbital projection using Fortran orb2points.

This script uses the Fortran firecore_orb2points function to correctly project
a molecular orbital to a real-space grid, serving as a reference for validating
the OpenCL implementation.

Key difference from current (incorrect) implementation:
- Fortran uses spherical harmonics order: [py, pz, px] for p-orbitals
- Current OpenCL assumes Cartesian order: [px, py, pz]
- This causes wrong symmetry and sign in the projected wavefunction
"""

import os
import sys
import argparse
import numpy as np
import matplotlib.pyplot as plt

# Allow running from tests/pyFireball
sys.path.append(os.path.join(os.path.dirname(__file__), "..", ".."))

from pyBall.AtomicSystem import AtomicSystem
from pyBall import FireCore as fc
from pyBall.FireballOCL.STM_utils import set_export_dir, save_plot, plot_atoms


def main():
    parser = argparse.ArgumentParser(description="Reference orbital projection using Fortran orb2points")
    parser.add_argument("--xyz", default="../../cpp/common_resources/xyz/PTCDA.xyz", help="Path to XYZ file")
    parser.add_argument("--mo", type=int, default=None, help="MO index (1-based). If None, use HOMO")
    parser.add_argument("--z", type=float, default=3.0, help="Height above molecular plane for projection (Å)")
    parser.add_argument("--size", type=float, default=20.0, help="Grid size in Å")
    parser.add_argument("--n", type=int, default=100, help="Grid resolution (nx=ny=n)")
    parser.add_argument("--nmax_scf", type=int, default=200, help="Max SCF iterations")
    parser.add_argument("--verbosity", type=int, default=0,  help="Fireball verbosity")
    parser.add_argument("--outdir", default="export/orbital_projection_fortran", help="Output directory")
    args = parser.parse_args()

    export_dir = set_export_dir(args.outdir)

    # Load molecule
    print(f"Loading molecule from {args.xyz}")
    mol = AtomicSystem(fname=args.xyz)
    print(f"Loaded {len(mol.apos)} atoms")

    # Initialize Fireball
    print("Initializing Fireball...")
    fc.setVerbosity(args.verbosity)
    fc.initialize(atomType=mol.atypes, atomPos=mol.apos, verbosity=args.verbosity)

    # Get dimensions
    dims = fc.get_HS_dims()
    norb = dims.norbitals
    nelec = dims.nelec
    homo_idx = nelec // 2
    print(f"norb={norb}, nelec={nelec}, HOMO index (1-based)={homo_idx}")

    # Run SCF
    print(f"Running SCF (nmax_scf={args.nmax_scf})...")
    forces, energies = fc.evalForce(mol.apos, nmax_scf=args.nmax_scf)
    print(f"SCF done. Etot={energies[0]:.6f} eV")

    # Get eigenvalues
    eigen = fc.get_eigen(ikp=1, norb=norb)
    print(f"Got {len(eigen)} eigenvalues")

    # Select MO
    if args.mo is None:
        mo_idx = homo_idx
    else:
        mo_idx = args.mo
    E_mo = eigen[mo_idx - 1]
    print(f"Selected MO {mo_idx} (HOMO{mo_idx - homo_idx:+d}) with E={E_mo:.4f} eV")

    # Build grid in molecular plane
    print("Building projection grid...")
    origin = mol.apos.mean(axis=0)
    normal = np.array([0.0, 0.0, 1.0])  # Assume z-normal for planar molecules

    # Create orthonormal in-plane basis
    trial = np.array([1.0, 0.0, 0.0])
    if abs(np.dot(trial, normal)) > 0.9:
        trial = np.array([0.0, 1.0, 0.0])
    x_axis = trial - np.dot(trial, normal) * normal
    x_axis /= np.linalg.norm(x_axis)
    y_axis = np.cross(normal, x_axis)
    y_axis /= np.linalg.norm(y_axis)

    # Grid parameters
    xs = np.linspace(-args.size/2, args.size/2, args.n)
    ys = np.linspace(-args.size/2, args.size/2, args.n)
    X, Y = np.meshgrid(xs, ys)

    # Generate 3D points at height z above plane
    plane_origin = origin + args.z * normal
    points = plane_origin[None, :] + X[..., None] * x_axis[None, None, :] + Y[..., None] * y_axis[None, None, :]
    points = points.reshape(-1, 3)

    print(f"Grid: {args.n}x{args.n} points, z={args.z} Å above plane")

    # Project orbital using Fortran orb2points
    print(f"Projecting MO {mo_idx} using Fortran orb2points...")
    mo_values = fc.orb2points(points, iMO=mo_idx, ikpoint=1)
    mo_2d = mo_values.reshape(args.n, args.n)

    print(f"MO value range: [{mo_2d.min():.3e}, {mo_2d.max():.3e}]")

    # Plot signed wavefunction
    fig, axes = plt.subplots(1, 2, figsize=(14, 6))
    fig.suptitle(f"MO {mo_idx} (HOMO{mo_idx - homo_idx:+d}) E={E_mo:.4f} eV - Fortran orb2points Reference")

    # Signed wavefunction (bwr colormap, symmetric)
    vmax = max(abs(mo_2d.min()), abs(mo_2d.max()))
    im0 = axes[0].imshow(mo_2d.T, origin='lower', extent=[xs.min(), xs.max(), ys.min(), ys.max()],  cmap='bwr', vmin=-vmax, vmax=vmax, aspect='equal')
    plot_atoms(axes[0], mol.apos, mol.atypes, color='green', ms=4)
    axes[0].set_xlabel("x (Å)")
    axes[0].set_ylabel("y (Å)")
    axes[0].set_title("Signed wavefunction ψ(r)")
    plt.colorbar(im0, ax=axes[0])

    # Squared density (hot colormap)
    im1 = axes[1].imshow(mo_2d**2, origin='lower',  extent=[xs.min(), xs.max(), ys.min(), ys.max()], cmap='hot', aspect='equal')
    plot_atoms(axes[1], mol.apos, mol.atypes, color='green', ms=4)
    axes[1].set_xlabel("x (Å)")
    axes[1].set_ylabel("y (Å)")
    axes[1].set_title("Squared density |ψ(r)|²")
    plt.colorbar(im1, ax=axes[1])

    plt.tight_layout()
    save_plot(fig, f"mo{mo_idx:04d}_fortran_ref", export_dir, dpi=140)

    # Save numerical data
    np.savez(os.path.join(export_dir, f"mo{mo_idx:04d}_fortran_ref.npz"), X=X, Y=Y, Z=mo_2d, mo_idx=mo_idx, E=E_mo, origin=origin, z=args.z, size=args.size)

    print(f"Saved to {export_dir}")
    print("Done.")


if __name__ == "__main__":
    main()
