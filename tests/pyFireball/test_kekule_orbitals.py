#!/usr/bin/env python3
"""Headless test: Kekule geometry -> DFTB relax -> FireCore orbitals -> PNG plots.

Run from tests/pyFireball/ directory so Fdata symlink is found:
    cd tests/pyFireball
    python test_kekule_orbitals.py

Outputs:
    export/kekule_orbitals/*.png

IMPORTANT NOTES for Kekule Explorer GUI plotting:
- Orbital and density plotting now work correctly in Kekule Explorer
- DO NOT use indexing='ij' in meshgrid - use default xy indexing
- DO NOT use .T transpose after reshape - data should be used as-is
- Density plotting: use 'bwr' colormap, NOT 'hot' - VisPy's 'hot' colormap has a bug
  where it expects RGB input (shape with 3 components) instead of scalar values,
  causing "operands could not be broadcast together with shapes (10000,) (3,)" error.
  The 'bwr' colormap is a MatplotlibColormap that correctly handles scalar input.
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "..", ".."))

from pyBall.KekuleBackend import KekuleBackend
from pyBall.AtomicSystem import AtomicSystem
from pyBall import FireCore as fc
from pyBall.FireballOCL.STM_utils import (
    set_export_dir, save_plot, plot_atoms, project_orbital_to_points,
    get_orbital_layout, build_grid_spec
)

# --- Ensure Fdata symlink exists (same convention as other tests) ---
_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_FDATA_LOCAL = os.path.join(_THIS_DIR, "Fdata")
_FDATA_RELATIVE = "../Fireball/Fdata_HCNOS"
if not (os.path.lexists(_FDATA_LOCAL) and os.path.realpath(_FDATA_LOCAL).endswith("Fdata_HCNOS")):
    if os.path.lexists(_FDATA_LOCAL):
        os.unlink(_FDATA_LOCAL)
    os.symlink(_FDATA_RELATIVE, _FDATA_LOCAL)


def build_molecule():
    """Build a test molecule (benzene + one extra ring = naphthalene-like)."""
    kb = KekuleBackend(a_CC=1.42)
    # Add two adjacent benzene rings
    kb.add_ring(0, 0)
    kb.add_ring(1, 0)
    # Add hydrogens
    kb.adjust_h()
    print(f"Built molecule: {len(kb.sys.apos)} atoms")
    print(f"  elements: {dict(zip(*np.unique(kb.sys.enames, return_counts=True)))}")
    return kb


def relax_with_dftb(kb, workdir='kekule_dftb_relax'):
    """Optional DFTB+ relaxation. Skip if DFTB not configured."""
    try:
        E, forces, lvs = kb.run_relaxation(workdir=workdir)
        print(f"DFTB relaxation done: E={E:.6f} eV")
        return True
    except Exception as e:
        print(f"DFTB relaxation skipped: {e}")
        return False


def run_firecore_scf(kb):
    """Initialize FireCore and run SCF on the current geometry."""
    # Convert enames to atomic numbers for FireCore
    from pyBall import elements
    atypes = np.array([elements.ELEMENT_DICT[e][0] for e in kb.sys.enames], dtype=np.int32)
    apos = np.array(kb.sys.apos, dtype=np.float64)

    fc.setVerbosity(0)
    fc.initialize(atomType=atypes, atomPos=apos)

    # Run SCF
    print("Running FireCore SCF...")
    fc.evalForce(apos, nmax_scf=200)

    # Get dimensions and eigenvalues
    dims = fc.get_HS_dims()
    norb = int(dims.norbitals)
    eigen = fc.get_eigen(ikp=1, norb=norb)

    # HOMO/LUMO
    occ = np.where(eigen < 0.0)[0]
    homo = int(occ[-1]) if len(occ) > 0 else len(eigen) // 2 - 1
    lumo = homo + 1
    print(f"HOMO={homo + 1} E={eigen[homo]:.4f} eV")
    print(f"LUMO={lumo + 1} E={eigen[lumo]:.4f} eV")

    # Get wavefunction coefficients
    C = fc.get_wfcoef(norb=norb)

    return dims, eigen, C, homo, lumo, atypes, apos


def project_orbital_firecore(apos, imo, z_height=2.0, size=12.0, n=120):
    """Project a single MO to a 2D xy-plane at given z using FireCore orb2points.

    Returns:
        X, Y, psi_2d, extent
    """
    # Build grid points
    origin = apos.mean(axis=0)
    grid_origin = origin - np.array([size / 2, size / 2, 0.0])
    xs = np.linspace(grid_origin[0], grid_origin[0] + size, n)
    ys = np.linspace(grid_origin[1], grid_origin[1] + size, n)
    X, Y = np.meshgrid(xs, ys, indexing='ij')
    Z = np.zeros_like(X) + (origin[2] + z_height)
    points = np.stack([X.ravel(), Y.ravel(), Z.ravel()], axis=1)

    # FireCore orb2points (1-based MO index)
    psi_flat = fc.orb2points(points.astype(np.float64), iMO=int(imo + 1), ikpoint=1)
    psi_2d = np.asarray(psi_flat, dtype=np.float64).reshape(n, n).T

    extent = [grid_origin[0], grid_origin[0] + size, grid_origin[1], grid_origin[1] + size]
    return X, Y, psi_2d, extent


def plot_orbital_panel(ax, X, Y, psi, extent, apos, atypes, title, cmap='bwr'):
    """Plot a single orbital panel."""
    vmax = max(abs(np.min(psi)), abs(np.max(psi)))
    if vmax < 1e-30:
        vmax = 1.0
    im = ax.imshow(psi, origin='lower', extent=extent,
                   cmap=cmap, vmin=-vmax, vmax=vmax, aspect='equal')
    ax.set_title(title)
    ax.set_xlabel('x (Å)')
    ax.set_ylabel('y (Å)')
    plot_atoms(ax, apos, atypes, color='green', ms=4)
    plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)
    return im


def main():
    os.chdir(os.path.dirname(__file__))
    outdir = set_export_dir(os.path.join(_THIS_DIR, "export", "kekule_orbitals"))
    print(f"Output directory: {outdir}")

    # 1. Build molecule
    kb = build_molecule()
    kb.save_xyz(os.path.join(outdir, "molecule_initial.xyz"))

    # 2. Optional DFTB relaxation
    relaxed = relax_with_dftb(kb)
    if relaxed:
        kb.save_xyz(os.path.join(outdir, "molecule_relaxed.xyz"))

    # 3. FireCore SCF
    dims, eigen, C, homo, lumo, atypes, apos = run_firecore_scf(kb)

    # 4. Project and plot HOMO and LUMO at different heights
    z_list = [1.0, 2.0, 4.0]
    mo_list = [
        (homo, "HOMO"),
        (lumo, "LUMO"),
        (homo - 1, "HOMO-1") if homo > 0 else None,
        (lumo + 1, "LUMO+1") if lumo < len(eigen) - 1 else None,
    ]
    mo_list = [m for m in mo_list if m is not None]

    for z in z_list:
        print(f"\n--- z = {z} Å ---")
        n_mos = len(mo_list)
        fig, axes = plt.subplots(2, 2, figsize=(12, 10))
        axes = axes.ravel()

        for idx, (imo, label) in enumerate(mo_list):
            print(f"  Projecting {label} (MO {imo + 1})...")
            X, Y, psi, extent = project_orbital_firecore(
                apos, imo, z_height=z, size=14.0, n=100
            )
            E = eigen[imo]
            title = f"{label} (MO {imo + 1}) E={E:+.3f} eV  z={z:.1f}Å"
            plot_orbital_panel(axes[idx], X, Y, psi, extent, apos, atypes, title)

        plt.tight_layout()
        save_plot(fig, f"orbitals_z{z:.1f}", outdir, dpi=140)

    print("\nDone.")


if __name__ == "__main__":
    main()
