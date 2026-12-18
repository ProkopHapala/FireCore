#!/usr/bin/env python3
r"""General MO vs Green's-function LDOS projection test for any molecule.

Goal:
- Verify Fireball sparse H,S mapping to dense AO matrix
- Compare orbital wavefunction \psi_n(r) against LDOS(r;E=eps_n)
- Verify Green's function parity (Fortran vs NumPy)
- Verify CPU LDOS projection parity
- Verify OpenCL LDOS projection parity

Usage:
    python test_mo_vs_ldos.py --xyz PTCDA.xyz --mo 74 --z 1.0
    python test_mo_vs_ldos.py --xyz H2O.xyz --orbitals "0-5" --z 1.0

Outputs:
    export/mo_vs_ldos/{mol_name}/moXXXX_parity.png  (4-panel: MO, LDOS_F, LDOS_CPU, LDOS_CL)

Run from:
  cd tests/pyFireball
  python test_mo_vs_ldos.py
"""

import os
import sys
import argparse
import numpy as np
import matplotlib.pyplot as plt

sys.path.append(os.path.join(os.path.dirname(__file__), "..", ".."))

from pyBall.AtomicSystem import AtomicSystem
from pyBall import FireCore as fc
from pyBall.FireballOCL.Grid import GridProjector
from pyBall.FireballOCL.STM_utils import (
    set_export_dir, save_plot, plot_atoms, project_orbital_to_points,
    get_orbital_layout, sparse_to_dense, dense_to_sparse_blocks, build_plane_grid
)

np.set_printoptions(precision=6, suppress=True, linewidth=np.inf)

_THIS_DIR = os.path.dirname(__file__)


def main():
    parser = argparse.ArgumentParser(description="General MO vs LDOS comparison for any molecule")
    parser.add_argument("--xyz", default="../../cpp/common_resources/xyz/PTCDA.xyz", help="Path to XYZ file")
    parser.add_argument("--mo", type=int, default=None, help="MO index (1-based). If None, use HOMO")
    parser.add_argument("--orbitals", type=str, default=None, help='MO indices: "0,1,2" or "0-5". If None, uses --mo or HOMO')
    parser.add_argument("--z", type=float, default=1.0, help="Height above molecular plane (Å)")
    parser.add_argument("--size", type=float, default=20.0, help="Grid extent (Å)")
    parser.add_argument("--n", type=int, default=160, help="Grid resolution (nx=ny=n)")
    parser.add_argument("--nmax_scf", type=int, default=200, help="Max SCF iterations")
    parser.add_argument("--verbosity", type=int, default=0, help="Fireball verbosity")
    parser.add_argument("--outdir", default="export/mo_vs_ldos", help="Output directory")
    parser.add_argument("--eta", type=float, default=1e-2, help="LDOS broadening (eV)")
    args = parser.parse_args()

    # Load molecule
    if not os.path.isabs(args.xyz):
        xyz_path = os.path.join(_THIS_DIR, args.xyz)
    else:
        xyz_path = args.xyz
    
    mol = AtomicSystem(xyz_path)
    atomPos = mol.apos.astype(np.float64)
    atomTypes = mol.atypes.astype(np.int32)
    natoms = mol.natoms
    mol_name = os.path.basename(xyz_path).replace('.xyz', '')

    export_dir = set_export_dir(os.path.join(args.outdir, mol_name))

    # Initialize Fireball
    fc.setVerbosity(args.verbosity)
    fc.initialize(atomType=atomTypes, atomPos=atomPos, verbosity=args.verbosity)

    # Run SCF
    fc.evalForce(atomPos, nmax_scf=args.nmax_scf)

    # Get dimensions and sparse data
    dims = fc.get_HS_dims()
    data = fc.get_HS_neighs(dims)  # neighbor metadata used only for dense->blocks packing later

    natoms = int(dims.natoms)
    norb = int(dims.norbitals)

    # Dense H,S from Fortran ktransform (Gamma)
    kpt = np.array((0.0, 0.0, 0.0), dtype=np.float64)
    Hk_fc, Sk_fc = fc.get_HS_k(kpt, norb)
    Hk_fc = np.asarray(Hk_fc, dtype=np.complex128)
    Sk_fc = np.asarray(Sk_fc, dtype=np.complex128)
    H = Hk_fc
    S = Sk_fc
    eig = fc.get_eigen(ikp=1, norb=norb)
    print(f"eigen (eV)={np.round(eig, 6)}")

    C = fc.get_wfcoef(norb=norb)

    # mapping for OpenCL basis/projectors
    n_orb_atom, offs = get_orbital_layout(data, natoms)
    norb_per = n_orb_atom.astype(np.int32)

    fdata_dir = os.path.join(_THIS_DIR, "Fdata")

    # grid plane
    X, Y, pts, extent = build_plane_grid(atomPos, z=args.z, size=args.size, n=args.n)

    gp = GridProjector(fdata_dir=fdata_dir)
    gp.verbosity = 0
    gp.load_basis(species_nz=sorted(set(atomTypes.tolist())))

    atoms_dict = {
        'pos': atomPos.astype(np.float32),
        'Rcut': np.full(natoms, 6.0, dtype=np.float32),
        'type': atomTypes.astype(np.int32),
    }

    xs = np.linspace(extent[0], extent[1], args.n)
    ys = np.linspace(extent[2], extent[3], args.n)
    dx = float(xs[1] - xs[0])
    dy = float(ys[1] - ys[0])
    origin = np.array([xs[0], ys[0], atomPos[:, 2].mean() + args.z], dtype=np.float32)
    grid_spec = {
        'origin': origin,
        'dA': np.array([dx, 0.0, 0.0], dtype=np.float32),
        'dB': np.array([0.0, dy, 0.0], dtype=np.float32),
        'dC': np.array([0.0, 0.0, 1.0], dtype=np.float32),
        'ngrid': np.array([args.n, args.n, 1], dtype=np.int32),
    }

    # Choose orbitals to plot
    if args.mo is not None:
        mo_list = [args.mo - 1]  # Convert to 0-based
    elif args.orbitals is not None:
        if '-' in args.orbitals:
            start, end = map(int, args.orbitals.split('-'))
            mo_list = list(range(start, end + 1))
        else:
            mo_list = [int(x) for x in args.orbitals.split(',')]
    else:
        # Default to HOMO-4 to LUMO+4 (like test_stm_orbital_projection.py)
        occupied = np.where(eig < 0)[0]
        if len(occupied) > 0:
            homo_idx = occupied[-1]
            lumo_idx = homo_idx + 1
        else:
            homo_idx = norb // 2
            lumo_idx = homo_idx + 1
        mo_list = list(range(max(0, homo_idx - 4), min(norb, lumo_idx + 4)))

    print(f"MO indices to plot: {[i+1 for i in mo_list]}")

    eta = args.eta

    # Build orbital-to-atom mapping for OpenCL projector
    orb2atom = np.array([ia for ia in range(natoms) for _ in range(int(n_orb_atom[ia]))], dtype=np.int32)

    for mo in mo_list:
        E = float(eig[mo])

        # --- Fortran reference panels
        psiF = np.asarray(fc.orb2points(pts.astype(np.float64), iMO=int(mo + 1), ikpoint=1), dtype=np.float64).reshape(args.n, args.n).T
        ldosF = np.asarray(fc.ldos2points(pts.astype(np.float64), E=E, eta=eta, mode=1, iMO=int(mo + 1), ikpoint=1), dtype=np.float64).reshape(args.n, args.n).T

        # --- Python Green's function from sparse->dense mapping
        Hs = H
        Ss = S
        z = E + 1j * eta
        A = z * S - H
        Gnp = np.linalg.inv(A)

        # Compare against Fortran G(k) (Gamma)
        Gfc = np.asarray(fc.get_G_k(kpt, E=E, eta=eta, norb=norb), dtype=np.complex128)
        dG = float(np.max(np.abs(Gnp - Gfc)))
        print(f"[G PARITY] MO {mo+1} max|Gnp-Gfc|={dG:.3e}")

        # --- CPU reference LDOS using Fortran-exported basis vectors at all points
        phi_all = np.asarray(fc.basis2points(pts.astype(np.float64), ikpoint=1), dtype=np.float64)  # (npts,norb)
        # ldosCPU(ip) = phi(ip)^T * spec * phi(ip)
        spec = -(1.0 / np.pi) * np.imag(Gnp)
        ldosCPU_flat = np.einsum('pi,ij,pj->p', phi_all, spec, phi_all, optimize=True)
        ldosCPU = np.asarray(ldosCPU_flat, dtype=np.float64).reshape(args.n, args.n).T
        dL_cpu = float(np.max(np.abs(ldosCPU - ldosF)))
        print(f"[LDOS CPU] MO {mo+1} max|ldosCPU-ldosF|={dL_cpu:.3e}")

        # --- OpenCL LDOS projection
        rho_blocks = dense_to_sparse_blocks(data, spec, natoms, int(dims.numorb_max))
        tasks_np, task_atoms_np = gp.build_tasks(atoms_dict, grid_spec, nMaxAtom=64)
        ldosCL3d = gp.project(rho_blocks, data, atoms_dict, grid_spec, tasks=(tasks_np, task_atoms_np), nMaxAtom=64, use_gpu_tasks=False, use_tiled=True)
        ldosCL = np.asarray(ldosCL3d[:, :, 0], dtype=np.float32).T

        dL_cl = float(np.max(np.abs(ldosCL - ldosF)))
        print(f"[LDOS CL]  MO {mo+1} max|ldosCL-ldosF|={dL_cl:.3e}")

        # --- OpenCL orbital projection
        psiCL_flat = project_orbital_to_points(C, int(mo), atomTypes, atomPos, orb2atom, n_orb_atom, os.path.join(fdata_dir, 'basis'), points=pts.astype(np.float32))
        psiCL = np.asarray(psiCL_flat, dtype=np.float64).reshape(args.n, args.n).T

        # Plot 2x2 panels
        fig, axes = plt.subplots(2, 2, figsize=(11, 8))
        fig.suptitle(f"{mol_name} MO {mo+1}  E={E:+.4f} eV  z={args.z:.1f} Å")

        # Row 1: MO (signed, bwr colormap)
        def _panel_mo(ax, Z, title):
            vmax = max(abs(np.min(Z)), abs(np.max(Z)))
            if vmax < 1e-30:
                vmax = 1.0
            im = ax.imshow(Z, origin='lower', extent=extent, cmap='bwr', vmin=-vmax, vmax=vmax, aspect='equal')
            ax.set_title(title)
            plot_atoms(ax, atomPos, atomTypes, color='green', ms=6)
            plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

        # Row 2: LDOS (positive, viridis colormap)
        def _panel_ldos(ax, Z, title):
            vmax = np.max(Z)
            if vmax < 1e-30:
                vmax = 1.0
            im = ax.imshow(Z, origin='lower', extent=extent, cmap='viridis', vmin=0, vmax=vmax, aspect='equal')
            ax.set_title(title)
            plot_atoms(ax, atomPos, atomTypes, color='green', ms=6)
            plt.colorbar(im, ax=ax, fraction=0.046, pad=0.04)

        _panel_mo(axes[0,0], psiF, "Fortran MO ψ(r)")
        _panel_mo(axes[0,1], psiCL, f"OpenCL MO ψ(r)")

        _panel_ldos(axes[1,0], ldosF, f"Fortran LDOS(r;E={E:+.3f})")
        _panel_ldos(axes[1,1], ldosCL, f"OpenCL LDOS (d={dL_cl:.2e})")

        for ax in axes.flat:
            ax.set_xlabel('x (Å)')
            ax.set_ylabel('y (Å)')

        plt.tight_layout()
        save_plot(fig, f"mo{mo+1:04d}_parity", export_dir)
        plt.close(fig)

    print(f"\nDone. Output in {export_dir}")


if __name__ == "__main__":
    main()
