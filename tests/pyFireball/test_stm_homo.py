#!/usr/bin/env python3
"""
Basic STM test: Compare transport methods at HOMO energy.

PURPOSE:
  Validate that all STM transport methods produce maps resembling the PTCDA HOMO orbital
  when evaluated at the HOMO energy with a single H-atom tip at z=3.0 Å.

PHYSICAL BACKGROUND:
  The STM current in the Landauer-Büttiker formalism is:
    I = (2e/h) ∫ T(E) [f(E-μ_L) - f(E-μ_R)] dE

  At small bias and fixed energy E, the spatial variation of the current is dominated by
  the transmission T(E,x,y). Three complementary approaches are compared:

  1) NEGF Caroli (direct solver):
     G^r(E) = [(E+iη)S - H - Σ_L - Σ_R]^{-1}
     T(E) = Tr[Γ_L G^r Γ_R G^a]

  2) NEGF response metric (deterministic probe):
     A = (E+iη)S - H - Σ_L - Σ_R
     x = solve(A, b)  # b = source vector on lead L
     resp = x† Γ_R x  # measures coupling to lead R

  3) MO overlap (sum over states, dominated by HOMO):
     v_smp(s) = Σ_{i∈tip} H_{TS}(i,:)  # effective tip→sample coupling vector
     t_n(s) = v_smp(s) · C_{:,n}        # overlap with MO n
     I(s) = |t_n(s)|²                   # intensity

  At the HOMO energy, the MO overlap method should produce a map that visually
  resembles the HOMO orbital shape (including nodal planes). The NEGF methods
  should produce similar maps if the coupling is weak and the lead broadening is
  small.

TEST CONFIGURATION:
  - Tip: Single hydrogen atom (s-orbital only, px/py/pz padded with zeros)
  - Sample: PTCDA molecule
  - Energy: PTCDA HOMO orbital energy (from eigenvalues)
  - Height: z = 3.0 Å above sample center
  - Scan: 2D xy map ±7 Å, step 0.5 Å

EXPECTED OUTCOME:
  All methods should produce similar 2D maps that visually resemble the HOMO orbital.
  The MO overlap map should clearly show the HOMO nodal structure.

USAGE:
  cd tests/pyFireball
  python test_stm_homo.py

  REQUIRES:
    - export/stm_phase1/dos_H.npz (single H atom tip DOS)
    - export/stm_phase1/dos_PTCDA.npz (PTCDA sample DOS with eps and C arrays)

  To regenerate DOS files with eigenvectors:
    python stm_compute_dos.py --xyz H.xyz --out export/stm_phase1/dos_H.npz
    python stm_compute_dos.py --xyz PTCDA.xyz --out export/stm_phase1/dos_PTCDA.npz

OUTPUTS:
  - export/stm_homo_test/homo_map_compare.png (2x2 comparison of methods)
  - export/stm_homo_test/homo_map_compare.npz (numerical data)
  - export/stm_homo_test/pdos_total.png (PDOS curve)
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt

# Path setup — must run from tests/pyFireball (Fireball requires cwd = Fdata parent)
_THIS_DIR  = os.path.dirname(os.path.abspath(__file__))
_REPO_ROOT = os.path.normpath(os.path.join(_THIS_DIR, "..", ".."))
if _REPO_ROOT not in sys.path:
    sys.path.insert(0, _REPO_ROOT)
os.chdir(_THIS_DIR)

# Fdata symlink
_FDATA_HCNOS = os.path.join(_REPO_ROOT, "tests", "Fireball", "Fdata_HCNOS")
_FDATA_LOCAL  = os.path.join(_THIS_DIR, "Fdata")
if os.path.realpath(_FDATA_LOCAL) if os.path.exists(_FDATA_LOCAL) else "" != os.path.realpath(_FDATA_HCNOS):
    if os.path.lexists(_FDATA_LOCAL):
        os.unlink(_FDATA_LOCAL)
    os.symlink(_FDATA_HCNOS, _FDATA_LOCAL)

from pyBall.FireballOCL.STM import (
    build_inter_system_blocks_exp_sk, assemble_combined_HS,
    select_atoms_by_xy_radius, select_lead_orbitals_by_atoms,
    negf_current, negf_response_at_energy,
    coupling_vec_tip_to_sample, mo_overlap_amplitude,
    find_homo_from_eps, project_pdos_to_grid
)
from pyBall.FireballOCL.STM_utils import set_export_dir, save_plot, plot_2d_map, plot_atoms, project_orbital_to_grid


def main():
    export_dir = set_export_dir(os.path.join(os.path.dirname(__file__), "export", "stm_homo_test"))

    dos_tip_path = os.path.join(os.path.dirname(__file__), "export", "stm_phase1", "dos_H.npz")
    dos_smp_path = os.path.join(os.path.dirname(__file__), "export", "stm_phase1", "dos_PTCDA.npz")

    if not os.path.exists(dos_tip_path):
        raise FileNotFoundError(f"Missing tip DOS file: {dos_tip_path}  (expected single-H tip; generate with stm_compute_dos.py)")
    if not os.path.exists(dos_smp_path):
        raise FileNotFoundError(f"Missing sample DOS file: {dos_smp_path}")

    tip = np.load(dos_tip_path)
    smp = np.load(dos_smp_path)

    for k in ['H','S','atomTypes','atomPos','orb2atom','norb_per']:
        if k not in tip: raise KeyError(f"tip npz missing '{k}'")
        if k not in smp: raise KeyError(f"smp npz missing '{k}'")
    if ('eps' not in smp) or ('C' not in smp):
        raise KeyError("Sample dos_PTCDA.npz missing 'eps'/'C' (regenerate DOS with updated stm_compute_dos.py)")

    # Choose HOMO energy of sample
    E_F = float(smp['E_fermi']) if ('E_fermi' in smp) else None
    mo_idx, E_homo = find_homo_from_eps(smp['eps'], E_fermi=E_F)
    print(f"HOMO: mo={mo_idx}  E={E_homo:.6f} eV  E_F={E_F}")

    # Scan parameters
    z = 3.0
    xy_range = 7.0
    xy_step = 0.5
    x_arr = np.arange(-xy_range, xy_range + xy_step*0.5, xy_step)
    y_arr = np.arange(-xy_range, xy_range + xy_step*0.5, xy_step)

    # Coupling parameters (vacuum exponential + SK angular)
    beta = 1.0
    r0 = 3.0
    rcut = 6.0
    A_ss = -1.0
    A_sp = -1.0
    A_ppsig = -1.0
    A_pppi = +1.0

    # Lead definitions (WBL): pick few atoms around contact region
    # For this HOMO test we use simple geometric selection:
    #   - tip lead: all tip orbitals
    #   - sample lead: atoms with lowest z (surface-contact)
    leadL = np.arange(tip['H'].shape[0], dtype=int)
    smp_atom_ids = np.where(smp['atomPos'][:,2] <= (np.min(smp['atomPos'][:,2]) + 0.2))[0]
    leadR = select_lead_orbitals_by_atoms(smp['orb2atom'], smp_atom_ids)

    gammaL = 2.0
    gammaR = 2.0
    eta = 1e-4

    I_caroli = np.zeros((len(x_arr), len(y_arr)), dtype=float)
    I_resp   = np.zeros((len(x_arr), len(y_arr)), dtype=float)
    I_mo     = np.zeros((len(x_arr), len(y_arr)), dtype=float)

    tip_types = tip['atomTypes']
    tip_pos0  = tip['atomPos']
    smp_types = smp['atomTypes']
    smp_pos   = smp['atomPos']

    tip_center = tip_pos0.mean(axis=0)
    smp_center = smp_pos.mean(axis=0)
    tip_pos_base = tip_pos0 - tip_center  # center tip at origin

    # Evaluate maps
    for ix, x in enumerate(x_arr):
        for iy, y in enumerate(y_arr):
            tip_offset = np.array([float(x), float(y), float(z)]) + smp_center
            tip_pos = tip_pos_base + tip_offset[None, :]

            pairs, Hb, Sb = build_inter_system_blocks_exp_sk(
                tip_types, tip_pos, tip['norb_per'],
                smp_types, smp_pos, smp['norb_per'],
                rcut=rcut, beta=beta, r0=r0,
                A_ss=A_ss, A_sp=A_sp, A_pp_sig=A_ppsig, A_pp_pi=A_pppi,
                overlap_scale=0.0
            )

            # MO overlap diagnostic (HOMO only): I ~ |t|^2
            v_s = coupling_vec_tip_to_sample(tip['H'].shape[0], smp['H'].shape[0], tip['norb_per'], smp['norb_per'], pairs, Hb, reduce_tip='sum')
            _, t2 = mo_overlap_amplitude(v_s, smp['C'], mo_idx)
            I_mo[ix, iy] = t2

            # Assemble combined system for NEGF
            Hc, Sc = assemble_combined_HS(
                tip['H'], tip['S'], tip['orb2atom'], tip['norb_per'],
                smp['H'], smp['S'], smp['orb2atom'], smp['norb_per'],
                tip_pos, smp_pos, pairs, Hb, Sb, tip_offset=np.array([0.0, 0.0, 0.0])
            )

            # Caroli at single energy
            _, T = negf_current(np.array([E_homo]), Hc, Sc, leadL, leadR, gammaL=gammaL, gammaR=gammaR, eta=eta, E0=E_homo, E1=E_homo)
            I_caroli[ix, iy] = float(T[0])

            # Response metric at single energy
            I_resp[ix, iy] = negf_response_at_energy(E_homo, Hc, Sc, leadL, leadR, gammaL=gammaL, gammaR=gammaR, eta=eta, source='L', measure='R', normalize=True)

        if (ix % max(1, len(x_arr)//10)) == 0:
            print(f" ix={ix}/{len(x_arr)}  x={x:7.3f}")

    # PDOS curve and real-space projection around HOMO
    fig_pdos, ax_pdos = plt.subplots(1,1, figsize=(7,4))
    ax_pdos.plot(smp['E_grid'], smp['A'].sum(axis=1), 'k-', lw=1.0)
    ax_pdos.axvline(E_homo, color='r', lw=1.0, ls='--')
    ax_pdos.set_xlabel('E (eV)'); ax_pdos.set_ylabel('PDOS total'); ax_pdos.set_title('PTCDA PDOS (total)')
    save_plot(fig_pdos, 'pdos_total', export_dir)

    # 3D PDOS projection (energy window around HOMO) and slice at z ~ (center+z)
    fdata_basis_dir = os.path.join(os.path.dirname(__file__), 'Fdata')
    try:
        dens3d, grid = project_pdos_to_grid(smp['A'], smp['E_grid'], E_homo, smp_types, smp_pos, smp['orb2atom'], fdata_basis_dir, dE_window=0.05, step=0.2, margin=3.5)
        org = np.array(grid['origin'], dtype=float)
        stepv = float(grid['dA'][0])
        iz = int(np.clip(np.round((smp_center[2] + z - org[2]) / stepv), 0, dens3d.shape[2]-1))
        pdos_xy = dens3d[:, :, iz]
    except Exception as e:
        print(f"[WARN] PDOS projection failed: {e}")
        pdos_xy = None

    # Plot comparison (2x2) - use bwr colormap with asymmetric normalization per map
    fig, axes = plt.subplots(2, 2, figsize=(12, 10))
    fig.suptitle(f"HOMO (E={E_homo:.3f} eV) STM Comparison — Single H tip at z={z:.1f} Å")

    # MO overlap - bwr asymmetric (use actual min/max)
    plot_2d_map(axes[0,0], I_mo, x_arr, y_arr, "MO overlap intensity |t|²", cmap='bwr', vmin=I_mo.min(), vmax=I_mo.max())
    plot_atoms(axes[0,0], smp['atomPos'], smp['atomTypes'], color='green', ms=3)

    # NEGF response - bwr asymmetric (use actual min/max)
    plot_2d_map(axes[0,1], I_resp, x_arr, y_arr, "NEGF response metric", cmap='bwr', vmin=I_resp.min(), vmax=I_resp.max())
    plot_atoms(axes[0,1], smp['atomPos'], smp['atomTypes'], color='green', ms=3)

    # NEGF Caroli - bwr asymmetric (use actual min/max)
    plot_2d_map(axes[1,0], I_caroli, x_arr, y_arr, "NEGF Caroli transmission", cmap='bwr', vmin=I_caroli.min(), vmax=I_caroli.max())
    plot_atoms(axes[1,0], smp['atomPos'], smp['atomTypes'], color='green', ms=3)

    if pdos_xy is not None:
        xa = org[0] + np.arange(pdos_xy.shape[0]) * stepv
        ya = org[1] + np.arange(pdos_xy.shape[1]) * stepv
        im3 = plot_2d_map(axes[1,1], pdos_xy, xa, ya, f"PDOS proj slice z={z:.1f}Å (grid)")
        plot_atoms(axes[1,1], smp['atomPos'], smp['atomTypes'], color='green', ms=3)
    else:
        axes[1,1].axis('off')

    plt.tight_layout()
    save_plot(fig, 'homo_map_compare', export_dir)

    np.savez(os.path.join(export_dir, 'homo_map_compare.npz'),
             x=x_arr, y=y_arr, z=z,
             E_homo=E_homo, mo=mo_idx,
             I_mo=I_mo, I_resp=I_resp, I_caroli=I_caroli)

    # ═══ MO projection (signed and squared) ═══════════════════════════════════════
    print("\n" + "="*65)
    print("Projecting HOMO orbital to real-space grid (signed and squared)")
    print("="*65)

    try:
        fdata_basis = os.path.join(_THIS_DIR, "Fdata", "basis")
        if not os.path.isdir(fdata_basis):
            raise FileNotFoundError(f"Basis dir not found: {fdata_basis}")

        psi_signed, psi_sq, gspec = project_orbital_to_grid(
            smp['C'], mo_idx, smp['atomTypes'], smp['atomPos'],
            smp['orb2atom'].astype(int), smp['norb_per'],
            fdata_basis, step=0.2, margin=3.5
        )

        print(f"  Grid shape={psi_signed.shape}  range=[{psi_signed.min():.3e},{psi_signed.max():.3e}]")
        print(f"  Squared range=[{psi_sq.min():.3e},{psi_sq.max():.3e}]")

        # Take max projection along z for 2D comparison
        psi_signed_xy = psi_signed.max(axis=2)
        psi_sq_xy = psi_sq.max(axis=2)

        # Plot MO (signed and squared) with atoms
        fig_mo, axes_mo = plt.subplots(1, 2, figsize=(14, 6))
        fig_mo.suptitle(f"HOMO (mo={mo_idx}, E={E_homo:.3f} eV) Real-Space Projection")

        # Signed wavefunction (bwr colormap, symmetric around zero)
        vmax_signed = max(abs(psi_signed_xy.min()), abs(psi_signed_xy.max()))
        im_signed = axes_mo[0].imshow(psi_signed_xy.T, origin='lower',
                                     extent=[gspec['origin'][0], gspec['origin'][0] + gspec['ngrid'][0]*0.2,
                                             gspec['origin'][1], gspec['origin'][1] + gspec['ngrid'][1]*0.2],
                                     cmap='bwr', vmin=-vmax_signed, vmax=vmax_signed, aspect='equal')
        plot_atoms(axes_mo[0], smp['atomPos'], smp['atomTypes'], color='green', ms=4)
        axes_mo[0].set_xlabel("x (Å)")
        axes_mo[0].set_ylabel("y (Å)")
        axes_mo[0].set_title("Signed wavefunction ψ(r) (blue=positive, red=negative)")
        plt.colorbar(im_signed, ax=axes_mo[0])

        # Squared density (hot colormap)
        im_sq = axes_mo[1].imshow(psi_sq_xy.T, origin='lower',
                                 extent=[gspec['origin'][0], gspec['origin'][0] + gspec['ngrid'][0]*0.2,
                                         gspec['origin'][1], gspec['origin'][1] + gspec['ngrid'][1]*0.2],
                                 cmap='hot', aspect='equal')
        plot_atoms(axes_mo[1], smp['atomPos'], smp['atomTypes'], color='green', ms=4)
        axes_mo[1].set_xlabel("x (Å)")
        axes_mo[1].set_ylabel("y (Å)")
        axes_mo[1].set_title("Squared density |ψ(r)|²")
        plt.colorbar(im_sq, ax=axes_mo[1])

        plt.tight_layout()
        save_plot(fig_mo, "homo_projection", export_dir, dpi=140)

        # Save numerical data
        np.savez(os.path.join(export_dir, "homo_projection.npz"),
                 psi_signed=psi_signed, psi_sq=psi_sq, grid_spec=gspec)

    except Exception as e:
        import traceback
        traceback.print_exc()
        print(f"  [WARN] MO projection failed: {e}")


if __name__ == '__main__':
    main()
