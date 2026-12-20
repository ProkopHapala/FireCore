#!/usr/bin/env python3
"""Generate visual verification artifacts for the PN GPU optimization campaign:

  1) xylitol isolated relaxation trajectory (production split mode, SR3/SRcut=4.0)
  2) waterbox_4x4x4 PBC(1,1,1) relaxation trajectory (16 A cubic cell)

Outputs multi-frame extended-XYZ trajectories + convergence traces (CSV/PNG) into out_viz/.
Frames capture positions + forces every K steps through the canonical run_MD_PN() entry point.
Extended XYZ header carries step/E/maxF (and Lattice for PBC) so ASE/pymol/MolGUI can read it.
"""
import os, sys
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
out_dir  = os.path.join(this_dir, "out_viz")
os.makedirs(out_dir, exist_ok=True)
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))

import pyopencl as cl
from pyBall.AtomicSystem import AtomicSystem
from pyBall.OCL.MMFF import MMFF as MMFF_pyocl
from pyBall.OCL.MolecularDynamics import MolecularDynamics

WATERBOX = os.path.join(this_dir, "out_a11", "waterbox_4x4x4.mol2")
XYLITOL  = os.path.abspath(os.path.join(this_dir, "../../../cpp/common_resources/mol/xylitol.mol2"))


def make_system(path, nPBC, cell=16.0):
    mol = AtomicSystem(fname=path)
    mm = MMFF_pyocl(bTorsion=False, verbosity=0)
    mm.nPBC = nPBC
    if any(nPBC) and (not hasattr(mol, 'lvec') or mol.lvec is None or np.allclose(mol.lvec, 0)):
        mol.lvec = np.diag([cell, cell, cell])
    mm.toMMFFsp3_loc_PN(mol=mol, atom_types=mm.atom_types)
    mm.make_back_neighs(b_cap_neighs=False)
    if any(nPBC):
        mm.lvec = np.diag([cell, cell, cell]).astype(np.float32)
    return mm, mol


def build_md(mm, mode='split', sr_model=3, SRcut=4.0):
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.queue = cl.CommandQueue(md.ctx)
    md.init_PN(sr_model=sr_model, SRcut=SRcut, sEpairs=1.0, mode=mode, idum0=int(mm.idum0), ndum=int(mm.ndum), allow_synthetic=True)  # synthetic-fixture script (wrong physics — see __main__ guard)
    md.pack_system(0, mm)
    return md


def atom_species(mol, natoms, idum0):
    """Element symbols per site in internal (permuted) order; dummy (lone-pair) sites are written as X.
    mol.enames is permuted in-place by toMMFFsp3_loc_PN and covers only the real atoms [0,idum0)."""
    enames = getattr(mol, 'enames', None)
    if enames is None or len(enames) < idum0:
        raise RuntimeError(f"atom_species(): mol.enames missing/short ({None if enames is None else len(enames)}) for idum0={idum0}")
    out = []
    for i in range(natoms):
        if i >= idum0:
            out.append('X')
        else:
            e = str(enames[i])
            out.append(''.join(ch for ch in e if ch.isalpha())[:2] or 'X')
    return out


def capture_frame(md, natoms, nvec):
    apos   = md.download_buf('apos').astype(np.float32).reshape(-1, 4)
    aforce = md.download_buf('aforce').astype(np.float32).reshape(-1, 4)
    pos = apos[:natoms, :3].copy()
    f   = aforce[:natoms, :3]
    w   = aforce[:natoms, 3]
    maxf = float(np.linalg.norm(f, axis=1).max())
    return pos, float(w.sum()), maxf


def relax_traj(name, path, nPBC, max_steps, cell, fconv=0.05, dt=0.1, damp=0.95, flim=1000.0, center=False, noise=0.0, mode='split'):
    """Relax until max|F| < fconv (or max_steps) with FIRE-style per-particle uphill brake (kernel-level)
    and light velocity damping. Frames: every 20 steps up to step 1000, then every 100."""
    print(f"\n=== relax_traj {name}: {path} nPBC={nPBC} max_steps={max_steps} cell={cell} dt={dt} damp={damp} mode={mode}")
    mm, mol = make_system(path, nPBC, cell)
    natoms, idum0, nvec = int(mm.natoms), int(mm.idum0), int(mm.natoms) + int(mm.nnode)
    print(f"  natoms={natoms} real={idum0} dum={int(mm.ndum)} nvec={nvec}")
    if noise > 0.0:
        rng = np.random.default_rng(42)
        mm.apos[:natoms, :3] += (rng.standard_normal((natoms, 3)) * noise).astype(np.float32)
        print(f"  applied {noise} A symmetry-breaking noise to initial positions")
    if center and any(nPBC):
        c = np.array(mm.apos[:natoms, :3], dtype=np.float64)
        shift = np.array([cell / 2.0] * 3) - (c.max(axis=0) + c.min(axis=0)) / 2.0
        mm.apos[:natoms, :3] += shift.astype(np.float32)
        print(f"  centered molecule into cell by shift {shift}")
    md = build_md(mm, mode=mode)
    md.toGPU('MDparams', np.array([dt, damp, flim, 0.0], dtype=np.float32), byte_offset=0)
    species = atom_species(mol, natoms, idum0)
    frames, hist = [], []
    md._run_PN(move=False)   # evaluate forces/energy at the initial geometry without moving
    pos, E, maxf = capture_frame(md, natoms, nvec)
    frames.append((0, pos, E, maxf)); hist.append((0, E, maxf))
    conv_step = -1
    for istep in range(max_steps):
        md.run_step_PN()
        k = istep + 1
        if (k % 20 == 0 and k <= 1000) or (k % 100 == 0):
            pos, E, maxf = capture_frame(md, natoms, nvec)
            frames.append((k, pos, E, maxf)); hist.append((k, E, maxf))
            if maxf < fconv:
                conv_step = k
                print(f"  CONVERGED at step {k}: maxF={maxf:.5f} < {fconv}")
                break
    xyz_path = os.path.join(out_dir, f"{name}.xyz")
    with open(xyz_path, 'w') as fo:
        for istep, pos, E, maxf in frames:
            fo.write(f"{natoms}\n")
            lat = ""
            if any(nPBC):
                lat = f'Lattice="{cell} 0 0 0 {cell} 0 0 0 {cell}" '
            fo.write(f'{lat}step={istep} E={E:.6f} maxF={maxf:.6f}\n')
            for i in range(natoms):
                fo.write(f"{species[i]:2s} {pos[i,0]:12.6f} {pos[i,1]:12.6f} {pos[i,2]:12.6f}\n")
    csv_path = os.path.join(out_dir, f"{name}_convergence.csv")
    with open(csv_path, 'w') as fo:
        fo.write("step,E,maxF\n")
        for istep, e, mf in hist:
            fo.write(f"{istep},{e:.8f},{mf:.8f}\n")
    print(f"  wrote {xyz_path} ({len(frames)} frames) + {csv_path}")
    print(f"  convergence: E {hist[0][1]:.4f} -> {hist[-1][1]:.4f} | maxF {hist[0][2]:.4f} -> {hist[-1][2]:.6f} | conv_step={conv_step}")
    return hist

if __name__ == "__main__":
    # WRONG-PHYSICS WARNING: this script builds systems WITHOUT apply_epair_bundle — relaxation runs use
    # the synthetic placeholder SR table (uniform amplitudes, no donor/acceptor sign structure) and
    # generic mol2 typing. Results are qualitatively wrong for H-bond physics. Use viz_relax_epair_correct.py
    # (typed Paolo inputs + fitted EpairTypes.dat bundle) for anything scientific. This script remains only
    # for kernel-performance smoke purposes; it now requires explicit acknowledgement.
    import sys as _sys
    if "--i-know-synthetic-params" not in _sys.argv:
        raise SystemExit("REFUSING to run: viz_relax_trajectories.py uses synthetic placeholder SR parameters (wrong physics).\n"
                         "Use viz_relax_epair_correct.py for production physics, or pass --i-know-synthetic-params for kernel smoke only.")

    h_xyl = relax_traj("xylitol_pbc12_relax_gpu", XYLITOL, (1, 1, 1), max_steps=20000, cell=12.0, center=True)
    h_wb  = relax_traj("waterbox_pbc_relax_gpu", WATERBOX, (1, 1, 1), max_steps=20000, cell=16.0)
    WB310 = os.path.join(out_dir, "waterbox_4x4x4_d310.mol2")
    if os.path.exists(WB310):
        h_wd  = relax_traj("waterbox_d310_pbc12_relax_gpu", WB310, (1, 1, 1), max_steps=20000, cell=12.4, noise=0.15)

    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 2, figsize=(11, 7))
    for col, (name, h) in enumerate([("xylitol PBC 12A", h_xyl), ("waterbox d310 PBC 12.4A", h_wd)]):
        s = np.array([r[0] for r in h]); E = np.array([r[1] for r in h]); mf = np.array([r[2] for r in h])
        axs[0, col].plot(s, E, '.-'); axs[0, col].set_xlabel("MD step"); axs[0, col].set_ylabel("E (kernel units)")
        axs[0, col].set_title(f"{name}: energy convergence"); axs[0, col].grid(alpha=0.3)
        axs[1, col].semilogy(s, mf, '.-', color='tab:red'); axs[1, col].set_xlabel("MD step"); axs[1, col].set_ylabel("max|F| (eV/A)")
        axs[1, col].set_title(f"{name}: force convergence"); axs[1, col].grid(alpha=0.3)
    fig.suptitle("PN GPU relaxation with per-particle uphill brake + light damping (dt=0.1 damp=0.95), SR3 SRcut=4.0")
    fig.tight_layout()
    png = os.path.join(out_dir, "relax_convergence.png")
    fig.savefig(png, dpi=130)
    print(f"\nwrote {png}")
    print("VIZ_TRAJECTORIES DONE")
