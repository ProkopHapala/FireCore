#!/usr/bin/env python3
"""Pair-relaxation movie: real-space visualization of epair forcefield docking dynamics (user request 2026-12-03).

Builds a scan pair at a chosen start frame (larger x0 => visible docking), relaxes with the production
GPU epair forcefield, snapshots positions every few steps, renders 3D frames with:
  - real atoms as spheres (element colors), covalent bonds as sticks
  - lone-pair epairs as small blue dots, sigma holes as small red dots, thin sticks to hosts
Assembles frames into an animated GIF + keeps PNGs for frame-by-frame review.

Usage: python3 relax_pair_movie.py <scanfile.xyz> [--x0 3.0] [--nsteps 400] [--every 4] [--azim -60]
"""
import os, sys, argparse
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, '../../..')))
sys.path.insert(0, this_dir)

ELEMENT_STYLE = {'O': ('#d04030', 220), 'N': ('#3050d0', 200), 'C': ('#555555', 180), 'H': ('#cccccc', 90), 'F': ('#60c060', 180), 'Cl': ('#60c060', 200), 'Br': ('#a05030', 210)}

def build_pair(scanfile, x0_target, slice_tag='z 00', rot_extra=None):
    """Build the pair system at the scan frame nearest x0_target. Reuses the validated scan-harness path."""
    from epair_scan import parse_scan_frames, parse_pair_name, load_species_mapping
    from epair_system import build_system
    from paolo_sr import load_paolo_atom_types
    acc, don = parse_pair_name(scanfile)
    frames = parse_scan_frames(scanfile, slice_tag)
    iframe = int(np.argmin([abs(f['x0'] - x0_target) for f in frames]))
    f0 = frames[0]; fs = frames[iframe]
    print(f"start frame: x0={fs['x0']:.2f} A (frame {iframe}/{len(frames)}), scan Etot ref {fs['etot']:.4f} eV", flush=True)
    n0 = f0['n0']; nat = len(f0['labels'])
    repo_root = os.path.abspath(os.path.join(this_dir, "../../.."))
    atom_types = load_paolo_atom_types(repo_root)
    types_acc, bonds_acc = load_species_mapping(acc, f0['labels'], f0['pos'], f0['qs'], 0, n0, atom_types, verbose=False)
    types_don, bonds_don = load_species_mapping(don, f0['labels'], f0['pos'], f0['qs'], n0, nat, atom_types, verbose=False)
    types = types_acc + types_don
    bonds = bonds_acc + [(a + n0, b + n0) for a, b in bonds_don]
    frag_of = [0] * n0 + [1] * (nat - n0)
    mm, info = build_system(types, fs['pos'].copy(), f0['qs'].copy(), bonds, atom_types, frag_of=frag_of)
    print(f"built {acc}-{don}: natoms={info['natoms']} ndum={info['ndum']} (sigma={info['n_sigma']} lonepair={info['n_lonepair']})", flush=True)
    info['bonds_input'] = bonds
    return mm, info, types, atom_types, frag_of, acc, don

def relax_with_trajectory(mm, info, nsteps, every):
    """Relax through production GPU path, snapshotting positions. Returns (traj [nframe,nvecs,4], energies, fmaxs)."""
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    bc = info['bconfig']
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split', idum0=info['idum0'], ndum=info['ndum'], alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
    md.pack_system(0, mm)
    nvecs = int(info['nvecs'])
    buf = np.empty((nvecs, 4), dtype=np.float32)
    def evaluate():
        md.evaluate_forces_PN()
        cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
        return float(buf[:, 3].sum(dtype=np.float64)), float(np.linalg.norm(buf[:, :3].astype(np.float64), axis=1)[:info['idum0']].max())
    traj = []; energies = []; fmaxs = []
    apos = np.empty((nvecs, 4), dtype=np.float32)
    def snapshot():
        cl.enqueue_copy(md.queue, apos, md.buffer_dict['apos']); md.queue.finish()
        traj.append(apos.copy())
    E0, F0 = evaluate(); snapshot(); energies.append(E0); fmaxs.append(F0)
    print(f"relax start: E={E0:.4f} eV Fmax={F0:.4f} eV/A", flush=True)
    for istep in range(1, nsteps + 1):
        md.run_step_PN()
        if istep % every == 0:
            E, F = evaluate(); snapshot(); energies.append(E); fmaxs.append(F)
            if istep % (every * 10) == 0: print(f"  step {istep}: E={E:.4f} Fmax={F:.4f}", flush=True)
    print(f"relax end: E={energies[-1]:.4f} eV Fmax={fmaxs[-1]:.4f} eV/A ({len(traj)} frames)", flush=True)
    return traj, energies, fmaxs

def render_frames(traj, energies, mm, info, types, atom_types, outdir, tag, azim=-60.0, elev=18.0):
    """Render 3D frames: atoms+bonds, lone pairs blue / sigma holes red with host sticks. Fixed camera+limits."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    idum0 = info['idum0']; ndum = info['ndum']
    # builder-order real-atom metadata
    a2o = np.asarray(mm.atom2orig, dtype=np.int32)
    elems = []; bonds_b = []
    for ib in range(idum0):
        t = types[int(a2o[ib])]
        elems.append(atom_types[t].element_name.strip('_'))
    # remap input-order bonds to builder order
    o2a = np.full(int(a2o.max()) + 1, -1, dtype=np.int32)
    for ib in range(idum0): o2a[int(a2o[ib])] = ib
    bonds_b = [(int(o2a[a]), int(o2a[b])) for a, b in info['bonds_input'] if o2a[a] >= 0 and o2a[b] >= 0]
    # dummy classification by host type: H host => sigma hole (red), else lone pair (blue)
    dclass = []
    for idum in range(ndum):
        host = int(mm.epairHost[idum])
        ht = types[int(a2o[host])]
        dclass.append(('sigma', host) if ht.startswith('H') else ('lone', host))
    # fixed axis limits over the whole trajectory (positions of real atoms only)
    P = np.array([t[:idum0, :3] for t in traj])
    c = P.mean(axis=(0, 1)); r = float(np.abs(P - c).max()) * 1.15 + 0.8
    pngs = []
    for it, pos in enumerate(traj):
        fig = plt.figure(figsize=(7, 6), dpi=90)
        ax = fig.add_subplot(111, projection='3d')
        p = pos[:idum0, :3]
        for ib in range(idum0):
            col, sz = ELEMENT_STYLE.get(elems[ib], ('#888888', 120))
            ax.scatter(*p[ib], c=col, s=sz, edgecolors='black', linewidths=0.5, depthshade=False)
        for a, b in bonds_b:
            ax.plot([p[a, 0], p[b, 0]], [p[a, 1], p[b, 1]], [p[a, 2], p[b, 2]], c='#333333', lw=1.6)
        for idum in range(ndum):
            kind, host = dclass[idum]
            dp = pos[idum0 + idum, :3]; hp = p[host]
            col = '#cc2222' if kind == 'sigma' else '#2266ff'
            ax.scatter(*dp, c=col, s=32, edgecolors='none', depthshade=False, alpha=0.9)
            ax.plot([hp[0], dp[0]], [hp[1], dp[1]], [hp[2], dp[2]], c=col, lw=0.8, alpha=0.55)
        ax.set_xlim(c[0] - r, c[0] + r); ax.set_ylim(c[1] - r, c[1] + r); ax.set_zlim(c[2] - r, c[2] + r)
        ax.view_init(elev=elev, azim=azim)
        ax.set_box_aspect((1, 1, 1))
        ax.set_xticks([]); ax.set_yticks([]); ax.set_zticks([])
        ax.set_title(f"{tag}  frame {it}  E={energies[it]:.4f} eV", fontsize=10)
        png = os.path.join(outdir, f"frame_{it:04d}.png")
        fig.savefig(png); plt.close(fig)
        pngs.append(png)
        if it % 20 == 0: print(f"  rendered frame {it}/{len(traj)}", flush=True)
    return pngs

def write_xyz_movie(traj, energies, mm, info, types, atom_types, path, include_dummies=True):
    """Multiframe xyz trajectory — open in any molecular viewer. Real atoms by bare element
    (H/C/N/O). If include_dummies: lone pairs=He, sigma holes=Li. Set include_dummies=False
    for Jmol-friendly real-atom-only movies."""
    idum0 = info['idum0']; ndum = info['ndum']
    a2o = np.asarray(mm.atom2orig, dtype=np.int32)
    elems = [atom_types[types[int(a2o[ib])]].element_name.strip('_') for ib in range(idum0)]
    delems = []
    if include_dummies:
        for idum in range(ndum):
            ht = types[int(a2o[int(mm.epairHost[idum])])]
            delems.append('Li' if ht.startswith('H') else 'He')
    n = idum0 + (ndum if include_dummies else 0)
    with open(path, 'w') as f:
        for it, pos in enumerate(traj):
            note = 'real+epairs(He/Li)' if include_dummies else 'real atoms only (Jmol)'
            f.write(f"{n}\nframe {it}  E={energies[it]:.6f} eV  ({note})\n")
            for ib in range(idum0):
                p = pos[ib]
                f.write(f"{elems[ib]:2s} {p[0]:15.8f} {p[1]:15.8f} {p[2]:15.8f}\n")
            if include_dummies:
                for idum in range(ndum):
                    p = pos[idum0 + idum]
                    f.write(f"{delems[idum]:2s} {p[0]:15.8f} {p[1]:15.8f} {p[2]:15.8f}\n")
    print(f"xyz movie written: {path} ({len(traj)} frames, {n} atoms/frame)", flush=True)

def make_gif(pngs, gifpath, duration=90):
    from PIL import Image
    imgs = [Image.open(p) for p in pngs]
    imgs[0].save(gifpath, save_all=True, append_images=imgs[1:], duration=duration, loop=0)
    print(f"GIF written: {gifpath} ({len(pngs)} frames)", flush=True)

def run(scanfile, x0=3.0, nsteps=400, every=4, azim=-60.0, elev=18.0, slice_tag='z 00', dt=0.1, damp=0.1):
    acc, don = os.path.basename(scanfile).replace('.xyz', '').split('_')
    stag = slice_tag.replace(' ', '')
    tag = f"{acc.split('-')[0]}_{don.split('-')[0]}_{stag}"
    mm, info, types, atom_types, frag_of, accn, donn = build_pair(scanfile, x0, slice_tag=slice_tag)
    mm.dt = dt; mm.damp = damp
    print(f"integrator: dt={mm.dt} damp={mm.damp}", flush=True)
    traj, energies, fmaxs = relax_with_trajectory(mm, info, nsteps, every)
    outdir = os.path.join(this_dir, 'out_relax', f"movie_{tag}")
    os.makedirs(outdir, exist_ok=True)
    write_xyz_movie(traj, energies, mm, info, types, atom_types, os.path.join(outdir, f"movie_{tag}.xyz"))
    # pngs = render_frames(traj, energies, mm, info, types, atom_types, outdir, tag, azim=azim, elev=elev)   # disabled: user wants xyz only; matplotlib rendering of 151 frames dominated runtime
    # make_gif(pngs, os.path.join(outdir, f"movie_{tag}.gif"))
    return outdir

if __name__ == '__main__':
    ap = argparse.ArgumentParser()
    ap.add_argument('scanfile')
    ap.add_argument('--x0', type=float, default=3.0)
    ap.add_argument('--nsteps', type=int, default=400)
    ap.add_argument('--every', type=int, default=4)
    ap.add_argument('--azim', type=float, default=-60.0)
    ap.add_argument('--elev', type=float, default=18.0)
    ap.add_argument('--slice', dest='slice_tag', default='z 00')
    ap.add_argument('--dt', type=float, default=0.1)
    ap.add_argument('--damp', type=float, default=0.1)
    args = ap.parse_args()
    run(args.scanfile, x0=args.x0, nsteps=args.nsteps, every=args.every, azim=args.azim, elev=args.elev, slice_tag=args.slice_tag, dt=args.dt, damp=args.damp)
    print("MOVIE DONE", flush=True)
