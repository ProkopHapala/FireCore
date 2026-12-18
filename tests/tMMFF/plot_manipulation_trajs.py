#!/usr/bin/env python3
"""Generate and visualize AFM manipulation trajectories for ML diagnostics.

Top panel: tip position trajectory (the impulse)
Bottom panel: molecule response (atom on opposite side from anchor)
"""

import os
import sys
import numpy as np
import matplotlib.pyplot as plt

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.append(BASE)

from pyBall.OCL.RigidBodyAFM import RigidBodyAFM

# ------------------------------------------------------------------
def read_xyz(fname):
    with open(fname, 'r') as f:
        lines = f.readlines()
    natoms = int(lines[0].strip())
    enames = []
    apos = []
    for line in lines[2:2 + natoms]:
        parts = line.split()
        if len(parts) >= 4:
            enames.append(parts[0])
            apos.append([float(parts[1]), float(parts[2]), float(parts[3])])
    return np.array(apos, dtype=np.float32), enames


# ------------------------------------------------------------------
def run_trajectory(afm, tip_start, tip_end, nsteps_relax=2000, dt=0.05,
                   lin_damp=0.99, ang_damp=0.99, fconv=1e-3, tconv=1e-3,
                   nsubsteps=16, track_atom=28, init_pos=None, init_quat=None):
    """Move tip from start to end in nsubsteps, relaxing at each substep.
    Returns dict with step arrays: tip_xy, track_xy, pos, quat.
    """
    if init_pos is not None and init_quat is not None:
        afm.rbd.reset_pose(init_pos, init_quat)

    tips = np.linspace(tip_start, tip_end, nsubsteps, dtype=np.float32)

    tip_xy = np.zeros((nsubsteps, 2), dtype=np.float32)
    track_xy = np.zeros((nsubsteps, 2), dtype=np.float32)
    pos_all = np.zeros((nsubsteps, 3), dtype=np.float32)
    quat_all = np.zeros((nsubsteps, 4), dtype=np.float32)
    conv_all = np.zeros(nsubsteps, dtype=bool)
    fn_all = np.zeros(nsubsteps, dtype=np.float32)
    tn_all = np.zeros(nsubsteps, dtype=np.float32)

    for i, tip in enumerate(tips):
        afm.set_anchor_positions(tip)
        out, c = afm.relax_to_constraint(nsteps=nsteps_relax, dt=dt,
                                          fconv=fconv, tconv=tconv,
                                          lin_damp=lin_damp, ang_damp=ang_damp)
        pos = out['pos'][0, :3]
        quat = out['quats'][0]
        apos_world = out['atom_positions'][0, track_atom, :3]
        tip_xy[i] = tip[:2]
        track_xy[i] = apos_world[:2]
        pos_all[i] = pos
        quat_all[i] = quat
        conv_all[i] = c[0]
        fn_all[i] = np.linalg.norm(out['body_force'][0, :3])
        tn_all[i] = np.linalg.norm(out['body_torque'][0, :3])

    return {
        'tip_xy': tip_xy,
        'track_xy': track_xy,
        'pos': pos_all,
        'quat': quat_all,
        'conv': conv_all,
        'fn': fn_all,
        'tn': tn_all,
    }


# ------------------------------------------------------------------
def generate_sweep(mol_path, sub_xyz, gridff_path, anchor_idx=26, track_atom=28,
                   z0=3.2, ntraj=24, nsubsteps=12, step_size=0.5):
    """Generate manipulation trajectories with varying start positions and directions."""
    afm = RigidBodyAFM(mol_path, gridff_path, sub_xyz,
                       anchor_idx=anchor_idx, anchor_k=20.0, mass_rot=4.0)
    mol_apos, _ = read_xyz(mol_path)
    anchor_atom_pos = mol_apos[anchor_idx]

    # Tip starts on a grid within one unit cell (4x4 Å for NaCl 1x1)
    n_per_side = int(np.ceil(np.sqrt(ntraj)))
    xs = np.linspace(0.0, 4.0, n_per_side, endpoint=False)
    ys = np.linspace(0.0, 4.0, n_per_side, endpoint=False)
    X, Y = np.meshgrid(xs, ys)
    starts = np.column_stack([X.ravel(), Y.ravel(), np.full(X.size, z0)])
    starts = starts[:ntraj].astype(np.float32)

    # Direction angles (radians)
    angles = np.linspace(0, 2 * np.pi, ntraj, endpoint=False)

    trajectories = []

    # Store a single initial pose to reset from (avoids warm-start drift)
    init_com = starts[0] - anchor_atom_pos
    afm.prepare(n_bodies=1, initial_positions=np.array([init_com], dtype=np.float32))
    init_pose = afm.rbd.download_outputs()
    init_pos = init_pose['pos'].copy()
    init_quat = init_pose['quats'].copy()

    for i, (start, angle) in enumerate(zip(starts, angles)):
        dx = step_size * np.cos(angle)
        dy = step_size * np.sin(angle)
        end = start + np.array([dx * nsubsteps, dy * nsubsteps, 0.0], dtype=np.float32)

        print(f"  traj {i:2d}: start=({start[0]:.2f},{start[1]:.2f}) "
              f"dir={np.degrees(angle):.0f}deg end=({end[0]:.2f},{end[1]:.2f})")

        traj = run_trajectory(afm, start, end, nsubsteps=nsubsteps,
                              track_atom=track_atom,
                              init_pos=init_pos, init_quat=init_quat)
        trajectories.append(traj)

    return trajectories


# ------------------------------------------------------------------
def plot_diagnostic(trajectories, outpath='manipulation_trajs.png', track_atom=28):
    """Plot tip trajectories (top) and molecule response (bottom) for all runs."""
    n = len(trajectories)
    cmap = plt.get_cmap('tab20')

    fig, axes = plt.subplots(2, 2, figsize=(14, 10), sharex=True)
    ax_tip_x, ax_tip_y, ax_atm_x, ax_atm_y = axes.ravel()

    for i, traj in enumerate(trajectories):
        color = cmap(i % 20)
        s = np.arange(len(traj['tip_xy']))
        tip = traj['tip_xy']
        atm = traj['track_xy']

        # thin lines, no markers
        ax_tip_x.plot(s, tip[:, 0], ls='-', lw=0.3, color=color)
        ax_tip_y.plot(s, tip[:, 1], ls='-', lw=0.3, color=color)
        ax_atm_x.plot(s, atm[:, 0], ls='-', lw=0.3, color=color)
        ax_atm_y.plot(s, atm[:, 1], ls='-', lw=0.3, color=color)

    ax_tip_x.set_title('Tip X')
    ax_tip_y.set_title('Tip Y')
    ax_atm_x.set_title(f'Atom {track_atom} X')
    ax_atm_y.set_title(f'Atom {track_atom} Y')

    for ax in axes.ravel():
        ax.set_xlabel('substep')
        ax.grid(True, ls=':', alpha=0.4)

    fig.suptitle('AFM Manipulation Trajectories: Tip (top) vs Molecule Response (bottom)')
    plt.tight_layout()
    plt.savefig(outpath, dpi=200)
    print(f"Saved diagnostic plot: {outpath}")


def plot_xy_trails(trajectories, outpath='manipulation_xy.png', track_atom=28):
    """2D XY trail plot: tip paths and atom paths overlaid."""
    fig, ax = plt.subplots(figsize=(8, 8))
    cmap = plt.get_cmap('tab20')

    for i, traj in enumerate(trajectories):
        color = cmap(i % 20)
        tip = traj['tip_xy']
        atm = traj['track_xy']
        ax.plot(tip[:, 0], tip[:, 1], ls='-', lw=0.5, color=color, alpha=0.6)
        ax.plot(atm[:, 0], atm[:, 1], ls='--', lw=0.5, color=color, alpha=0.6)

    ax.set_aspect('equal')
    ax.set_xlabel('X [A]')
    ax.set_ylabel('Y [A]')
    ax.set_title(f'Solid=tip, Dashed=atom {track_atom}')
    ax.grid(True, ls=':', alpha=0.4)
    plt.tight_layout()
    plt.savefig(outpath, dpi=200)
    print(f"Saved XY trail plot: {outpath}")


# ------------------------------------------------------------------
def main():
    data_root = os.path.join(BASE, 'cpp', 'common_resources')
    mol_path = os.path.join(data_root, 'xyz', 'PTCDA.xyz')
    sub_xyz = os.path.join(data_root, 'xyz', 'NaCl_1x1_L2.xyz')
    gridff_path = os.path.join(data_root, 'NaCl_1x1_L2', 'Bspline_PLQd.npy')

    for p in (mol_path, sub_xyz, gridff_path):
        if not os.path.exists(p):
            raise FileNotFoundError(f"Missing: {p}")

    anchor_idx = 26   # 0-based; 1-based atom #27 (oxygen, upper-left)
    track_atom = 28   # 0-based; 1-based atom #29 (oxygen, lower-right, opposite side)
    ntraj = 16
    nsubsteps = 12
    step_size = 0.4

    print("=" * 60)
    print(f"Generating {ntraj} manipulation trajectories")
    print(f"  anchor atom : {anchor_idx} (O, upper-left)")
    print(f"  track atom  : {track_atom} (O, lower-right)")
    print(f"  tip z0      : 3.2")
    print(f"  step size   : {step_size} A")
    print(f"  nsubsteps   : {nsubsteps}")
    print("=" * 60)

    trajs = generate_sweep(mol_path, sub_xyz, gridff_path,
                           anchor_idx=anchor_idx, track_atom=track_atom,
                           ntraj=ntraj, nsubsteps=nsubsteps, step_size=step_size)

    outdir = os.path.join(BASE, 'tests', 'tMMFF')
    plot_diagnostic(trajs, outpath=os.path.join(outdir, 'manipulation_trajs.png'),
                    track_atom=track_atom)
    plot_xy_trails(trajs, outpath=os.path.join(outdir, 'manipulation_xy.png'),
                   track_atom=track_atom)

    # Save data as NPZ for later ML training
    npz_path = os.path.join(outdir, 'manipulation_data.npz')
    np.savez(npz_path, ntraj=len(trajs),
             **{f'traj_{i:02d}_tip_xy': t['tip_xy'] for i, t in enumerate(trajs)},
             **{f'traj_{i:02d}_track_xy': t['track_xy'] for i, t in enumerate(trajs)},
             **{f'traj_{i:02d}_pos': t['pos'] for i, t in enumerate(trajs)},
             **{f'traj_{i:02d}_quat': t['quat'] for i, t in enumerate(trajs)})
    print(f"Saved training data: {npz_path}")


if __name__ == '__main__':
    main()
