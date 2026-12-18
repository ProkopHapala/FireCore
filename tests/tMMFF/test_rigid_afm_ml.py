#!/usr/bin/env python3
"""Minimal integration test: PTCDA on NaCl via RigidBodyAFM + PyTorch.
Runs small 1D sequential scan, 2D parallel scan, and shows PyTorch data layout.
"""

import os
import sys
import argparse
import numpy as np

BASE = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, BASE)

import torch
from pyBall.OCL.RigidBodyAFM import RigidBodyAFM

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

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


def resolve_paths():
    data_root = os.path.join(BASE, 'cpp', 'common_resources')
    mol_path = os.path.join(data_root, 'xyz', 'PTCDA.xyz')
    sub_xyz = os.path.join(data_root, 'xyz', 'NaCl_1x1_L2.xyz')
    gridff_path = os.path.join(data_root, 'NaCl_1x1_L2', 'Bspline_PLQd.npy')
    return mol_path, sub_xyz, gridff_path


# ------------------------------------------------------------------
def test_pytorch():
    print("=" * 60)
    print("TEST 0: PyTorch / CUDA availability")
    print("=" * 60)
    print(f"torch version   : {torch.__version__}")
    print(f"cuda available  : {torch.cuda.is_available()}")
    if torch.cuda.is_available():
        print(f"cuda device     : {torch.cuda.get_device_name(0)}")
        x = torch.randn(4, 4, device='cuda')
    else:
        x = torch.randn(4, 4)
    print(f"sample tensor   : sum={x.sum().item():.6f}  device={x.device}")
    print("OK\n")


# ------------------------------------------------------------------
def write_xyz_frame(fout, enames, pos3, comment=""):
    fout.write(f"{len(enames)}\n")
    fout.write(f"{comment}\n")
    for e, p in zip(enames, pos3):
        fout.write(f"{e:3s} {p[0]:12.6f} {p[1]:12.6f} {p[2]:12.6f}\n")


def test_1d_scan():
    print("=" * 60)
    print("TEST 1: 1D sequential relaxed scan (small)")
    print("=" * 60)

    mol_path, sub_xyz, gridff_path = resolve_paths()
    for p in (mol_path, sub_xyz, gridff_path):
        if not os.path.exists(p):
            raise FileNotFoundError(f"Missing: {p}")

    mol_apos, mol_enames = read_xyz(mol_path)
    com = mol_apos.mean(axis=0)
    anchor_idx = int(np.argmin(np.linalg.norm(mol_apos - com, axis=1)))
    print(f"molecule atoms  : {len(mol_enames)}")
    print(f"anchor index    : {anchor_idx}")

    # Match parameters from working batch test (test_rigid_gridff_ptcda_batch.py)
    nscan = 8
    x0, x1 = 0.0, 4.0
    y0, z0 = 2.0, 3.2
    dx = (x1 - x0) / nscan
    nsteps = 2000
    dt = 0.05
    lin_damp = 0.99
    ang_damp = 0.99
    fconv = 1e-3
    tconv = 1e-3
    print(f"params          : nsteps={nsteps} dt={dt} damp={lin_damp}/{ang_damp} fconv={fconv} tconv={tconv}")

    # Use mass_rot=4.0 like working batch test for rotational stability
    afm = RigidBodyAFM(mol_path, gridff_path, sub_xyz,
                       anchor_idx=anchor_idx, anchor_k=20.0, mass_rot=4.0)

    tip = np.array([x0, y0, z0], dtype=np.float32)
    initial_com = tip - mol_apos[anchor_idx]
    afm.prepare(n_bodies=1, initial_positions=np.array([initial_com], dtype=np.float32))

    # Store initial pose for reset between scan steps (avoid warm-start error accumulation)
    init_pos = afm.rbd.download_outputs()['pos'].copy()
    init_quat = afm.rbd.download_outputs()['quats'].copy()

    dataset = []
    traj_path = os.path.join(BASE, 'tests', 'tMMFF', 'debug_1d_traj.xyz')
    traj_f = open(traj_path, 'w')

    for i in range(nscan):
        # Reset to initial pose before each relaxation (no warm-start)
        afm.rbd.reset_pose(init_pos, init_quat)

        # relax at current tip
        afm.set_anchor_positions(tip)
        out0, c0 = afm.relax_to_constraint(nsteps=nsteps, dt=dt, fconv=fconv, tconv=tconv,
                                            lin_damp=lin_damp, ang_damp=ang_damp)
        pos0 = out0['pos'][0, :3].copy()
        quat0 = out0['quats'][0].copy()
        fn0 = np.linalg.norm(out0['body_force'][0, :3])
        tn0 = np.linalg.norm(out0['body_torque'][0, :3])

        # Save one frame of this relaxed state
        apos0 = out0['atom_positions'][0, :, :3]
        write_xyz_frame(traj_f, mol_enames, apos0,
                          comment=f"step={i} tip=({tip[0]:.3f},{tip[1]:.3f},{tip[2]:.3f}) "
                                   f"f_norm={fn0:.6e} t_norm={tn0:.6e} conv={c0[0]}")

        # advance tip
        tip_next = tip.copy()
        tip_next[0] += dx

        # Reset again before next tip
        afm.rbd.reset_pose(init_pos, init_quat)

        # relax at new tip
        afm.set_anchor_positions(tip_next)
        out1, c1 = afm.relax_to_constraint(nsteps=nsteps, dt=dt, fconv=fconv, tconv=tconv,
                                            lin_damp=lin_damp, ang_damp=ang_damp)
        pos1 = out1['pos'][0, :3].copy()
        quat1 = out1['quats'][0].copy()
        fn1 = np.linalg.norm(out1['body_force'][0, :3])
        tn1 = np.linalg.norm(out1['body_torque'][0, :3])

        dataset.append({
            'tip0': tip.copy(),
            'tip1': tip_next.copy(),
            'pos0': pos0,
            'quat0': quat0,
            'pos1': pos1,
            'quat1': quat1,
            'conv': bool(c0[0]) and bool(c1[0]),
            'fn0': float(fn0), 'tn0': float(tn0),
            'fn1': float(fn1), 'tn1': float(tn1),
        })

        print(f"  step {i}: tip ({tip[0]:.2f} -> {tip_next[0]:.2f})  "
              f"pos ({pos0[0]:.3f},{pos0[1]:.3f},{pos0[2]:.3f}) -> "
              f"({pos1[0]:.3f},{pos1[1]:.3f},{pos1[2]:.3f})  "
              f"conv=({c0[0]},{c1[0]})  fn={fn0:.3e}/{fn1:.3e}  tn={tn0:.3e}/{tn1:.3e}")

        tip = tip_next

    traj_f.close()
    print(f"trajectory saved: {traj_path}")
    print(f"Generated {len(dataset)} training pairs\n")
    return dataset


# ------------------------------------------------------------------
def test_2d_parallel():
    print("=" * 60)
    print("TEST 2: 2D parallel scan (small)")
    print("=" * 60)

    mol_path, sub_xyz, gridff_path = resolve_paths()
    mol_apos, _ = read_xyz(mol_path)
    com = mol_apos.mean(axis=0)
    anchor_idx = int(np.argmin(np.linalg.norm(mol_apos - com, axis=1)))

    nx, ny = 8, 8
    n_bodies = nx * ny
    xs = np.linspace(0.0, 4.0, nx, dtype=np.float32)
    ys = np.linspace(0.0, 4.0, ny, dtype=np.float32)
    X, Y = np.meshgrid(xs, ys)

    initial_coms = np.zeros((n_bodies, 3), dtype=np.float32)
    initial_coms[:, 0] = X.flatten() - mol_apos[anchor_idx, 0]
    initial_coms[:, 1] = Y.flatten() - mol_apos[anchor_idx, 1]
    initial_coms[:, 2] = 3.2 - mol_apos[anchor_idx, 2]

    afm = RigidBodyAFM(mol_path, gridff_path, sub_xyz,
                       anchor_idx=anchor_idx, anchor_k=20.0, mass_rot=4.0)
    afm.prepare(n_bodies=n_bodies, initial_positions=initial_coms)

    tips = np.vstack([X.flatten(), Y.flatten(), np.full(n_bodies, 3.2, dtype=np.float32)]).T
    afm.set_anchor_positions(tips)

    print(f"relaxing {n_bodies} replicas with damp=0.99/0.99 ...")
    outputs, converged = afm.relax_to_constraint(nsteps=2000, dt=0.05,
                                                 fconv=1e-3, tconv=1e-3,
                                                 lin_damp=0.99, ang_damp=0.99)
    n_conv = int(converged.sum())
    print(f"converged       : {n_conv}/{n_bodies}")

    # Print force norms of non-converged
    if n_conv < n_bodies:
        bad = ~converged
        fn_bad = np.linalg.norm(outputs['body_force'][bad, :3], axis=1)
        tn_bad = np.linalg.norm(outputs['body_torque'][bad, :3], axis=1)
        print(f"non-conv f_norm : min={fn_bad.min():.3e} max={fn_bad.max():.3e} mean={fn_bad.mean():.3e}")
        print(f"non-conv t_norm : min={tn_bad.min():.3e} max={tn_bad.max():.3e} mean={tn_bad.mean():.3e}")

    pos = outputs['pos'][:, :3]
    f_z = outputs['atom_force'][:, anchor_idx, 2]
    print(f"Fz range        : [{f_z.min():.4f}, {f_z.max():.4f}]")
    print(f"COM z range     : [{pos[:, 2].min():.4f}, {pos[:, 2].max():.4f}]")

    # Demonstrate PyTorch tensors from GPU results
    tips_t = torch.from_numpy(tips)
    pos_t = torch.from_numpy(pos)
    print(f"tips tensor     : {tuple(tips_t.shape)}")
    print(f"pos  tensor     : {tuple(pos_t.shape)}")
    print("OK\n")


# ------------------------------------------------------------------
def test_ml_data_format():
    print("=" * 60)
    print("TEST 3: ML batch layout demo")
    print("=" * 60)

    B = 16
    tip0 = torch.rand(B, 3) * 4.0
    tip1 = tip0 + torch.randn(B, 3) * 0.5
    pos0 = torch.randn(B, 3) * 0.1
    quat0 = torch.randn(B, 4)
    quat0 = quat0 / torch.norm(quat0, dim=1, keepdim=True)

    # Dummy prediction (ML would output this)
    pos1 = pos0 + (tip1 - tip0) * 0.8
    quat1 = quat0

    batch = {
        'tip0': tip0,
        'tip1': tip1,
        'pos0': pos0,
        'quat0': quat0,
        'pos1': pos1,
        'quat1': quat1,
    }
    for k, v in batch.items():
        print(f"  {k:8s}  shape={tuple(v.shape)}  dtype={v.dtype}  device={v.device}")
    print("OK\n")


def _load_manipulation_npz(npz_path):
    d = np.load(npz_path, allow_pickle=True)
    if all(k in d.keys() for k in ('tip0', 'tip1', 'pos0', 'pos1', 'quat0', 'quat1', 'tips_all')):
        out = {k: np.asarray(d[k], dtype=np.float32) for k in ('tip0', 'tip1', 'pos0', 'pos1', 'quat0', 'quat1', 'tips_all')}
        return out
    tip_keys = sorted([k for k in d.keys() if k.startswith('traj_') and k.endswith('_tip')])
    if not tip_keys:
        raise FileNotFoundError(f"No traj_*_tip keys found in {npz_path}")
    ntraj = len(tip_keys)
    tips = np.stack([np.asarray(d[k], dtype=np.float32) for k in tip_keys], axis=0)
    tracks = np.stack([np.asarray(d[k.replace('_tip', '_track')], dtype=np.float32) for k in tip_keys], axis=0)
    anchors = np.stack([np.asarray(d[k.replace('_tip', '_anchor')], dtype=np.float32) for k in tip_keys], axis=0)
    return {'tips_all': tips, 'tracks_all': tracks, 'anchors_all': anchors}


def _plot_manip_xy_xz(tips, anchors, tracks, outdir, suffix, track_atom, anchor_idx, z0):
    cmap = plt.get_cmap('tab20')

    # XY
    fig, (ax_ta, ax_tr) = plt.subplots(1, 2, figsize=(14, 7))
    for i in range(tips.shape[0]):
        color = cmap(i % 20)
        tip = tips[i]
        anc = anchors[i]
        trk = tracks[i]
        ax_ta.plot(tip[:, 0], tip[:, 1], ls='-', lw=0.5, color=color, alpha=0.7)
        ax_ta.plot(anc[:, 0], anc[:, 1], ls='--', lw=0.5, color=color, alpha=0.7)
        ax_tr.plot(trk[:, 0], trk[:, 1], ls='-', lw=0.5, color=color, alpha=0.8)
    for ax in (ax_ta, ax_tr):
        ax.set_aspect('equal')
        ax.set_xlabel('X [A]')
        ax.set_ylabel('Y [A]')
        ax.grid(True, ls=':', alpha=0.4)
    ax_ta.set_title('Tip (solid) + Anchor (dashed)')
    ax_tr.set_title(f'Track atom {track_atom} (opposite end)')
    plt.suptitle(f'XY: atom{track_atom} response to atom{anchor_idx} pull (0deg tip, z0={z0}) {suffix}')
    plt.tight_layout()
    fxy = os.path.join(outdir, f'manip_xy{suffix}.png')
    plt.savefig(fxy, dpi=200)
    plt.close(fig)

    # XZ
    fig, (ax_ta, ax_tr) = plt.subplots(1, 2, figsize=(14, 7))
    for i in range(tips.shape[0]):
        color = cmap(i % 20)
        tip = tips[i]
        anc = anchors[i]
        trk = tracks[i]
        ax_ta.plot(tip[:, 0], tip[:, 2], ls='-', lw=0.5, color=color, alpha=0.7)
        ax_ta.plot(anc[:, 0], anc[:, 2], ls='--', lw=0.5, color=color, alpha=0.7)
        ax_tr.plot(trk[:, 0], trk[:, 2], ls='-', lw=0.5, color=color, alpha=0.8)
    for ax in (ax_ta, ax_tr):
        ax.set_xlabel('X [A]')
        ax.set_ylabel('Z [A]')
        ax.grid(True, ls=':', alpha=0.4)
    ax_ta.set_title('Tip (solid) + Anchor (dashed)')
    ax_tr.set_title(f'Track atom {track_atom} (opposite end)')
    plt.suptitle(f'XZ: height variation during manipulation (0deg tip, z0={z0}) {suffix}')
    plt.tight_layout()
    fxz = os.path.join(outdir, f'manip_xz{suffix}.png')
    plt.savefig(fxz, dpi=200)
    plt.close(fig)

    print(f"Saved XY plot: {fxy}")
    print(f"Saved XZ plot: {fxz}")


def test_ml_train_predict(npz_path=None, epochs=20, lr=1e-3, batch_size=4096):
    print("=" * 60)
    print("TEST 5: ML train + predict (tip -> track atom)")
    print("=" * 60)

    if npz_path is None:
        npz_path = os.path.join(BASE, 'tests', 'tMMFF', 'manipulation_data.npz')
    if not os.path.exists(npz_path):
        raise FileNotFoundError(npz_path)

    d = _load_manipulation_npz(npz_path)
    if not all(k in d for k in ('tip0', 'tip1', 'pos0', 'pos1', 'quat0', 'quat1', 'tips_all')):
        raise RuntimeError(f"{npz_path} does not contain pose-to-pose training data; re-run --test manip")

    tip0 = d['tip0']
    tip1 = d['tip1']
    pos0 = d['pos0']
    pos1 = d['pos1']
    quat0 = d['quat0']
    quat1 = d['quat1']
    tips_all = d['tips_all']
    ntraj, nsub, _ = tips_all.shape

    X = np.concatenate([tip0, tip1, pos0, quat0], axis=1)
    Y = np.concatenate([pos1, quat1], axis=1)

    dev = 'cuda' if torch.cuda.is_available() else 'cpu'
    Xt = torch.from_numpy(X)
    Yt = torch.from_numpy(Y)
    # shuffle/split
    perm = torch.randperm(Xt.shape[0])
    Xt = Xt[perm]
    Yt = Yt[perm]
    ntrain = int(0.9 * Xt.shape[0])
    Xtr, Ytr = Xt[:ntrain], Yt[:ntrain]
    Xva, Yva = Xt[ntrain:], Yt[ntrain:]

    model = torch.nn.Sequential(
        torch.nn.Linear(13, 128), torch.nn.ReLU(),
        torch.nn.Linear(128, 128), torch.nn.ReLU(),
        torch.nn.Linear(128, 7),
    ).to(dev)

    opt = torch.optim.Adam(model.parameters(), lr=lr)
    loss_fn = torch.nn.MSELoss()

    Xtr = Xtr.to(dev)
    Ytr = Ytr.to(dev)
    Xva = Xva.to(dev)
    Yva = Yva.to(dev)

    nb = int(np.ceil(Xtr.shape[0] / batch_size))
    for ie in range(epochs):
        model.train()
        ep_loss = 0.0
        for ib in range(nb):
            i0 = ib * batch_size
            i1 = min((ib + 1) * batch_size, Xtr.shape[0])
            xb = Xtr[i0:i1]
            yb = Ytr[i0:i1]
            pred = model(xb)
            pred_pos = pred[:, :3]
            pred_q = pred[:, 3:7]
            pred_q = pred_q / torch.norm(pred_q, dim=1, keepdim=True).clamp_min(1e-12)
            pred = torch.cat([pred_pos, pred_q], dim=1)
            loss = loss_fn(pred, yb)
            opt.zero_grad()
            loss.backward()
            opt.step()
            ep_loss += float(loss.detach().cpu()) * (i1 - i0)
        ep_loss /= float(Xtr.shape[0])
        model.eval()
        with torch.no_grad():
            pv = model(Xva)
            pv_pos = pv[:, :3]
            pv_q = pv[:, 3:7]
            pv_q = pv_q / torch.norm(pv_q, dim=1, keepdim=True).clamp_min(1e-12)
            pv = torch.cat([pv_pos, pv_q], dim=1)
            va = loss_fn(pv, Yva).detach().cpu().item()
        print(f"epoch {ie:3d}  train_mse={ep_loss:.6e}  val_mse={va:.6e}")

    # Autoregressive rollout using ground-truth tips
    mol_path, _, _ = resolve_paths()
    mol_apos, mol_enames = read_xyz(mol_path)
    mass_table = {'H': 1.0079, 'C': 12.011, 'N': 14.007, 'O': 15.999, 'F': 18.998, 'Na': 22.990, 'Mg': 24.305, 'Al': 26.982, 'Si': 28.085, 'P': 30.974, 'S': 32.06, 'Cl': 35.45, 'K': 39.098, 'Ca': 40.078, 'Br': 79.904, 'I': 126.904}
    masses = np.array([mass_table[e] for e in mol_enames], dtype=np.float32)
    com0 = (mol_apos * masses[:, None]).sum(axis=0) / masses.sum()
    rel = mol_apos - com0[None, :]
    r_anchor = rel[26].astype(np.float32)
    r_track = rel[28].astype(np.float32)

    def qrot(q, v):
        qv = q[..., :3]
        qw = q[..., 3:4]
        t = 2.0 * np.cross(qv, v)
        return v + qw * t + np.cross(qv, t)

    pos_pred = np.zeros((ntraj, nsub, 3), dtype=np.float32)
    quat_pred = np.zeros((ntraj, nsub, 4), dtype=np.float32)
    pos_pred[:, 0, :] = d['pos0'].reshape(ntraj, nsub - 1, 3)[:, 0, :]
    quat_pred[:, 0, :] = d['quat0'].reshape(ntraj, nsub - 1, 4)[:, 0, :]

    model.eval()
    for j in range(1, nsub):
        x = np.concatenate([tips_all[:, j - 1, :], tips_all[:, j, :], pos_pred[:, j - 1, :], quat_pred[:, j - 1, :]], axis=1)
        with torch.no_grad():
            p = model(torch.from_numpy(x).to(dev)).detach().cpu().numpy().astype(np.float32)
        pos_pred[:, j, :] = p[:, :3]
        q = p[:, 3:7]
        q /= np.linalg.norm(q, axis=1, keepdims=True)
        m = q[:, 3] < 0
        q[m] *= -1.0
        quat_pred[:, j, :] = q

    anchors_pred = pos_pred + qrot(quat_pred, r_anchor[None, None, :])
    tracks_pred = pos_pred + qrot(quat_pred, r_track[None, None, :])

    outdir = os.path.join(BASE, 'tests', 'tMMFF')
    z0 = float(np.median(tips_all[:, 0, 2]))
    _plot_manip_xy_xz(tips_all, anchors_pred, tracks_pred, outdir, suffix='_pred', track_atom=28, anchor_idx=26, z0=z0)
    print("OK\n")


# ------------------------------------------------------------------
def test_manipulation(ntraj=64, nsubsteps=12, step_size=0.4, z0=3.2,
                      anchor_idx=26, track_atom=28,
                      nsteps_relax=2000, dt=0.05, fconv=1e-3, tconv=1e-3,
                      lin_damp=0.99, ang_damp=0.99):
    """Generate manipulation trajectories and plot XY/XZ diagnostics."""
    print("=" * 60)
    print("TEST 4: Manipulation trajectories + diagnostics")
    print("=" * 60)

    mol_path, sub_xyz, gridff_path = resolve_paths()
    mol_apos, mol_enames = read_xyz(mol_path)
    afm = RigidBodyAFM(mol_path, gridff_path, sub_xyz,
                       anchor_idx=anchor_idx, anchor_k=20.0, mass_rot=4.0)

    # Single angle (0deg), replicas spaced along y-axis (0 to 4A)
    # Tip moves along x-axis: direction (1, 0, 0)
    angle = np.deg2rad(0.0)
    ys = np.linspace(0.0, 4.0, ntraj, endpoint=False)
    starts = np.column_stack([np.full(ntraj, 0.0), ys, np.full(ntraj, z0)])
    starts = starts.astype(np.float32)
    dx = step_size * np.cos(angle)
    dy = step_size * np.sin(angle)

    ends = starts + np.array([dx * nsubsteps, dy * nsubsteps, 0.0], dtype=np.float32)
    for i, (start, end) in enumerate(zip(starts, ends)):
        print(f"  traj {i:2d}: start=({start[0]:.2f},{start[1]:.2f}) "
              f"dir=0deg end=({end[0]:.2f},{end[1]:.2f})")

    init_coms = starts - mol_apos[anchor_idx]
    afm.prepare(n_bodies=ntraj, initial_positions=init_coms)

    alpha = np.linspace(0.0, 1.0, nsubsteps, dtype=np.float32)
    tips_all = starts[:, None, :] + (ends - starts)[:, None, :] * alpha[None, :, None]

    tip_xyz = np.zeros((ntraj, nsubsteps, 3), dtype=np.float32)
    track_xyz = np.zeros((ntraj, nsubsteps, 3), dtype=np.float32)
    anchor_xyz = np.zeros((ntraj, nsubsteps, 3), dtype=np.float32)
    pos_xyz = np.zeros((ntraj, nsubsteps, 3), dtype=np.float32)
    quat_xyzw = np.zeros((ntraj, nsubsteps, 4), dtype=np.float32)
    conv_all = np.zeros((ntraj, nsubsteps), dtype=bool)
    fn_all = np.zeros((ntraj, nsubsteps), dtype=np.float32)
    tn_all = np.zeros((ntraj, nsubsteps), dtype=np.float32)
    max_anchor_sep = 0.0

    # Stage 1: relax initial pose at start tip (remove dependence on unrelaxed initial placement)
    tips0 = tips_all[:, 0, :]
    afm.set_anchor_positions(tips0)
    out, c = afm.relax_to_constraint(nsteps=nsteps_relax, dt=dt,
                                      fconv=fconv, tconv=tconv,
                                      lin_damp=lin_damp, ang_damp=ang_damp)
    q = out['quats'].copy()
    m = q[:, 3] < 0
    q[m] *= -1.0
    apos_world = out['atom_positions'][:, :, :3]
    tip_xyz[:, 0, :] = tips0
    track_xyz[:, 0, :] = apos_world[:, track_atom, :]
    anchor_xyz[:, 0, :] = apos_world[:, anchor_idx, :]
    pos_xyz[:, 0, :] = out['pos'][:, :3]
    quat_xyzw[:, 0, :] = q
    conv_all[:, 0] = c
    fn_all[:, 0] = np.linalg.norm(out['body_force'][:, :3], axis=1)
    tn_all[:, 0] = np.linalg.norm(out['body_torque'][:, :3], axis=1)
    sep = np.linalg.norm(anchor_xyz[:, 0, :] - tips0, axis=1)
    max_anchor_sep = max(max_anchor_sep, float(sep.max()))
    if np.any(sep > 0.5):
        for ib in np.where(sep > 0.5)[0]:
            print(f"    WARNING traj {ib} step 0: anchor-tip separation {sep[ib]:.3f} A > 0.5 A")

    # Stage 2: manipulation scan from the relaxed state
    for j in range(1, nsubsteps):
        tips = tips_all[:, j, :]
        afm.set_anchor_positions(tips)
        out, c = afm.relax_to_constraint(nsteps=nsteps_relax, dt=dt,
                                          fconv=fconv, tconv=tconv,
                                          lin_damp=lin_damp, ang_damp=ang_damp)
        q = out['quats'].copy()
        m = q[:, 3] < 0
        q[m] *= -1.0
        apos_world = out['atom_positions'][:, :, :3]
        tip_xyz[:, j, :] = tips
        track_xyz[:, j, :] = apos_world[:, track_atom, :]
        anchor_xyz[:, j, :] = apos_world[:, anchor_idx, :]
        pos_xyz[:, j, :] = out['pos'][:, :3]
        quat_xyzw[:, j, :] = q
        conv_all[:, j] = c
        fn_all[:, j] = np.linalg.norm(out['body_force'][:, :3], axis=1)
        tn_all[:, j] = np.linalg.norm(out['body_torque'][:, :3], axis=1)
        sep = np.linalg.norm(anchor_xyz[:, j, :] - tips, axis=1)
        max_anchor_sep = max(max_anchor_sep, float(sep.max()))
        if np.any(sep > 0.5):
            for ib in np.where(sep > 0.5)[0]:
                print(f"    WARNING traj {ib} step {j}: anchor-tip separation {sep[ib]:.3f} A > 0.5 A")

    trajectories = []
    for i in range(ntraj):
        trajectories.append({
            'tip_xyz': tip_xyz[i],
            'track_xyz': track_xyz[i],
            'anchor_xyz': anchor_xyz[i],
            'conv': conv_all[i],
            'fn': fn_all[i],
            'tn': tn_all[i],
        })
    print(f"\nMax anchor-tip separation: {max_anchor_sep:.3f} A")
    # NOTE: temporarily warning only while debugging physics
    if max_anchor_sep > 0.5:
        print(f"  WARNING: Anchor spring stretched > 0.5 A (physics issue to debug)")

    outdir = os.path.join(BASE, 'tests', 'tMMFF')

    # Plot 1: XY trajectories (left=tip+anchor, right=track atom)
    fig, (ax_ta, ax_tr) = plt.subplots(1, 2, figsize=(14, 7))
    cmap = plt.get_cmap('tab20')
    for i, traj in enumerate(trajectories):
        color = cmap(i % 20)
        tip = traj['tip_xyz']
        atm = traj['track_xyz']
        anc = traj['anchor_xyz']
        # Left panel: tip + anchor
        ax_ta.plot(tip[:, 0], tip[:, 1], ls='-', lw=0.5, color=color, alpha=0.7, label='tip' if i == 0 else '')
        ax_ta.plot(anc[:, 0], anc[:, 1], ls='--', lw=0.5, color=color, alpha=0.7, label='anchor' if i == 0 else '')
        # Right panel: track atom (opposite end)
        ax_tr.plot(atm[:, 0], atm[:, 1], ls='-', lw=0.5, color=color, alpha=0.8, label='track' if i == 0 else '')
    for ax in (ax_ta, ax_tr):
        ax.set_aspect('equal')
        ax.set_xlabel('X [A]')
        ax.set_ylabel('Y [A]')
        ax.grid(True, ls=':', alpha=0.4)
    ax_ta.set_title('Tip (solid) + Anchor (dashed)')
    ax_tr.set_title(f'Track atom {track_atom} (opposite end)')
    ax_ta.legend(loc='upper right')
    ax_tr.legend(loc='upper right')
    plt.suptitle(f'XY: atom{track_atom} response to atom{anchor_idx} pull (0deg tip, z0={z0})')
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, 'manip_xy.png'), dpi=200)
    print(f"Saved XY plot: {os.path.join(outdir, 'manip_xy.png')}")

    # Plot 2: XZ trajectories (left=tip+anchor, right=track atom)
    fig, (ax_ta, ax_tr) = plt.subplots(1, 2, figsize=(14, 7))
    for i, traj in enumerate(trajectories):
        color = cmap(i % 20)
        tip = traj['tip_xyz']
        atm = traj['track_xyz']
        anc = traj['anchor_xyz']
        ax_ta.plot(tip[:, 0], tip[:, 2], ls='-', lw=0.5, color=color, alpha=0.7, label='tip' if i == 0 else '')
        ax_ta.plot(anc[:, 0], anc[:, 2], ls='--', lw=0.5, color=color, alpha=0.7, label='anchor' if i == 0 else '')
        ax_tr.plot(atm[:, 0], atm[:, 2], ls='-', lw=0.5, color=color, alpha=0.8, label='track' if i == 0 else '')
    for ax in (ax_ta, ax_tr):
        ax.set_xlabel('X [A]')
        ax.set_ylabel('Z [A]')
        ax.grid(True, ls=':', alpha=0.4)
    ax_ta.set_title('Tip (solid) + Anchor (dashed)')
    ax_tr.set_title(f'Track atom {track_atom} (opposite end)')
    ax_ta.legend(loc='upper right')
    ax_tr.legend(loc='upper right')
    plt.suptitle(f'XZ: height variation during manipulation (0deg tip, z0={z0})')
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, 'manip_xz.png'), dpi=200)
    print(f"Saved XZ plot: {os.path.join(outdir, 'manip_xz.png')}")

    # Plot 3: Convergence diagnostics
    fig, axes = plt.subplots(2, 2, figsize=(12, 8), sharex=True)
    ax_fn, ax_tn, ax_conv, ax_z = axes.ravel()
    for i, traj in enumerate(trajectories):
        color = cmap(i % 20)
        s = np.arange(nsubsteps)
        ax_fn.plot(s, traj['fn'], ls='-', lw=0.3, color=color)
        ax_tn.plot(s, traj['tn'], ls='-', lw=0.3, color=color)
        ax_conv.plot(s, traj['conv'].astype(float), ls='-', lw=0.5, color=color)
        ax_z.plot(s, traj['track_xyz'][:, 2], ls='-', lw=0.3, color=color)
    ax_fn.set_ylabel('|F| [eV/A]')
    ax_fn.set_title('Force norm')
    ax_tn.set_ylabel('|T| [eV]')
    ax_tn.set_title('Torque norm')
    ax_conv.set_ylabel('converged')
    ax_conv.set_title('Convergence flag')
    ax_z.set_ylabel('Z [A]')
    ax_z.set_title('Tracked atom Z')
    for ax in axes.ravel():
        ax.set_xlabel('substep')
        ax.grid(True, ls=':', alpha=0.4)
    plt.tight_layout()
    plt.savefig(os.path.join(outdir, 'manip_conv.png'), dpi=200)
    print(f"Saved convergence diagnostics: {os.path.join(outdir, 'manip_conv.png')}")

    # Summary stats
    all_fn = np.concatenate([t['fn'] for t in trajectories])
    all_tn = np.concatenate([t['tn'] for t in trajectories])
    all_conv = np.concatenate([t['conv'] for t in trajectories])
    print(f"\nConvergence: {all_conv.sum()}/{len(all_conv)} ({100*all_conv.mean():.1f}%)")
    print(f"Force norm  : min={all_fn.min():.3e} max={all_fn.max():.3e} mean={all_fn.mean():.3e}")
    print(f"Torque norm : min={all_tn.min():.3e} max={all_tn.max():.3e} mean={all_tn.mean():.3e}")

    # Save data
    npz_path = os.path.join(outdir, 'manipulation_data.npz')
    tip0 = tip_xyz[:, :-1, :].reshape(-1, 3)
    tip1 = tip_xyz[:, 1:, :].reshape(-1, 3)
    pos0 = pos_xyz[:, :-1, :].reshape(-1, 3)
    pos1 = pos_xyz[:, 1:, :].reshape(-1, 3)
    quat0 = quat_xyzw[:, :-1, :].reshape(-1, 4)
    quat1 = quat_xyzw[:, 1:, :].reshape(-1, 4)
    np.savez(npz_path,
             ntraj=len(trajectories), nsubsteps=nsubsteps,
             tip0=tip0, tip1=tip1, pos0=pos0, pos1=pos1, quat0=quat0, quat1=quat1,
             tips_all=tip_xyz, pos_all=pos_xyz, quat_all=quat_xyzw,
             **{f'traj_{i:02d}_tip': t['tip_xyz'] for i, t in enumerate(trajectories)},
             **{f'traj_{i:02d}_track': t['track_xyz'] for i, t in enumerate(trajectories)},
             **{f'traj_{i:02d}_anchor': t['anchor_xyz'] for i, t in enumerate(trajectories)})
    print(f"Saved training data: {npz_path}")
    print("OK\n")


# ------------------------------------------------------------------
if __name__ == '__main__':
    ap = argparse.ArgumentParser(description='RigidBodyAFM ML integration tests')
    ap.add_argument('--test', default='all', choices=['all', 'pytorch', '1d', '2d', 'ml', 'manip', 'train'],
                    help='Which test to run')
    ap.add_argument('--ntraj', type=int, default=64, help='Number of manipulation trajectories')
    ap.add_argument('--nsubsteps', type=int, default=12, help='Substeps per trajectory')
    ap.add_argument('--step-size', type=float, default=0.4, help='Step size [A]')
    ap.add_argument('--z0', type=float, default=15.0, help='Tip Z height [A]')
    ap.add_argument('--anchor', type=int, default=26, help='Anchor atom index (0-based)')
    ap.add_argument('--track', type=int, default=28, help='Tracked atom index (0-based)')
    ap.add_argument('--nsteps', type=int, default=2000, help='Relaxation steps')
    ap.add_argument('--fconv', type=float, default=1e-3, help='Force convergence threshold')
    ap.add_argument('--tconv', type=float, default=1e-3, help='Torque convergence threshold')
    ap.add_argument('--epochs', type=int, default=30, help='ML training epochs')
    ap.add_argument('--lr', type=float, default=1e-3, help='ML learning rate')
    ap.add_argument('--batch-size', dest='batch_size', type=int, default=4096, help='ML batch size')
    args = ap.parse_args()

    tests = {
        'pytorch': test_pytorch,
        '1d': test_1d_scan,
        '2d': test_2d_parallel,
        'ml': test_ml_data_format,
        'manip': lambda: test_manipulation(
            ntraj=args.ntraj, nsubsteps=args.nsubsteps, step_size=args.step_size, z0=args.z0,
            anchor_idx=args.anchor, track_atom=args.track,
            nsteps_relax=args.nsteps, fconv=args.fconv, tconv=args.tconv),
        'train': lambda: test_ml_train_predict(epochs=args.epochs, lr=args.lr, batch_size=args.batch_size),
    }

    if args.test == 'all':
        for name, fn in tests.items():
            fn()
    else:
        tests[args.test]()

    print("=" * 60)
    print("ALL TESTS COMPLETE")
    print("=" * 60)
