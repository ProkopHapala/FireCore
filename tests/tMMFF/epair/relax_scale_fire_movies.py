#!/usr/bin/env python3
"""Single-replica FIRE relaxation movies + log-Fmax plots for xylitol / AT / CG.

Uses MMFFmulti GPU path:
  mmff → iParalel=2 (run_ocl_opt, FIRE)
  uff  → iParalel=3 (run_uff_ocl, FIRE via cvf)

Outputs under out_relax/fire_movies/:
  <ff>_<system>_<mode>.xyz          multiframe trajectory
  <ff>_<system>_<mode>_fmax.png     log10 Fmax vs step
  <ff>_<system>_<mode>_fmax.csv     step,Fmax
  INDEX.txt

Usage (from tests/tMMFF/epair):
  python3 -u relax_scale_fire_movies.py
  python3 -u relax_scale_fire_movies.py xylitol AT          # subset of systems
  python3 -u relax_scale_fire_movies.py --nsteps 1500 --every 10
"""
import os, sys, argparse, time, shutil
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
INPUTS = {
    'xylitol': os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/xylitol_paolo.xyz'),
    'CG':      os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/CG_pair.xyz'),
    'AT':      os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/AT_pair.xyz'),
}
OUT = os.path.join(HERE, 'out_relax', 'fire_movies')


def _init(mmff, system, mode, ff):
    xyz = INPUTS[system]
    b_uff = (ff == 'uff')
    b_epairs = (mode != 'off')
    mmff.setVerbosity(verbosity=0, idebug=0)
    if b_epairs:
        mmff.setPNLayout(True)
        mmff.loadEpairTypes(EPAIR_BUNDLE)
        mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.setSubtractNonBond(0, 0)
    mmff.init(
        nSys_=1, xyz_name=xyz, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=b_epairs, bUFF=b_uff, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    if b_uff:
        mmff.getBuffs_UFF()
    else:
        mmff.getBuffs()
    mmff.setSubtractNonBond(0, 0)
    return b_uff


def _fmax(mmff, natoms=None):
    fa = np.asarray(mmff.gpu_aforces)[0, :, :3]
    if natoms is not None:
        fa = fa[:int(natoms)]
    return float(np.linalg.norm(fa.astype(np.float64), axis=1).max())


def _finite(mmff):
    ap = np.asarray(mmff.gpu_atoms)
    fa = np.asarray(mmff.gpu_aforces)
    return bool(np.isfinite(ap[..., :3]).all() and np.isfinite(fa[..., :3]).all())


def _enames_from_xyz(path, natoms):
    """Read element labels from a Paolo-typed XYZ (name in col0)."""
    labs = []
    with open(path) as f:
        lines = f.read().splitlines()
    # skip header; atoms until blank / lattice
    for line in lines[2:]:
        if not line.strip() or line.startswith('lvs') or line[0].isdigit():
            if labs:
                break
            continue
        labs.append(line.split()[0])
        if len(labs) >= natoms:
            break
    if len(labs) < natoms:
        labs += ['X'] * (natoms - len(labs))
    return labs[:natoms]


def _append_xyz_frame(fh, enames, pos, comment):
    n = len(enames)
    fh.write(f'{n}\n{comment}\n')
    for i in range(n):
        p = pos[i]
        fh.write(f'{enames[i]:4s} {p[0]:15.8f} {p[1]:15.8f} {p[2]:15.8f}\n')


def _plot_fmax(steps, fmaxs, path, title):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    f = np.asarray(fmaxs, dtype=np.float64)
    f = np.maximum(f, 1e-16)
    fig, ax = plt.subplots(figsize=(6.0, 4.0), dpi=120)
    ax.semilogy(steps, f, '-o', ms=2.5, lw=1.2, color='#1a5f7a')
    ax.set_xlabel('step')
    ax.set_ylabel(r'$F_{\mathrm{max}}$ (eV/Å)')
    ax.set_title(title)
    ax.grid(True, which='both', ls=':', alpha=0.5)
    fig.tight_layout()
    fig.savefig(path)
    plt.close(fig)


def run_one(system, mode, ff, nsteps, every, dt, Fconv):
    from pyBall import MMFF_multi as mmff
    tag = f'{ff}_{system}_{mode}'
    print(f'\n=== {tag} nsteps={nsteps} every={every} dt={dt} Fconv={Fconv}', flush=True)
    t0 = time.time()
    b_uff = _init(mmff, system, mode, ff)
    i_par = 3 if b_uff else 2
    natoms = int(mmff.natoms)
    # Real-atom count for PN: epairs are trailing; for movies show all atoms (incl. epairs) with XYZ names when possible
    enames = _enames_from_xyz(INPUTS[system], natoms)
    if len(enames) < natoms:
        enames = enames + ['He'] * (natoms - len(enames))  # epair dummies

    dst = os.path.join(OUT, tag + '.xyz')
    # UFF C++ traj is available; MMFF run_ocl_opt does not honor setTrjName — write frames from Python.
    if b_uff:
        stem = os.path.join(OUT, tag + '_sys')
        mmff.setTrjName(stem, savePerNsteps=every, bDel=True)

    # Chunked steps: FIRE state now persists across UFF run() calls; MMFF never reset FIRE.
    # Fconv=0 during chunks so we don't stop on swapped fire.ff (MMFF); stop on true aforce Fmax.
    steps, fmaxs = [], []
    mmff.run(1, Fconv=0.0, iParalel=i_par, dt=dt, damping=0.1)
    fm = _fmax(mmff, natoms)
    steps.append(0); fmaxs.append(fm)
    print(f'  start Fmax={fm:.6g}', flush=True)
    with open(dst, 'w') as fh:
        pos = np.asarray(mmff.gpu_atoms)[0, :natoms, :3]
        _append_xyz_frame(fh, enames, pos, f'# step 0 |F|={fm:.6g}')
        done = 0
        while done < nsteps:
            chunk = min(every, nsteps - done)
            nd = mmff.run(chunk, Fconv=0.0, iParalel=i_par, dt=dt, damping=0.1)
            nadd = int(nd) if nd and nd > 0 else chunk
            done += nadd
            fm = _fmax(mmff, natoms)
            steps.append(done); fmaxs.append(fm)
            pos = np.asarray(mmff.gpu_atoms)[0, :natoms, :3]
            _append_xyz_frame(fh, enames, pos, f'# step {done} |F|={fm:.6g}')
            if done % max(every * 5, every) == 0 or done >= nsteps:
                print(f'  step {done}: Fmax={fm:.6g} finite={_finite(mmff)}', flush=True)
            if Fconv > 0 and fm < Fconv:
                print(f'  early stop: Fmax={fm:.6g} < Fconv={Fconv}', flush=True)
                break
            if not _finite(mmff) or fm > 1e8:
                print(f'  FAIL: unstable Fmax={fm:.6g} finite={_finite(mmff)}', flush=True)
                break

    f0, f1 = fmaxs[0], fmaxs[-1]
    csv = os.path.join(OUT, tag + '_fmax.csv')
    with open(csv, 'w') as f:
        f.write('step,Fmax\n')
        for s, fm in zip(steps, fmaxs):
            f.write(f'{s},{fm:.8g}\n')
    png = os.path.join(OUT, tag + '_fmax.png')
    _plot_fmax(steps, fmaxs, png, f'{tag}  FIRE  Fmax {f0:.3g}→{f1:.3g}')
    wall = time.time() - t0
    print(f'  done wall={wall:.2f}s Fmax {f0:.6g}->{f1:.6g}', flush=True)
    print(f'REVIEW: {dst}')
    print(f'REVIEW: {png}')
    ok = _finite(mmff) and f1 < 1.0
    return (0 if ok else 1), tag, f0, f1


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('systems', nargs='*', default=list(INPUTS))
    ap.add_argument('--nsteps', type=int, default=1500)
    ap.add_argument('--every', type=int, default=10)
    ap.add_argument('--dt', type=float, default=0.05)
    ap.add_argument('--Fconv', type=float, default=1e-3)
    ap.add_argument('--ffs', nargs='+', default=['mmff', 'uff'])
    ap.add_argument('--modes', nargs='+', default=['off', 'on'])
    args = ap.parse_args()
    for s in args.systems:
        if s not in INPUTS:
            print(f'unknown system {s}; choose {sorted(INPUTS)}'); return 2
    os.makedirs(OUT, exist_ok=True)
    results = []
    rc = 0
    for system in args.systems:
        for mode in args.modes:
            for ff in args.ffs:
                # Fresh process state: MMFF_multi init is not re-entrant after ElementTypes load.
                # Run each case in-process sequentially; ElementTypes duplicate fails on re-init,
                # so spawn a child for each case.
                import subprocess
                cmd = [sys.executable, '-u', __file__, '--one', system, mode, ff,
                       '--nsteps', str(args.nsteps), '--every', str(args.every),
                       '--dt', str(args.dt), '--Fconv', str(args.Fconv)]
                print('RUN', ' '.join(cmd), flush=True)
                p = subprocess.run(cmd, cwd=HERE)
                if p.returncode != 0:
                    rc = p.returncode
                results.append((system, mode, ff, p.returncode))
    idx = os.path.join(OUT, 'INDEX.txt')
    with open(idx, 'w') as f:
        f.write('FIRE single-replica relax movies + log Fmax\n')
        f.write(f'nsteps={args.nsteps} every={args.every} dt={args.dt} Fconv={args.Fconv}\n\n')
        for system, mode, ff, r in results:
            tag = f'{ff}_{system}_{mode}'
            f.write(f'{tag}  rc={r}  {tag}.xyz  {tag}_fmax.png\n')
    print(f'REVIEW: {idx}')
    print('FIRE_MOVIES DONE' if rc == 0 else 'FIRE_MOVIES FAIL')
    return rc


def main_one():
    """Child entry: --one system mode ff ..."""
    ap = argparse.ArgumentParser()
    ap.add_argument('--one', nargs=3, metavar=('SYSTEM', 'MODE', 'FF'))
    ap.add_argument('--nsteps', type=int, default=1500)
    ap.add_argument('--every', type=int, default=10)
    ap.add_argument('--dt', type=float, default=0.05)
    ap.add_argument('--Fconv', type=float, default=1e-3)
    args = ap.parse_args()
    os.makedirs(OUT, exist_ok=True)
    system, mode, ff = args.one
    rc, tag, f0, f1 = run_one(system, mode, ff, args.nsteps, args.every, args.dt, args.Fconv)
    print(f'ONE_RESULT {tag} Fmax {f0:.6g}->{f1:.6g} rc={rc}')
    return rc


if __name__ == '__main__':
    if '--one' in sys.argv:
        sys.exit(main_one())
    sys.exit(main())
