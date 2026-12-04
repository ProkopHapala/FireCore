#!/usr/bin/env python3
"""Prepare #48 scale geometries + single-replica PBC/relax XYZ movies.

Usage (from tests/tMMFF/epair):
  python3 -u relax_pbc_movies.py prepare          # write mol_xyzs_scale/*.xyz only
  python3 -u relax_pbc_movies.py movies [nsteps] [every]
  python3 -u relax_pbc_movies.py all [nsteps] [every]
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
OUT = os.path.join(HERE, 'out_relax', 'movies_xyz')
OUT_JMOL = os.path.join(OUT, 'jmol')  # real-atom-only trajectories for Jmol


def enable_pbc(mm, lvec, nPBC=(1, 0, 0)):
    mm.nPBC = tuple(nPBC)
    mm.npbc = int((2*nPBC[0]+1)*(2*nPBC[1]+1)*(2*nPBC[2]+1))
    mm.lvec = np.asarray(lvec, dtype=np.float64)
    zsi = nPBC[0] + (2*nPBC[0]+1)*(nPBC[1] + (2*nPBC[1]+1)*nPBC[2])
    mm.neighCell = np.full_like(mm.neighCell, zsi)


def relax_and_write(mm, info, types, atom_types, path, nsteps, every, lvec, nPBC, dt=0.1, damp=0.1):
    from relax_pair_movie import relax_with_trajectory, write_xyz_movie
    enable_pbc(mm, lvec, nPBC)
    # DEBUG: previous scale movies used bare mm.dt=0.01 default → max|dr|~0.008A over 120 steps (looked "frozen")
    mm.dt = float(dt); mm.damp = float(damp)
    print(f"=== {os.path.basename(path)} nPBC={nPBC} nsteps={nsteps} every={every} natoms={info['natoms']} dt={mm.dt} damp={mm.damp}", flush=True)
    traj, energies, fmaxs = relax_with_trajectory(mm, info, nsteps, every)
    write_xyz_movie(traj, energies, mm, info, types, atom_types, path, include_dummies=True)
    # Jmol copy: bare H/C/N/O only (no He/Li epairs)
    os.makedirs(OUT_JMOL, exist_ok=True)
    jpath = os.path.join(OUT_JMOL, os.path.basename(path).replace('.xyz', '_elem.xyz'))
    write_xyz_movie(traj, energies, mm, info, types, atom_types, jpath, include_dummies=False)
    print(f"  Fmax {fmaxs[0]:.3f}->{fmaxs[-1]:.3f}  E {energies[0]:.3f}->{energies[-1]:.3f}", flush=True)
    print(f"  Jmol traj: {jpath}", flush=True)
    return path, jpath, fmaxs[0], fmaxs[-1]


def cmd_prepare():
    from epair_system import prepare_scale_geometries
    written = prepare_scale_geometries()
    print('Prepared scale geometries:')
    for tag, path, meta in written:
        print(f"  {tag:12s} n_real={meta['n_real']:3d} nPBC={meta['nPBC']}  {path}")
    print('PREPARE_SCALE PASS')
    return 0


def cmd_movies(nsteps=120, every=4):
    sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
    from paolo_sr import load_paolo_atom_types
    from epair_system import (prepare_scale_geometries, make_diacid_fragment, make_xylitol_paolo,
                              make_basepair_CG, make_basepair_AT, build_from_fragment)
    os.makedirs(OUT, exist_ok=True)
    prepare_scale_geometries()
    at = load_paolo_atom_types(ROOT)
    jobs = []
    for n in (2, 4, 8):
        fr = make_diacid_fragment(n)
        jobs.append((f'scale_diacid_n{n}_pbc.xyz', fr, (1, 0, 0)))
    jobs.append(('scale_xylitol.xyz', make_xylitol_paolo(), (0, 0, 0)))
    jobs.append(('scale_CG_pair.xyz', make_basepair_CG(), (0, 0, 0)))
    jobs.append(('scale_AT_pair.xyz', make_basepair_AT(), (0, 0, 0)))
    written = []
    for fname, fr, nPBC in jobs:
        mm, info = build_from_fragment(fr, at)
        types = info['types']
        path, jpath, f0, f1 = relax_and_write(mm, info, types, at, os.path.join(OUT, fname), nsteps, every, fr['lvec'], nPBC)
        written.append((path, jpath, info['natoms'], f0, f1))
    # index for humans / Jmol
    idx = os.path.join(OUT, 'INDEX_scale_movies.txt')
    with open(idx, 'w') as f:
        f.write('Scale-system relaxation trajectories\n')
        f.write('====================================\n')
        f.write('Full (with He=lone-pair, Li=sigma-hole):\n')
        for p, jp, na, f0, f1 in written:
            f.write(f'  {p}\n')
        f.write('\nJmol-friendly real atoms only (H/C/N/O):\n')
        for p, jp, na, f0, f1 in written:
            f.write(f'  {jp}\n')
        f.write('\nStatic geometries (Paolo types): Paolos_Data/mol_xyzs_scale/*.xyz\n')
        f.write('Static geometries (elements):   Paolos_Data/mol_xyzs_scale/jmol/*_elem.xyz\n')
    print('\nXYZ movies (open Jmol paths in Jmol):')
    for p, jp, na, f0, f1 in written:
        print(f'  {jp}  natoms={na} Fmax {f0:.2f}->{f1:.2f}')
    print(f'INDEX: {idx}')
    print('RELAX_SCALE_MOVIES PASS')
    return 0


def main():
    sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
    args = sys.argv[1:] or ['all']
    cmd = args[0]
    if cmd == 'prepare':
        return cmd_prepare()
    nsteps = int(args[1]) if len(args) > 1 else 120
    every = int(args[2]) if len(args) > 2 else 4
    if cmd == 'movies':
        return cmd_movies(nsteps, every)
    if cmd == 'all':
        cmd_prepare(); return cmd_movies(nsteps, every)
    # backward compat: numeric first arg = old H2O-only path → now all
    if cmd.isdigit():
        return cmd_movies(int(cmd), int(args[1]) if len(args) > 1 else 4)
    print(__doc__); return 2


if __name__ == '__main__':
    sys.exit(main())
