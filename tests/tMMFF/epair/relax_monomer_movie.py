#!/usr/bin/env python3
"""Monomer relaxation movie (multiframe xyz) — visual check of intramolecular behaviour (planarity, epair frames).

Starts from a mol_xyzs monomer, optionally with the HCOOH hydroxyl H rotated out of plane, and relaxes with the
production GPU PN forcefield (bonded + epair SR/H2). Lone pairs written as He, sigma holes as Li.

Usage: python3 relax_monomer_movie.py HCOOH.xyz --rotation 60 --nsteps 3000 --every 20 [--tag after_fix]
"""
import os, sys, argparse
import numpy as np
this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, '../../..')))
sys.path.insert(0, this_dir)
from intramolecular_probe import build_monomer, dihedral
from paolo_sr import load_paolo_atom_types
from relax_pair_movie import relax_with_trajectory, write_xyz_movie

ap = argparse.ArgumentParser()
ap.add_argument('xyzname')
ap.add_argument('--rotation', type=float, default=0.0, help='initial O-H rotation in degrees (HCOOH only)')
ap.add_argument('--nsteps', type=int, default=3000)
ap.add_argument('--every', type=int, default=20)
ap.add_argument('--dt', type=float, default=0.1)
ap.add_argument('--damp', type=float, default=0.1)
ap.add_argument('--tag', default='')
args = ap.parse_args()

atom_types = load_paolo_atom_types(os.path.abspath(os.path.join(this_dir, '../../..')))
mm, info = build_monomer(args.xyzname, atom_types, np.deg2rad(args.rotation))
mm.dt = args.dt; mm.damp = args.damp
types = info['types']
traj, energies, fmaxs = relax_with_trajectory(mm, info, args.nsteps, args.every)
if all(t in types for t in ('O4', 'C_2', 'O2', 'H8')):
    a, c, o, h = (int(mm.orig2atom[types.index(t)]) for t in ('O4', 'C_2', 'O2', 'H8'))
    print(f"O=C-O-H dihedral: start {dihedral(traj[0][:, :3].astype(np.float64), a, c, o, h):+.2f} deg -> end {dihedral(traj[-1][:, :3].astype(np.float64), a, c, o, h):+.2f} deg", flush=True)
stem = f"monomer_{os.path.splitext(args.xyzname)[0]}_rot{args.rotation:g}" + (f"_{args.tag}" if args.tag else '')
outdir = os.path.join(this_dir, 'out_relax', 'movies_xyz'); os.makedirs(outdir, exist_ok=True)
write_xyz_movie(traj, energies, mm, info, types, atom_types, os.path.join(outdir, stem + '.xyz'))
