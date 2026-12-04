#!/usr/bin/env python3
"""Batch multiframe .xyz relaxation movies for Hbond/PN campaign systems.

Reuses relax_monomer_movie / relax_pair_movie / water-dimer builders.
Outputs under out_relax/movies_xyz/ and out_relax/movie_*/.

Usage (from tests/tMMFF/epair):
    python3 -u make_all_xyz_movies.py
"""
import os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

OUT = os.path.join(HERE, 'out_relax', 'movies_xyz')
os.makedirs(OUT, exist_ok=True)
SCAN_DIR = '/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split'
MOL_DIR = os.path.join(HERE, 'Paolos_Data', 'mol_xyzs')

# Short but viewable: ~40–80 frames each; keep total wall time under ~1 min on GTX 1650.
MONO_NSTEPS, MONO_EVERY = 400, 10
PAIR_NSTEPS, PAIR_EVERY = 300, 5
DIMER_NSTEPS, DIMER_EVERY = 300, 5
UFF_NSTEPS, UFF_EVERY = 200, 5

MONOMERS = [
    'H2O.xyz', 'NH3.xyz', 'HF.xyz', 'HCN.xyz', 'CH2O.xyz', 'CH2NH.xyz',
    'HCOOH.xyz', 'HCONH2.xyz', 'C5H5N.xyz', 'C4H5N.xyz', 'C4H3NO2.xyz',
]
# HF may be absent from mol_xyzs — skip if missing
MONOMERS = [m for m in MONOMERS if os.path.exists(os.path.join(MOL_DIR, m))]

PAIRS = [
    # (scanfile basename, slice, x0, tag)
    ('H2O-A1_H2O-D1-y.xyz', 'y -60', 3.0, 'H2O_H2O_y-60'),
    ('HCOOH-A1_HCOOH-D1-z.xyz', 'z 00', 3.0, 'HCOOH_HCOOH_z00_cyclic'),
    ('HCOOH-A2_HCOOH-D1-z.xyz', 'z 00', 3.0, 'HCOOH_HCOOH_z00_single'),
    ('CH2O-A1_H2O-D1-y.xyz', 'y -60', 3.0, 'CH2O_H2O_y-60'),
    ('HCONH2-A1_H2O-D1-y.xyz', 'y -60', 3.0, 'HCONH2_H2O_y-60'),
    ('NH3-A1_H2O-D1-y.xyz', 'y -60', 3.0, 'NH3_H2O_y-60'),
    ('HCN-A1_H2O-D1-y.xyz', 'y -60', 3.0, 'HCN_H2O_y-60'),
    # G5 hetero extras (#29)
    ('H2O-A1_HCONH2-D1-y.xyz', 'z 00', 2.8, 'H2O_HCONH2_z00'),
    ('NH3-A1_HCONH2-D1-y.xyz', 'z 00', 2.8, 'NH3_HCONH2_z00'),
]


def run_monomers():
    from paolo_sr import load_paolo_atom_types
    from intramolecular_probe import build_monomer
    from relax_pair_movie import relax_with_trajectory, write_xyz_movie
    at = load_paolo_atom_types(ROOT)
    jobs = [(m, 0.0) for m in MONOMERS]
    if 'HCOOH.xyz' in MONOMERS:
        jobs.append(('HCOOH.xyz', 60.0))  # out-of-plane OH start
    done = []
    for xyzname, rot in jobs:
        t0 = time.time()
        print(f'\n=== monomer {xyzname} rot={rot:g}', flush=True)
        mm, info = build_monomer(xyzname, at, np.deg2rad(rot))
        mm.dt = 0.1; mm.damp = 0.1
        traj, energies, fmaxs = relax_with_trajectory(mm, info, MONO_NSTEPS, MONO_EVERY)
        stem = f"monomer_{os.path.splitext(xyzname)[0]}_rot{rot:g}"
        path = os.path.join(OUT, stem + '.xyz')
        write_xyz_movie(traj, energies, mm, info, info['types'], at, path)
        print(f'  wall {time.time()-t0:.1f}s  Fmax {fmaxs[0]:.3f}->{fmaxs[-1]:.3f}  -> {path}', flush=True)
        done.append(path)
    return done


def run_pairs():
    from relax_pair_movie import build_pair, relax_with_trajectory, write_xyz_movie
    done = []
    for base, slice_tag, x0, tag in PAIRS:
        sf = os.path.join(SCAN_DIR, base)
        if not os.path.exists(sf):
            print(f'SKIP pair missing: {sf}', flush=True); continue
        t0 = time.time()
        print(f'\n=== pair {tag} x0={x0}', flush=True)
        mm, info, types, atom_types, frag_of, acc, don = build_pair(sf, x0, slice_tag=slice_tag)
        mm.dt = 0.1; mm.damp = 0.1
        traj, energies, fmaxs = relax_with_trajectory(mm, info, PAIR_NSTEPS, PAIR_EVERY)
        path = os.path.join(OUT, f'pair_{tag}.xyz')
        write_xyz_movie(traj, energies, mm, info, types, atom_types, path)
        # also keep under movie_<tag>/ for consistency with older layout
        d2 = os.path.join(HERE, 'out_relax', f'movie_{tag}'); os.makedirs(d2, exist_ok=True)
        write_xyz_movie(traj, energies, mm, info, types, atom_types, os.path.join(d2, f'movie_{tag}.xyz'))
        print(f'  wall {time.time()-t0:.1f}s  Fmax {fmaxs[0]:.3f}->{fmaxs[-1]:.3f}  -> {path}', flush=True)
        done.append(path)
    return done


def run_water_dimer():
    print('\n=== water dimer (analytic start)', flush=True)
    t0 = time.time()
    # invoke dedicated script as module main with reduced steps
    import relax_water_dimer_movie as wdm
    # main writes to out_relax/water_dimer_relax_split.xyz
    wdm.main(nsteps=DIMER_NSTEPS, frame_every=DIMER_EVERY, mode='split')
    src = os.path.join(HERE, 'out_relax', 'water_dimer_relax_split.xyz')
    dst = os.path.join(OUT, 'pair_H2O_H2O_analytic_dimer.xyz')
    if os.path.exists(src):
        import shutil; shutil.copy2(src, dst)
        print(f'  wall {time.time()-t0:.1f}s  -> {dst}', flush=True)
        return [dst]
    print(f'  WARN: missing {src}', flush=True)
    return []


def run_uff_pn_h2o():
    """UFF+PN GPU trajectory via MMFFmulti iParalel=3 + setTrjName."""
    print('\n=== UFF+PN GPU H2O', flush=True)
    t0 = time.time()
    from pyBall import MMFF_multi as mmff
    H2O = os.path.join(MOL_DIR, 'H2O.xyz')
    PAOLO = os.path.join(HERE, 'Paolos_Data', 'AtomTypes.dat')
    trj = os.path.join(OUT, 'uff_pn_gpu_H2O.xyz')
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(os.path.join(HERE, 'Paolos_Data', 'EpairTypes.dat'))  # #54 fitted SR3
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.init(
        nSys_=1, xyz_name=H2O, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=True, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.getBuffs_UFF()
    mmff.setSubtractNonBond(0, 0)
    # Multiframe: one run_uff_ocl(nsteps) with savePerNsteps; writes stem_000.xyz
    stem = os.path.join(OUT, 'uff_pn_gpu_H2O_sys')
    mmff.setTrjName(stem, savePerNsteps=UFF_EVERY, bDel=True)
    mmff.run(UFF_NSTEPS, iParalel=3, dt=0.05, damping=0.1, Fconv=1e-4)
    fa = mmff.gpu_aforces
    print(f'  uff done: Fmax={float(np.abs(fa[:,:,:3]).max()):.4f}', flush=True)
    src = stem + '_000.xyz'
    if os.path.exists(src):
        import shutil
        shutil.copy2(src, trj)
        print(f'  wall {time.time()-t0:.1f}s  -> {trj} (from {src})', flush=True)
        return [trj]
    print(f'  WARN: trajectory not found at {src} — writing host snapshot fallback', flush=True)
    apos = mmff.gpu_atoms[0]
    nat = int(mmff.natoms)
    with open(trj, 'w') as f:
        f.write(f'{nat}\nUFF+PN GPU H2O final frame\n')
        for i in range(nat):
            p = apos[i]
            f.write(f'X  {p[0]:15.8f} {p[1]:15.8f} {p[2]:15.8f}\n')
    return [trj]


def main():
    t0 = time.time()
    all_paths = []
    all_paths += run_monomers()
    all_paths += run_water_dimer()
    all_paths += run_pairs()
    all_paths += run_uff_pn_h2o()
    print('\n======== ALL XYZ MOVIES ========')
    for p in all_paths:
        nframes = 0
        if os.path.exists(p):
            with open(p) as f:
                # count frames roughly: lines starting with integer atom count alone is hard; count "frame " comments
                txt = f.read()
            nframes = txt.count('\nframe ') + txt.count('# step ')
            if nframes == 0:
                nframes = txt.count('\n') // max(1, int(txt.split('\n', 1)[0]) + 2) if txt else 0
        print(f'  {p}  (~frames marker={nframes})')
    print(f'TOTAL wall {time.time()-t0:.1f}s  nfiles={len(all_paths)}')
    print(f'Open folder: {OUT}')
    return 0


if __name__ == '__main__':
    sys.exit(main())
