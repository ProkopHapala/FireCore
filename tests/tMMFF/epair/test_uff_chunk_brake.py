#!/usr/bin/env python3
"""Chunked damped-MD brake regression for UFF GPU.

Replica 0 gets an initial velocity field opposite to the force field. At the first
10-step host synchronization boundary <f|v> must be negative and the velocity must
be zeroed once. Replica 1 starts at exactly zero velocity, must not brake, and must
remain nonzero after the same boundary. This tests both the brake and per-replica
selectivity of the GPU brake mask. Sustained cv=0 is incorrect; exact zero after
the final step of this 10-step run proves that the boundary brake itself fired.

Run from tests/tMMFF/epair:
    python3 -u test_uff_chunk_brake.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
HCOOH_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/HCOOH.xyz')
NSYS = 2


def main():
    from pyBall import MMFF_multi as mmff
    print('=== UFF GPU chunked damped-MD boundary brake')
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.init(
        nSys_=NSYS, xyz_name=HCOOH_XYZ, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=True, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.setSubtractNonBond(0, 0)
    mmff.getBuffs_UFF()

    mmff.run(1, iParalel=2)  # force-only GPU evaluation; fills gpu_aforces
    fa = np.array(mmff.gpu_aforces[0, :, :3], dtype=np.float64, copy=True)
    f2 = float((fa*fa).sum())
    print(f'initial force norm^2={f2:.8e}')
    if not np.isfinite(f2) or f2 < 1e-8:
        print('FAIL: cannot construct opposite-velocity brake test from near-zero/invalid force'); return 1

    mmff.gpu_avel[:] = 0.0
    mmff.gpu_avel[0, :, :3] = -fa / np.sqrt(f2) * 2.0   # replica 0 force-opposed: must brake; replica 1 stays zero: must not brake
    for iS in range(NSYS):
        mmff.upload_sys(iS, bParams=False, bForces=False, bVel=True, blvec=False)

    ndone = mmff.run(10, iParalel=3, dt=0.02, damping=0.1, Fconv=0.0)
    for iS in range(NSYS):
        mmff.download_sys(iS, bForces=False, bVel=True)
    va0 = np.asarray(mmff.gpu_avel[0, :, :3])
    va1 = np.asarray(mmff.gpu_avel[1, :, :3])
    vmax0 = float(np.abs(va0).max())
    vmax1 = float(np.abs(va1).max())
    print(f'brake chunk: ndone={ndone}/10 vmax_replica0_braked={vmax0:.8e} vmax_replica1_unbraked={vmax1:.8e}')
    if ndone != 10:
        print(f'FAIL: ndone={ndone}'); return 1
    if not np.isfinite(va0).all() or not np.isfinite(va1).all():
        print('FAIL: non-finite velocities'); return 1
    if vmax0 != 0.0:
        print('FAIL: negative <f|v> chunk did not apply exactly one boundary brake'); return 1
    if vmax1 < 1e-8:
        print('FAIL: brake mask is not replica-selective (unbraked replica was zeroed)'); return 1
    print('UFF_CHUNK_BRAKE PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
