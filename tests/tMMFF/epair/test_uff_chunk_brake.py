#!/usr/bin/env python3
"""Chunked damped-MD brake regression for UFF GPU.

An initial velocity field is imposed opposite to the force field. At the first
10-step host synchronization boundary <f|v> must be negative and the host must
zero the velocity once. Sustained cv=0 is incorrect; exact zero after the final
step of this 10-step run proves that the boundary brake itself fired.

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


def main():
    from pyBall import MMFF_multi as mmff
    print('=== UFF GPU chunked damped-MD boundary brake')
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.init(
        nSys_=1, xyz_name=HCOOH_XYZ, surf_name=None, smile_name=None,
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
    mmff.gpu_avel[0, :, :3] = -fa / np.sqrt(f2) * 2.0   # large enough that all pre-update velocities in chunk 1 remain force-opposed
    mmff.upload_sys(0, bParams=False, bForces=False, bVel=True, blvec=False)

    ndone = mmff.run(10, iParalel=3, dt=0.02, damping=0.1, Fconv=0.0)
    mmff.download_sys(0, bForces=False, bVel=True)
    va = np.asarray(mmff.gpu_avel[0, :, :3])
    vmax = float(np.abs(va).max())
    print(f'brake chunk: ndone={ndone}/10 vmax_after_boundary={vmax:.8e}')
    if ndone != 10:
        print(f'FAIL: ndone={ndone}'); return 1
    if not np.isfinite(va).all():
        print('FAIL: non-finite velocities'); return 1
    if vmax != 0.0:
        print('FAIL: negative <f|v> chunk did not apply exactly one boundary brake'); return 1
    print('UFF_CHUNK_BRAKE PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
