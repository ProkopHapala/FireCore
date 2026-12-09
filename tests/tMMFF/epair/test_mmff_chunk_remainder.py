#!/usr/bin/env python3
"""MMFFsp3 GPU chunked damped-MD remainder regression.

A single bulk run(25) must execute all 25 kernel steps even though the host
reduction chunk is 10 steps (remainder 5). This guards the niter/nPerVFs
integer-division regression.

Run from tests/tMMFF/epair:
    python3 -u test_mmff_chunk_remainder.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')
NSTEPS = 25
NSYS = 2


def main():
    if not os.path.isfile(H2O_XYZ): raise FileNotFoundError(H2O_XYZ)
    from pyBall import MMFF_multi as mmff

    print(f'=== MMFFsp3 GPU chunk remainder: H2O PN nSys={NSYS} nsteps={NSTEPS}')
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.init(
        nSys_=NSYS, xyz_name=H2O_XYZ, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.getBuffs()
    mmff.setSubtractNonBond(0, 0)

    ndone = mmff.run(NSTEPS, iParalel=2, Fconv=0.0)
    fa = np.asarray(mmff.gpu_aforces)
    ap = np.asarray(mmff.gpu_atoms)
    Fmax = float(np.abs(fa[:, :, :3]).max())
    print(f'bulk GPU damped MD: ndone={ndone}/{NSTEPS} Fmax={Fmax:.6f} eV/A')
    if ndone != NSTEPS:
        print(f'FAIL: chunk remainder dropped steps ndone={ndone}'); return 1
    if not np.isfinite(fa[:, :, :3]).all() or not np.isfinite(ap[:, :, :3]).all():
        print('FAIL: non-finite forces or positions after bulk GPU damped MD'); return 1
    print('MMFF_CHUNK_REMAINDER PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
