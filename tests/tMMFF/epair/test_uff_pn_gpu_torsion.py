#!/usr/bin/env python3
"""UFF+PN real-torsion restoration and chunked GPU remainder regression.

HCOOH must carry both ordinary all-real UFF torsions and appended epair
azimuth torsions. A 25-step GPU damped-MD run must execute all 25 steps
(25 is not divisible by the 10-step host-reduction chunk).

Run from tests/tMMFF/epair:
    python3 -u test_uff_pn_gpu_torsion.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
HCOOH_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/HCOOH.xyz')
NSTEPS = 25


def main():
    if not os.path.isfile(HCOOH_XYZ): raise FileNotFoundError(HCOOH_XYZ)
    from pyBall import MMFF_multi as mmff

    print('=== UFF+PN HCOOH torsion topology + GPU chunk remainder')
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

    with open(HCOOH_XYZ) as f: nreal = int(f.readline().strip())
    natoms = int(mmff.natoms); ndih = int(mmff.ndihedrals)
    dihAtoms = np.array(mmff.dihAtoms, dtype=np.int32).reshape(ndih, 4)
    n_all_real = int(np.all(dihAtoms < nreal, axis=1).sum())
    n_epair_led = int((dihAtoms[:, 0] >= nreal).sum())
    print(f'topology: input_real={nreal} natoms={natoms} ndihedrals={ndih} all_real={n_all_real} epair_led={n_epair_led}')
    if natoms != 10 or nreal != 5:
        print(f'FAIL: unexpected HCOOH PN layout natoms={natoms} input_real={nreal}'); return 1
    if ndih != 6 or n_all_real != 2 or n_epair_led != 4 or (n_all_real + n_epair_led) != ndih:
        print('FAIL: expected 2 ordinary real torsions + 4 epair azimuth torsions = 6 total'); return 1

    ndone = mmff.run(NSTEPS, iParalel=3, dt=0.02, damping=0.1, Fconv=0.0)
    fa = np.asarray(mmff.gpu_aforces)
    ap = np.asarray(mmff.gpu_atoms)
    Fmax = float(np.abs(fa[..., :3]).max())
    print(f'GPU damped MD: ndone={ndone}/{NSTEPS} Fmax={Fmax:.6f} eV/A')
    if ndone != NSTEPS:
        print(f'FAIL: chunk remainder dropped steps ndone={ndone}'); return 1
    if not np.isfinite(fa[..., :3]).all() or not np.isfinite(ap[..., :3]).all():
        print('FAIL: non-finite forces or positions after GPU damped MD'); return 1
    print('UFF_PN_GPU_TORSION PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
