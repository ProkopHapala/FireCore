#!/usr/bin/env python3
"""Regression: nonfinite GPU forces must fail loudly, never pass as converged.

Before the fix the UFF integration kernel silently zeroed NaN/Inf forces and the host
convergence reduction ignored NaN comparisons — a broken atom could freeze in place and
the relaxation reported CONVERGED. This test injects a NaN coordinate into a UFF GPU
relaxation in a subprocess and asserts:
  - the process exits non-zero (C++ fail-loud exit)
  - output contains the nonfinite diagnostic
  - output does NOT contain CONVERGED

Run from tests/tMMFF/epair:
    python3 -u test_uff_gpu_nan_failoud.py
"""
import os, sys
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))

CHILD = r'''
import os, sys
import numpy as np
ROOT = os.path.abspath(os.path.join(os.getcwd(), '../../..'))
sys.path.insert(0, ROOT); sys.path.insert(0, os.getcwd())
from pyBall import MMFF_multi as mmff

mmff.setVerbosity(verbosity=0, idebug=0)
mmff.setPNLayout(True)
mmff.loadEpairTypes('Paolos_Data/EpairTypes.dat')
mmff.setPnGpuMode(2)
mmff.setExclusion2(1)
mmff.init(nSys_=1, xyz_name='Paolos_Data/mol_xyzs/HCOOH.xyz', surf_name=None, smile_name=None,
    bMMFF=True, bEpairs=True, bUFF=True, nPBC=(0,0,0), gridStep=-1.0,
    sElementTypes=os.path.join(ROOT,'cpp/common_resources/ElementTypes.dat'), sAtomTypes='Paolos_Data/AtomTypes.dat',
    sBondTypes=os.path.join(ROOT,'cpp/common_resources/BondTypes.dat'), sAngleTypes=os.path.join(ROOT,'cpp/common_resources/AngleTypes.dat'),
    sDihedralTypes=os.path.join(ROOT,'cpp/common_resources/DihedralTypes.dat'))
mmff.setSubtractNonBond(0,0)
mmff.getBuffs_UFF()
natoms = int(mmff.natoms)
pos = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()
pos[0, 0] = np.nan  # scan_relaxed writes confs directly into ffu.apos -> reliable GPU injection
confs = np.ascontiguousarray(pos[None, :, :])
print('child: running scan_relaxed GPU with NaN input — must die loudly', flush=True)
mmff.scan_relaxed(confs, niter=20, dt=0.01, Fconv=1e-8, iParalel=2)
print('child: SURVIVED — fail-loud detection missing', flush=True)
'''


def main():
    print('=== UFF GPU NaN fail-loud regression')
    r = subprocess.run([sys.executable, '-u', '-c', CHILD], cwd=HERE, capture_output=True, text=True, timeout=300)
    out = r.stdout + r.stderr
    print(f'  child returncode: {r.returncode}')
    lines = [L for L in out.splitlines() if 'ERROR' in L or 'nonfinite' in L or 'CONVERGED' in L or 'SURVIVED' in L]
    for L in lines[:6]: print(f'  | {L}')

    ok = True
    if r.returncode == 0:
        print('FAIL: child survived NaN GPU relaxation — nonfinite detection missing'); ok = False
    if 'nonfinite' not in out and 'ERROR' not in out:
        print('FAIL: no nonfinite diagnostic in child output'); ok = False
    if 'CONVERGED' in out:
        print('FAIL: NaN relaxation reported CONVERGED'); ok = False
    if 'SURVIVED' in out:
        print('FAIL: relaxation completed despite NaN input'); ok = False

    if not ok:
        return 1
    print('UFF_GPU_NAN_FAILLOUD PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
