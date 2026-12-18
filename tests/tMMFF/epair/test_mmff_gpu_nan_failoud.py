#!/usr/bin/env python3
"""Regression: nonfinite GPU forces must fail loudly in the MMFF chunked reduction, never pass as converged.

evalVFs() downloads the GPU cvf accumulator and reduces it in evalVF_new(), which now checks
every entry for NaN/Inf and exits loudly. This test injects a NaN coordinate into the packed
host-side gpu_atoms array, uploads it, and runs the MMFF GPU relaxation in a subprocess:
  - the process must exit non-zero (C++ fail-loud exit)
  - output contains the nonfinite diagnostic
  - output does NOT contain CONVERGED

Run from tests/tMMFF/epair:
    python3 -u test_mmff_gpu_nan_failoud.py
"""
import os, sys
import subprocess

HERE = os.path.dirname(os.path.abspath(__file__))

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
mmff.init(nSys_=1, xyz_name='Paolos_Data/mol_xyzs/H2O.xyz', surf_name=None, smile_name=None,
    bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0,0,0), gridStep=-1.0,
    sElementTypes=os.path.join(ROOT,'cpp/common_resources/ElementTypes.dat'), sAtomTypes='Paolos_Data/AtomTypes.dat',
    sBondTypes=os.path.join(ROOT,'cpp/common_resources/BondTypes.dat'), sAngleTypes=os.path.join(ROOT,'cpp/common_resources/AngleTypes.dat'),
    sDihedralTypes=os.path.join(ROOT,'cpp/common_resources/DihedralTypes.dat'))
mmff.getBuffs()
mmff.setSubtractNonBond(0,0)
gpu_atoms = mmff.gpu_atoms          # host-side packed array uploaded by upload()
gpu_atoms[0, 0, 0] = np.nan         # inject NaN into atom0 x of replica 0
print('child: uploading NaN position and running MMFF GPU relaxation — must die loudly', flush=True)
mmff.upload(bParams=True, bForces=False, bVel=True, blvec=True)
mmff.run(nstepMax=50, dt=0.05, Fconv=1e-12, ialg=2, damping=0.1, iParalel=2)
print('child: SURVIVED — fail-loud detection missing', flush=True)
'''


def main():
    print('=== MMFF GPU NaN fail-loud regression')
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
    print('MMFF_GPU_NAN_FAILLOUD PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
