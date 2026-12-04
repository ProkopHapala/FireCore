#!/usr/bin/env python3
"""F.5 — GPU UFF+PN short smoke (typed water, SR3, split PN).

Init MMFFmulti with bUFF+bPNLayout, run a few run_uff_ocl steps (iParalel=3),
assert finite positions/forces and non-zero nonbond activity.

Run from tests/tMMFF/epair:
    python3 -u test_uff_pn_gpu_smoke.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')
SR_MODEL = 3
SRCUT = 4.0
SEPAIRS = 1.0
RDAMP = 0.0
ALPHA = 1.6
NSTEPS = 10
NSYS = 2


def main():
    assert os.path.exists(H2O_XYZ)
    from pyBall import MMFF_multi as mmff

    print(f'=== F.5 UFF+PN GPU smoke: H2O SR3 nSys={NSYS} nsteps={NSTEPS}')
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(os.path.join(HERE, 'Paolos_Data/EpairTypes.dat'))  # #54 fitted bundle for SR3
    mmff.setPnGpuMode(2)  # split
    mmff.setExclusion2(1)
    mmff.init(
        nSys_=NSYS, xyz_name=H2O_XYZ, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=True, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.getBuffs_UFF()
    mmff.setSubtractNonBond(0, 0)
    natoms = int(mmff.natoms)
    print(f'init: natoms={natoms} nSys={NSYS}')
    if natoms < 5:
        print(f'FAIL: expected PN dummies, natoms={natoms}'); return 1
    if mmff.gpu_srParams is None or mmff.gpu_excl is None:
        print('FAIL: gpu_srParams/gpu_excl not bound'); return 1
    n_sr = int((np.abs(mmff.gpu_srParams[0, :, :3]) > 0).any(axis=1).sum())
    n_ex = int((mmff.gpu_excl[0] >= 0).sum())
    print(f'srParams nonzero rows={n_sr}/{natoms}  excl entries={n_ex}')
    if n_sr == 0:
        print('FAIL: srParams all zero'); return 1
    if n_ex == 0:
        print('FAIL: excl empty'); return 1

    # iParalel=3 → run_uff_ocl (UFF GPU bonded + PN nonbond)
    for istep in range(NSTEPS):
        mmff.run(1, iParalel=3, dt=0.05, damping=0.1, Fconv=1e-4)
        fa = mmff.gpu_aforces
        apos = mmff.gpu_atoms
        Fmax = float(np.abs(fa[:, :, :3]).max())
        print(f'  step {istep:3d}: Fmax={Fmax:.6f} eV/A')
        if not np.isfinite(fa[:, :, :3]).all() or not np.isfinite(apos[:, :, :3]).all():
            print('FAIL: non-finite after UFF+PN GPU step'); return 1

    fa = mmff.gpu_aforces
    if float(np.abs(fa[:, :, :3]).max()) < 1e-12:
        print('FAIL: forces all zero — PN/nonbond path inactive'); return 1
    print('F5_UFF_PN_GPU_SMOKE PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
