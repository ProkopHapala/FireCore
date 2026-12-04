#!/usr/bin/env python3
"""Distinct-pose multi-replica regression (C++ MMFFmulti PN, bUFF=False).

For UFF first-call residency see `test_uff_first_call_distinct_poses.py`.
Clones used to wipe independent poses when re-packing every run(). Gate:
  - nSys>=3 replicas start identical after init
  - apply distinct Cartesian shifts per replica on host gpu_atoms, upload(bParams=False)
  - one GPU step; forces/energies must differ across replicas (not all equal to replica 0)
  - finite positions/forces

Run from tests/tMMFF/epair:
    python3 -u test_multi_replica_distinct_poses.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')
NSYS = 4
SHIFT = 0.08  # Angstrom per replica index along x (real atoms)


def main():
    assert os.path.exists(H2O_XYZ), H2O_XYZ
    from pyBall import MMFF_multi as mmff

    print(f'=== multi-replica distinct poses: H2O PN nSys={NSYS}')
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
    mmff.setSubtractNonBond(0, 0)
    mmff.getBuffs()
    natoms = int(mmff.natoms); nvecs = int(mmff.nvecs)
    print(f'init: natoms={natoms} nvecs={nvecs} nSys={NSYS}')
    if natoms < 5:
        print(f'FAIL: expected PN dummies, natoms={natoms}'); return 1

    a0 = np.array(mmff.gpu_atoms, dtype=np.float64).copy()
    # After init all replicas should be clones
    for iS in range(1, NSYS):
        d = np.max(np.abs(a0[iS] - a0[0]))
        if d > 1e-6:
            print(f'WARN: init replicas already differ iS={iS} max|Δ|={d:.3e}')

    # Distinct poses: shift real-ish atoms (first 3 for water) along x by iS*SHIFT
    n_shift = min(3, natoms)
    for iS in range(NSYS):
        mmff.gpu_atoms[iS, :n_shift, 0] = a0[iS, :n_shift, 0] + iS * SHIFT
    mmff.upload(bParams=False, bForces=False, bVel=False, blvec=False)

    mmff.run(1, iParalel=2, Fconv=1e-12)
    mmff.download(bForces=True, bVel=False)
    fa = np.array(mmff.gpu_aforces, dtype=np.float64)
    ap = np.array(mmff.gpu_atoms, dtype=np.float64)

    if not np.isfinite(fa[..., :3]).all():
        print('FAIL: non-finite forces'); return 1
    if not np.isfinite(ap[..., :3]).all():
        print('FAIL: non-finite positions'); return 1

    # Positions still distinct
    for iS in range(1, NSYS):
        dx = float(np.mean(ap[iS, :n_shift, 0] - ap[0, :n_shift, 0]))
        print(f'  replica {iS}: mean Δx(real)={dx:.5f} (expect ~{iS*SHIFT:.5f})')
        if abs(dx - iS * SHIFT) > 0.5 * SHIFT:
            print('FAIL: poses collapsed toward replica 0 after run (re-pack wipe?)'); return 1

    # Forces must not be identical across replicas (geometry differ → forces differ)
    Fnorm = np.linalg.norm(fa[:, :natoms, :3].reshape(NSYS, -1), axis=1)
    print(f'  |F|_atomblock per replica: {Fnorm}')
    spreads = [float(np.max(np.abs(fa[iS, :natoms, :3] - fa[0, :natoms, :3]))) for iS in range(1, NSYS)]
    print(f'  max|F_i-F_0| per replica: {spreads}')
    if max(spreads) < 1e-8:
        print('FAIL: all replica forces identical despite distinct poses'); return 1
    if float(np.abs(fa[..., :3]).max()) < 1e-12:
        print('FAIL: forces all zero'); return 1

    print('MULTI_REPLICA_DISTINCT_POSES PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
