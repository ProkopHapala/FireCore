#!/usr/bin/env python3
"""UFF first-call replica independence (review 2026-12-04 round 2).

Upload four distinct poses BEFORE the first public GPU run(). The first call
must NOT re-pack from W.ffu (that wiped offsets to zero). Explicit upload()
establishes bUFF_gpu_coords_resident.

Run from tests/tMMFF/epair:
    python3 -u test_uff_first_call_distinct_poses.py [--per-replica]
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
SHIFT = 0.08


def main():
    if sys.argv[1:] not in ([], ['--per-replica']):
        raise ValueError('expected no arguments or --per-replica')
    per_replica = bool(sys.argv[1:])
    assert os.path.exists(H2O_XYZ)
    from pyBall import MMFF_multi as mmff

    print(f'=== UFF first-call distinct poses nSys={NSYS}')
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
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
    mmff.setSubtractNonBond(0, 0)
    mmff.getBuffs_UFF()
    natoms = int(mmff.natoms)
    print(f'init: natoms={natoms}')
    if natoms < 5:
        print('FAIL: expected PN dummies'); return 1

    a0 = np.array(mmff.gpu_atoms, dtype=np.float64).copy()
    n_shift = min(3, natoms)
    for iS in range(NSYS):
        mmff.gpu_atoms[iS, :n_shift, 0] = a0[iS, :n_shift, 0] + iS * SHIFT
    # Explicit upload must establish residency BEFORE first run
    if per_replica:
        for iS in range(1, NSYS):
            mmff.upload_sys(iS, bParams=True, bForces=False, bVel=False, blvec=True)
    else:
        mmff.upload(bParams=False, bForces=False, bVel=False, blvec=False)

    # FIRST public GPU call — this used to wipe all offsets to 0
    mmff.run(1, iParalel=3, dt=0.05, damping=0.1, Fconv=1e-4)
    mmff.download(bForces=True, bVel=False)
    ap = np.array(mmff.gpu_atoms, dtype=np.float64)
    if not np.isfinite(ap).all() or not np.isfinite(mmff.gpu_aforces).all():
        print('FAIL: nonfinite first-step positions or forces'); return 1
    if per_replica:
        mmff.gpu_atoms[1:] = np.nan
        for iS in range(1, NSYS):
            mmff.download_sys(iS, bForces=True, bVel=False)
        np.testing.assert_array_equal(mmff.gpu_atoms, ap)

    for iS in range(1, NSYS):
        dx = float(np.mean(ap[iS, :n_shift, 0] - ap[0, :n_shift, 0]))
        expect = iS * SHIFT
        print(f'  after FIRST run: replica {iS} mean Δx={dx:.5f} (expect ~{expect:.5f})')
        # Allow small MD drift but not collapse to zero
        if abs(dx) < 0.5 * SHIFT:
            print('FAIL: first UFF GPU call wiped distinct poses (re-pack from W.ffu)'); return 1
        if abs(dx - expect) > 0.5 * SHIFT:
            print(f'FAIL: pose drift too large |Δx-expect|={abs(dx-expect):.5f}'); return 1

    # Second call still preserves independence
    mmff.run(1, iParalel=3, dt=0.05, damping=0.1, Fconv=1e-4)
    mmff.download(bForces=True, bVel=False)
    ap2 = np.array(mmff.gpu_atoms, dtype=np.float64)
    if not np.isfinite(ap2).all() or not np.isfinite(mmff.gpu_aforces).all():
        print('FAIL: nonfinite second-step positions or forces'); return 1
    for iS in range(1, NSYS):
        dx = float(np.mean(ap2[iS, :n_shift, 0] - ap2[0, :n_shift, 0]))
        print(f'  after SECOND run: replica {iS} mean Δx={dx:.5f}')
        if abs(dx) < 0.5 * SHIFT:
            print('FAIL: poses collapsed on second call'); return 1

    print('UFF_FIRST_CALL_DISTINCT_POSES PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
