#!/usr/bin/env python3
"""UFF+PN multi-replica GPU scan parity and momentum invariant.

Four distinct HCOOH configurations are evaluated in one GPU replica batch and
then one-by-one on CPU. Per-replica force-piece offsets are correct only if
all batch lanes agree with the serial CPU reference. Total force per isolated
molecule must remain near zero.

Run from tests/tMMFF/epair:
    python3 -u test_uff_multireplica_scan_parity.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
HCOOH_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/HCOOH.xyz')
NSYS = 4
FORCE_ATOL = 2e-2   # eV/A — float32 GPU vs float64 CPU direct-force parity gate
MOM_TOL = 2e-4      # eV/A — total-force norm for one isolated molecule


def main():
    if not os.path.isfile(HCOOH_XYZ): raise FileNotFoundError(HCOOH_XYZ)
    from pyBall import MMFF_multi as mmff

    print(f'=== UFF+PN multi-replica scan parity: HCOOH nSys={NSYS}')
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
    natoms = int(mmff.natoms)
    if natoms != 10:
        print(f'FAIL: unexpected HCOOH PN natoms={natoms}'); return 1

    base = np.array(mmff.apos[:, :3], dtype=np.float64).copy()
    rng = np.random.default_rng(1234)
    confs = []
    for ic in range(NSYS):
        amp = 0.02 + 0.02*ic
        confs.append(base + amp*rng.normal(size=base.shape))
    confs = np.ascontiguousarray(np.array(confs, dtype=np.float64))

    Fgpu = mmff.scan(confs, iParalel=2)
    Fcpu = mmff.scan(confs, iParalel=0)
    dmax = float(np.abs(Fgpu - Fcpu).max())
    drel = dmax / max(float(np.abs(Fcpu).max()), 1e-12)
    print(f'force parity: max|Fgpu-Fcpu|={dmax:.3e} eV/A rel_to_max={drel:.3e}')
    print('per-conf max|diff|: ' + ' '.join(f'{float(np.abs(Fgpu[i]-Fcpu[i]).max()):.3e}' for i in range(NSYS)))
    if not np.isfinite(Fgpu).all() or not np.isfinite(Fcpu).all():
        print('FAIL: non-finite scan force'); return 1
    if dmax > FORCE_ATOL:
        print(f'FAIL: GPU replica-batch forces differ from CPU reference (tol {FORCE_ATOL:.1e})'); return 1

    mg = np.linalg.norm(Fgpu.sum(axis=1), axis=1)
    mc = np.linalg.norm(Fcpu.sum(axis=1), axis=1)
    print('momentum |sum F| GPU: ' + ' '.join(f'{x:.3e}' for x in mg))
    print('momentum |sum F| CPU: ' + ' '.join(f'{x:.3e}' for x in mc))
    if float(mc.max()) > MOM_TOL:
        print(f'FAIL: CPU total force violates momentum invariant (max {mc.max():.3e})'); return 1
    if float(mg.max()) > MOM_TOL:
        print(f'FAIL: GPU total force violates momentum invariant (max {mg.max():.3e})'); return 1

    print('UFF_MULTIREPLICA_SCAN_PARITY PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
