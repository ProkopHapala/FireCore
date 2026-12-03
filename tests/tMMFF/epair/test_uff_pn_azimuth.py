#!/usr/bin/env python3
"""F.5 / #42 — UFF+PN Ksp→azimuth dihedrals/inversions smoke.

- H2O (npi=0 host): expect ndihedrals==0 (no azimuth), FIRE finite
- CH2O (C_2 + O4 npi>0): expect ndihedrals>0 involving epairs, ninversions>0 on C, FIRE finite

Run from tests/tMMFF/epair:
    python3 -u test_uff_pn_azimuth.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
MOL = os.path.join(HERE, 'Paolos_Data/mol_xyzs')


def _init(xyz):
    from pyBall import MMFF as mmff
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.init(
        xyz_name=os.path.join(MOL, xyz), bMMFF=True, bUFF=True, bEpairs=True, bPNLayout=True,
        nPBC=(0, 0, 0), gridStep=-1.0, sr_model=0, SRcut=4.0, sEpairs=1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.init_buffers(bUFF=True)
    mmff.getBuffs_UFF()
    return mmff


def check_mol(xyz, expect_dih, expect_inv_min=0):
    print(f'\n=== UFF+PN azimuth: {xyz}')
    mmff = _init(xyz)
    natoms = int(mmff.natoms)
    ndih = int(mmff.ndihedrals)
    ninv = int(mmff.ninversions)
    pn = mmff.getPNTopology(natoms)
    idum0 = int(pn['idum0']); ndum = int(pn['ndum'])
    print(f'  natoms={natoms} idum0={idum0} ndum={ndum} ndihedrals={ndih} ninversions={ninv}')
    if ndum < 1:
        print('FAIL: expected PN dummies'); return 1
    if expect_dih and ndih <= 0:
        print(f'FAIL: expected azimuth dihedrals for {xyz}, got {ndih}'); return 1
    if (not expect_dih) and ndih != 0:
        print(f'FAIL: water-like {xyz} should have 0 azimuth dihedrals, got {ndih}'); return 1
    if ninv < expect_inv_min:
        print(f'FAIL: expected >= {expect_inv_min} inversions, got {ninv}'); return 1
    if ndih > 0:
        dihAtoms = np.array(mmff.dihAtoms, dtype=np.int32).reshape(-1, 4)
        dihParams = np.array(mmff.dihParams, dtype=np.float64).reshape(-1, 3)
        if not np.isfinite(dihParams).all():
            print('FAIL: non-finite dihParams'); return 1
        n_epair_endpoint = 0
        for id_ in range(ndih):
            a = dihAtoms[id_]
            if (a[0] >= idum0) or (a[3] >= idum0):
                n_epair_endpoint += 1
            k, d, n = dihParams[id_]
            print(f'  dih[{id_}] atoms{tuple(a.tolist())} k={k:.4f} d={int(d)} n={int(n)}')
            if int(n) != 2 or int(d) != -1:
                print(f'FAIL: expected planar n=2 d=-1, got n={n} d={d}'); return 1
            if not (k > 0):
                print(f'FAIL: non-positive dihedral k={k}'); return 1
        if n_epair_endpoint == 0:
            print('FAIL: no dihedral involves an epair atom'); return 1
        print(f'  epair-touching dihedrals: {n_epair_endpoint}/{ndih}')
    if ninv > 0:
        invParams = np.array(mmff.invParams, dtype=np.float64).reshape(-1, 4)
        if not np.isfinite(invParams).all():
            print('FAIL: non-finite invParams'); return 1
    mmff.run_FIRE(nstepMax=40, dt=0.05, Fconv=1e-3)
    apos = np.array(mmff.DOFs, dtype=np.float64)
    fapos = np.array(mmff.fDOFs, dtype=np.float64)
    if not np.isfinite(apos).all() or not np.isfinite(fapos).all():
        print('FAIL: non-finite after FIRE'); return 1
    print(f'  FIRE ok Fmax={float(np.abs(fapos).max()):.4f}')
    print(f'  PASS {xyz}')
    return 0


def main():
    rc = 0
    rc |= check_mol('H2O.xyz', expect_dih=False, expect_inv_min=0)
    rc |= check_mol('CH2O.xyz', expect_dih=True, expect_inv_min=3)   # C_2 planar → 3 permuted inversions
    rc |= check_mol('HCOOH.xyz', expect_dih=True, expect_inv_min=3)
    if rc == 0:
        print('\nF5_UFF_PN_AZIMUTH PASS')
    return rc


if __name__ == '__main__':
    sys.exit(main())
