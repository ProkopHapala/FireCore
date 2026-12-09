#!/usr/bin/env python3
"""UFF+PN bond-order inference regression.

The production graph contains epair/sigma-hole dummies, but UFF bond-order
perception must run on the real-atom graph. HCOOH keeps a true carbonyl double
bond, while formamide must get amide resonance orders (C=O 1.5, C-N 1.41),
not the invalid 1+min(npi)=2 promotion of conjugated single bonds.

Run from tests/tMMFF/epair:
    python3 -u test_uff_bond_orders.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
MOL_HCOOH  = os.path.join(HERE, 'Paolos_Data/mol_xyzs/HCOOH.xyz')
MOL_HCONH2 = os.path.join(HERE, 'Paolos_Data/mol_xyzs/HCONH2.xyz')
MOL_C5H5N  = os.path.join(HERE, 'Paolos_Data/mol_xyzs/C5H5N.xyz')
MOL_C5H5N  = os.path.join(HERE, 'Paolos_Data/mol_xyzs/C5H5N.xyz')


def read_labels(path):
    with open(path) as f:
        n = int(f.readline().strip()); f.readline()
        return [f.readline().split()[0] for _ in range(n)]


def key(a, b):
    return tuple(sorted((a, b)))


def check_molecule(mmff, path, expected):
    print(f'--- bond-order check {os.path.basename(path)}')
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.init(
        xyz_name=path, bMMFF=True, bUFF=True, bEpairs=True, bPNLayout=True,
        nPBC=(0, 0, 0), gridStep=-1.0, sr_model=0, SRcut=4.0, sEpairs=1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.init_buffers(bUFF=True)
    mmff.getBuffs_UFF()
    labels = read_labels(path); nreal = len(labels)
    bonAtoms  = np.asarray(mmff.bonAtoms, dtype=np.int32).reshape(-1, 2)
    bonOrders = np.asarray(mmff.bonOrders, dtype=np.float64)
    print(f'natoms={mmff.natoms} input_real={nreal} nbonds={mmff.nbonds}')
    natoms = int(mmff.natoms)
    pn = mmff.getPNTopology(natoms)
    atom2orig = np.asarray(pn['atom2orig'], dtype=np.int32)
    got = {}
    for ib, (i, j) in enumerate(bonAtoms):
        io, jo = int(atom2orig[i]), int(atom2orig[j])
        if 0 <= io < nreal and 0 <= jo < nreal:
            k = key(labels[io], labels[jo]); bo = float(bonOrders[ib])
            print(f'  real bond[{ib}] exported({i},{j}) original({io},{jo}) {labels[io]}-{labels[jo]} order={bo:.6f}')
            if not np.isfinite(bo) or bo <= 0.0:
                print(f'FAIL: invalid order for bond {k}'); return 1
            got.setdefault(k, []).append(bo)
    for k, bo_exp in expected.items():
        if k not in got:
            print(f'FAIL: missing expected real bond {k}'); return 1
        err = max(abs(x - bo_exp) for x in got[k])
        print(f'  check {k}: expected={bo_exp:.6f} maxerr={err:.3e}')
        if err > 1e-8:
            print(f'FAIL: bond-order mismatch {k}'); return 1
    return 0


def main():
    from pyBall import MMFF as mmff
    print('=== UFF+PN real-graph bond-order inference')
    rc = check_molecule(mmff, MOL_HCOOH, {
        key('O4',  'C_2'): 2.0,
        key('C_2', 'H_'):  1.0,
        key('C_2', 'O2'):  1.0,
        key('O2',  'H8'):  1.0,
    })
    if rc: return rc
    rc = check_molecule(mmff, MOL_HCONH2, {
        key('O3',  'C_2'): 1.5,
        key('C_2', 'N7'):  1.41,
        key('C_2', 'H_'):  1.0,
        key('N7',  'H6'):  1.0,
    })
    if rc: return rc
    rc = check_molecule(mmff, MOL_C5H5N, {
        key('N3',  'C_R'): 1.5,
        key('C_R', 'C_R'): 1.5,
        key('C_R', 'H_'):  1.0,
    })
    if rc: return rc
    print('UFF_BOND_ORDERS PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
