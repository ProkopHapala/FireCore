#!/usr/bin/env python3
"""F.5 starter — UFF+PN construction smoke (typed water).

Init C++ MolWorld with bUFF+bPNLayout+bEpairs, Paolo AtomTypes, verify:
  - ndum=4 (2 lone pairs + 2 sigma holes)
  - host–dummy bonds at Lepair=1.2
  - finite UFF energy after a few CPU optimizer steps
GPU PN under UFF is covered separately by `test_uff_pn_gpu_smoke.py` (#41) — this file is CPU-only.

Run from tests/tMMFF/epair:
    python3 -u test_uff_pn_build.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')
LEPAIR = 1.2


def main():
    assert os.path.exists(H2O_XYZ)
    from pyBall import MMFF as mmff

    print('=== F.5 UFF+PN build smoke: H2O.xyz')
    mmff.setVerbosity(verbosity=0, idebug=0)
    # sr_model=0: construction+bonded only (GPU PN+UFF not wired yet)
    mmff.init(
        xyz_name=H2O_XYZ, bMMFF=True, bUFF=True, bEpairs=True, bPNLayout=True,
        nPBC=(0, 0, 0), gridStep=-1.0, sr_model=0, SRcut=4.0, sEpairs=1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.init_buffers(bUFF=True)
    mmff.getBuffs_UFF()
    natoms = int(mmff.natoms)
    nbonds = int(mmff.nbonds)
    nangles = int(mmff.nangles)
    pn = mmff.getPNTopology(natoms)
    idum0 = int(pn['idum0']); ndum = int(pn['ndum'])
    print(f'natoms={natoms} nbonds={nbonds} nangles={nangles} idum0={idum0} ndum={ndum}')
    if ndum != 4:
        print(f'FAIL: expected ndum=4 for water PN, got {ndum}'); return 1
    if idum0 != natoms - ndum:
        print(f'FAIL: idum0={idum0} != natoms-ndum={natoms-ndum}'); return 1

    apos = np.array(mmff.DOFs, dtype=np.float64)
    bonAtoms = np.array(mmff.bonAtoms, dtype=np.int32).reshape(-1, 2)
    bonParams = np.array(mmff.bonParams, dtype=np.float64).reshape(-1, 2)
    n_epair_bonds = 0
    for ib in range(nbonds):
        i, j = int(bonAtoms[ib, 0]), int(bonAtoms[ib, 1])
        if (i >= idum0) != (j >= idum0):  # exactly one dummy
            n_epair_bonds += 1
            k, l0 = float(bonParams[ib, 0]), float(bonParams[ib, 1])  # toUFF: Vec2d{B.k, B.l0}
            r = float(np.linalg.norm(apos[i] - apos[j]))
            print(f'  epair bond {ib}: atoms({i},{j}) l0={l0:.4f} k={k:.4f} |r|={r:.4f}')
            if abs(l0 - LEPAIR) > 1e-6:
                print(f'FAIL: epair l0={l0} != {LEPAIR}'); return 1
    if n_epair_bonds != 4:
        print(f'FAIL: expected 4 epair bonds, got {n_epair_bonds}'); return 1
    if nangles < 6:
        print(f'FAIL: expected angles including epair legs, nangles={nangles}'); return 1
    bonParams_all = np.array(mmff.bonParams, dtype=np.float64).reshape(-1, 2)
    angParams = np.array(mmff.angParams, dtype=np.float64).reshape(-1, 5)
    if not np.isfinite(bonParams_all).all():
        print('FAIL: non-finite bonParams after UFF+PN construct'); return 1
    if not np.isfinite(angParams).all():
        print(f'FAIL: non-finite angParams after UFF+PN construct:\n{angParams}'); return 1

    # UFF MD run(dt=-1,damping=-1) is pre-existing-unstable (cdamp=2); use FIRE like other UFF paths.
    outE = np.full(40, np.nan); outF = np.full(40, np.nan)
    nfire = mmff.run_FIRE(nstepMax=40, dt=0.05, Fconv=1e-3, outE=outE, outF=outF)
    fapos = np.array(mmff.fDOFs, dtype=np.float64)
    apos2 = np.array(mmff.DOFs, dtype=np.float64)
    print(f'FIRE trace: n={nfire} E0={outE[0]:.8f} Eend={outE[nfire-1]:.8f} F0={outF[0]:.8f} Fend={outF[nfire-1]:.8f}')
    if not np.isfinite(outE[:nfire]).all() or not np.isfinite(outF[:nfire]).all():
        print('FAIL: non-finite FIRE energy/force trace'); return 1
    if not np.isfinite(apos2).all() or not np.isfinite(fapos).all():
        print('FAIL: non-finite positions/forces after UFF FIRE'); return 1
    hosts = np.asarray(pn['epairHost'], dtype=np.int32)
    for idum in range(ndum):
        ia = idum0 + idum
        r = float(np.linalg.norm(apos2[ia] - apos2[int(hosts[idum])]))
        print(f'  after FIRE: dummy {ia} host {hosts[idum]} |r|={r:.4f}')
        if abs(r - LEPAIR) > 0.35:
            print(f'FAIL: dummy–host distance drifted too far ({r})'); return 1
    print('F5_UFF_PN_BUILD PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
