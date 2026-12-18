#!/usr/bin/env python3
"""Regression: CPU UFF+PN production path under PBC must match the explicit-image oracle.

Before the fix the CPU periodic dispatch selected legacy LJ before checking sr_model,
and the forcefield objects never received nPBC — so periodic CPU evaluation silently
evaluated the wrong potential. This test scans one H2O configuration in an 8A cell
with nPBC=(1,0,0), bonded terms disabled, and compares:
  - CPU serial (iParalel=0) vs oracle   [UFF::run dispatch + nPBC propagation]
  - CPU OpenMP (iParalel=1) vs serial   [run_omp reduction/dispatch consistency]
  - GPU        (iParalel=2) vs oracle   [production GPU packing under PBC]

Run from tests/tMMFF/epair:
    python3 -u test_uff_cpu_pbc_oracle.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')
nPBC = (1, 0, 0)
F_TOL_SERIAL = 5e-3   # eV/A — float64 CPU vs float64 oracle should be tight; margin for param mismatch detection
F_TOL_GPU = 5e-3      # eV/A — float32 GPU vs float64 oracle
E_TOL = 2e-4


def main():
    from pyBall import MMFF_multi as mmff
    from test_pbc_oracle import oracle_pbc

    lines = open(H2O_XYZ).read().splitlines()
    outdir = os.path.join(HERE, 'out_a12'); os.makedirs(outdir, exist_ok=True)
    xyz = os.path.join(outdir, 'H2O_pbc_cell.xyz')
    n = int(lines[0].split()[0])
    with open(xyz, 'w') as f:
        f.write(f'{n}\n'); f.write('lvs 8 0 0  0 8 0  0 0 8\n')
        for L in lines[2:2+n]: f.write(L + '\n')

    print(f'=== UFF+PN CPU PBC oracle regression: {xyz} nPBC={nPBC}')
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.init(
        nSys_=1, xyz_name=xyz, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=True, nPBC=nPBC, gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.setSubtractNonBond(0, 0)
    mmff.getBuffs_UFF()
    # nonbonded-only forces: disable bonded terms (0=unchanged, negative=disable)
    mmff.setSwitchesUFF(DoBond=-1, DoAngle=-1, DoDihedral=-1, DoInversion=-1)

    natoms = int(mmff.natoms)
    excl = np.array(mmff.gpu_excl[0], dtype=np.int32)[:natoms].copy()
    pos = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()
    req = np.array(mmff.REQs[:natoms], dtype=np.float64).reshape(-1, 4).copy()
    srp = np.array(mmff.gpu_srParams[0], dtype=np.float64)[:natoms].copy()
    dum_rows = np.where(np.any(np.abs(srp[:, :2]) > 0, axis=1))[0]
    idum0 = int(dum_rows[0]) if len(dum_rows) else natoms
    print(f'  natoms={natoms} idum0={idum0} ndum={natoms-idum0}')

    L = 8.0
    lvec = np.array([[L, 0, 0], [0, L, 0], [0, 0, L]], dtype=np.float64)
    excl_or = {ia: set(int(v) for v in excl[ia] if v >= 0) for ia in range(natoms)}
    SRcut, sEpairs, alpha, Rdamp = 4.0, 1.0, 1.6, 0.0
    Eo, _, _, Fo, _ = oracle_pbc(pos, req, srp, excl_or, lvec, nPBC, idum0, SRcut, sEpairs, alpha, Rdamp, sr_model=3)

    confs = np.ascontiguousarray(pos[None, :, :].copy())
    Fcpu0 = mmff.scan(confs, iParalel=0)[0]
    Fcpu1 = mmff.scan(confs, iParalel=1)[0]
    Fgpu  = mmff.scan(confs, iParalel=2)[0]

    d0 = float(np.abs(Fcpu0 - Fo).max())
    d1 = float(np.abs(Fcpu1 - Fcpu0).max())
    d2 = float(np.abs(Fgpu - Fo).max())
    print(f'  CPU serial vs oracle: max|dF|={d0:.3e} eV/A')
    print(f'  CPU omp vs serial:    max|dF|={d1:.3e} eV/A')
    print(f'  GPU vs oracle:        max|dF|={d2:.3e} eV/A')
    print(f'  oracle E={Eo:.8e}')

    ok = True
    if not np.isfinite(Fcpu0).all() or not np.isfinite(Fcpu1).all() or not np.isfinite(Fgpu).all():
        print('FAIL: nonfinite forces'); ok = False
    if d0 > F_TOL_SERIAL:
        print(f'FAIL: CPU serial PBC force deviates from oracle (tol {F_TOL_SERIAL:.1e}) — periodic PN dispatch/nPBC broken?'); ok = False
    if d1 > 1e-6:
        print(f'FAIL: OMP and serial CPU forces differ — run_omp reduction/dispatch inconsistent'); ok = False
    if d2 > F_TOL_GPU:
        print(f'FAIL: GPU PBC force deviates from oracle (tol {F_TOL_GPU:.1e})'); ok = False

    # momentum conservation per isolated-image pair network: total force must vanish
    mom = float(np.linalg.norm(Fcpu0.sum(axis=0)))
    print(f'  CPU total force norm: {mom:.3e}')
    if mom > 1e-4:
        print('FAIL: total force does not vanish under PBC'); ok = False

    if not ok:
        return 1
    print('UFF_CPU_PBC_ORACLE PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
