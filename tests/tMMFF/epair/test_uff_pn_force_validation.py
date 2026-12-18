#!/usr/bin/env python3
"""Force validation matrix for the PN potential (review item D).

1. FD energy-consistency of the oracle (float64, isolated AND periodic):
   analytic forces must match -dE/dx by central difference for every atom
   (real atoms AND epair dummies). Since production CPU forces match the oracle
   to 1e-10 (test_uff_cpu_pbc_oracle), oracle FD consistency transfers to production.

2. Physical invariants on PRODUCTION forces (exact for an isolated system):
   net force ~ 0, net torque ~ 0, translation invariance, rotation equivariance.
   Run in a subprocess because the library cannot re-init in one process.

3. PBC lattice-shift sensitivity — informational: production does NOT wrap positions
   into the home cell, so the finite image sum is not invariant when an atom is
   shifted by exactly one lattice vector (its image set changes). Finite-image
   artifact family (review item C), not a force bug.

Run from tests/tMMFF/epair:
    python3 -u test_uff_pn_force_validation.py
"""
import os, sys
import subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')


def setup(mmff, xyz, nPBC=(1, 0, 0)):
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
    mmff.setSwitchesUFF(DoBond=-1, DoAngle=-1, DoDihedral=-1, DoInversion=-1)   # nonbonded PN only


CHILD = r"""
import os, sys
import numpy as np
HERE = os.getcwd()
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
from test_uff_pn_force_validation import setup
from pyBall import MMFF_multi as mmff

mode = sys.argv[1] if len(sys.argv) > 1 else 'iso'
xyz = os.path.join(HERE, 'out_a12', 'H2O_fd_cell.xyz')
setup(mmff, xyz, nPBC=(0, 0, 0) if mode == 'iso' else (1, 0, 0))
natoms = int(mmff.natoms)
pos = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()

def prod_forces(p, iPar):
    confs = np.ascontiguousarray(p[None, :, :].astype(np.float64))
    return mmff.scan(confs, iParalel=iPar)[0]

for tag, iPar in [('CPU', 0), ('GPU', 2)]:
    F = prod_forces(pos, iPar)
    if mode == 'iso':
        Fnet = F.sum(axis=0)
        tau = np.cross(pos - pos.mean(axis=0), F).sum(axis=0)
        print(f'RESULT {tag} fnet={np.linalg.norm(Fnet):.6e} torque={np.linalg.norm(tau):.6e}')
        Ft = prod_forces(pos + np.array([0.37, -0.21, 0.11]), iPar)
        print(f'RESULT {tag} translation={float(np.abs(Ft - F).max()):.6e}')
        c = pos.mean(axis=0); th = 0.5
        Rz = np.array([[np.cos(th), -np.sin(th), 0], [np.sin(th), np.cos(th), 0], [0, 0, 1.0]])
        Fr = prod_forces((pos - c) @ Rz.T + c, iPar)
        print(f'RESULT {tag} rotation={float(np.abs(Fr - F @ Rz.T).max()):.6e}')
    else:
        posl = pos.copy(); posl[0, 0] += 8.0
        Fl = prod_forces(posl, iPar)
        print(f'RESULT {tag} lattice_shift={float(np.abs(Fl - F).max()):.6e}')
"""


def write_cell():
    lines = open(H2O_XYZ).read().splitlines()
    outdir = os.path.join(HERE, 'out_a12'); os.makedirs(outdir, exist_ok=True)
    xyz = os.path.join(outdir, 'H2O_fd_cell.xyz')
    n = int(lines[0].split()[0])
    with open(xyz, 'w') as f:
        f.write(f'{n}\n'); f.write('lvs 8 0 0  0 8 0  0 0 8\n')
        for L in lines[2:2+n]: f.write(L + '\n')
    return xyz


def main():
    import re
    from pyBall import MMFF_multi as mmff
    from test_pbc_oracle import oracle_pbc

    xyz = write_cell()
    print('=== PN force validation matrix (H2O+epairs, nonbonded only)')

    # ---- oracle data via one production init (also serves FD reference geometry) ----
    setup(mmff, xyz, nPBC=(1, 0, 0))
    natoms = int(mmff.natoms)
    excl = np.array(mmff.gpu_excl[0], dtype=np.int32)[:natoms].copy()
    pos = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()
    req = np.array(mmff.REQs[:natoms], dtype=np.float64).reshape(-1, 4).copy()
    srp = np.array(mmff.gpu_srParams[0], dtype=np.float64)[:natoms].copy()
    dum_rows = np.where(np.any(np.abs(srp[:, :2]) > 0, axis=1))[0]
    idum0 = int(dum_rows[0]) if len(dum_rows) else natoms
    excl_or = {ia: set(int(v) for v in excl[ia] if v >= 0) for ia in range(natoms)}
    lvec = np.array([[8.0, 0, 0], [0, 8.0, 0], [0, 0, 8.0]], dtype=np.float64)
    SRcut, sEpairs, alpha, Rdamp = 4.0, 1.0, 1.6, 0.0

    ok = True

    # ---------- 1. FD energy-consistency of oracle (isolated + PBC) ----------
    h = 1e-6
    for tag, pbc in [('isolated', (0, 0, 0)), ('PBC(1,0,0)', (1, 0, 0))]:
        E0, _, _, F0, _ = oracle_pbc(pos, req, srp, excl_or, lvec, pbc, idum0, SRcut, sEpairs, alpha, Rdamp, sr_model=3)
        maxerr = 0.0; worst = None
        for ia in range(natoms):
            for c in range(3):
                dp = np.zeros_like(pos); dp[ia, c] = h
                Ep = oracle_pbc(pos + dp, req, srp, excl_or, lvec, pbc, idum0, SRcut, sEpairs, alpha, Rdamp, sr_model=3)[0]
                Em = oracle_pbc(pos - dp, req, srp, excl_or, lvec, pbc, idum0, SRcut, sEpairs, alpha, Rdamp, sr_model=3)[0]
                ffd = -(Ep - Em) / (2 * h)
                err = abs(ffd - F0[ia, c])
                if err > maxerr: maxerr, worst = err, (ia, c)
        print(f'  FD[{tag}]: max|F_analytic - F_fd| = {maxerr:.3e}  (worst atom{worst[0]} c{worst[1]})')
        if maxerr > 1e-4:
            print(f'FAIL: oracle force-energy FD inconsistency [{tag}]'); ok = False

    # ---------- 2/3. production invariants in subprocesses ----------
    results = {}
    for mode in ['iso', 'pbc']:
        r = subprocess.run([sys.executable, '-u', '-c', CHILD, mode], cwd=HERE, capture_output=True, text=True, timeout=300)
        for L in r.stdout.splitlines():
            if L.startswith('RESULT'):
                print('  ' + L[7:])
                parts = L.split()
                tag = parts[1]
                for kv in parts[2:]:
                    k, v = kv.split('=')
                    results[(tag, k)] = float(v)
        if r.returncode != 0:
            print(f'FAIL: child[{mode}] died rc={r.returncode}'); ok = False

    for tag, tol in [('CPU', 1e-8), ('GPU', 2e-4)]:
        if (tag, 'fnet') in results and results[(tag, 'fnet')] > tol:
            print(f'FAIL[{tag}]: net force {results[(tag,"fnet")]:.2e} — translation conservation broken'); ok = False
        if (tag, 'torque') in results and results[(tag, 'torque')] > max(tol, 1e-6):
            print(f'FAIL[{tag}]: net torque {results[(tag,"torque")]:.2e} — rotation conservation broken (isolated system!)'); ok = False
        for key, label in [('translation', 'translation invariance'), ('rotation', 'rotation equivariance')]:
            if (tag, key) in results and results[(tag, key)] > (1e-9 if tag == 'CPU' else 2e-4):
                print(f'FAIL[{tag}]: {label} broken max|dF|={results[(tag,key)]:.3e}'); ok = False

    print('UFF_PN_FORCE_VALIDATION PASS' if ok else 'UFF_PN_FORCE_VALIDATION FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
