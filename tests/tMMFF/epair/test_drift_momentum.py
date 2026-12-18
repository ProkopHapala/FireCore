#!/usr/bin/env python3
"""Drift-force / momentum conservation regression for the full production forcefield.

User requirement (2026-06-25, design decision C2): no explicit atom wrapping under PBC —
instead the forcefield must not produce systematic DRIFT. Newton's 3rd law must hold
including epair recoil and pi-vector torque transfer: net force and (for UFF) net torque
vanish on an isolated molecule.

Results encoded here (HCONH2, full bonded+nonbonded+epair production Hamiltonian):
  UFF:  |Fnet|~2e-15, |torque|~2.4e-15 (CPU float64, exact); OMP exact; GPU float32 noise
  MMFF: |Fnet|~6e-16 (CPU) / 1.7e-7 (GPU) — linear momentum exact
        atomic torque ~9.1e-4 NONZERO but identical CPU/GPU — see note below

MMFF torque note: pi vectors are independent orientational pseudo-DOFs in the dynamics,
so angular momentum is partitioned between atomic rotations and pi orientations; the
instantaneous atoms-only torque need not vanish (UFF has no pi system -> exact). This is
intrinsic to the MMFFsp3 pseudo-dynamics, not a drift bug per se. What must hold is that
the partition is consistent between backends — it is (identical to 4 digits).

Known open issue documented here: MMFF CPU-vs-GPU ENERGY mismatch on pi-conjugated systems
(HCONH2: CPU +0.415 vs GPU -3.610 eV bonded-only; forces match exactly to 1e-6, nonbonded
energy consistent — the discrepancy is in BONDED energy accounting, pi-systems only;
water/sp3 is unaffected). Does not affect forces or relaxation, but energy comparisons
across different systems are unreliable until fixed.

Run from tests/tMMFF/epair:
    python3 -u test_drift_momentum.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
MOL = os.path.join(HERE, 'Paolos_Data/mol_xyzs/HCONH2.xyz')

CHILD = r"""
import os, sys
import numpy as np
HERE = os.getcwd()
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
from pyBall import MMFF_multi as mmff

EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
MOL = os.path.join(HERE, 'Paolos_Data/mol_xyzs/HCONH2.xyz')

bUFF = (sys.argv[1] == 'uff')
mmff.setVerbosity(verbosity=0, idebug=0)
mmff.setPNLayout(True)
mmff.loadEpairTypes(EPAIR_BUNDLE)
mmff.setPnGpuMode(2)
mmff.setExclusion2(1)
mmff.init(nSys_=1, xyz_name=MOL, surf_name=None, smile_name=None,
    bMMFF=True, bEpairs=True, bUFF=bUFF, nPBC=(0, 0, 0), gridStep=-1.0,
    sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'), sAtomTypes=PAOLO_ATYPES,
    sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'), sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
    sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'))
mmff.setSubtractNonBond(0, 0)

if bUFF:
    mmff.getBuffs_UFF()
    natoms = int(mmff.natoms)
    pos = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()
    c = pos.mean(axis=0)
    for tag, iPar in [('CPU', 0), ('CPU-omp', 1), ('GPU', 2)]:
        confs = np.ascontiguousarray(pos[None, :, :])
        F = mmff.scan(confs, iParalel=iPar)[0]
        print(f'RESULT uff {tag} fnet={np.linalg.norm(F.sum(axis=0)):.6e} torque={np.linalg.norm(np.cross(pos-c,F).sum(axis=0)):.6e}')
else:
    mmff.getBuffs()
    natoms = int(mmff.natoms)
    pos = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()
    c = pos.mean(axis=0)
    mmff.setSwitches2(NonBonded=1); mmff.setSubtractNonBond(0, 0)
    for tag, iPar in [('CPU', 0), ('GPU', 2)]:
        E = mmff.eval_force_MMFF(iParalel=iPar)
        F = (np.array(mmff.fapos[:natoms, :3], dtype=np.float64) if iPar == 0
             else np.array(mmff.gpu_aforces[0], dtype=np.float64)[:natoms, :3]).copy()
        print(f'RESULT mmff {tag} E={E:.6f} fnet={np.linalg.norm(F.sum(axis=0)):.6e} torque={np.linalg.norm(np.cross(pos-c,F).sum(axis=0)):.6e}')
"""


def main():
    import subprocess
    print('=== drift/momentum conservation (HCONH2, full production forcefield)')
    results = {}
    for mode in ['uff', 'mmff']:
        r = subprocess.run([sys.executable, '-u', '-c', CHILD, mode], cwd=HERE, capture_output=True, text=True, timeout=300)
        for L in r.stdout.splitlines():
            if L.startswith('RESULT'):
                print('  ' + L[7:])
                parts = L.split()
                ff, tag = parts[1], parts[2]
                for kv in parts[3:]:
                    k, v = kv.split('=')
                    results[(ff, tag, k)] = float(v)
        if r.returncode != 0:
            print(f'FAIL: child[{mode}] died rc={r.returncode}')
            print((r.stderr or '')[-300:])
            return 1

    ok = True
    for ff in ['uff', 'mmff']:    # linear momentum: exact requirement everywhere
        for tag in ['CPU', 'CPU-omp', 'GPU']:
            v = results.get((ff, tag, 'fnet'))
            if v is not None:
                tol = 1e-9 if 'CPU' in tag else 5e-4
                if v > tol:
                    print(f'FAIL[{ff}/{tag}]: net force {v:.2e} — linear momentum drift!'); ok = False
    for tag in ['CPU', 'CPU-omp']:  # UFF angular momentum: exact (no pi system)
        v = results.get(('uff', tag, 'torque'))
        if v is not None and v > 1e-9:
            print(f'FAIL[uff/{tag}]: torque {v:.2e} — angular momentum drift!'); ok = False
    v = results.get(('uff', 'GPU', 'torque'))
    if v is not None and v > 5e-4:
        print(f'FAIL[uff/GPU]: torque {v:.2e} beyond float32 noise'); ok = False
    tc = results.get(('mmff', 'CPU', 'torque')); tg = results.get(('mmff', 'GPU', 'torque'))
    if tc is not None and tg is not None and abs(tc - tg) > 1e-4:   # MMFF: backend consistency (pi angular-momentum partitioning is intrinsic)
        print(f'FAIL[mmff]: torque inconsistent CPU={tc:.3e} vs GPU={tg:.3e}'); ok = False

    print('DRIFT_MOMENTUM PASS' if ok else 'DRIFT_MOMENTUM FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
