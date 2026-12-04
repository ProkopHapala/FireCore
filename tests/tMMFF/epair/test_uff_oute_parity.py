#!/usr/bin/env python3
"""UFF GPU outE channel correctness (review 2026-12-04 round 2).

Bond writes half-share at each directed endpoint; host sums fapos.w with NO extra 0.5.
Gate vs frozen CPU UFF bonded energy (+ PN when active) and a finite-difference force check.

Run from tests/tMMFF/epair:
    python3 -u test_uff_oute_parity.py [typed_fixture.xyz]
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')
E_ABS_TOL = 5e-5   # eV — float32 accumulate vs CPU double
E_REL_TOL = 1e-5
FD_EPS = 1e-4
FD_ABS_TOL = 0.02  # eV/A — central FD of float32 energy
FD_REL_TOL = 0.01


def _init_uff(xyz, nSys=1):
    from pyBall import MMFF_multi as mmff
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.init(
        nSys_=nSys, xyz_name=xyz, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=True, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.setSubtractNonBond(0, 0)
    mmff.getBuffs_UFF()
    return mmff


def _gpu_E(mmff):
    outE = np.full(1, np.nan, dtype=np.float64)
    mmff.run(1, iParalel=2, outE=outE)  # eval_UFF_ocl → sum fapos.w
    return float(outE[0])


def _cpu_E(mmff):
    """One CPU MD step with tiny dt. Fconv must be tiny so UFF::run writes outE before break."""
    outE = np.full(1, np.nan, dtype=np.float64)
    mmff.run(1, iParalel=0, dt=1e-30, damping=1.0, Fconv=1e-30, outE=outE)
    E = float(outE[0])
    if hasattr(mmff, 'Es') and mmff.Es is not None:
        print(f'  CPU outE={E:.6f} Es[0]={float(mmff.Es[0]):.6f}')
    return E


def _check_fixture(xyz):
    print(f'\n--- {os.path.basename(xyz)}')
    mmff = _init_uff(xyz, nSys=1)
    natoms = int(mmff.natoms)
    print(f'natoms={natoms}')
    # Stretch first real atom so energy/forces nonzero and FD sensitive
    mmff.gpu_atoms[0, 0, 0] += 0.05
    mmff.upload(bParams=False, bForces=False, bVel=False, blvec=False)

    E_gpu = _gpu_E(mmff)
    # GPU run mirrors replica 0 to ffu for the CPU evaluation.
    Fx = float(mmff.gpu_aforces[0, 0, 0])
    x0 = float(mmff.gpu_atoms[0, 0, 0])
    E_cpu = _cpu_E(mmff)
    dE = abs(E_gpu - E_cpu)
    rel = dE / max(abs(E_cpu), 1e-12)
    print(f'  E_gpu={E_gpu:.6f} E_cpu={E_cpu:.6f} |ΔE|={dE:.3e} rel={rel:.3e}')
    if not np.isfinite([E_gpu, E_cpu]).all() or not np.isclose(E_gpu, E_cpu, atol=E_ABS_TOL, rtol=E_REL_TOL):
        print('FAIL: GPU vs CPU energy'); return 1

    # FD on same mmff instance (no second init — ElementTypes.dat not re-entrant)
    mmff.gpu_atoms[0, 0, 0] = x0 + FD_EPS
    mmff.upload(bParams=False, bForces=False, bVel=False, blvec=False)
    Ep = _gpu_E(mmff)
    mmff.gpu_atoms[0, 0, 0] = x0 - FD_EPS
    mmff.upload(bParams=False, bForces=False, bVel=False, blvec=False)
    Em = _gpu_E(mmff)
    F_fd = -(Ep - Em) / (2 * FD_EPS)
    print(f'  FD: Fx={Fx:.6f} F_fd={F_fd:.6f} |Δ|={abs(Fx-F_fd):.3e}')
    if not np.isfinite([Fx, F_fd]).all() or abs(Fx) <= 1e-4 or not np.isclose(F_fd, Fx, atol=FD_ABS_TOL, rtol=FD_REL_TOL):
        print('FAIL: FD force mismatch or unexercised component'); return 1
    return 0


def main():
    if len(sys.argv) > 2:
        raise ValueError('expected at most one typed XYZ fixture')
    xyz = sys.argv[1] if len(sys.argv) == 2 else H2O_XYZ
    if not os.path.isfile(xyz):
        raise FileNotFoundError(xyz)
    # Single init only (ElementTypes.dat load is not re-entrant in-process)
    if _check_fixture(xyz) != 0:
        return 1
    print('UFF_OUTE_PARITY PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
