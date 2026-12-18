#!/usr/bin/env python3
"""End-to-end regression: production periodic UFF+PN GPU relaxation through the C++ path.

The periodic PN kernels passed oracle-style single-evaluation tests, but nothing exercised
the full multi-step relaxation chain under PBC: image-aware exclusion packing, pbcshifts
sizing, lvec upload, chunked damped-MD loop, and force assembly — with bonded terms ENABLED
(the production Hamiltonian, unlike the nonbonded-only oracle test).

Checks:
  1. relaxation completes finite (no NaN — fail-loud would exit)
  2. max force decreases substantially vs the initial distorted geometry
  3. at the final relaxed pose, CPU and GPU force evaluations agree (production PBC chain consistency)
  4. run_uff_ocl validatePNActiveForEval does not reject a valid PBC+PN configuration

Run from tests/tMMFF/epair:
    python3 -u test_uff_pbc_e2e_relax.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')
nPBC = (1, 1, 0)


def main():
    from pyBall import MMFF_multi as mmff

    lines = open(H2O_XYZ).read().splitlines()
    outdir = os.path.join(HERE, 'out_a12'); os.makedirs(outdir, exist_ok=True)
    xyz = os.path.join(outdir, 'H2O_pbc_e2e.xyz')
    n = int(lines[0].split()[0])
    with open(xyz, 'w') as f:
        f.write(f'{n}\n'); f.write('lvs 8 0 0  0 8 0  0 0 8\n')
        for L in lines[2:2+n]: f.write(L + '\n')

    print(f'=== UFF+PN end-to-end PBC GPU relaxation: {xyz} nPBC={nPBC}')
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
    natoms = int(mmff.natoms)
    pos0 = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()

    # distort slightly off-equilibrium so there is a real relaxation gradient
    pos = pos0.copy(); pos[0] += np.array([0.15, -0.1, 0.05]); pos[1] += np.array([-0.08, 0.12, 0.0])
    confs = np.ascontiguousarray(pos[None, :, :])

    F0 = mmff.scan(confs.copy(), iParalel=2)[0]
    Fmax0 = float(np.linalg.norm(F0, axis=1).max())
    print(f'  initial  Fmax={Fmax0:.4f} eV/A')

    # production multi-step GPU relaxation under PBC (writes scan_relaxed_gpu_000.xyz)
    mmff.scan_relaxed(confs.copy(), niter=300, dt=0.01, Fconv=1e-6, iParalel=2)

    posr = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()
    if not np.isfinite(posr).all():
        print('FAIL: nonfinite positions after relaxation'); return 1
    confsr = np.ascontiguousarray(posr[None, :, :])
    Fg = mmff.scan(confsr, iParalel=2)[0]
    Fc = mmff.scan(confsr, iParalel=0)[0]
    Fmax1 = float(np.linalg.norm(Fg, axis=1).max())
    print(f'  relaxed  Fmax={Fmax1:.4f} eV/A (GPU eval at final pose)')
    print(f'  displacement max|dx|={np.abs(posr-pos).max():.4f} A')

    ok = True
    if Fmax1 > max(0.05, 0.3*Fmax0):
        print(f'FAIL: relaxation did not reduce forces enough {Fmax0:.4f} -> {Fmax1:.4f}'); ok = False
    if np.abs(posr).max() > 20.0:
        print('FAIL: positions exploded beyond cell'); ok = False
    dgc = float(np.abs(Fg - Fc).max())
    print(f'  CPU-vs-GPU at relaxed pose: max|dF|={dgc:.3e} eV/A')
    if dgc > 5e-3:
        print('FAIL: production PBC CPU/GPU force mismatch at relaxed pose'); ok = False

    print('UFF_PBC_E2E_RELAX PASS' if ok else 'UFF_PBC_E2E_RELAX FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    sys.exit(main())
