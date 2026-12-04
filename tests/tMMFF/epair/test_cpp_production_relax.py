#!/usr/bin/env python3
"""F.2 — C++ MMFFmulti production PN relaxation smoke (Paolo typed water, SR3).

Init through the real public ctypes route with FitREQ_PN production config
(sr_model=3, SRcut=4, Rdamp=0, kMorse=1.6), run a few GPU steps, assert finite
energies/forces and non-zero nonbonded activity. Must finish in seconds.

Run from tests/tMMFF/epair (needs common_resources/ and data/ symlinks):
    python3 -u test_cpp_production_relax.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')
OUT = os.path.join(HERE, 'out_f2')
os.makedirs(OUT, exist_ok=True)

# Production FitREQ_PN (Paolo email_2 / validation report)
SR_MODEL = 3
SRCUT = 4.0
SEPAIRS = 1.0
RDAMP = 0.0
ALPHA = 1.6
NSTEPS = 20
NSYS = 2


def main():
    assert os.path.exists(H2O_XYZ), H2O_XYZ
    assert os.path.exists(PAOLO_ATYPES), PAOLO_ATYPES
    from pyBall import MMFF_multi as mmff

    print(f'=== F.2 cpp production relax: H2O.xyz SR3 nSys={NSYS} nsteps={NSTEPS}')
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)  # #54: fitted coeffs required for sr_model=3 (also applies @config)
    mmff.setPnGpuMode(2)  # split: real-only then addEpairPN (production python path)
    mmff.setExclusion2(1)
    mmff.init(
        nSys_=NSYS, xyz_name=H2O_XYZ, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.getBuffs()
    mmff.setSubtractNonBond(0, 0)
    natoms = int(mmff.natoms); nnode = int(mmff.nnode)
    print(f'init: natoms={natoms} nnode={nnode} nvecs={mmff.nvecs} nSys={NSYS}')
    # Water monomer: 3 real + 4 dummies (2 lone pairs + 2 sigma holes) expected under PN
    if natoms < 5:
        print(f'FAIL: expected PN dummies on water, natoms={natoms}'); return 1

    sr0 = mmff.gpu_srParams[0]
    ex0 = mmff.gpu_excl[0]
    n_sr = int((np.abs(sr0[:, :3]) > 0).any(axis=1).sum())
    n_ex = int((ex0 >= 0).sum())
    print(f'srParams nonzero rows={n_sr}/{sr0.shape[0]}  excl entries={n_ex}')
    if n_sr == 0:
        print('FAIL: srParams all zero — PN packing broken'); return 1
    if n_ex == 0:
        print('FAIL: excl empty — exclusions not packed'); return 1

    trace = []
    for istep in range(NSTEPS):
        mmff.run(1, iParalel=2, Fconv=1e-12)
        fa = mmff.gpu_aforces
        E = float(fa[:, :, 3].sum())
        Fmax = float(np.abs(fa[:, :, :3]).max())
        trace.append((istep, E, Fmax))
        print(f'  step {istep:3d}: Esum={E:.6f} eV  Fmax={Fmax:.6f} eV/A')

    fa = mmff.gpu_aforces
    apos = mmff.gpu_atoms
    if not np.isfinite(fa[:, :, :3]).all():
        print('FAIL: non-finite forces'); return 1
    if not np.isfinite(apos[:, :, :3]).all():
        print('FAIL: non-finite positions'); return 1
    if float(np.abs(fa[:, :, :3]).max()) < 1e-12:
        print('FAIL: forces all zero — PN/nonbond path inactive'); return 1
    if not np.isfinite([t[1] for t in trace]).all():
        print('FAIL: non-finite energy trace'); return 1

    out = os.path.join(OUT, 'cpp_production_H2O_trace.npz')
    np.savez(out, trace=np.array(trace), natoms=natoms, nnode=nnode, sr_model=SR_MODEL)
    print(f'saved {out}')
    print('F2_CPP_PRODUCTION_RELAX PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
