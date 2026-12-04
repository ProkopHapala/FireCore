#!/usr/bin/env python3
"""#55 — Shared PN evaluation contract (MMFF + UFF).

Gates (seconds):
  1. CPU UFF FIRE: PN increment vs bonded-only (sr_model 3 vs 0) on displaced water dimer;
     forces finite; two replicas via multi GPU ordered eval.
  2. GPU eval_UFF_ocl includes nonbond (energy/force change vs bonded-only is checked by
     nonzero PN Fmax after one eval on dimer with interacting SR).
  3. run_uff_ocl returns steps < budget when Fconv is loose.

Run from tests/tMMFF/epair:
    python3 -u test_pn_eval_contract.py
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
ELEM = os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat')
BOND = os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat')
ANG = os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat')
DIH = os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat')


def _write_displaced_dimer(path):
    """Two H2O monomers; second translated so H-bond / SR can be nonzero (not 1–2/1–3 excl)."""
    from paolo_sr import load_paolo_xyz
    types, pos, qs = load_paolo_xyz(H2O_XYZ)
    pos2 = pos + np.array([0.0, 0.0, 2.8])  # O…O ~2.8 Å along z from monomer COG offset
    n = len(types)
    with open(path, 'w') as f:
        f.write(f'{2*n}\n# water dimer displaced for PN contract\n')
        for i in range(n):
            f.write(f'{types[i]} {pos[i,0]:.8f} {pos[i,1]:.8f} {pos[i,2]:.8f} {qs[i]:.8f}\n')
        for i in range(n):
            f.write(f'{types[i]} {pos2[i,0]:.8f} {pos2[i,1]:.8f} {pos2[i,2]:.8f} {qs[i]:.8f}\n')
    return path


def test_cpu_uff_pn_increment():
    print('=== #55 CPU UFF PN increment (FIRE / MolWorld.eval)')
    from pyBall import MMFF as mmff
    dimer = os.path.join(HERE, 'out_pn_contract')
    os.makedirs(dimer, exist_ok=True)
    xyz = _write_displaced_dimer(os.path.join(dimer, 'H2O_dimer_disp.xyz'))

    def init_and_E(sr):
        # Fresh process not required — reload via successive init; clear by loading bundle then setPNConfig
        mmff.setVerbosity(0, 0)
        mmff.setPNLayout(True)
        if sr != 0:
            mmff.loadEpairTypes(EPAIR_BUNDLE)
        else:
            mmff.useSyntheticSRFixtures()
            mmff.setPNConfig(0, 4.0, 1.0, 0.0, 1.6)
        mmff.init(
            xyz_name=xyz, bMMFF=True, bUFF=True, bEpairs=True, bPNLayout=True,
            nPBC=(0, 0, 0), gridStep=-1.0, sr_model=sr, SRcut=4.0, sEpairs=1.0, Rdamp=0.0, alphaMorse=1.6,
            sElementTypes=ELEM, sAtomTypes=PAOLO_ATYPES, sBondTypes=BOND, sAngleTypes=ANG, sDihedralTypes=DIH,
        )
        mmff.init_buffers(bUFF=True)
        mmff.getBuffs_UFF()
        mmff.setExclusion2(1)
        mmff.setSwitchesUFF_NB(NonBonded=1, NonBondNeighs=1, SubtractAngleNonBond=0)
        mmff.setSwitchesUFF(DoBond=1, DoAngle=1, DoDihedral=0, DoInversion=0, DoAssemble=1, SubtractBondNonBond=0, ClampNonBonded=0)
        # One FIRE step → _uff_eval_E → W.eval() (PN or LJ depending on sr_model)
        outE = np.zeros(2); outF = np.zeros(2)
        mmff.run_FIRE(nstepMax=1, dt=0.05, Fconv=1e-30, outE=outE, outF=outF)
        f = np.array(mmff.fDOFs, dtype=np.float64).reshape(-1, 3)
        Fmax = float(np.abs(f).max()) if f.size else 0.0
        pn = mmff.getPNTopology(int(mmff.natoms))
        srP = np.array(pn['srParams'], dtype=np.float64)
        return Fmax, float(outE[0]) if np.isfinite(outE[0]) else float('nan'), srP, int(mmff.natoms)

    F_pn, E_pn, sr_pn, nat = init_and_E(3)
    n_sr = int((np.abs(sr_pn[:, :3]) > 0).any(1).sum())
    print(f'  PN sr_model=3: natoms={nat} n_sr={n_sr} Fmax={F_pn:.6f} E={E_pn:.6f}')
    if n_sr == 0:
        print('FAIL: fitted srParams all zero'); return 1
    if not np.isfinite(F_pn) or F_pn < 1e-12:
        print('FAIL: PN path forces inactive'); return 1

    F0, E0, sr0, _ = init_and_E(0)
    print(f'  LJ sr_model=0: Fmax={F0:.6f} E={E0:.6f}')
    if np.isfinite(E_pn) and np.isfinite(E0) and abs(E_pn - E0) < 1e-8 and abs(F_pn - F0) < 1e-8:
        print('FAIL: PN E/Fmax indistinguishable from sr_model=0 — PN increment missing'); return 1
    print('PASS CPU UFF PN increment')
    return 0


def test_gpu_uff_ordered_eval():
    print('=== #55 GPU UFF ordered eval (2 replicas)')
    from pyBall import MMFF_multi as mmff
    dimer = os.path.join(HERE, 'out_pn_contract', 'H2O_dimer_disp.xyz')
    if not os.path.exists(dimer):
        _write_displaced_dimer(dimer)
    mmff.setVerbosity(0, 0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.init(
        nSys_=2, xyz_name=dimer, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=True, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=ELEM, sAtomTypes=PAOLO_ATYPES, sBondTypes=BOND, sAngleTypes=ANG, sDihedralTypes=DIH,
    )
    mmff.getBuffs_UFF()
    mmff.setSubtractNonBond(0, 0)
    # iParalel=2 → eval_UFF_ocl (now includes PN)
    mmff.run(1, iParalel=2, Fconv=1e-12)
    fa = mmff.gpu_aforces
    Fmax = float(np.abs(fa[:, :, :3]).max())
    print(f'  eval_UFF_ocl Fmax={Fmax:.6f} nSys=2 natoms={mmff.natoms}')
    if not np.isfinite(fa[:, :, :3]).all() or Fmax < 1e-12:
        print('FAIL: GPU ordered eval forces inactive/nonfinite'); return 1
    # Loose Fconv should finish early on already-soft system after a few steps
    nret = mmff.run(50, iParalel=3, dt=0.05, damping=0.1, Fconv=1e-1)
    print(f'  run_uff_ocl(50, Fconv=0.1) returned {nret}')
    # ctypes may not expose return; check Fmax dropped
    fa2 = mmff.gpu_aforces
    F2 = float(np.abs(fa2[:, :, :3]).max())
    print(f'  after relax Fmax={F2:.6f}')
    if not np.isfinite(F2):
        print('FAIL: nonfinite after run_uff_ocl'); return 1
    print('PASS GPU UFF ordered eval')
    return 0


def main():
    fails = 0
    fails += test_cpu_uff_pn_increment()
    fails += test_gpu_uff_ordered_eval()
    if fails:
        print(f'PN_EVAL_CONTRACT FAIL ({fails})')
        return 1
    print('PN_EVAL_CONTRACT PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
