#!/usr/bin/env python3
'''Regression: eval_force_MMFF CPU-vs-GPU parity incl. nonbonded PN.
Root-cause history: the CPU force-only branch propagated subtraction flags via legacy setNonBond()
(bSubtractAngleNonBond forced ON), double-counting 1-3 nonbonded under exclusion2/PN => max|dF|~10 eV/A.
Fixed by using setNonBondStrategy(bNonBondNeighs*2-1, bExclusion2) before the bonded eval.
Also checks state-neutrality: eval_force_MMFF must not move atoms or accumulate cvf.'''
import os, sys
import numpy as np
ROOT = os.path.abspath('../../..')
sys.path.insert(0, ROOT); sys.path.insert(0, os.getcwd())
from pyBall import MMFF_multi as mmff

mmff.setVerbosity(verbosity=0, idebug=0)
mmff.setPNLayout(True)
mmff.loadEpairTypes('Paolos_Data/EpairTypes.dat')
mmff.setPnGpuMode(2)
mmff.setExclusion2(1)
mmff.init(nSys_=1, xyz_name='Paolos_Data/mol_xyzs/H2O.xyz', surf_name=None, smile_name=None,
    bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0,0,0), gridStep=-1.0,
    sElementTypes=os.path.join(ROOT,'cpp/common_resources/ElementTypes.dat'), sAtomTypes='Paolos_Data/AtomTypes.dat',
    sBondTypes=os.path.join(ROOT,'cpp/common_resources/BondTypes.dat'), sAngleTypes=os.path.join(ROOT,'cpp/common_resources/AngleTypes.dat'),
    sDihedralTypes=os.path.join(ROOT,'cpp/common_resources/DihedralTypes.dat'))
mmff.getBuffs()
natoms = int(mmff.natoms)
x0 = np.array(mmff.apos[:natoms], dtype=np.float64).copy()

ok = True
for nb, tag in [(-1,'NB off'), (1,'NB on')]:
    mmff.setSwitches2(NonBonded=nb)
    mmff.setSubtractNonBond(0,0)
    Eg = mmff.eval_force_MMFF(iParalel=2)
    Fg = np.array(mmff.gpu_aforces[0], dtype=np.float64)[:natoms, :3].copy()
    Ec = mmff.eval_force_MMFF(iParalel=0)
    Fc = np.array(mmff.fapos[:natoms, :3], dtype=np.float64).copy()
    dF = np.abs(Fc-Fg).max(); dE = abs(Ec-Eg)
    print(f'  {tag}: Eg={Eg:.6f} Ec={Ec:.6f} max|dF|={dF:.3e} dE={dE:.3e}')
    if dF > 5e-5:
        print(f'FAIL[{tag}]: CPU-vs-GPU force-only parity broken max|dF|={dF:.3e}'); ok = False
    if not np.isfinite(Fc).all() or not np.isfinite(Fg).all():
        print(f'FAIL[{tag}]: nonfinite forces'); ok = False

# State neutrality: positions must be unchanged, and a repeated eval must give identical results
mmff.setSwitches2(NonBonded=1); mmff.setSubtractNonBond(0,0)
E1 = mmff.eval_force_MMFF(iParalel=2)
F1 = np.array(mmff.gpu_aforces[0], dtype=np.float64)[:natoms, :3].copy()
E2 = mmff.eval_force_MMFF(iParalel=2)
F2 = np.array(mmff.gpu_aforces[0], dtype=np.float64)[:natoms, :3].copy()
x1 = np.array(mmff.apos[:natoms], dtype=np.float64)
dx = np.abs(x1-x0).max(); dE12 = abs(E1-E2); dF12 = np.abs(F1-F2).max()
print(f'  state-neutrality: |dx|={dx:.3e} repeat dE={dE12:.3e} dF={dF12:.3e}')
if dx > 1e-12:   print(f'FAIL: eval_force_MMFF moved atoms by {dx:.3e}'); ok = False
if dE12 > 0 or dF12 > 0: print(f'FAIL: repeated eval not identical dE={dE12:.3e} dF={dF12:.3e}'); ok = False

print('test_mmff_eval_force_parity PASS' if ok else 'test_mmff_eval_force_parity FAIL')
sys.exit(0 if ok else 1)
