#!/usr/bin/env python3
"""P2 regression: UFF auxiliary-force overwrite coverage and dynamic component switching.

1. Poisons fint with NaN, runs all bonded kernels without clearing fint, and requires
   bit-identical assembled forces versus the zero-initialized reference. HCONH2 has
   nonzero angle, dihedral, and inversion counts, so every fint owner is exercised.
2. Exercises the production C++ OpenCL path with angles first enabled and then disabled.
   The disabled-channel evaluation must match CPU; without the conditional production
   fint clear it would retain the stale angle contribution from the first evaluation.
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../..'))
sys.path.insert(0, ROOT)

MOL = os.path.join(ROOT, 'cpp/common_resources/xyz/HCONH2.xyz')
DATA = os.path.join(ROOT, 'cpp/common_resources')


def launch_bonded_no_clear(uff):
    if not uff.args_setup:
        uff.prepare_kernel_args()
    q = uff.queue
    nS = uff.nSystems
    uff.prg.evalBondsAndHNeigh_UFF(q, (uff.natoms*nS,), None, *uff.kernel_args['evalBondsAndHNeigh_UFF'])
    uff.prg.evalAngles_UFF(q, (uff.nangles*nS,), None, *uff.kernel_args['evalAngles_UFF'])
    uff.prg.evalDihedrals_UFF(q, (uff.ndihedrals*nS,), None, *uff.kernel_args['evalDihedrals_UFF'])
    uff.prg.evalInversions_UFF(q, (uff.ninversions*nS,), None, *uff.kernel_args['evalInversions_UFF'])
    uff.prg.assembleForces_UFF(q, (uff.natoms*nS,), None, *uff.kernel_args['assembleForces_UFF'])
    q.finish()


def fill_f32(uff, name, value):
    import pyopencl as cl
    buf = uff.buffer_dict[name]
    cl.enqueue_fill_buffer(uff.queue, buf, np.float32(value), 0, buf.size)
    uff.queue.finish()


def test_pyocl_fint_nan_overwrite():
    import pyopencl as cl
    from pyBall.AtomicSystem import AtomicSystem
    from pyBall.OCL.UFF import UFF_CL
    print('=== pyOpenCL UFF fint NaN-overwrite proof: HCONH2')
    mol = AtomicSystem(fname=MOL)
    uff = UFF_CL(nloc=32, debug_build_options='-DDBG_UFF=0')
    uff_data = uff.toUFF(mol)
    print(f'counts: bonds={uff.nbonds} angles={uff.nangles} dihedrals={uff.ndihedrals} inversions={uff.ninversions}')
    if not (uff.nbonds > 0 and uff.nangles > 0 and uff.ndihedrals > 0 and uff.ninversions > 0):
        print('FAIL: HCONH2 fixture does not exercise all fint-owning channels')
        return 1
    uff.upload_topology_params(uff_data)
    uff.upload_positions(mol.apos)

    fill_f32(uff, 'fapos', 0.0)
    fill_f32(uff, 'fint', 0.0)
    launch_bonded_no_clear(uff)
    Fref = uff.get_forces(iSys=0).copy()

    fill_f32(uff, 'fapos', 0.0)
    fill_f32(uff, 'fint', np.nan)
    launch_bonded_no_clear(uff)
    Fpoison = uff.get_forces(iSys=0).copy()

    finite = np.isfinite(Fpoison).all()
    same = np.array_equal(Fpoison, Fref)
    dmax = float(np.abs(Fpoison - Fref).max()) if finite else float('nan')
    print(f'poisoned-result finite={finite} bitwise_equal={same} max|dF|={dmax:.3e}')
    if not finite:
        print('FAIL: NaN escaped into assembled forces — some read fint slot was not overwritten')
        return 1
    if not same:
        print('FAIL: poisoned and reference assembled forces differ — overwrite coverage is incomplete or order-dependent')
        return 1
    print('PASS pyOpenCL fint overwrite coverage')
    return 0


def test_production_dynamic_angle_disable():
    from pyBall import MMFF_multi as mmff
    print('=== production C++ OpenCL dynamic angle-disable regression: HCONH2')
    os.chdir(os.path.join(ROOT, 'cpp'))   # production library loads common_resources/cl/UFF.cl relative to cpp/
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.init(
        nSys_=1, xyz_name=MOL, surf_name=None,
        sElementTypes=os.path.join(DATA, 'ElementTypes.dat'),
        sAtomTypes=os.path.join(DATA, 'AtomTypes.dat'),
        sBondTypes=os.path.join(DATA, 'BondTypes.dat'),
        sAngleTypes=os.path.join(DATA, 'AngleTypes.dat'),
        sDihedralTypes=os.path.join(DATA, 'DihedralTypes.dat'),
        bMMFF=False, bUFF=True, b141=True, bSimple=True, bConj=True, bCumulene=True, nPBC=(0, 0, 0),
    )
    mmff.getBuffs_UFF()
    mmff.setSwitches2(PBC=-1, NonBonded=-1, NonBondNeighs=-1, SurfAtoms=-1, GridFF=-1)
    natoms = int(mmff.natoms)
    pos0 = np.array(mmff.apos[:natoms, :3], dtype=np.float64)
    ii = np.arange(natoms, dtype=np.float64)
    pos = pos0 + 0.11*np.stack([np.sin(1.7*ii+0.2), np.cos(1.1*ii-0.4), np.sin(0.9*ii+0.7)], axis=1)
    confs = np.ascontiguousarray(pos[None, :, :])

    mmff.setSwitchesUFF(DoBond=1, DoAngle=1, DoDihedral=1, DoInversion=1, DoAssemble=1, SubtractBondNonBond=-1, ClampNonBonded=-1)
    Ffull_gpu = mmff.scan(confs, iParalel=2)[0]   # populate GPU fint angle slots
    mmff.setSwitchesUFF(DoBond=1, DoAngle=-1, DoDihedral=1, DoInversion=1, DoAssemble=1, SubtractBondNonBond=-1, ClampNonBonded=-1)
    Fnoang_gpu = mmff.scan(confs, iParalel=2)[0]
    Fnoang_cpu = mmff.scan(confs, iParalel=0)[0]

    d_gpu_cpu = float(np.abs(Fnoang_gpu - Fnoang_cpu).max())
    stale_signal = float(np.abs(Ffull_gpu - Fnoang_cpu).max())
    finite = np.isfinite(Fnoang_gpu).all() and np.isfinite(Fnoang_cpu).all()
    print(f'finite={finite} GPU-vs-CPU(no-angle) max|dF|={d_gpu_cpu:.3e}; stale-angle signal max|Ffull-Fnoang_cpu|={stale_signal:.3e}')
    if not finite:
        print('FAIL: non-finite production force')
        return 1
    if stale_signal < 1e-4:
        print('FAIL: fixture is insensitive to angle forces; regression would not detect stale fint')
        return 1
    if d_gpu_cpu > 2e-5:
        print('FAIL: GPU disabled-angle result mismatch — conditional fint clear is absent or ineffective')
        return 1
    print('PASS production dynamic component-disable clear')
    return 0


def main():
    fails = 0
    fails += test_pyocl_fint_nan_overwrite()
    fails += test_production_dynamic_angle_disable()
    print(f'RESULT test_uff_clear_redundancy {"PASS" if fails == 0 else "FAIL"}')
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
