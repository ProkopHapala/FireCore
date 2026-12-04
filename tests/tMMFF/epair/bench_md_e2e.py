#!/usr/bin/env python3
"""End-to-end C++ OpenCL MMFF/PN relaxation throughput benchmark.

Times one blocking mmff.run(nsteps, iParalel=2) call. This excludes Python per-step
orchestration; the measured cost is the production C++ GPU relaxation loop, including
its internal convergence synchronization every nPerVFs steps.

Usage from tests/tMMFF/epair:
  python3 -u bench_md_e2e.py xylitol on  5000 1000
  python3 -u bench_md_e2e.py xylitol off 5000 1000
Modes:
  on   = production PN split path, fitted epair bundle, bEpairs=True
  off  = no-epair baseline, bEpairs=False, legacy nonbonded path
  sr0  = same PN topology but sEpairs=0 (algorithmic feature-off comparator)
"""
import os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
INPUTS = {
    'xylitol': os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/xylitol_paolo.xyz'),
    'CG':      os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/CG_pair.xyz'),
    'AT':      os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/AT_pair.xyz'),
    'H2O':     os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz'),
}


def estimate_mb(nsys, natoms_est):
    # Coarse lower-order estimate for float4 position/force/velocity/cvf plus topology arrays.
    return nsys * natoms_est * 16 * 8 / 1e6


def main():
    if len(sys.argv) < 5:
        print(__doc__); return 2
    system, mode, nSys, nsteps = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    nwarm = int(sys.argv[5]) if len(sys.argv) > 5 else 20
    if system not in INPUTS: raise KeyError(f'unknown system {system}; choose {sorted(INPUTS)}')
    if mode not in ('on', 'off', 'sr0'): raise ValueError('mode must be on/off/sr0')
    xyz = INPUTS[system]
    if not os.path.exists(xyz): raise FileNotFoundError(xyz)

    from pyBall import MMFF_multi as mmff
    print(f'=== MD_E2E system={system} mode={mode} nSys={nSys} nsteps={nsteps} nwarm={nwarm}')
    print(f'input: {xyz}')
    print(f'rough gpu+host buffer footprint estimate: {estimate_mb(nSys, 128):.1f} MB (upper-order small-molecule estimate)')
    mmff.setVerbosity(verbosity=0, idebug=0)
    b_epairs = mode != 'off'
    if b_epairs:
        mmff.setPNLayout(True)
        mmff.loadEpairTypes(EPAIR_BUNDLE)  # applies production SR3/SRcut/Lepairs/kMorse config
        if mode == 'sr0':
            mmff.setPNConfig(sr_model=3, SRcut=4.0, sEpairs=0.0, Rdamp=0.0, alphaMorse=1.6)
        mmff.setPnGpuMode(2)  # split real-only + additive SR gather
    mmff.setExclusion2(1)
    tinit0 = time.perf_counter()
    mmff.init(
        nSys_=nSys, xyz_name=xyz, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=b_epairs, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.getBuffs()
    mmff.setSubtractNonBond(0, 0)
    tinit1 = time.perf_counter()
    natoms = int(mmff.natoms); nnode = int(mmff.nnode); nvecs = int(mmff.nvecs)
    print(f'init: natoms={natoms} nnode={nnode} nvecs={nvecs} nSys={nSys} init_wall={tinit1-tinit0:.3f} s')
    if mode == 'on' and natoms <= nnode:
        print('FAIL: PN mode did not create e-pair dummy atoms'); return 1
    if mode == 'off' and natoms != nnode:
        print(f'FAIL: off baseline unexpectedly has dummy/vector atoms natoms={natoms} nnode={nnode}'); return 1

    if nwarm > 0:
        nwdone = mmff.run(nwarm, Fconv=0.0, iParalel=2)
        print(f'warmup done: {nwdone}/{nwarm} steps')
    t0 = time.perf_counter()
    ndone = mmff.run(nsteps, Fconv=0.0, iParalel=2)
    wall = time.perf_counter() - t0
    if ndone <= 0: raise RuntimeError(f'run returned ndone={ndone}')
    batch_sps = ndone / wall
    repl_sps = ndone * nSys / wall
    us_batch_step = wall * 1e6 / ndone
    us_replica_step = wall * 1e6 / (ndone * nSys)

    # Post-run sanity: run_ocl_opt downloads atoms/forces at completion.
    ap = np.asarray(mmff.gpu_atoms)
    fa = np.asarray(mmff.gpu_aforces)
    finite_pos = bool(np.isfinite(ap[:, :, :3]).all())
    finite_force = bool(np.isfinite(fa[:, :, :3]).all())
    fmax = float(np.abs(fa[:, :, :3]).max())
    print(f'post: finite_pos={finite_pos} finite_force={finite_force} Fmax={fmax:.6g}')
    if not finite_pos or not finite_force:
        print('FAIL: non-finite positions or forces after timed run'); return 1

    outdir = os.path.join(HERE, 'out_bench'); os.makedirs(outdir, exist_ok=True)
    csv = os.path.join(outdir, 'md_e2e_results.csv')
    new = not os.path.exists(csv)
    with open(csv, 'a') as f:
        if new: f.write('system,mode,nSys,nsteps_requested,nsteps_done,natoms,nnode,nvecs,wall_s,us_per_batch_step,replica_steps_per_s,batch_steps_per_s,fmax\n')
        f.write(f'{system},{mode},{nSys},{nsteps},{ndone},{natoms},{nnode},{nvecs},{wall:.8f},{us_batch_step:.4f},{repl_sps:.3f},{batch_sps:.3f},{fmax:.6g}\n')
    print(f'MD_E2E_RESULT system={system} mode={mode} nSys={nSys} ndone={ndone} natoms={natoms} wall={wall:.6f}s us_batch_step={us_batch_step:.3f} replica_steps_per_s={repl_sps:.1f} batch_steps_per_s={batch_sps:.1f}')
    print(f'CSV: {csv}')
    print('MD_E2E PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
