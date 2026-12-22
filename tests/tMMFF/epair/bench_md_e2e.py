#!/usr/bin/env python3
"""End-to-end C++ OpenCL multi-replica relaxation throughput benchmark.

Times one blocking mmff.run(...) call. Excludes Python per-step orchestration;
measures the production C++ GPU relaxation loop (incl. nPerVFs sync).

Supports bonded models:
  mmff = MMFFsp3  (iParalel=2 → run_ocl_opt)
  uff  = UFF      (iParalel=3 → run_uff_ocl = bonded + NB/PN)

Usage from tests/tMMFF/epair:
  python3 -u bench_md_e2e.py xylitol on  5000 1000
  python3 -u bench_md_e2e.py xylitol off 5000 1000 20 mmff
  python3 -u bench_md_e2e.py xylitol on  5000 1000 20 uff
  python3 -u bench_md_e2e.py H2O     on    8   50 10 uff   # quick smoke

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
FFS = ('mmff', 'uff')
MODES = ('on', 'off', 'sr0')
CSV_HEADER = 'ff,system,mode,stripe,nSys,nsteps_requested,nsteps_done,natoms,nnode,nvecs,wall_s,us_per_batch_step,replica_steps_per_s,batch_steps_per_s,fmax\n'


def estimate_mb(nsys, natoms_est):
    # Coarse lower-order estimate for float4 position/force/velocity/cvf plus topology arrays.
    return nsys * natoms_est * 16 * 8 / 1e6


def _preflight_gpu():
    """Refuse PoCL/CPU OpenCL — C++ host currently exit(0) on CL2.0 build failure, which looks like PASS."""
    try:
        import pyopencl as cl
    except ImportError:
        print('WARN: pyopencl not importable; skipping GPU preflight (will rely on C++ OpenCL init)')
        return 0
    plats = cl.get_platforms()
    if not plats:
        print('FAIL: no OpenCL platforms'); return 1
    gpus = []
    for p in plats:
        try:
            gpus.extend(p.get_devices(device_type=cl.device_type.GPU))
        except cl.LogicError:
            pass
    if not gpus:
        print('FAIL: no OpenCL GPU device (only CPU/PoCL?). Throughput bench requires NVIDIA GPU.')
        for p in plats:
            print(f'  platform: {p.name}')
            for d in p.get_devices():
                print(f'    device: {d.name} type={cl.device_type.to_string(d.type)}')
        return 1
    print(f'OpenCL GPU preflight OK: {[d.name for d in gpus]}')
    return 0


def _migrate_csv(csv_path):
    """Old CSV lacked ff column; rewrite existing rows as ff=mmff."""
    with open(csv_path) as f:
        lines = f.read().splitlines()
    if not lines:
        return
    hdr = lines[0].strip()
    if hdr.startswith('ff,'):
        return
    if not hdr.startswith('system,'):
        raise RuntimeError(f'unexpected CSV header in {csv_path}: {hdr}')
    bak = csv_path + '.pre_ff.bak'
    os.rename(csv_path, bak)
    with open(csv_path, 'w') as f:
        f.write(CSV_HEADER)
        for line in lines[1:]:
            if line.strip():
                f.write('mmff,' + line + '\n')
    print(f'migrated CSV (added ff=mmff); backup: {bak}')


def run_one(system, mode, nSys, nsteps, nwarm, ff, stripe=0):  # T2: tiled default — striped is opt-in
    if system not in INPUTS: raise KeyError(f'unknown system {system}; choose {sorted(INPUTS)}')
    if mode not in MODES: raise ValueError(f'mode must be one of {MODES}')
    if ff not in FFS: raise ValueError(f'ff must be one of {FFS}')
    xyz = INPUTS[system]
    if not os.path.exists(xyz): raise FileNotFoundError(xyz)
    rc = _preflight_gpu()
    if rc: return rc

    from pyBall import MMFF_multi as mmff
    b_uff = (ff == 'uff')
    i_par = 3 if b_uff else 2
    print(f'=== MD_E2E ff={ff} system={system} mode={mode} nSys={nSys} nsteps={nsteps} nwarm={nwarm} iParalel={i_par} stripe={stripe}')
    print(f'input: {xyz}')
    print(f'rough gpu+host buffer footprint estimate: {estimate_mb(nSys, 128):.1f} MB (upper-order small-molecule estimate)')
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setNbStripeMode(stripe)  # 2026-12-22: striped vs legacy nonbond kernels — throughput comparison
    b_epairs = mode != 'off'
    if b_epairs:
        mmff.setPNLayout(True)
        mmff.loadEpairTypes(EPAIR_BUNDLE)  # applies production SR3/SRcut/Lepairs/kMorse config
        if mode == 'sr0':
            mmff.setPNConfig(sr_model=3, SRcut=4.0, sEpairs=0.0, Rdamp=0.0, alphaMorse=1.6)
        mmff.setPnGpuMode(2)  # split real-only + additive SR gather
    mmff.setExclusion2(1)
    # Exclusion2 path: subtract must be off (excl already drops 1-2/1-3). Set before init so UFF GPU bSub binds correctly.
    mmff.setSubtractNonBond(0, 0)
    tinit0 = time.perf_counter()
    mmff.init(
        nSys_=nSys, xyz_name=xyz, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=b_epairs, bUFF=b_uff, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    if b_uff:
        mmff.getBuffs_UFF()
    else:
        mmff.getBuffs()
    mmff.setSubtractNonBond(0, 0)  # rebind if init left bSub stale
    tinit1 = time.perf_counter()
    natoms = int(mmff.natoms)
    # getBuffs_UFF() does not bind nnode/nvecs; MMFF getBuffs() does.
    nnode = int(getattr(mmff, 'nnode', -1) or -1)
    nvecs = int(getattr(mmff, 'nvecs', natoms) or natoms)
    print(f'init: natoms={natoms} nnode={nnode} nvecs={nvecs} nSys={nSys} init_wall={tinit1-tinit0:.3f} s')
    if mode == 'on':
        if b_uff:
            if mmff.gpu_srParams is None:
                print('FAIL: UFF PN mode missing gpu_srParams'); return 1
            n_sr = int((np.abs(mmff.gpu_srParams[0, :, :3]) > 0).any(axis=1).sum())
            if n_sr == 0:
                print('FAIL: UFF PN mode srParams all zero'); return 1
            if natoms < 5:
                print(f'FAIL: UFF PN mode expected dummies, natoms={natoms}'); return 1
        elif nnode < 0 or natoms <= nnode:
            print('FAIL: MMFF PN mode did not create e-pair dummy atoms'); return 1
    if mode == 'off' and (not b_uff) and nnode >= 0 and natoms != nnode:
        print(f'FAIL: MMFF off baseline unexpectedly has dummy/vector atoms natoms={natoms} nnode={nnode}'); return 1

    run_kw = dict(Fconv=0.0, iParalel=i_par)
    if b_uff:
        # UFF GPU path is fixed-dt damped MD (not FIRE). Stabilize stiff LJ via Flim/FmaxNonBonded (~10), not heavy damping.
        run_kw.update(dt=0.05, damping=0.1)

    if nwarm > 0:
        nwdone = mmff.run(nwarm, **run_kw)
        print(f'warmup done: {nwdone}/{nwarm} steps')
    t0 = time.perf_counter()
    ndone = mmff.run(nsteps, **run_kw)
    wall = time.perf_counter() - t0
    if ndone <= 0: raise RuntimeError(f'run returned ndone={ndone}')
    batch_sps = ndone / wall
    repl_sps = ndone * nSys / wall
    us_batch_step = wall * 1e6 / ndone

    # Post-run sanity: GPU download happens inside run_*_ocl.
    ap = np.asarray(mmff.gpu_atoms)
    fa = np.asarray(mmff.gpu_aforces)
    finite_pos = bool(np.isfinite(ap[:, :, :3]).all())
    finite_force = bool(np.isfinite(fa[:, :, :3]).all())
    fmax = float(np.linalg.norm(fa[:, :, :3].astype(np.float64), axis=2).max())   # P1.9: vector-norm max|F|, unified with trajectory scripts (was max abs component — up to sqrt(3)x smaller)
    print(f'post: finite_pos={finite_pos} finite_force={finite_force} Fmax={fmax:.6g}')
    if not finite_pos or not finite_force:
        print('FAIL: non-finite positions or forces after timed run'); return 1

    outdir = os.path.join(HERE, 'out_bench'); os.makedirs(outdir, exist_ok=True)
    csv = os.path.join(outdir, 'md_e2e_results_v2.csv')
    new = not os.path.exists(csv)
    with open(csv, 'a') as f:
        if new: f.write(CSV_HEADER)
        f.write(f'{ff},{system},{mode},{stripe},{nSys},{nsteps},{ndone},{natoms},{nnode},{nvecs},{wall:.8f},{us_batch_step:.4f},{repl_sps:.3f},{batch_sps:.3f},{fmax:.6g}\n')
    print(f'MD_E2E_RESULT ff={ff} system={system} mode={mode} stripe={stripe} nSys={nSys} ndone={ndone} natoms={natoms} wall={wall:.6f}s us_batch_step={us_batch_step:.3f} replica_steps_per_s={repl_sps:.1f} batch_steps_per_s={batch_sps:.1f}')
    print(f'CSV: {csv}')
    print('MD_E2E PASS')
    return 0


def main():
    if len(sys.argv) < 5:
        print(__doc__); return 2
    system, mode, nSys, nsteps = sys.argv[1], sys.argv[2], int(sys.argv[3]), int(sys.argv[4])
    nwarm = int(sys.argv[5]) if len(sys.argv) > 5 else 20
    # positional: ff(6) stripe(7) — stripe: 1=striped kernels (default), 0=legacy tiled
    
    ff = sys.argv[6].lower() if len(sys.argv) > 6 else 'mmff'
    stripe = int(sys.argv[7]) if len(sys.argv) > 7 else 0  # T2: tiled default
    return run_one(system, mode, nSys, nsteps, nwarm, ff, stripe)


if __name__ == '__main__':
    sys.exit(main())
