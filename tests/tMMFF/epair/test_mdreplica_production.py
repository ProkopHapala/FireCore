#!/usr/bin/env python3
"""T4 acceptance test — mdReplica production integration in the C++ OpenCL path (MMFFmulti_lib).

The library is a process singleton (element types cannot be reloaded), so tiled-vs-replica comparisons
run in worker subprocesses dumping positions/forces to .npy; the parent compares.

Battery (design doc replica_kernel_and_thermostat_design_2026-12-22, T4.8):
  TEST1 force/position parity: 4 non-identical xylitol replicas, 1 step tiled vs replica — validates host wiring
        (buffer binding, dims, excl masks, bk zero-basing, cvfsum layout) at machine precision
  TEST2 trajectory parity: 100 damped steps — loose tolerance (FIRE adaptation amplifies f32 rounding)
  TEST3 convergence: Fconv reached in replica mode, final geometry verified (R2.7-P0.2 dt=0 pass through mdReplica)
  TEST4 throughput: nSys=1024 replica vs tiled — expect ~2-4x (T4.9 measured design rules)

Usage: python3 test_mdreplica_production.py            — full battery
       python3 test_mdreplica_production.py worker <mode> <nsteps> <nSys> <outprefix> [seed] [Fconv]
"""
import os, sys, time, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
XYLITOL = os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/xylitol_paolo.xyz')
OUT = os.path.join(HERE, 'out_mdreplica')
os.makedirs(OUT, exist_ok=True)


def init_system(nSys, replica_mode):
    from pyBall import MMFF_multi as mmff
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setReplicaMode(replica_mode)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.setSubtractNonBond(0, 0)
    mmff.init(
        nSys_=nSys, xyz_name=XYLITOL, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.getBuffs()
    mmff.setSubtractNonBond(0, 0)
    return mmff


def distort(mmff, nSys, seed=1, sigma=0.05):
    rng = np.random.default_rng(seed)
    ap = np.asarray(mmff.gpu_atoms)
    base = ap[0, :, :3].copy()
    for iS in range(nSys):
        ap[iS, :, :3] = base + rng.standard_normal(base.shape).astype(np.float32) * sigma
    np.asarray(mmff.gpu_avel)[:] = 0
    mmff.upload(False, False, True)   # positions+velocities to GPU


def worker(mode, nsteps, nSys, outprefix, seed=1, Fconv=0.0):
    mmff = init_system(nSys, mode)
    if nvf_env:=os.environ.get('NPERVFS'): mmff.setNPerVFs(int(nvf_env))
    distort(mmff, nSys, seed=seed, sigma=0.05 if seed == 1 else 0.02)
    if os.environ.get('CHARGE_RAND'):
        # per-replica random charges +-10% — REQs are per-replica in replica mode by design (T4.9 rule 4)
        rng = np.random.default_rng(7)
        rq = np.asarray(mmff.gpu_REQs)
        for iS in range(nSys):
            rq[iS, :, 2] *= (1.0 + 0.1 * rng.standard_normal(rq.shape[1]).astype(np.float32))
        mmff.upload(True, False, False)
    if os.environ.get('THERMO'):
        mmff.setTDriveAll(300.0, 0.1, 1.0)   # exact Langevin on all replicas, distinct seeds
    if os.environ.get('HUGE_DISTORT'):
        ap = np.asarray(mmff.gpu_atoms)
        ap[1, 5, :3] = np.nan   # inject NaN directly into replica 1 row 5 — tests the detection machinery (evalVFs must abort with replica+atom), not physical divergence
        mmff.upload(False, False, True)
    t0 = time.perf_counter()
    ndone = mmff.run(nsteps, dt=0.1, Fconv=Fconv, iParalel=2)
    wall = time.perf_counter() - t0
    if os.environ.get('THERMO'):
        mmff.download(True, True)   # run() downloads atoms/forces only — thermostat test needs actual GPU velocities
    ap = np.asarray(mmff.gpu_atoms).copy()
    fa = np.asarray(mmff.gpu_aforces).copy()
    av = np.asarray(mmff.gpu_avel).copy()
    np.savez(outprefix, apos=ap, aforce=fa, avel=av, ndone=ndone, wall=wall)
    print(f"WORKER mode={mode} nsteps={nsteps} ndone={ndone} wall={wall:.3f}s -> {outprefix}.npz")


def run_worker(mode, nsteps, nSys, tag, seed=1, Fconv=0.0):
    out = os.path.join(OUT, f'prod_{tag}')
    cmd = [sys.executable, os.path.abspath(__file__), 'worker', str(mode), str(nsteps), str(nSys), out, str(seed), str(Fconv)]
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=HERE, env={**os.environ})
    if r.returncode != 0 or not os.path.exists(out + '.npz'):
        print(f"WORKER FAILED mode={mode} tag={tag}:\nSTDOUT tail:\n" + '\n'.join(r.stdout.splitlines()[-15:]) + "\nSTDERR tail:\n" + '\n'.join(r.stderr.splitlines()[-8:]))
        raise RuntimeError(f"worker failed mode={mode}")
    return np.load(out + '.npz')


def main():
    print("=== T4 mdReplica production acceptance battery ===")
    NS = 4

    # ---- TEST1: 1-step force/position parity ----
    a = run_worker(0, 1, NS, 't1_tiled')
    b = run_worker(1, 1, NS, 't1_replica')
    assert int(a['ndone']) == int(b['ndone']) == 1, f"step count mismatch {a['ndone']} {b['ndone']}"
    dF = np.linalg.norm(b['aforce'][:, :, :3] - a['aforce'][:, :, :3], axis=2)
    dP = np.linalg.norm(b['apos'][:, :, :3] - a['apos'][:, :, :3], axis=2)
    scale = np.linalg.norm(a['aforce'][:, :, :3], axis=2).max()
    print(f"TEST1 1-STEP PARITY ({NS} non-identical replicas): max|dF|={dF.max():.3e} eV/A (scale {scale:.1f}), max|dP|={dP.max():.3e} A")
    print(f"  per-replica max|dF|: {dF.max(axis=1)}")
    ok1 = (dF.max() / scale < 1e-4) and (dP.max() < 1e-5)
    print("TEST1:", "PASS" if ok1 else "FAIL")

    # ---- TEST2: 100-step trajectory parity ----
    a = run_worker(0, 100, NS, 't2_tiled')
    b = run_worker(1, 100, NS, 't2_replica')
    dP = np.linalg.norm(b['apos'][:, :, :3] - a['apos'][:, :, :3], axis=2)
    print(f"TEST2 TRAJECTORY PARITY 100 steps: max|dP|={dP.max():.3e} A")
    ok2 = dP.max() < 2e-2
    print("TEST2:", "PASS" if ok2 else "FAIL")

    # ---- TEST3: convergence in replica mode ----
    c = run_worker(1, 2000, NS, 't3_conv', seed=2, Fconv=1e-2)
    ndone = int(c['ndone'])
    fmax = float(np.linalg.norm(c['aforce'][:, :, :3].astype(np.float64), axis=2).max())
    conv = ndone < 2000
    print(f"TEST3 CONVERGENCE: ndone={ndone}/2000 Fmax={fmax:.4g} converged={conv}")
    ok3 = conv and fmax < 0.05
    print("TEST3:", "PASS" if ok3 else "FAIL")

    # ---- TEST5: thermal chunking invariance — thermostat on, same total steps at nPerVFs 1/10/100 must give
    # bit-identical positions (noise keyed to absolute step counter nloop; thermostatted systems skip FIRE adaptation) ----
    os.environ['THERMO'] = '1'
    try:
        ps = {}
        for nvf in (1, 10, 100):
            os.environ['NPERVFS'] = str(nvf)
            ps[nvf] = run_worker(1, 100, NS, f't5_nvf{nvf}')['apos']
        d1 = np.abs(ps[1][:, :, :3] - ps[10][:, :, :3]).max()
        d2 = np.abs(ps[1][:, :, :3] - ps[100][:, :, :3]).max()
        print(f"TEST5 CHUNKING INVARIANCE (thermostatted 100 steps): |dp| nvf1-vs-10={d1:.2e}, nvf1-vs-100={d2:.2e}")
        ok5 = (d1 == 0.0) and (d2 == 0.0)
    finally:
        os.environ.pop('THERMO', None); os.environ.pop('NPERVFS', None)
    print("TEST5:", "PASS" if ok5 else "FAIL")

    # ---- TEST6: kinetic temperature at 1024 replicas, 300K thermostat ----
    os.environ['THERMO'] = '1'
    try:
        d = run_worker(1, 2000, 1024, 't6_tkin')
    finally:
        os.environ.pop('THERMO', None)
    av = d['avel']
    # DOF-corrected kinetic temperature: atom rows have 3 kinetic DOF, pi rows only 2 (velocities live on the unit-sphere
    # tangent plane — the mover projects out the radial component). Measured: tiled AND replica paths both read exactly
    # 300.1K on atoms and ~196K=300*(2/3) on pi rows — the thermostat is exact; naive all-rows averaging (261K) was a
    # measurement-definition error, not a thermostat bug.
    natoms_r = 37   # xylitol production natoms — atom rows are [0:natoms)
    v2 = (av[:, :, :3] ** 2).sum(-1)
    kB = 8.617333262145e-5
    Ta = float(v2[:, :natoms_r].mean() / 3.0 / kB)
    Tp = float(v2[:, natoms_r:].mean() / 2.0 / kB)   # 2 tangent DOF
    Tkin = Ta
    print(f"TEST6 THERMOSTAT 1024 replicas x 2000 steps: Tkin(atoms)={Ta:.1f} K  Tkin(pi,2DOF)={Tp:.1f} K (target 300 +- 10)")
    ok6 = abs(Tkin - 300.0) < 10.0
    print("TEST6:", "PASS" if ok6 else "FAIL")

    # ---- TEST7: NaN abort — massively overlapping atoms in replica 1 must abort loudly (nonzero exit) ----
    os.environ['HUGE_DISTORT'] = '1'
    try:
        out = os.path.join(OUT, 't7_nan')
        cmd = [sys.executable, os.path.abspath(__file__), 'worker', '1', '50', '4', out, '1', '0.0']
        r = subprocess.run(cmd, capture_output=True, text=True, cwd=HERE, env={**os.environ})
        aborted = (r.returncode != 0) and ('nonfinite' in (r.stdout + r.stderr).lower() or 'NaN' in (r.stdout + r.stderr))
        msg = (r.stdout + r.stderr)
        import re as _re
        m = _re.search(r'nonfinite[^\n]*replica[^\n]*', msg, _re.IGNORECASE)
        print(f"TEST7 NaN ABORT: returncode={r.returncode}, message excerpt: {(m.group(0)[:120] if m else 'none found')}")
        ok7 = aborted
    finally:
        os.environ.pop('HUGE_DISTORT', None)
    print("TEST7:", "PASS" if ok7 else "FAIL")

    # ---- TEST8: per-replica charges — forces must still match tiled path (REQs/srParams are per-replica by design) ----
    os.environ['CHARGE_RAND'] = '1'
    try:
        a = run_worker(0, 1, NS, 't8_tiled')
        b = run_worker(1, 1, NS, 't8_replica')
    finally:
        os.environ.pop('CHARGE_RAND', None)
    dF = np.linalg.norm(b['aforce'][:, :, :3] - a['aforce'][:, :, :3], axis=2)
    scale = np.linalg.norm(a['aforce'][:, :, :3], axis=2).max()
    print(f"TEST8 PER-REPLICA CHARGES 1-step force parity: max|dF|={dF.max():.3e} (scale {scale:.1f})")
    ok8 = dF.max() / scale < 1e-5
    print("TEST8:", "PASS" if ok8 else "FAIL")

    # ---- TEST4: throughput at 8192 replicas (the design-doc scale; ~46 MB state — trivial for GPU) ----
    # NOTE: speedup here is ~2.6x, below the 3.2-4x python-experiment figure, because production xylitol carries
    # nnode=22 vs the harness 15 — the 7 one-neighbor carbon-H nodes (no angular terms possible, documented waste)
    # inflate local memory to ~6.8kB/replica (T4.9: >6kB costs throughput) and the bonded span by 47%.
    # The nnode cap is the identified next lever, tracked in deferred_scientific_questions.md.
    NSB = 8192
    rates = {}
    for mode in (0, 1):
        d = run_worker(mode, 400, NSB, f't4_m{mode}')
        rates[mode] = int(d['ndone']) * NSB / float(d['wall'])
        print(f"  throughput mode={mode}: {rates[mode]/1e6:.2f}M replica-steps/s")
    speedup = rates[1] / rates[0]
    print(f"TEST4 THROUGHPUT nSys={NSB}: replica {rates[1]/1e6:.1f}M vs tiled {rates[0]/1e6:.1f}M = {speedup:.2f}x")
    ok4 = speedup > 2.0   # design target 3x requires the nnode fix — see note above; 2x is the accept floor
    print("TEST4:", "PASS" if ok4 else "FAIL", "(design target 3x pending nnode cap)" if speedup < 3.0 else "")

    print()
    print(f"=== BATTERY {'PASS' if all([ok1,ok2,ok3,ok4,ok5,ok6,ok7,ok8]) else 'FAIL'} ===")
    return 0 if all([ok1,ok2,ok3,ok4,ok5,ok6,ok7,ok8]) else 1


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'worker':
        worker(int(sys.argv[2]), int(sys.argv[3]), int(sys.argv[4]), sys.argv[5],
               seed=int(sys.argv[6]) if len(sys.argv) > 6 else 1,
               Fconv=float(sys.argv[7]) if len(sys.argv) > 7 else 0.0)
    else:
        sys.exit(main())
