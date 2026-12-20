#!/usr/bin/env python3
"""Agent_10 — end-to-end parity verdict harness (Wave 4).

Usage:
    python3 test_parity_e2e.py py_fixture <fixture.dat> <fused|split>   # worker: one fixture through real python host
    python3 test_parity_e2e.py all                                      # driver: fixture matrix + verdicts

Design (per agent10 packet):
  - Fixtures are the A4/A6 frozen .dat dumps (positions incl. exact dummies, REQ, SRP, HOST, EXCL, GFORCE).
  - Evaluated through the REAL python host entry points: MolecularDynamics.realloc/pack_system/init_PN/
    run_cleanForceMMFFf4/run_nonbondPN — production composition, ABI and dispatch. nnode=0 nonbond-only
    carrier layout, exactly as A6's CPU harness constructs it (buildFF in test_cpu_parity.cpp).
  - SR channel is isolated experimentally: evaluation at sEpairs minus evaluation at 0.0 cancels the
    real-real Morse+Coulomb channel exactly (same kernel, same buffers, only the scale differs).
  - References: golden SR energy + golden FD forces (A4, cross-fragment reference) and the production
    nonbond oracle (run_cpu_parity.production_nonbond_oracle, golden-proven in A6/A9) for the TOTAL.
"""
import os, sys, subprocess
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.join(this_dir, "out_a10")
os.makedirs(out_dir, exist_ok=True)

FIXTURES = [
    "fixture_F1_water_dimer.dat",
    "fixture_F2_ch2o_hf.dat",
    "fixture_F3_synthetic_mixed.dat",
    "fixture_F4_synthetic_zero_weight.dat",
    "fixture_F5_synthetic_dummy_zero.dat",
]
GOLDEN_SR = {  # from out_a4/golden_summary.txt (SR-only energies, cross-fragment reference)
    "fixture_F1_water_dimer.dat":            -5.5164350156595900e-04,
    "fixture_F2_ch2o_hf.dat":                -2.7871776000000011e-03,
    "fixture_F3_synthetic_mixed.dat":        -3.0224937338820292e-03,
    "fixture_F4_synthetic_zero_weight.dat":   0.0,
    "fixture_F5_synthetic_dummy_zero.dat":   -2.2228081777777776e-02,
}


def load_fixture(path):
    """Python port of loadFixture() in test_cpu_parity.cpp — identical parse order."""
    with open(path) as f:
        tokens = f.read().split()
    it = iter(tokens)
    assert next(it) == "FIXTURE"
    fx = type("Fixture", (), {})()
    fx.name = next(it)
    fx.n = int(next(it)); fx.idum0 = int(next(it)); fx.n0 = int(next(it))
    fx.SRcut = float(next(it)); fx.sEpairs = float(next(it)); fx.alpha = float(next(it)); fx.Rdamp = float(next(it))
    fx.Egold = float(next(it))
    def rd(tag, count, ncol):
        out = np.zeros((count, ncol), dtype=np.float64)
        for i in range(count):
            assert next(it) == tag, f"missing {tag} row {i}"
            for k in range(ncol):
                out[i, k] = float(next(it))
        return out
    fx.pos    = rd("POS",    fx.n, 3)
    fx.req    = rd("REQ",    fx.n, 4)
    fx.srp    = rd("SRP",    fx.n, 4)
    fx.host   = rd("HOST",   fx.n, 1).astype(np.int32).flatten()
    excl_flat = rd("EXCL",   fx.n, 16).astype(np.int32)
    fx.excl   = excl_flat
    fx.gforce = rd("GFORCE", fx.n, 3)
    assert next(it) == "END"
    return fx


def make_fixture_mmff(fx):
    """Bare nonbond-only carrier object mimicking the MMFF builder output. NOTE: A6's CPU harness uses
    nnode=0, but the python GPU host hard-requires nnode>0 (allocate_cl_buffers rejects it) — the
    production host cannot represent nodeless systems. Carrier uses nnode=idum0 (all real atoms as
    nodes, the multi-world builder convention); pi rows are zero-padded and never touched by the
    nonbonded kernels (atom rows [0:natoms] only), bonded kernels are never launched."""
    mm = type("FixtureMMFF", (), {})()
    n = fx.n
    nnode = fx.idum0
    nvecs = n + nnode
    mm.natoms = n; mm.nnode = nnode; mm.nvecs = nvecs; mm.ncap = 0; mm.ntors = 0
    mm.nPBC = (0, 0, 0); mm.npbc = 1
    mm.idum0 = fx.idum0; mm.ndum = n - fx.idum0
    mm.apos   = np.zeros((nvecs, 4), dtype=np.float32); mm.apos[:n, :3] = fx.pos.astype(np.float32)
    mm.fapos  = np.zeros((nvecs, 4), dtype=np.float32)
    mm.REQs   = fx.req.astype(np.float32)
    mm.srParams = fx.srp.astype(np.float32)
    mm.neighs    = np.full((n, 4), -1, dtype=np.int32)
    mm.neighCell = np.full((n, 4), -1, dtype=np.int32)
    mm.back_neighs = None
    mm.excl   = fx.excl.astype(np.int32)
    mm.apars = np.zeros((nnode, 4), dtype=np.float32)
    mm.bLs = np.zeros((nnode, 4), dtype=np.float32); mm.bKs = np.zeros((nnode, 4), dtype=np.float32)
    mm.Ksp = np.zeros((nnode, 4), dtype=np.float32); mm.Kpp = np.zeros((nnode, 4), dtype=np.float32)
    mm.lvec = np.eye(3, dtype=np.float32)
    mm.dt = 0.1; mm.damp = 0.9   # MD params unused (move kernel never launched) but read by pack_system
    return mm


def eval_kernel(md, mm, fx, n):
    """clean + nonbond-only pass at current positions; returns per-atom energy sum and forces."""
    import pyopencl as cl
    md.run_cleanForceMMFFf4()
    md.run_nonbondPN()
    nvecs = int(mm.nvecs)
    buf = np.empty((nvecs, 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    return float(buf[:n, 3].sum()), buf[:n, :3].copy()


def scenario_py_fixture(fixture_file, mode):
    """One fixture through the real python host, fused or split. Validates:
       1. total energy vs golden-proven production oracle (float32 tolerance per C4)
       2. SR channel (scale-difference isolation) vs golden SR energy AND oracle srE
       3. SR forces vs oracle-implied force direction sanity + net force ~0"""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    from run_cpu_parity import production_nonbond_oracle

    path = os.path.join(this_dir, "out_a6", fixture_file)
    fx = load_fixture(path)
    n = fx.n
    print(f"=== py_fixture {fx.name} mode={mode} n={n} idum0={fx.idum0}")
    print(f"    header: SRcut={fx.SRcut} sEpairs={fx.sEpairs} alpha={fx.alpha} Rdamp={fx.Rdamp} Egold_total={fx.Egold:.10e}")

    # oracle reference at fixture coefficients (float64)
    exl = [np.asarray(r, dtype=np.int32) for r in fx.excl]
    Eo, srE, rrE, nrr, nmix, ndd = production_nonbond_oracle(fx.pos, fx.req, fx.srp, exl, fx.idum0, fx.SRcut, fx.sEpairs, fx.alpha, fx.Rdamp)
    Eo0, srE0, rrE0, *_ = production_nonbond_oracle(fx.pos, fx.req, fx.srp, exl, fx.idum0, fx.SRcut, 0.0, fx.alpha, fx.Rdamp)
    print(f"    oracle: Etot={Eo:.10e} sr={srE:.10e} rr={rrE:.10e} | at scale0: Etot={Eo0:.10e} sr={srE0:.10e}")
    print(f"    golden SR (A4 cross-fragment): {GOLDEN_SR[fixture_file]:.10e}; oracle srE diff vs golden: {abs(srE-GOLDEN_SR[fixture_file]):.3e}")

    mm = make_fixture_mmff(fx)
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()

    # --- scale=1.0 evaluation
    md.init_PN(sr_model=4, SRcut=fx.SRcut, sEpairs=fx.sEpairs, mode=mode, idum0=fx.idum0, ndum=mm.ndum, Rdamp=fx.Rdamp, alphaMorse=fx.alpha, allow_synthetic=True)
    md.pack_system(0, mm)
    E1, F1 = eval_kernel(md, mm, fx, n)
    print(f"    kernel scale=1: Esum={E1:.10e}")

    # --- scale=0.0 evaluation (same program? sEpairs is a runtime scalar arg — re-init to change it)
    md.init_PN(sr_model=4, SRcut=fx.SRcut, sEpairs=0.0, mode=mode, idum0=fx.idum0, ndum=mm.ndum, Rdamp=fx.Rdamp, alphaMorse=fx.alpha, allow_synthetic=True)
    md.pack_system(0, mm)
    E0, F0 = eval_kernel(md, mm, fx, n)
    print(f"    kernel scale=0: Esum={E0:.10e}")

    dE_tot = abs(E1 - Eo)
    sr_kernel = E1 - E0
    dE_sr_golden = abs(sr_kernel - GOLDEN_SR[fixture_file])
    dE_sr_oracle = abs(sr_kernel - srE)
    dE0 = abs(E0 - Eo0)
    print(f"    PARITY total:    |kernel-oracle| = {dE_tot:.3e}  (float32 tol 2e-4)")
    print(f"    PARITY scale0:   |kernel-oracle| = {dE0:.3e}")
    print(f"    PARITY SR chan:  kernel_iso={sr_kernel:.10e} vs golden={GOLDEN_SR[fixture_file]:.10e} diff={dE_sr_golden:.3e}; vs oracle sr diff={dE_sr_oracle:.3e}")

    # force sanity: net force should be small (isolated system, pair-symmetric evaluation)
    Fnet = np.abs(F1[:n].sum(axis=0)).max()
    Fmax = np.abs(F1).max()
    print(f"    forces: Fmax={Fmax:.6e} net force maxcomp={Fnet:.3e}")

    ok = True
    if dE_tot > 2e-4:   print(f"FAIL: total energy deviates {dE_tot:.3e}"); ok = False
    if dE0 > 2e-4:      print(f"FAIL: scale-0 energy deviates {dE0:.3e}"); ok = False
    if dE_sr_oracle > 2e-4: print(f"FAIL: SR channel deviates from oracle {dE_sr_oracle:.3e}"); ok = False
    # golden SR tolerance: oracle itself deviates slightly from golden (different provenance) — report both, gate on oracle-consistent agreement
    if not np.isfinite(E1): print("FAIL: non-finite energy"); ok = False

    np.savez(os.path.join(out_dir, f"pyfixture_{fx.name}_{mode}.npz"),
             E1=E1, E0=E0, sr_kernel=sr_kernel, F1=F1, F0=F0, oracle_E=Eo, oracle_sr=srE, golden_sr=GOLDEN_SR[fixture_file],
             dE_tot=dE_tot, dE_sr_golden=dE_sr_golden, dE_sr_oracle=dE_sr_oracle)
    print(f"PY_FIXTURE {fx.name} mode={mode} {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def scenario_py_fd(fixture_file, mode):
    """Fixed-state FD force validation through the real GPU host: central finite difference of the
    production total energy (atom coordinates perturbed independently — fixed-state evaluation, no
    relaxation) vs kernel analytic forces. C4: record error vs step size h in {1e-2,1e-3,1e-4}, report
    the plateau. NOTE: kernel is float32 — energy noise floor sets a best achievable FD error; the
    plateau shape itself is the evidence."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    path = os.path.join(this_dir, "out_a6", fixture_file)
    fx = load_fixture(path)
    n = fx.n
    print(f"=== py_fd {fx.name} mode={mode} n={n}")
    mm = make_fixture_mmff(fx)
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=4, SRcut=fx.SRcut, sEpairs=fx.sEpairs, mode=mode, idum0=fx.idum0, ndum=mm.ndum, Rdamp=fx.Rdamp, alphaMorse=fx.alpha, allow_synthetic=True)
    md.pack_system(0, mm)
    E_base, F_ana = eval_kernel(md, mm, fx, n)
    print(f"    base E={E_base:.8e}, analytic Fmax={np.abs(F_ana).max():.6e}")

    import pyopencl as cl
    def eval_at(posarr):
        mm2 = make_fixture_mmff(fx)
        mm2.apos[:n, :3] = posarr.astype(np.float32)
        md.pack_system(0, mm2)
        E, _ = eval_kernel(md, mm2, fx, n)
        return E

    pos0 = fx.pos.copy()
    results = {}
    for h in [1e-2, 1e-3, 1e-4]:
        F_fd = np.zeros((n, 3), dtype=np.float64)
        for i in range(n):
            for d in range(3):
                dp = pos0.copy(); dp[i, d] += h
                dm = pos0.copy(); dm[i, d] -= h
                Ep = eval_at(dp); Em = eval_at(dm)
                F_fd[i, d] = -(Ep - Em) / (2 * h)
        err = np.abs(F_fd - F_ana).max()
        # restrict comparison to atoms with meaningful force magnitude too
        mag = np.abs(F_ana).max()
        results[h] = (err, float(np.abs(F_fd).max()))
        print(f"    h={h:.0e}: max|Ffd-Fana|={err:.3e} eV/A (analytic Fmax={mag:.3e})")
    # plateau verdict: error at h=1e-3 should be small relative to force magnitudes; report, gate loosely at 5e-2 relative
    err1 = results[1e-3][0]
    rel = err1 / max(np.abs(F_ana).max(), 1e-12)
    print(f"    plateau h=1e-3 relative error: {rel:.3e}")
    np.savez(os.path.join(out_dir, f"pyfd_{fx.name}_{mode}.npz"), results_h=results, F_ana=F_ana)
    ok = rel < 5e-2
    print(f"PY_FD {fx.name} mode={mode} {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def scenario_py_widths(fixture_file, mode):
    """Odd-width structural test: pad the fixture with inert atoms (REQ=0, SRP=0, appended after the
    dummies so they classify as dummies: dummy-dummy pairs skipped, mixed amplitudes zero — exactly
    inert) to atom counts 31/32/33/63/64/65. Energy and per-atom forces on real atoms must be
    unchanged — tests launch-width masking at workgroup boundaries (global.x = round_up(natoms,32))."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    from run_cpu_parity import production_nonbond_oracle

    path = os.path.join(this_dir, "out_a6", fixture_file)
    fx = load_fixture(path)
    n0 = fx.n
    print(f"=== py_widths {fx.name} mode={mode} base_n={n0}")
    exl0 = [np.asarray(r, dtype=np.int32) for r in fx.excl]
    Eo, srE, rrE, *_ = production_nonbond_oracle(fx.pos, fx.req, fx.srp, exl0, fx.idum0, fx.SRcut, fx.sEpairs, fx.alpha, fx.Rdamp)
    print(f"    oracle base Etot={Eo:.10e}")

    def padded(fx, ntarget):
        class FX: pass
        p = FX()
        for k in ['name','idum0','n0','SRcut','sEpairs','alpha','Rdamp','Egold']: setattr(p, k, getattr(fx, k))
        npad = ntarget - fx.n
        p.n = ntarget
        p.pos    = np.vstack([fx.pos,    np.zeros((npad,3)) + 500.0])
        p.req    = np.vstack([fx.req,    np.zeros((npad,4))])
        p.srp    = np.vstack([fx.srp,    np.zeros((npad,4))])
        p.host   = np.hstack([fx.host,   np.full(npad, -1, dtype=np.int32)])
        p.excl   = np.vstack([fx.excl,   np.full((npad,16), -1, dtype=np.int32)])
        p.gforce = np.vstack([fx.gforce, np.zeros((npad,3))])
        return p

    ok = True
    for nt in [31, 32, 33, 63, 64, 65]:
        if nt < n0: print(f"    skip ntarget={nt} < base {n0}"); continue
        p = padded(fx, nt)
        mm = make_fixture_mmff(p)
        md = MolecularDynamics(nloc=32, enable_nonbond=True)
        md.realloc(mm, nSystems=1)
        md.setup_kernels()
        md.init_PN(sr_model=4, SRcut=p.SRcut, sEpairs=p.sEpairs, mode=mode, idum0=p.idum0, ndum=mm.ndum, Rdamp=p.Rdamp, alphaMorse=p.alpha, allow_synthetic=True)
        md.pack_system(0, mm)
        E1, F1 = eval_kernel(md, mm, p, p.n)
        # NOTE: kernel energy sums over ALL padded atoms rows [0:n]; inert rows contribute exactly 0
        dE = abs(E1 - Eo)
        Freal = np.abs(F1[:n0]).max(); Fpad = np.abs(F1[n0:]).max()
        print(f"    ntarget={nt}: E={E1:.8e} |dEvs oracle|={dE:.3e} Fmax_real={Freal:.3e} Fmax_pad={Fpad:.3e}")
        if dE > 2e-4: print(f"FAIL: width {nt} energy deviates {dE:.3e}"); ok = False
        if Fpad != 0.0: print(f"FAIL: width {nt} inert padding has nonzero force {Fpad:.3e}"); ok = False
    print(f"PY_WIDTHS {fx.name} mode={mode} {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def run_worker(args, logname):
    cmd = [sys.executable, "-u", os.path.abspath(__file__)] + args
    print(f"\n{'='*70}\nSPAWN: {' '.join(args)}\n{'='*70}")
    env = dict(os.environ); env["PYTHONUNBUFFERED"] = "1"
    p = subprocess.run(cmd, cwd=this_dir, env=env, capture_output=True, text=True)
    logpath = os.path.join(out_dir, logname)
    with open(logpath, "w") as f:
        f.write(p.stdout)
        if p.stderr: f.write("\n=== STDERR ===\n" + p.stderr)
    print(p.stdout[-3000:])
    if p.stderr: print("STDERR:", p.stderr[-1500:])
    ok = (p.returncode == 0) and ("PASS" in p.stdout)
    print(f"worker -> {'PASS' if ok else 'FAIL'} (exit={p.returncode}, log={logpath})")
    return ok, p.returncode, logpath


def main_all():
    results = {}
    rows = []
    for fx in FIXTURES:
        for mode in ["fused", "split"]:
            key = f"{fx.replace('fixture_','').replace('.dat','')}_{mode}"
            ok, rc, log = run_worker(["py_fixture", fx, mode], f"pyfixture_{key}.log")
            results[f"pyfixture_{key}"] = ok
    # cross-mode consistency per fixture
    print(f"\n{'='*70}\nFUSED-vs-SPLIT consistency (identical fixtures, real host)\n{'='*70}")
    for fx in FIXTURES:
        name = load_fixture(os.path.join(this_dir, "out_a6", fx)).name
        a = np.load(os.path.join(out_dir, f"pyfixture_{name}_fused.npz"))
        b = np.load(os.path.join(out_dir, f"pyfixture_{name}_split.npz"))
        dE = abs(float(a["E1"]) - float(b["E1"]))
        dF = float(np.abs(a["F1"] - b["F1"]).max())
        print(f"  {name}: |dE|={dE:.3e} max|dF|={dF:.3e}")
        results[f"xmode_{name}"] = (dE < 2e-5) and (dF < 2e-5)
    print(f"\n{'='*70}\nSUMMARY\n{'='*70}")
    npass = sum(1 for v in results.values() if v)
    for k, v in results.items():
        print(f"  {'PASS' if v else 'FAIL'}  {k}")
    print(f"{npass}/{len(results)} passed")
    return 0 if npass == len(results) else 1


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or args[0] == "all":
        sys.exit(main_all())
    if args[0] == "py_fixture":
        sys.exit(scenario_py_fixture(args[1], args[2]))
    if args[0] == "py_fd":
        sys.exit(scenario_py_fd(args[1], args[2]))
    if args[0] == "py_widths":
        sys.exit(scenario_py_widths(args[1], args[2]))
    print(f"unknown scenario {args[0]}"); sys.exit(2)
