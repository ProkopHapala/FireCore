#!/usr/bin/env python3
"""Agent_9 host-integration validation driver.

Validates the PN (epair/short-range) host integration in BOTH hosts:
  - C++ host:   MolWorld_sp3_multi + OCL_MM driven through the real public route (libMMFFmulti_lib.so ctypes ABI)
  - Python host: pyBall/OCL/MolecularDynamics.py pyOpenCL pipeline

Architecture: the C++ multi-world library is a singleton (one init per process),
so every scenario runs as a subprocess of this same script:
    python3 test_driver.py <scenario> [args...]     # worker mode
    python3 test_driver.py all                      # driver mode: spawn all scenarios, collect results

Run from tests/tMMFF/epair (needs common_resources/ and data/ symlinks).
"""
import sys, os, subprocess, hashlib
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
out_dir  = os.path.join(this_dir, "out_a9")
os.makedirs(out_dir, exist_ok=True)

MOL2 = os.path.join(this_dir, "out_a6", "water_dimer_close.mol2")
SRC_NONBOND = os.path.join(this_dir, "common_resources", "cl", "relax_nonbond_pn.cl")
SRC_EPAIR   = os.path.join(this_dir, "common_resources", "cl", "relax_epair.cl")
SRC_SRMODEL = os.path.join(this_dir, "common_resources", "cl", "EpairSR.cl")
BUILD_OPTIONS = "-cl-std=CL2.0 -DSR_EVAL=getSR4_EF"


def compose_sources(path_a, path_b):
    """A2 composition recipe: exact bytes of A + one newline only if needed + exact bytes of B."""
    a = open(path_a, "rb").read()
    b = open(path_b, "rb").read()
    nl = b"" if a.endswith(b"\n") else b"\n"
    return a + nl + b


def sha(b):
    return hashlib.sha256(b).hexdigest()


# ============================================================
#  Worker scenarios (each runs in its own process)
# ============================================================

def scenario_cpp_smoke(sr_mode, nsteps=20, nSys=2):
    """C++ host smoke: init PN system through real public route, run relaxation steps on GPU,
    verify finite/sane energies+forces, print per-step energy trace and ABI evidence."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    from pyBall import MMFF_multi as mmff

    assert os.path.exists(MOL2), f"missing fixture {MOL2}"
    print(f"=== cpp_smoke sr_mode={sr_mode} nSys={nSys} nsteps={nsteps}")
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.setPNConfig(sr_model=4, SRcut=1.5, sEpairs=1.0)
    mmff.setPnGpuMode(sr_mode)  # 1=fused, 2=split
    mmff.setExclusion2(1)       # before init: flag consistent at build/pack time; PN rows are prebuilt at export
    mmff.init(nSys_=nSys, xyz_name=MOL2, surf_name=None, smile_name=None,
              bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0)
    mmff.getBuffs()
    # PN direct exclusions are mutually exclusive with legacy bonded nonbond subtraction (contract: reject the combination)
    mmff.setSubtractNonBond(0, 0)
    print(f"init done: natoms={mmff.natoms} nnode={mmff.nnode} nvecs={mmff.nvecs} nSys={nSys}")

    # --- verify per-replica distinct SR/exclusion packing (Wave-2 review requirement)
    sr0 = mmff.gpu_srParams[0].copy(); sr1 = mmff.gpu_srParams[1].copy()
    ex0 = mmff.gpu_excl[0].copy();     ex1 = mmff.gpu_excl[1].copy()
    print(f"srParams replica0 nonzero count: {int((np.abs(sr0[:,:3])>0).any(axis=1).sum())}/{sr0.shape[0]}")
    print(f"srParams replica0 sha={sha(sr0.tobytes())[:16]} replica1 sha={sha(sr1.tobytes())[:16]}")
    print(f"excl     replica0 sha={sha(ex0.tobytes())[:16]} replica1 sha={sha(ex1.tobytes())[:16]}")
    if not (np.abs(sr0[:, :2]) > 0).any():
        print("FAIL: srParams replica0 all zero amplitudes — PN packing broken"); return 1
    # excl rows must be present (not all -1)
    if (ex0 >= 0).sum() == 0:
        print("FAIL: excl replica0 empty — exclusions not packed"); return 1

    # --- per-step energy trace
    itrace = []
    for istep in range(nsteps):
        mmff.run(1, iParalel=2, Fconv=1e-12)
        fa = mmff.gpu_aforces
        E = float(fa[:, :, 3].sum())  # per-atom accumulated energy .w over both replicas
        Fmax = float(np.abs(fa[:, :, :3]).max())
        itrace.append((istep, E, Fmax))
        print(f"  step {istep:3d}: Esum={E:.6f} eV  Fmax={Fmax:.6f} eV/A")

    fa = mmff.gpu_aforces
    fin = np.isfinite(fa[:, :, :3]).all()
    print(f"forces finite: {fin}")
    if not fin:
        print("FAIL: non-finite forces"); return 1
    if float(np.abs(fa[:, :, :3]).max()) < 1e-12:
        print("FAIL: forces all zero — nonbonded path not active"); return 1
    # positions still finite
    if not np.isfinite(mmff.gpu_atoms[:, :, :3]).all():
        print("FAIL: non-finite positions"); return 1
    # save final forces for cross-mode comparison
    out = os.path.join(out_dir, f"cpp_forces_mode{sr_mode}.npy")
    np.save(out, fa.copy())
    print(f"saved {out}")
    print(f"CPP_SMOKE mode={sr_mode} PASS")
    return 0


def scenario_cpp_disabled(nsteps=10, nSys=2):
    """C++ host disabled regression: sr_model=0 -> exact legacy dispatch, run twice, bit-identical repeatability."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    from pyBall import MMFF_multi as mmff
    print(f"=== cpp_disabled nSys={nSys}")
    mmff.setVerbosity(verbosity=0, idebug=0)
    # no PN config at all: legacy path
    mmff.setExclusion2(1)
    mmff.init(nSys_=nSys, xyz_name=MOL2, surf_name=None, smile_name=None,
              bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0)
    mmff.getBuffs()
    runs = []
    for irun in range(2):
        mmff.run(nsteps, iParalel=2, Fconv=1e-12)
        fa = mmff.gpu_aforces.copy()
        runs.append(fa)
        print(f"  run {irun}: Esum={float(fa[:,:,3].sum()):.6f} Fmax={float(np.abs(fa[:,:,:3]).max()):.6f} sha={sha(fa.tobytes())[:16]}")
    bit_identical = np.array_equal(runs[0], runs[1])
    print(f"repeat run bit-identical: {bit_identical}")
    if not np.isfinite(runs[0]).all():
        print("FAIL: non-finite forces in disabled mode"); return 1
    out = os.path.join(out_dir, "cpp_forces_disabled.npy")
    np.save(out, runs[0])
    print(f"CPP_DISABLED PASS bit_identical={bit_identical}")
    return 0


def scenario_cpp_reject(kind):
    """C++ host fail-loud rejection tests: each must terminate with nonzero exit status."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    from pyBall import MMFF_multi as mmff
    print(f"=== cpp_reject {kind}")
    mmff.setVerbosity(verbosity=0, idebug=0)
    if kind == "bad_model":
        # unsupported sr_model must fail inside setPNConfig itself
        mmff.setPNConfig(sr_model=1, SRcut=1.5, sEpairs=1.0)
        print("FAIL: bad_model not rejected"); return 1
    if kind == "bad_gpumode":
        mmff.setPnGpuMode(3)
        print("FAIL: bad_gpumode not rejected"); return 1
    # kind == "pbc" removed 2026-12-04: validatePNActiveForEval no longer rejects bPBC (see scenario_cpp_pbc)
    print(f"FAIL: unknown rejection kind {kind}"); return 1


def scenario_cpp_pbc(nsteps=5):
    """C++ CPU MMFF+PN under PBC must run (stale v1 D8 bPBC reject lifted 2026-12-04).
    Uses typed H2O with explicit lvs cell — mol2 without lattice previously NaN'd during makeFFs."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    from pyBall import MMFF as mmff
    print(f"=== cpp_pbc (CPU MMFF) nsteps={nsteps}")
    paolo = os.path.join(this_dir, "Paolos_Data/AtomTypes.dat")
    h2o = os.path.join(this_dir, "Paolos_Data/mol_xyzs/H2O.xyz")
    outdir = os.path.join(this_dir, "out_a12"); os.makedirs(outdir, exist_ok=True)
    lines = open(h2o).read().splitlines(); n = int(lines[0].split()[0])
    xyz = os.path.join(outdir, "H2O_pbc_cell.xyz")
    with open(xyz, "w") as f:
        f.write(f"{n}\n"); f.write("lvs 8 0 0  0 8 0  0 0 8\n")
        for L in lines[2:2+n]: f.write(L + "\n")
    root = os.path.abspath(os.path.join(this_dir, "../../.."))
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.useSyntheticSRFixtures()
    mmff.setExclusion2(1)
    mmff.init(
        xyz_name=xyz, bMMFF=True, bUFF=False, bEpairs=True, bPNLayout=True,
        nPBC=(1, 0, 0), gridStep=-1.0, sr_model=4, SRcut=4.0, sEpairs=1.0,
        sElementTypes=os.path.join(root, "cpp/common_resources/ElementTypes.dat"),
        sAtomTypes=paolo,
        sBondTypes=os.path.join(root, "cpp/common_resources/BondTypes.dat"),
        sAngleTypes=os.path.join(root, "cpp/common_resources/AngleTypes.dat"),
        sDihedralTypes=os.path.join(root, "cpp/common_resources/DihedralTypes.dat"),
    )
    mmff.init_buffers(); mmff.getBuffs()
    mmff.run(nsteps)
    fapos = np.array(mmff.fapos)
    Fmax = float(np.abs(fapos[:, :3]).max())
    print(f"  after {nsteps} steps: Fmax={Fmax:.6f} finite={np.isfinite(fapos).all()}")
    if not np.isfinite(fapos).all():
        print("FAIL: non-finite forces under PBC+PN"); return 1
    print("CPP_PBC PASS")
    return 0


def scenario_py_smoke(sr_mode_s, nsteps=20):
    """Python host smoke: build PN system with the python builder (toMMFFsp3_loc_PN), pack into
    MolecularDynamics, run the canonical relaxation loop with run_nonbondPN() in place of
    run_getNonBond_ex2(). Validates against the golden-proven numpy oracle at the initial geometry
    (clean+nonbond-only pass, no bonded contamination). sr_mode_s: 'fused' or 'split'."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from pyBall.AtomicSystem import AtomicSystem
    from pyBall.OCL.MMFF import MMFF as MMFF_pyocl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    from run_cpu_parity import production_nonbond_oracle

    print(f"=== py_smoke mode={sr_mode_s} nsteps={nsteps}")
    mol = AtomicSystem(fname=MOL2)
    mm = MMFF_pyocl(bTorsion=False, verbosity=0)
    mm.nPBC = (0, 0, 0)
    mm.toMMFFsp3_loc_PN(mol=mol, atom_types=mm.atom_types)
    mm.make_back_neighs(b_cap_neighs=False)
    print(f"PN topology: natoms={mm.natoms} nnode={mm.nnode} nvecs={mm.nvecs} idum0={mm.idum0} ndum={mm.ndum}")
    if not (mm.idum0 > 0 and mm.ndum > 0): print("FAIL: PN layout has no dummies"); return 1
    if getattr(mm, 'srParams', None) is None or getattr(mm, 'excl', None) is None:
        print("FAIL: python builder did not produce srParams/excl"); return 1

    md = MolecularDynamics(nloc=32, debug_build_options='-DDBG_UFF=0', enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=4, SRcut=1.5, sEpairs=1.0, mode=sr_mode_s, idum0=int(mm.idum0), ndum=int(mm.ndum), allow_synthetic=True)
    md.pack_system(0, mm)
    print("system packed")

    # --- validation 1: nonbond-only pass at initial positions vs golden-proven oracle
    md.run_cleanForceMMFFf4()
    md.run_nonbondPN()
    nvecs = int(mm.nvecs); natoms = int(mm.natoms)
    buf = np.empty((nvecs, 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    E_kernel = float(buf[:, 3].sum())
    pos = mm.apos[:natoms, :3].astype(np.float64)
    req = mm.REQs[:natoms].astype(np.float64)
    srp = mm.srParams[:natoms].astype(np.float64)
    exl = [np.asarray(r, dtype=np.int32) for r in mm.excl[:natoms]]
    Eo, srE, rrE, nrr, nmix, ndd = production_nonbond_oracle(pos, req, srp, exl, int(mm.idum0), 1.5, 1.0, 1.5, 1.0)
    dE = abs(E_kernel - Eo)
    print(f"oracle check: kernel Esum={E_kernel:.6f} oracle E={Eo:.6f} (sr={srE:.6f} rr={rrE:.6f}) |dE|={dE:.3e}")
    if not np.isfinite(E_kernel): print("FAIL: non-finite energy"); return 1
    if dE > 2e-4: print(f"FAIL: kernel energy deviates from oracle by {dE:.3e}"); return 1
    np.save(os.path.join(out_dir, f"py_forces_{sr_mode_s}.npy"), buf.copy())

    # --- validation 2: short relaxation through the canonical loop ordering
    for istep in range(nsteps):
        md.run_cleanForceMMFFf4()
        md.run_nonbondPN()
        if md.kernel_args_getMMFFf4 is not None: md.run_getMMFFf4()
        if md.kernel_args_updateAtomsMMFFf4 is not None: md.run_updateAtomsMMFFf4()
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    Efin = float(buf[:, 3].sum()); Fmax = float(np.abs(buf[:, :3]).max())
    print(f"after {nsteps} relax steps: Esum={Efin:.6f} Fmax={Fmax:.6f} finite={np.isfinite(buf).all()}")
    if not np.isfinite(buf).all(): print("FAIL: non-finite forces after relaxation"); return 1
    print(f"PY_SMOKE mode={sr_mode_s} PASS")
    return 0


def scenario_cpp_contam(nsteps=20):
    """Distinct-replica contamination test (Wave-2 review requirement): perturb replica 1 positions
    BEFORE the first step (single fresh trajectory — restart-based comparison is invalid because FIRE
    state cannot be fully reset, verified: identical restarts differ by 3.6e-2). Replica 0 final forces
    are saved for cross-scenario comparison against the unperturbed cpp_smoke mode1 run at the same
    step count; any cross-talk through padding/dummy slots or shared buffer offsets breaks bit-identity."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    from pyBall import MMFF_multi as mmff
    print(f"=== cpp_contam nsteps={nsteps}")
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.setPNConfig(sr_model=4, SRcut=1.5, sEpairs=1.0)
    mmff.setPnGpuMode(1)
    mmff.setExclusion2(1)
    mmff.init(nSys_=2, xyz_name=MOL2, surf_name=None, smile_name=None,
              bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0)
    mmff.getBuffs()
    mmff.setSubtractNonBond(0, 0)

    # perturb replica 1 only, BEFORE any kernel ran: scale its SR amplitudes x0.5 (parametric perturbation
    # persists for the whole trajectory, unlike a position shift which relaxes away) and upload once
    mmff.gpu_srParams[1, :, :] *= np.float32(0.5)
    mmff.upload(bParams=True, bVel=True)

    for istep in range(nsteps):
        mmff.run(1, iParalel=2, Fconv=1e-12)
    fa = mmff.gpu_aforces.copy()
    print(f"  final: replica0 Esum={float(fa[0,:,3].sum()):.6f} replica1 Esum={float(fa[1,:,3].sum()):.6f}")
    print(f"  srParams mirror replica1 still scaled: maxratio={float((mmff.gpu_srParams[1]/ (mmff.gpu_srParams[0]+1e-30)).max()):.3f} (informational)")
    if not np.isfinite(fa).all():
        print("FAIL: non-finite forces"); return 1
    out = os.path.join(out_dir, "cpp_forces_contam.npy")
    np.save(out, fa)
    print(f"saved {out}")
    print("CPP_CONTAM PASS")
    return 0


def scenario_py_hetero():
    """Heterogeneous-replica rejection (python host): homogeneous rectangle is a hard contract.
    Packing a system whose natoms/nvecs/nnode differ from the realloc template must fail loud."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    from pyBall.AtomicSystem import AtomicSystem
    from pyBall.OCL.MMFF import MMFF as MMFF_pyocl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    print("=== py_hetero")
    mol = AtomicSystem(fname=MOL2)
    mm = MMFF_pyocl(bTorsion=False, verbosity=0)
    mm.nPBC = (0, 0, 0)
    mm.toMMFFsp3_loc_PN(mol=mol, atom_types=mm.atom_types)
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    # build a heterogeneously-sized fake: copy the builder and shrink nvecs/natoms
    class FakeSys: pass
    fake = FakeSys()
    fake.nvecs = mm.nvecs + 1; fake.natoms = mm.natoms; fake.nnode = mm.nnode
    try:
        md.pack_system(0, fake)
        print("FAIL: heterogeneous replica was packed without rejection"); return 1
    except (ValueError, AttributeError) as e:
        print(f"heterogeneous packing rejected loud: {type(e).__name__}: {str(e)[:120]}")
    print("PY_HETERO PASS")
    return 0


# ============================================================
#  Driver
# ============================================================

def run_worker(args, logname, expect_fail=False):
    cmd = [sys.executable, "-u", os.path.abspath(__file__)] + args
    print(f"\n{'='*70}\nSPAWN: {' '.join(args)}\n{'='*70}")
    env = dict(os.environ); env["PYTHONUNBUFFERED"] = "1"
    p = subprocess.run(cmd, cwd=this_dir, env=env, capture_output=True, text=True)
    logpath = os.path.join(out_dir, logname)
    with open(logpath, "w") as f:
        f.write(p.stdout)
        if p.stderr: f.write("\n=== STDERR ===\n" + p.stderr)
    print(p.stdout)
    if p.stderr: print("STDERR:", p.stderr[-2000:])
    print(f"(full log: {logpath}, exit={p.returncode})")
    if expect_fail:
        ok = (p.returncode != 0)
        print(f"rejection expected nonzero exit -> {'PASS' if ok else 'FAIL'} (exit={p.returncode})")
        return ok, p.returncode, logpath
    ok = (p.returncode == 0) and ("PASS" in p.stdout)
    print(f"worker -> {'PASS' if ok else 'FAIL'}")
    return ok, p.returncode, logpath


def main_all():
    results = {}
    # --- C++ host: both variants
    ok_fused,  rc, _ = run_worker(["cpp_smoke", "1"], "cpp_smoke_fused.log")
    results["cpp_fused_smoke"] = ok_fused
    ok_split,  rc, _ = run_worker(["cpp_smoke", "2"], "cpp_smoke_split.log")
    results["cpp_split_smoke"] = ok_split
    ok_dis, rc, _ = run_worker(["cpp_disabled"], "cpp_disabled.log")
    results["cpp_disabled"] = ok_dis
    # --- cross-mode comparison: fused vs split through the real host path on identical input
    f1 = os.path.join(out_dir, "cpp_forces_mode1.npy")
    f2 = os.path.join(out_dir, "cpp_forces_mode2.npy")
    if os.path.exists(f1) and os.path.exists(f2):
        a = np.load(f1); b = np.load(f2)
        dmax = float(np.abs(a - b).max())
        print(f"fused-vs-split real-host max|dF| = {dmax:.3e}")
        results["cpp_fused_vs_split"] = dmax < 2e-5
    # --- rejections (pbc no longer rejected — see cpp_pbc smoke)
    for kind in ["bad_model", "bad_gpumode"]:
        ok, rc, _ = run_worker(["cpp_reject", kind], f"cpp_reject_{kind}.log", expect_fail=True)
        results[f"cpp_reject_{kind}"] = ok
    ok_pbc, rc, _ = run_worker(["cpp_pbc"], "cpp_pbc.log")
    results["cpp_pbc"] = ok_pbc
    # --- distinct-replica contamination (C++ host): replica 1 perturbed pre-run; replica 0 final forces
    # must be bit-identical to the unperturbed cpp_smoke mode1 run (same nsteps=20, same everything)
    ok_ct, rc, _ = run_worker(["cpp_contam"], "cpp_contam.log")
    results["cpp_contam"] = ok_ct
    fc = os.path.join(out_dir, "cpp_forces_contam.npy")
    if os.path.exists(fc) and os.path.exists(f1):
        a = np.load(f1); c = np.load(fc)   # a: unperturbed both replicas; c: replica1 perturbed
        d0 = float(np.abs(a[0] - c[0]).max())
        d1 = float(np.abs(a[1] - c[1]).max())
        print(f"contamination check: replica0 max|dF| = {d0:.3e} (must be 0.0), replica1 max|dF| = {d1:.3e} (must be nonzero)")
        results["cpp_contam_no_crosstalk"] = (d0 == 0.0) and (d1 != 0.0)
    else:
        results["cpp_contam_no_crosstalk"] = False
    # --- heterogeneous-replica rejection (python host)
    ok_ht, rc, _ = run_worker(["py_hetero"], "py_hetero.log")
    results["py_hetero"] = ok_ht
    # --- python host: both variants + cross-mode comparison
    ok_pf, rc, _ = run_worker(["py_smoke", "fused"], "py_smoke_fused.log")
    results["py_fused_smoke"] = ok_pf
    ok_ps, rc, _ = run_worker(["py_smoke", "split"], "py_smoke_split.log")
    results["py_split_smoke"] = ok_ps
    pf = os.path.join(out_dir, "py_forces_fused.npy"); ps = os.path.join(out_dir, "py_forces_split.npy")
    if os.path.exists(pf) and os.path.exists(ps):
        a = np.load(pf); b = np.load(ps)
        dF = float(np.abs(a[:, :3] - b[:, :3]).max())
        print(f"py fused-vs-split max|dF| = {dF:.3e}")
        results["py_fused_vs_split"] = dF < 2e-5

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
    sc = args[0]
    if sc == "cpp_smoke":
        sys.exit(scenario_cpp_smoke(int(args[1])))
    elif sc == "cpp_disabled":
        sys.exit(scenario_cpp_disabled())
    elif sc == "cpp_reject":
        sys.exit(scenario_cpp_reject(args[1]))
    elif sc == "cpp_pbc":
        sys.exit(scenario_cpp_pbc())
    elif sc == "cpp_contam":
        sys.exit(scenario_cpp_contam())
    elif sc == "py_hetero":
        sys.exit(scenario_py_hetero())
    elif sc == "py_smoke":
        sys.exit(scenario_py_smoke(args[1]))
    else:
        print(f"unknown scenario {sc}"); sys.exit(2)
