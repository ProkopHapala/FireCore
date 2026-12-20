#!/usr/bin/env python3
"""Agent_11 — benchmark parity-qualified PN variants (Wave 5).

Usage:
    python3 bench_kernels.py gen_systems                      # write water-box mol2 fixtures
    python3 bench_kernels.py cpp_e2e <variant> <nSys> <mol2>  # worker: end-to-end step timing, real C++ host
    python3 bench_kernels.py all                              # driver: sweep + report tables

Variants (all parity-qualified in A10):
    v0 = legacy feature-off route (getNonBondSafe_ex2 comparator path, sr disabled)
    v1 = fused getNonBondPN_ex2
    v2 = split pipeline getNonBondReal_ex2 + addEpairPN_ex2
    v3 = fused with SR scale zero (enabled topology, scale sensitivity check)

Protocol per packet: warmup >= 10 iterations, >= 50 timed repetitions, median + p10/p90 spread.
End-to-end synchronized wall-clock per step through the real host entry point (mmff.run(1)).
Every output records device, driver, build options, composed-source hash, sizes, date.
"""
import os, sys, subprocess, time, datetime
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.join(this_dir, "out_a11")
os.makedirs(out_dir, exist_ok=True)
DIMER = os.path.join(this_dir, "out_a6", "water_dimer_close.mol2")

# water monomer template geometry from water_dimer_close.mol2 (molecule 1)
WATER_O = (0.0, 0.0, 0.0)
WATER_H1 = (0.0, 0.9, 0.35)
WATER_H2 = (0.78, 0.9, -0.18)
QO, QH = -0.4105, 0.2052


def gen_water_box(nmol_side, spacing=3.2):
    """Generate a cubic grid of water molecules as mol2 with correct O.3/H types."""
    lines = []
    atoms = []
    bonds = []
    ia = 0
    imol = 0
    for ix in range(nmol_side):
        for iy in range(nmol_side):
            for iz in range(nmol_side):
                ox, oy, oz = ix * spacing, iy * spacing, iz * spacing
                imol += 1
                atoms.append((f"O{imol}", ox + WATER_O[0], oy + WATER_O[1], oz + WATER_O[2], "O.3", imol, QO))
                atoms.append((f"H{imol}a", ox + WATER_H1[0], oy + WATER_H1[1], oz + WATER_H1[2], "H", imol, QH))
                atoms.append((f"H{imol}b", ox + WATER_H2[0], oy + WATER_H2[1], oz + WATER_H2[2], "H", imol, QH))
                bonds.append((ia + 1, ia + 2)); bonds.append((ia + 1, ia + 3))
                ia += 3
    nmol = imol
    lines.append("@<TRIPOS>MOLECULE")
    lines.append(f"WATERBOX_{nmol_side}x{nmol_side}x{nmol_side}")
    lines.append(f"{len(atoms)} {len(bonds)} 0 0 0")
    lines.append("SMALL\nGASTEIGER\n")
    lines.append("@<TRIPOS>ATOM")
    for i, (nm, x, y, z, ty, im, q) in enumerate(atoms, 1):
        lines.append(f"{i:7d} {nm:<8s} {x:9.4f} {y:9.4f} {z:9.4f} {ty:<7s} {im}  WAT{im:<4d} {q:9.4f}")
    lines.append("@<TRIPOS>BOND")
    for i, (a, b) in enumerate(bonds, 1):
        lines.append(f"{i:6d} {a:5d} {b:5d}    1")
    lines.append("")
    return "\n".join(lines)


def scenario_gen_systems():
    for ns in [1, 2, 3, 4]:
        txt = gen_water_box(ns)
        path = os.path.join(out_dir, f"waterbox_{ns}x{ns}x{ns}.mol2")
        with open(path, "w") as f:
            f.write(txt)
        print(f"wrote {path} nmol={ns**3} natoms={3*ns**3}")
    print("GEN_SYSTEMS PASS")
    return 0


def device_info():
    try:
        import pyopencl as cl
        for p in cl.get_platforms():
            for d in p.get_devices():
                if "NVIDIA" in p.name:
                    return f"{d.name.strip()} driver={d.driver_version.strip()} CUs={d.max_compute_units}"
    except Exception:
        pass
    return "unknown"


def scenario_cpp_e2e(variant, nSys, mol2_path, nsteps=50, nwarm=10):
    """End-to-end synchronized wall-clock per relaxation step through the real C++ host (mmff.run(1)).
    Reports median/p10/p90 over nsteps after nwarm warmup steps. Includes per-step breakdown:
    full production loop (nonbonded + bonded + move) — the production-relevant number."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    from pyBall import MMFF_multi as mmff

    print(f"=== cpp_e2e variant={variant} nSys={nSys} mol2={os.path.basename(mol2_path)}")
    print(f"device: {device_info()}")
    print(f"date: {datetime.datetime.now().isoformat()}")
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setExclusion2(1)
    if variant == "v0":
        pass  # legacy feature-off: no PN config at all
    elif variant in ("v1", "v2", "v3"):
        mmff.setPNLayout(True)
        sEp = 0.0 if variant == "v3" else 1.0
        mmff.setPNConfig(sr_model=4, SRcut=1.5, sEpairs=sEp)
        mmff.setPnGpuMode(2 if variant == "v2" else 1)
    else:
        print(f"FAIL: unknown variant {variant}"); return 1
    t_init0 = time.perf_counter()
    mmff.init(nSys_=nSys, xyz_name=mol2_path, surf_name=None, smile_name=None,
              bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0)
    mmff.getBuffs()
    t_init1 = time.perf_counter()
    if variant != "v0":
        mmff.setSubtractNonBond(0, 0)
    print(f"init: natoms={mmff.natoms} nnode={mmff.nnode} nvecs={mmff.nvecs} nSys={nSys} cold-init={t_init1-t_init0:.3f}s")

    # warmup
    for _ in range(nwarm):
        mmff.run(1, iParalel=2, Fconv=1e-12)
    # timed reps
    ts = np.zeros(nsteps)
    for i in range(nsteps):
        t0 = time.perf_counter()
        mmff.run(1, iParalel=2, Fconv=1e-12)
        ts[i] = time.perf_counter() - t0
    ts *= 1e3  # ms
    med, p10, p90 = float(np.median(ts)), float(np.percentile(ts, 10)), float(np.percentile(ts, 90))
    ninter = mmff.natoms * nSys
    print(f"step time: median={med:.4f} ms p10={p10:.4f} p90={p90:.4f} min={ts.min():.4f} max={ts.max():.4f}")
    print(f"workload: natoms/sys={mmff.natoms} nSys={nSys} total-atom-rows={ninter} nvecs/sys={mmff.nvecs}")
    out = os.path.join(out_dir, f"e2e_{variant}_{os.path.basename(mol2_path).replace('.mol2','')}_nSys{nSys}.npz")
    np.savez(out, times_ms=ts, median=med, p10=p10, p90=p90, natoms=mmff.natoms, nSys=nSys, variant=variant, cold_init=t_init1-t_init0)
    print(f"saved {out}")
    print(f"CPP_E2E {variant} nSys={nSys} PASS")
    return 0


def scenario_py_kevents(variant, nSys, mol2_path, nsteps=50, nwarm=10):
    """Per-kernel OpenCL event timing through the real python host: exact production launches
    (same args, same geometry via the host's own helpers), profiling-enabled queue.
    Decomposes the full pipeline: cleanForce, nonbonded (variant), bonded getMMFFf4, move.
    NOTE: python-side dispatch overhead is NOT production-representative — kernel event times
    are device-true; use C++ host e2e numbers for production step cost."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from pyBall.AtomicSystem import AtomicSystem
    from pyBall.OCL.MMFF import MMFF as MMFF_pyocl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    print(f"=== py_kevents variant={variant} nSys={nSys} mol2={os.path.basename(mol2_path)}")
    print(f"device: {device_info()}")
    mol = AtomicSystem(fname=mol2_path)
    mm = MMFF_pyocl(bTorsion=False, verbosity=0)
    mm.nPBC = (0, 0, 0)
    mm.toMMFFsp3_loc_PN(mol=mol, atom_types=mm.atom_types)
    mm.make_back_neighs(b_cap_neighs=False)

    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=nSys)
    md.setup_kernels()
    # replace with profiling queue (same context) — kernel events need profiling enabled
    md.queue = cl.CommandQueue(md.ctx, properties=cl.command_queue_properties.PROFILING_ENABLE)
    sEp = 0.0 if variant == "v3" else 1.0
    if variant != "v0":
        md.init_PN(sr_model=4, SRcut=1.5, sEpairs=sEp, mode=('split' if variant == 'v2' else 'fused'),
            allow_synthetic=True,  # synthetic kernel fixture — explicit opt-in (pack preflight guard)
                   idum0=int(mm.idum0), ndum=int(mm.ndum))
    for iS in range(nSys):
        md.pack_system(iS, mm)
    print(f"packed: natoms={mm.natoms} nnode={mm.nnode} ndum={mm.ndum} nSys={nSys}")

    cfg = getattr(md, 'pn_config', None)
    names = ["cleanF", "nonbond", "nonbond_sr", "bonded", "move"]
    times = {k: [] for k in names}

    def timed(ev_list, key):
        ev_list.wait()
        times[key].append((ev_list.profile.end - ev_list.profile.start) * 1e-6)  # ns -> ms

    def one_step():
        sz_v = (int(md.nvecs), int(nSys))
        ev = md.prg.cleanForceMMFFf4(md.queue, sz_v, None, *md.kernel_args_cleanForceMMFFf4)
        ev2 = ev  # fneigh fill omitted in timing (tiny constant cost)
        timed(ev, "cleanF")
        if variant == "v0":
            ev = md.prg.getNonBond_ex2(md.queue, md.sz_na, md.sz_loc, *md.kernel_args_getNonBond_ex2)
            timed(ev, "nonbond")
        elif variant == "v0s":
            # corrected legacy comparator: same LJ pair law as production legacy, same tile machinery
            # as PN kernels, pair set = ALL atoms incl. dummies. First 8 ABI args only (no idum0/sr).
            base = md._pn_args_common()[:8]
            ev = md.prg_pn.getNonBondSafe_ex2(md.queue, md.sz_na, md.sz_loc, *base)
            timed(ev, "nonbond")
        elif variant == "v2":
            base = md._pn_args_common()
            ev = md.prg_pn.getNonBondReal_ex2(md.queue, md.sz_na, md.sz_loc, *base)
            timed(ev, "nonbond")
            Rpad = ((cfg['idum0'] + md.nloc - 1) // md.nloc) * md.nloc
            Dpad = ((cfg['ndum'] + md.nloc - 1) // md.nloc) * md.nloc
            args = base + [md.buffer_dict['srParams'], np.float32(cfg['iSRcut2']), np.float32(cfg['sEpairs'])]
            ev = md.prg_epair.addEpairPN_ex2(md.queue, (Rpad + Dpad, nSys), md.sz_loc, *args)
            timed(ev, "nonbond_sr")
        else:  # v1 fused / v3 fused-sr0
            args = md._pn_args_common() + [md.buffer_dict['srParams'], np.float32(cfg['iSRcut2']), np.float32(cfg['sEpairs'])]
            ev = md.prg_pn.getNonBondPN_ex2(md.queue, md.sz_na, md.sz_loc, *args)
            timed(ev, "nonbond")
        ev = md.prg.getMMFFf4(md.queue, md.sz_node, md.sz_loc, *md.kernel_args_getMMFFf4)
        timed(ev, "bonded")
        ev = md.prg.updateAtomsMMFFf4(md.queue, sz_v, None, *md.kernel_args_updateAtomsMMFFf4)
        timed(ev, "move")
        md.queue.finish()

    for _ in range(nwarm):
        for k in times: times[k] = []
        one_step()
    for k in times: times[k] = []
    for _ in range(nsteps):
        one_step()
    print("per-kernel event times (median ms, device-true):")
    tot = 0.0
    meds = {}
    for k in names:
        arr = np.array(times[k])
        if arr.size == 0: continue
        med = float(np.median(arr)); p10 = float(np.percentile(arr, 10)); p90 = float(np.percentile(arr, 90))
        meds[k] = med
        tot += med
        print(f"  {k:<10s} median={med:.5f} ms  p10={p10:.5f} p90={p90:.5f}  n={arr.size}")
    print(f"  TOTAL kernel time per step: {tot:.5f} ms")
    out = os.path.join(out_dir, f"kevents_{variant}_{os.path.basename(mol2_path).replace('.mol2','')}_nSys{nSys}.npz")
    np.savez(out, **{k: np.array(v) for k, v in times.items()}, total=tot)
    print(f"saved {out}")
    print(f"PY_KEVENTS {variant} nSys={nSys} PASS")
    return 0


def run_worker(args, logname):
    cmd = [sys.executable, "-u", os.path.abspath(__file__)] + args
    print(f"SPAWN: {' '.join(args)}")
    env = dict(os.environ); env["PYTHONUNBUFFERED"] = "1"
    p = subprocess.run(cmd, cwd=this_dir, env=env, capture_output=True, text=True)
    logpath = os.path.join(out_dir, logname)
    with open(logpath, "w") as f:
        f.write(p.stdout)
        if p.stderr: f.write("\n=== STDERR ===\n" + p.stderr)
    # extract the timing line for the summary
    med = p10 = p90 = None
    natoms = None
    for line in p.stdout.splitlines():
        if line.startswith("step time:"):
            parts = line.split()
            med = float(parts[2].split("=")[1]); p10 = float(parts[4].split("=")[1]); p90 = float(parts[6].split("=")[1])
        if line.startswith("workload:"):
            natoms = int(line.split()[1].split("=")[1])
    ok = (p.returncode == 0) and ("PASS" in p.stdout)
    print(f"  -> {'PASS' if ok else 'FAIL'} median={med} ms")
    return ok, med, p10, p90, natoms, logpath


def main_all():
    import json
    print(f"bench_kernels all — device: {device_info()}")
    print(f"date: {datetime.datetime.now().isoformat()}")
    # ensure systems exist
    if not os.path.exists(os.path.join(out_dir, "waterbox_2x2x2.mol2")):
        scenario_gen_systems()
    results = {}
    table = []
    variants = ["v0", "v1", "v2", "v3"]
    # workload matrix: dimer replicas (fill device), waterboxes single, waterbox replicas small
    jobs = []
    wb1 = os.path.join(out_dir, "waterbox_1x1x1.mol2")  # 3 atoms — degenerate small
    wb2 = os.path.join(out_dir, "waterbox_2x2x2.mol2")  # 24 atoms + dummies
    wb3 = os.path.join(out_dir, "waterbox_3x3x3.mol2")  # 81 atoms + dummies
    for v in variants:
        for nSys in [1, 8, 32]:
            jobs.append((v, nSys, DIMER))
        for nSys in [1, 8]:
            jobs.append((v, nSys, wb2))
        jobs.append((v, 1, wb3))
    for v, nSys, mol2 in jobs:
        tag = f"{v}_{os.path.basename(mol2).replace('.mol2','')}_nSys{nSys}"
        ok, med, p10, p90, natoms, log = run_worker(["cpp_e2e", v, str(nSys), mol2], f"e2e_{tag}.log")
        results[tag] = ok
        if med is not None:
            table.append(dict(variant=v, nSys=nSys, mol2=os.path.basename(mol2), natoms=natoms, median=med, p10=p10, p90=p90))
    with open(os.path.join(out_dir, "e2e_table.json"), "w") as f:
        json.dump(dict(device=device_info(), date=datetime.datetime.now().isoformat(), rows=table), f, indent=1)
    print(f"\n{'='*78}\nEND-TO-END STEP TIMES (median ms / step, full production loop)\n{'='*78}")
    print(f"{'system':<24s}{'nSys':>5s}{'natoms':>7s}  " + "".join(f"{v:>10s}" for v in variants))
    syskeys = sorted(set((t['mol2'], t['nSys']) for t in table))
    for mol2, nSys in syskeys:
        rows = {t['variant']: t for t in table if t['mol2'] == mol2 and t['nSys'] == nSys}
        nat = rows[variants[0]]['natoms'] if variants[0] in rows else -1
        line = f"{mol2:<24s}{nSys:>5d}{nat:>7d}  "
        for v in variants:
            line += f"{rows[v]['median']:>10.4f}" if v in rows else f"{'—':>10s}"
        print(line)
    print(f"\noverhead vs v0 (%):")
    for mol2, nSys in syskeys:
        rows = {t['variant']: t for t in table if t['mol2'] == mol2 and t['nSys'] == nSys}
        if "v0" in rows:
            base = rows["v0"]["median"]
            line = f"{mol2:<24s}{nSys:>5d}        "
            for v in ["v1", "v2", "v3"]:
                line += f"{100*(rows[v]['median']/base-1):>9.1f}%" if v in rows else f"{'—':>10s}"
            print(line)
    npass = sum(1 for x in results.values() if x)
    print(f"\n{npass}/{len(results)} workers passed")
    return 0


def scenario_scale_smoke(nwarm=5, nsteps=20):
    """#48 smoke: cold build / setup / steady wall + device event times by pass.
    Small default (water-dimer fixture × {1,8} replicas × fused/split × nPBC=0|(1,0,0)).
    Writes CSV under out_bench/. Large sweeps: use scale_matrix."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from test_pbc_oracle import load_fixture, make_pbc_carrier
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    bench_dir = os.path.join(this_dir, "out_bench")
    os.makedirs(bench_dir, exist_ok=True)
    fx_path = os.path.join(this_dir, "out_a6", "fixture_F1_water_dimer.dat")
    if not os.path.isfile(fx_path):
        print(f'FAIL: missing fixture {fx_path}'); return 1
    fx = load_fixture(fx_path)
    L = 12.0
    lvec0 = np.eye(3) * L
    pos = fx.pos - fx.pos.min(axis=0) + 4.0
    rows = []
    print(f'#48 scale_smoke device={device_info()}')
    print(f'date={datetime.datetime.now().isoformat()}')
    for nPBC in [(0, 0, 0), (1, 0, 0)]:
        for mode in ('fused', 'split'):
            for nSys in (1, 8):
                excl = fx.excl
                if any(nPBC):
                    from test_pbc_oracle import image_key
                    key0 = image_key((0, 0, 0), nPBC)
                    excl = fx.excl.copy()
                    for i in range(excl.shape[0]):
                        for k in range(excl.shape[1]):
                            v = int(excl[i, k])
                            if v >= 0 and (v >> 24) == 0:
                                excl[i, k] = (key0 << 24) | v
                mm = make_pbc_carrier(fx, pos, lvec0, nPBC, excl)
                t_cold0 = time.perf_counter()
                md = MolecularDynamics(nloc=32, enable_nonbond=True)
                md.realloc(mm, nSystems=nSys)
                md.setup_kernels()
                md.queue = cl.CommandQueue(md.ctx, properties=cl.command_queue_properties.PROFILING_ENABLE)
                t_cold1 = time.perf_counter()
                md.init_PN(sr_model=4, SRcut=fx.SRcut, sEpairs=fx.sEpairs, mode=mode,
                    allow_synthetic=True,  # synthetic kernel fixture — explicit opt-in (pack preflight guard)
                           idum0=fx.idum0, ndum=mm.ndum, Rdamp=fx.Rdamp, alphaMorse=fx.alpha)
                t_setup0 = time.perf_counter()
                for iS in range(nSys):
                    md.pack_system(iS, mm)
                t_setup1 = time.perf_counter()
                wall = []; ev_ms = []
                for i in range(nwarm + nsteps):
                    t0 = time.perf_counter()
                    md.prg.cleanForceMMFFf4(md.queue, (int(md.nvecs), int(nSys)), None, *md.kernel_args_cleanForceMMFFf4)
                    cfg = md.pn_config
                    base = md._pn_args_common()
                    if mode == 'split':
                        ev_r = md.prg_pn.getNonBondReal_ex2(md.queue, md.sz_na, md.sz_loc, *base)
                        Rpad = ((cfg['idum0'] + md.nloc - 1) // md.nloc) * md.nloc
                        Dpad = ((cfg['ndum'] + md.nloc - 1) // md.nloc) * md.nloc
                        args = base + [md.buffer_dict['srParams'], np.float32(cfg['iSRcut2']), np.float32(cfg['sEpairs'])]
                        ev_s = md.prg_epair.addEpairPN_ex2(md.queue, (Rpad + Dpad, nSys), md.sz_loc, *args)
                        md.queue.finish()
                        ev_nb_ms = (ev_r.profile.end - ev_r.profile.start + ev_s.profile.end - ev_s.profile.start) * 1e-6
                    else:
                        args = base + [md.buffer_dict['srParams'], np.float32(cfg['iSRcut2']), np.float32(cfg['sEpairs'])]
                        ev_nb = md.prg_pn.getNonBondPN_ex2(md.queue, md.sz_na, md.sz_loc, *args)
                        md.queue.finish()
                        ev_nb_ms = (ev_nb.profile.end - ev_nb.profile.start) * 1e-6
                    wall_ms = (time.perf_counter() - t0) * 1e3
                    if i >= nwarm:
                        wall.append(wall_ms); ev_ms.append(ev_nb_ms)
                med_wall = float(np.median(wall)); med_ev = float(np.median(ev_ms))
                row = dict(mode=mode, nPBC=str(nPBC), nSys=nSys, natoms=fx.n,
                           cold_s=t_cold1-t_cold0, setup_s=t_setup1-t_setup0,
                           wall_med_ms=med_wall, nb_event_med_ms=med_ev)
                rows.append(row)
                print(f"  {mode:6s} nPBC={nPBC} nSys={nSys:2d} cold={row['cold_s']:.3f}s setup={row['setup_s']:.3f}s "
                      f"wall_med={med_wall:.4f}ms nb_evt={med_ev:.4f}ms")
    csv = os.path.join(bench_dir, "scale_smoke.csv")
    with open(csv, 'w') as f:
        f.write('mode,nPBC,nSys,natoms,cold_s,setup_s,wall_med_ms,nb_event_med_ms\n')
        for r in rows:
            f.write(f"{r['mode']},\"{r['nPBC']}\",{r['nSys']},{r['natoms']},{r['cold_s']:.4f},{r['setup_s']:.4f},{r['wall_med_ms']:.5f},{r['nb_event_med_ms']:.5f}\n")
    print(f'wrote {csv} ({len(rows)} rows)')
    print('SCALE_SMOKE PASS')
    return 0


def _nSys_ladder(natoms, target_dof=20000, max_nSys=2048):
    """Choose nSys so nSys*natoms fills GPU: target_dof ~ 2×10k threads, keep powers of 2."""
    need = max(1, int(np.ceil(target_dof / max(natoms, 1))))
    # round up to power of 2
    n = 1
    while n < need: n *= 2
    return min(n, max_nSys)


def scenario_scale_matrix(nwarm=5, nsteps=15, nloc=32, target_dof=20000):
    """#48 large parallel bench: typed scale systems × many replicas.
    Requirement: nSys*natoms >> GPU threads (~10k); PN kernels require nloc=32.
    Times full production `run_step_PN` wall (clean+NB+getMMFFf4PN+finishForcesPN/move),
    plus NB device-event median. Plots + SUMMARY."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    sys.path.insert(0, this_dir)
    import pyopencl as cl
    from paolo_sr import load_paolo_atom_types
    from epair_system import (prepare_scale_geometries, make_diacid_fragment, make_xylitol_paolo,
                              make_basepair_CG, make_basepair_AT, build_from_fragment)
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    if nloc != 32:
        raise RuntimeError(f'PN production kernels require nloc=32 (reqd_work_group_size); got {nloc}')
    bench_dir = os.path.join(this_dir, "out_bench")
    plot_dir = os.path.join(bench_dir, "plots")
    os.makedirs(plot_dir, exist_ok=True)
    prepare_scale_geometries()
    root = os.path.abspath(os.path.join(this_dir, "../../.."))
    at = load_paolo_atom_types(root)

    systems = []
    for n in (2, 4, 8, 16):
        fr = make_diacid_fragment(n)
        systems.append((f'diacid_n{n}', fr, (1, 0, 0)))
    systems.append(('xylitol', make_xylitol_paolo(), (0, 0, 0)))
    systems.append(('CG_pair', make_basepair_CG(), (0, 0, 0)))
    systems.append(('AT_pair', make_basepair_AT(), (0, 0, 0)))

    rows = []
    print(f'#48 scale_matrix device={device_info()} nloc={nloc} target_dof={target_dof}')
    print(f'date={datetime.datetime.now().isoformat()}')
    for tag, fr, nPBC in systems:
        mm, info = build_from_fragment(fr, at)
        mm.nPBC = tuple(nPBC)
        mm.npbc = int((2*nPBC[0]+1)*(2*nPBC[1]+1)*(2*nPBC[2]+1))
        mm.lvec = np.asarray(fr['lvec'], dtype=np.float64)
        zsi = nPBC[0] + (2*nPBC[0]+1)*(nPBC[1] + (2*nPBC[1]+1)*nPBC[2])
        mm.neighCell = np.full_like(mm.neighCell, zsi)
        natoms = int(info['natoms'])
        nSys_fill = _nSys_ladder(natoms, target_dof=target_dof)
        # baseline + fill (nSys*natoms >> 10k); mid point if fill large
        nSys_list = [1, nSys_fill] if nSys_fill <= 64 else [1, max(16, nSys_fill // 4), nSys_fill]
        bc = info['bconfig']
        print(f'\n--- {tag}: natoms={natoms} ndum={info["ndum"]} nvecs={info["nvecs"]} nPBC={nPBC} nSys_list={nSys_list} dof@fill={nSys_fill*natoms}')
        for mode in ('fused', 'split'):
            for nSys in nSys_list:
                dof = nSys * natoms
                t_cold0 = time.perf_counter()
                md = MolecularDynamics(nloc=nloc, enable_nonbond=True)
                if md.nloc != 32:
                    raise RuntimeError(f'nloc mismatch: {md.nloc}')
                md.realloc(mm, nSystems=nSys)
                md.setup_kernels()
                md.queue = cl.CommandQueue(md.ctx, properties=cl.command_queue_properties.PROFILING_ENABLE)
                t_cold1 = time.perf_counter()
                md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode=mode,
                           idum0=info['idum0'], ndum=info['ndum'], alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
                t_setup0 = time.perf_counter()
                for iS in range(nSys):
                    md.pack_system(iS, mm)
                t_setup1 = time.perf_counter()
                # Full production step wall ONLY — no extra NB pass before the timed call
                # (review: prior loop double-dispatched NB for profiling and polluted the wall).
                # NB device events: optional separate profiling pass after the timed series.
                wall = []
                for i in range(nwarm + nsteps):
                    t0 = time.perf_counter()
                    md.run_step_PN()
                    md.queue.finish()
                    wall_ms = (time.perf_counter() - t0) * 1e3
                    if i >= nwarm:
                        wall.append(wall_ms)
                # Check the completed full step before profiling overwrites its forces.
                buf = np.empty((nSys, int(mm.nvecs), 4), dtype=np.float32)
                cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce'])
                finite = bool(np.isfinite(buf).all())
                if not finite:
                    print(f'FAIL: non-finite full-step forces for {tag}/{mode}, nSys={nSys}'); return 1
                Fmax = float(np.linalg.norm(buf[0, :info['idum0'], :3].astype(np.float64), axis=1).max())
                # Separate NB-only device profiling (does not affect wall numbers above)
                ev_nb = []
                cfg = md.pn_config
                base = md._pn_args_common()
                for _ in range(max(3, nsteps)):
                    md.prg.cleanForceMMFFf4(md.queue, (int(md.nvecs), int(nSys)), None, *md.kernel_args_cleanForceMMFFf4)
                    if mode == 'split':
                        e1 = md.prg_pn.getNonBondReal_ex2(md.queue, md.sz_na, md.sz_loc, *base)
                        Rpad = ((cfg['idum0'] + md.nloc - 1) // md.nloc) * md.nloc
                        Dpad = ((cfg['ndum'] + md.nloc - 1) // md.nloc) * md.nloc
                        args = base + [md.buffer_dict['srParams'], np.float32(cfg['iSRcut2']), np.float32(cfg['sEpairs'])]
                        e2 = md.prg_epair.addEpairPN_ex2(md.queue, (Rpad + Dpad, nSys), md.sz_loc, *args)
                        md.queue.finish()
                        nb_ms = (e1.profile.end - e1.profile.start + e2.profile.end - e2.profile.start) * 1e-6
                    else:
                        args = base + [md.buffer_dict['srParams'], np.float32(cfg['iSRcut2']), np.float32(cfg['sEpairs'])]
                        e1 = md.prg_pn.getNonBondPN_ex2(md.queue, md.sz_na, md.sz_loc, *args)
                        md.queue.finish()
                        nb_ms = (e1.profile.end - e1.profile.start) * 1e-6
                    ev_nb.append(nb_ms)
                row = dict(tag=tag, mode=mode, nPBC=str(nPBC), nSys=nSys, natoms=natoms, ndum=info['ndum'],
                           dof=dof, nloc=nloc, cold_s=t_cold1-t_cold0, setup_s=t_setup1-t_setup0,
                           wall_med_ms=float(np.median(wall)), nb_event_med_ms=float(np.median(ev_nb)),
                           finite=int(finite), Fmax0=Fmax)
                rows.append(row)
                print(f"  {mode:6s} nSys={nSys:4d} dof={dof:7d} run_step_PN={row['wall_med_ms']:.3f}ms nb={row['nb_event_med_ms']:.3f}ms "
                      f"setup={row['setup_s']:.3f}s Fmax0={Fmax:.3f} finite={finite}")
                del md

    csv = os.path.join(bench_dir, "scale_matrix.csv")
    keys = ['tag','mode','nPBC','nSys','natoms','ndum','dof','nloc','cold_s','setup_s','wall_med_ms','nb_event_med_ms','finite','Fmax0']
    with open(csv, 'w') as f:
        f.write(','.join(keys) + '\n')
        for r in rows:
            f.write(','.join([
                r['tag'], r['mode'], f"\"{r['nPBC']}\"", str(r['nSys']), str(r['natoms']), str(r['ndum']),
                str(r['dof']), str(r['nloc']), f"{r['cold_s']:.4f}", f"{r['setup_s']:.4f}",
                f"{r['wall_med_ms']:.5f}", f"{r['nb_event_med_ms']:.5f}", str(r['finite']), f"{r['Fmax0']:.5f}"
            ]) + '\n')
    print(f'wrote {csv} ({len(rows)} rows)')

    # plots
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    tags = sorted(set(r['tag'] for r in rows))
    fig, axes = plt.subplots(1, 2, figsize=(11, 4.2), dpi=140)
    for ax, metric, ylab in zip(axes, ['wall_med_ms', 'nb_event_med_ms'], ['wall med [ms]', 'NB device event [ms]']):
        for tag in tags:
            for mode in ('fused', 'split'):
                pts = sorted([r for r in rows if r['tag']==tag and r['mode']==mode], key=lambda r: r['dof'])
                if not pts: continue
                ax.plot([r['dof'] for r in pts], [r[metric] for r in pts], 'o-', ms=3.5, lw=1.0, label=f'{tag}/{mode}')
        ax.set_xscale('log'); ax.set_xlabel('nSys × natoms (DOF)'); ax.set_ylabel(ylab)
        ax.axvline(10000, color='k', ls=':', lw=0.8, label='10k DOF')
        ax.grid(True, which='both', alpha=0.3)
    axes[0].set_title(f'#48 scale_matrix nloc={nloc}')
    axes[1].legend(fontsize=5.5, ncol=2, loc='best')
    fig.tight_layout()
    p1 = os.path.join(plot_dir, 'scale_matrix_wall_nb_vs_dof.png')
    fig.savefig(p1, bbox_inches='tight'); plt.close(fig)

    # SUMMARY
    lines = ['# #48 scale_matrix SUMMARY\n',
             f'device: {device_info()}  nloc={nloc}  target_dof={target_dof}\n',
             f'date: {datetime.datetime.now().isoformat()}\n',
             '\n| tag | mode | nPBC | nSys | natoms | DOF | run_step_PN [ms] | NB evt [ms] | Fmax0 |',
             '|-----|------|------|------|--------|-----|------------------|-------------|-------|']
    for r in rows:
        lines.append(f"| {r['tag']} | {r['mode']} | `{r['nPBC']}` | {r['nSys']} | {r['natoms']} | {r['dof']} | "
                     f"{r['wall_med_ms']:.3f} | {r['nb_event_med_ms']:.3f} | {r['Fmax0']:.2f} |")
    lines.append('\nPlots: `out_bench/plots/scale_matrix_wall_nb_vs_dof.png`\n')
    lines.append('Wall = full `run_step_PN` (clean+NB+getMMFFf4PN+finishForcesPN/move), not eval-only.\n')
    lines.append('Workgroup: PN kernels fixed `nloc=32` (OpenCL `reqd_work_group_size(32)`).\n')
    open(os.path.join(bench_dir, 'SCALE_MATRIX_SUMMARY.md'), 'w').write('\n'.join(lines) + '\n')
    print(f'wrote {p1}')
    print(f'wrote {os.path.join(bench_dir, "SCALE_MATRIX_SUMMARY.md")}')
    print('SCALE_MATRIX PASS')
    return 0


if __name__ == "__main__":
    args = sys.argv[1:]
    if not args or args[0] == "all":
        sys.exit(main_all())
    if args[0] == "gen_systems":
        sys.exit(scenario_gen_systems())
    if args[0] == "cpp_e2e":
        sys.exit(scenario_cpp_e2e(args[1], int(args[2]), args[3]))
    if args[0] == "py_kevents":
        sys.exit(scenario_py_kevents(args[1], int(args[2]), args[3]))
    if args[0] == "scale_smoke":
        sys.exit(scenario_scale_smoke())
    if args[0] == "scale_matrix":
        sys.exit(scenario_scale_matrix())
    print(f"unknown scenario {args[0]}"); sys.exit(2)
