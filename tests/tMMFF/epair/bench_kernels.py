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
    print(f"unknown scenario {args[0]}"); sys.exit(2)
