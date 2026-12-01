#!/usr/bin/env python3
"""test_gpu_split.py — Agent_8 validation for split PN real-only + addEpairPN_ex2 composition.

Independent numpy oracle for D5 real-real and SR4 mixed epair terms. Runs synchronously and fails loudly.
"""

import hashlib
import json
import time
from pathlib import Path

import numpy as np
import pyopencl as cl

THIS_FILE = Path(__file__).resolve()
REPO_ROOT = THIS_FILE.parents[3]
EPAIR_EVAL_PATH = REPO_ROOT / "cpp/common_resources/cl/EpairSR.cl"
SPLIT_PATH = REPO_ROOT / "cpp/common_resources/cl/relax_epair.cl"
REAL_PATH = REPO_ROOT / "cpp/common_resources/cl/relax_nonbond_pn.cl"
OUTDIR = THIS_FILE.parent / "out_a8"
EXCL_MAX = 16
NLOC = 32
COULOMB_CONST = 14.3996448915
RDAMP = 0.5
ALPHA = 2.0
SRCUT = 2.0
ISRcut2 = 1.0/(SRCUT*SRCUT)
SEPAIRS = 1.0
ATOL_E = 1.0e-6
ATOL_F = 1.0e-5
RTOL = 1.0e-5

np.set_printoptions(linewidth=200, suppress=False)


def round_up(n, m):
    return ((n + m - 1) // m) * m


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def select_gpu():
    platforms = cl.get_platforms()
    gpus = []
    print("OpenCL platforms/devices:", flush=True)
    for ip, platform in enumerate(platforms):
        print(f"  platform[{ip}] {platform.name} vendor={platform.vendor} version={platform.version}", flush=True)
        for device in platform.get_devices():
            is_gpu = bool(device.type & cl.device_type.GPU)
            print(f"    device {device.name} vendor={device.vendor} version={device.version} gpu={is_gpu}", flush=True)
            if is_gpu:
                gpus.append((platform, device))
    if not gpus:
        raise RuntimeError("No OpenCL GPU device found; refusing CPU fallback")
    preferred = [pd for pd in gpus if "nvidia" in (pd[1].vendor + " " + pd[1].name).lower()]
    platform, device = preferred[0] if preferred else gpus[0]
    print(f"Selected OpenCL device: {device.name} vendor={device.vendor} version={device.version}", flush=True)
    return platform, device


def lattice_positions(natoms, spacing=1.45):
    nside = int(np.ceil(float(natoms) ** (1.0 / 3.0)))
    pts = []
    for iz in range(nside):
        for iy in range(nside):
            for ix in range(nside):
                pts.append((ix * spacing, iy * spacing, iz * spacing))
                if len(pts) == natoms:
                    arr = np.asarray(pts, dtype=np.float32)
                    arr -= arr.mean(axis=0, keepdims=True)
                    return arr
    raise RuntimeError("lattice_positions logic error")


def chain_exclusions(natoms):
    rows = [set() for _ in range(natoms)]
    def add(i, j):
        if 0 <= i < natoms and 0 <= j < natoms and i != j:
            rows[i].add(j)
            rows[j].add(i)
    for i in range(natoms - 1):
        add(i, i + 1)
    for i in range(natoms - 2):
        add(i, i + 2)
    return rows


def rows_to_array(rows):
    excl = np.full((len(rows), EXCL_MAX), -1, dtype=np.int32)
    for i, row in enumerate(rows):
        vals = sorted(row)
        if len(vals) > EXCL_MAX:
            raise ValueError(f"exclusion overflow at atom {i}: {len(vals)} > {EXCL_MAX}")
        excl[i, :len(vals)] = np.asarray(vals, dtype=np.int32)
    return excl


def add_sym_exclusion(rows, i, j):
    rows[i].add(j)
    rows[j].add(i)


def make_mixed_system(natoms, idum0, seed, nnode=3, jitter=0.04):
    if not (0 <= idum0 <= natoms):
        raise ValueError(f"invalid idum0={idum0} for natoms={natoms}")
    rng = np.random.default_rng(seed)
    pos = lattice_positions(natoms).astype(np.float32)
    pos += rng.uniform(-jitter, jitter, size=pos.shape).astype(np.float32)
    types = rng.integers(0, 4, size=natoms, dtype=np.int32)
    base_R = np.array([0.82, 0.90, 0.98, 1.06], dtype=np.float32)
    base_sqrtE = np.array([0.055, 0.075, 0.095, 0.115], dtype=np.float32)
    base_Q = np.array([-0.10, 0.07, -0.03, 0.09], dtype=np.float32)
    reqs = np.zeros((natoms, 4), dtype=np.float32)
    reqs[:, 0] = base_R[types] + rng.uniform(-0.01, 0.01, size=natoms)
    reqs[:, 1] = base_sqrtE[types] + rng.uniform(-0.004, 0.004, size=natoms)
    reqs[:, 2] = base_Q[types] + rng.uniform(-0.015, 0.015, size=natoms)
    reqs[idum0:, 2] = 0.0  # approved D4: dummy charges exactly zero
    reqs[:, 3] = 0.0

    sr = np.zeros((natoms, 4), dtype=np.float32)
    sr[:idum0, 2] = 0.35 + 0.65 * rng.uniform(0.0, 1.0, size=idum0)  # realWeight for all real atoms, including heavy atoms
    if idum0 > 0:
        sr[0, 2] = 1.0  # explicit heavy-atom eligibility sentinel: index 0 is treated as an active heavy real source
    ndum = natoms - idum0
    if ndum:
        sr[idum0:, 0] = 0.22 + 0.35 * rng.uniform(0.0, 1.0, size=ndum)
        sr[idum0:, 1] = rng.uniform(-0.16, 0.18, size=ndum)
    rows = chain_exclusions(natoms)
    return {"natoms": int(natoms), "nnode": int(nnode), "idum0": int(idum0), "pos": pos.astype(np.float32), "reqs": reqs, "sr": sr, "excl": rows_to_array(rows), "rows": rows, "seed": int(seed)}


def finalize_system(system):
    system["excl"] = rows_to_array(system["rows"])
    return system


def split_mapping(natoms, idum0, L=NLOC):
    ndum = natoms - idum0
    rpad = round_up(idum0, L)
    dpad = round_up(ndum, L)
    gx = rpad + dpad
    mapping = []
    for x in range(gx):
        if x < rpad:
            cls = "real"
            i = x
            valid = x < idum0
            jmin, jend = idum0, natoms
        else:
            xoff = x - rpad
            cls = "dummy"
            i = idum0 + xoff
            valid = xoff < ndum
            jmin, jend = 0, idum0
        mapping.append((x, cls, i, valid, jmin, jend))
    valid_ids = [m[2] for m in mapping if m[3]]
    exactly_once = sorted(valid_ids) == list(range(natoms))
    uniform = True
    for wg in range(gx // L):
        chunk = mapping[wg*L:(wg+1)*L]
        keys = {(m[1], m[4], m[5]) for m in chunk}
        if len(keys) != 1:
            uniform = False
    return {"ndum": ndum, "rpad": rpad, "dpad": dpad, "gx": gx, "mapping": mapping, "exactly_once": exactly_once, "uniform": uniform}


def check_mapping(system):
    m = split_mapping(system["natoms"], system["idum0"])
    print(f"MAPPING n={system['natoms']} idum0={system['idum0']} ndum={m['ndum']} rpad={m['rpad']} dpad={m['dpad']} gx={m['gx']} valid_once={m['exactly_once']} uniform={m['uniform']}", flush=True)
    if not (m["exactly_once"] and m["uniform"]):
        raise AssertionError("split destination mapping proof failed")
    return m


def eval_d5_ref(dp, reqi, reqj, rdamp=RDAMP, alpha=ALPHA):
    r2 = float(np.dot(dp, dp))
    r = float(np.sqrt(r2))
    R0 = float(reqi[0] + reqj[0])
    eps = float(reqi[1] * reqj[1])
    qq = float(reqi[2] * reqj[2])
    u = float(np.exp(-alpha * (r - R0)))
    ir2d = 1.0 / (r2 + rdamp * rdamp)
    Ec = COULOMB_CONST * qq * np.sqrt(ir2d)
    EM = eps * (u*u - 2.0*u)
    fr = -2.0*alpha*eps*u*(u-1.0)/r - Ec*ir2d
    return dp*fr, EM+Ec


def eval_sr4_ref(dp, A, B, ic2=ISRcut2):
    q = float(np.dot(dp, dp) * ic2)
    if q >= 1.0:
        return np.zeros(3, dtype=np.float64), 0.0
    V = 1.0 - q
    G = A + B*q
    E = G*V*V
    cof = 2.0*ic2*V*(B*V - 2.0*G)
    return dp*cof, E


def exclusion_set(row):
    return {int(x) for x in row if int(x) >= 0}


def oracle_system(system):
    natoms = system["natoms"]
    idum0 = system["idum0"]
    pos = system["pos"].astype(np.float64)
    req = system["reqs"].astype(np.float64)
    sr = system["sr"].astype(np.float64)
    out = np.zeros((natoms, 4), dtype=np.float64)
    counts = {"rr_directed": 0, "sr_directed": 0, "dd_directed": 0, "sr_excluded": 0}
    sr_pairs = set()
    for i in range(natoms):
        exc = exclusion_set(system["excl"][i])
        if i < idum0:
            for j in range(idum0):
                if i == j or j in exc:
                    continue
                dp = pos[j] - pos[i]
                f, e = eval_d5_ref(dp, req[i], req[j])
                out[i, :3] += f
                out[i, 3] += 0.5*e
                counts["rr_directed"] += 1
            for j in range(idum0, natoms):
                if j in exc:
                    counts["sr_excluded"] += 1
                    continue
                dp = pos[j] - pos[i]
                A = SEPAIRS*sr[j, 0]*sr[i, 2]
                B = SEPAIRS*sr[j, 1]*sr[i, 2]
                f, e = eval_sr4_ref(dp, A, B)
                out[i, :3] += f
                out[i, 3] += 0.5*e
                counts["sr_directed"] += 1
                sr_pairs.add((i, j))
        else:
            for j in range(idum0):
                if j in exc:
                    counts["sr_excluded"] += 1
                    continue
                dp = pos[j] - pos[i]
                A = SEPAIRS*sr[i, 0]*sr[j, 2]
                B = SEPAIRS*sr[i, 1]*sr[j, 2]
                f, e = eval_sr4_ref(dp, A, B)
                out[i, :3] += f
                out[i, 3] += 0.5*e
                counts["sr_directed"] += 1
                sr_pairs.add((i, j))
    nreal = idum0
    ndum = natoms-idum0
    rr_unique_excl = sum(1 for i in range(nreal) for j in exclusion_set(system["excl"][i]) if i < j < nreal)
    mixed_unique_excl = sum(1 for i in range(nreal) for j in exclusion_set(system["excl"][i]) if idum0 <= j < natoms)
    counts["rr_expected"] = nreal*(nreal-1) - 2*rr_unique_excl
    counts["sr_expected"] = 2*nreal*ndum - 2*mixed_unique_excl
    counts["mixed_unique_excluded"] = mixed_unique_excl
    if counts["rr_directed"] != counts["rr_expected"] or counts["sr_directed"] != counts["sr_expected"] or counts["dd_directed"] != 0:
        raise RuntimeError(f"oracle pair-count self-check failed: {counts}")
    return out, counts, sr_pairs


def pack_systems(systems):
    natoms = systems[0]["natoms"]
    nnode = systems[0]["nnode"]
    idum0 = systems[0]["idum0"]
    if any(s["natoms"] != natoms or s["nnode"] != nnode or s["idum0"] != idum0 for s in systems):
        raise ValueError("homogeneous natoms/nnode/idum0 required")
    ns = len(systems)
    nvec = natoms+nnode
    apos = np.full((ns, nvec, 4), np.nan, dtype=np.float32)
    aforce = np.full((ns, nvec, 4), np.nan, dtype=np.float32)  # dirty reused output evidence
    reqs = np.zeros((ns, natoms, 4), dtype=np.float32)
    sr = np.zeros((ns, natoms, 4), dtype=np.float32)
    excl = np.zeros((ns, natoms, EXCL_MAX), dtype=np.int32)
    lvecs = np.zeros((ns, 3, 4), dtype=np.float32)
    for isys, s in enumerate(systems):
        apos[isys, :natoms, :3] = s["pos"]
        apos[isys, :natoms, 3] = 0.0
        reqs[isys] = s["reqs"]
        sr[isys] = s["sr"]
        excl[isys] = s["excl"]
        lvecs[isys, 0, 0] = 50.0
        lvecs[isys, 1, 1] = 50.0
        lvecs[isys, 2, 2] = 50.0
    return {"ns": ns, "natoms": natoms, "nnode": nnode, "nvec": nvec, "idum0": idum0, "apos": apos, "aforce": aforce, "reqs": reqs, "sr": sr, "excl": excl, "lvecs": lvecs}


def upload_batch(ctx, batch):
    mf = cl.mem_flags
    return {
        "apos": cl.Buffer(ctx, mf.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["apos"])),
        "aforce": cl.Buffer(ctx, mf.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["aforce"])),
        "reqs": cl.Buffer(ctx, mf.READ_ONLY | cl.mem_flags.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["reqs"])),
        "sr": cl.Buffer(ctx, mf.READ_ONLY | cl.mem_flags.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["sr"])),
        "excl": cl.Buffer(ctx, mf.READ_ONLY | cl.mem_flags.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["excl"])),
        "lvecs": cl.Buffer(ctx, mf.READ_ONLY | cl.mem_flags.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["lvecs"])),
    }


def common_args(batch, bufs, include_sr=False):
    args = [
        np.array([batch["natoms"], batch["nnode"], 0, 0], dtype=np.int32),
        bufs["apos"], bufs["aforce"], bufs["reqs"], bufs["excl"], bufs["lvecs"],
        np.array([0, 0, 0, 0], dtype=np.int32),
        np.array([RDAMP, ALPHA, 0.0, 0.0], dtype=np.float32),
        np.int32(batch["idum0"]),
    ]
    if include_sr:
        args.extend([bufs["sr"], np.float32(ISRcut2), np.float32(SEPAIRS)])
    return args


def run_real(prg_real, queue, batch, bufs):
    kernel = cl.Kernel(prg_real, "getNonBondReal_ex2")
    gx = round_up(batch["natoms"], NLOC)
    return kernel(queue, (gx, batch["ns"]), (NLOC, 1), *common_args(batch, bufs, include_sr=False))


def run_split(prg_ep, queue, batch, bufs, kernel_name="addEpairPN_ex2"):
    kernel = cl.Kernel(prg_ep, kernel_name)
    mp = split_mapping(batch["natoms"], batch["idum0"])
    return kernel(queue, (mp["gx"], batch["ns"]), (NLOC, 1), *common_args(batch, bufs, include_sr=True))


def run_pipeline(prg_real, prg_ep, queue, batch, bufs, skip_empty_sr=False, kernel_name="addEpairPN_ex2"):
    ndum = batch["natoms"] - batch["idum0"]
    evt_real = run_real(prg_real, queue, batch, bufs)
    evt_sr = None
    if not (skip_empty_sr and ndum == 0):
        evt_sr = run_split(prg_ep, queue, batch, bufs, kernel_name=kernel_name)
        evt_sr.wait()
    else:
        evt_real.wait()
    out = np.empty_like(batch["aforce"])
    cl.enqueue_copy(queue, out, bufs["aforce"]).wait()
    queue.finish()
    return out, evt_real, evt_sr


def compare_outputs(name, out, refs, systems, counts_list):
    failures = []
    rows = []
    for isys, system in enumerate(systems):
        n = system["natoms"]
        gpu = out[isys, :n, :].astype(np.float64)
        ref = refs[isys]
        ferr = np.abs(gpu[:, :3] - ref[:, :3])
        eerr = np.abs(gpu[:, 3] - ref[:, 3])
        fratio = ferr/(ATOL_F + RTOL*np.abs(ref[:, :3]))
        eratio = eerr/(ATOL_E + RTOL*np.abs(ref[:, 3]))
        imf = np.unravel_index(int(np.argmax(fratio)), fratio.shape)
        ime = int(np.argmax(eratio))
        row = {
            "case": name, "system": isys, "max_abs_force": float(ferr.max()), "max_abs_energy": float(eerr.max()),
            "worst_force_ratio": float(fratio[imf]), "worst_energy_ratio": float(eratio[ime]),
            "force_pass": bool(np.all(ferr <= ATOL_F + RTOL*np.abs(ref[:, :3]))),
            "energy_pass": bool(np.all(eerr <= ATOL_E + RTOL*np.abs(ref[:, 3]))),
            "counts": counts_list[isys],
        }
        rows.append(row)
        print(
            f"CASE {name}/sys{isys} n={system['natoms']} idum0={system['idum0']} rr={counts_list[isys]['rr_directed']}/{counts_list[isys]['rr_expected']} srdir={counts_list[isys]['sr_directed']}/{counts_list[isys]['sr_expected']} "
            f"dd={counts_list[isys]['dd_directed']} max|dF|={row['max_abs_force']:.3e} max|dE|={row['max_abs_energy']:.3e} ratioF={row['worst_force_ratio']:.3f} ratioE={row['worst_energy_ratio']:.3f}",
            flush=True,
        )
        if not (row["force_pass"] and row["energy_pass"]):
            failures.append(f"{name}/sys{isys} oracle mismatch")
    return rows, failures


def validate_case(name, systems, prg_real, prg_ep, queue, kernel_name="addEpairPN_ex2"):
    for s in systems:
        check_mapping(s)
    batch = pack_systems(systems)
    bufs = upload_batch(prg_real.context, batch)
    out, evt_real, evt_sr = run_pipeline(prg_real, prg_ep, queue, batch, bufs, kernel_name=kernel_name)
    refs = []
    counts = []
    for s in systems:
        ref, cnt, _ = oracle_system(s)
        refs.append(ref)
        counts.append(cnt)
    rows, failures = compare_outputs(name, out, refs, systems, counts)
    real_end = evt_real.get_profiling_info(cl.profiling_info.END)
    sr_start = evt_sr.get_profiling_info(cl.profiling_info.START) if evt_sr is not None else real_end
    ordered = sr_start >= real_end
    print(f"ORDER {name}: in-order queue real_end={real_end} sr_start={sr_start} ordered={ordered}", flush=True)
    if not ordered:
        failures.append(f"{name} command ordering evidence failed")
    tail_ok = bool(np.all(np.isnan(out[:, batch["natoms"]:, :])))
    atom_finite = bool(np.all(np.isfinite(out[:, :batch["natoms"], :])))
    dirty_atoms = bool(np.all(np.isnan(batch["aforce"][:, :batch["natoms"], :])))
    print(f"SANITY {name}: dirty atom slots initially NaN={dirty_atoms}; atom outputs finite={atom_finite}; pi/vector-tail NaN sentinel preserved={tail_ok}", flush=True)
    if not dirty_atoms:
        failures.append(f"{name} dirty-buffer setup invalid")
    if not atom_finite:
        failures.append(f"{name} nonfinite atom output")
    if not tail_ok:
        failures.append(f"{name} vector-tail sentinel overwritten")
    return {"rows": rows, "failures": failures, "out": out, "refs": refs, "batch": batch, "bufs": bufs, "order": ordered}


def test_double_run(prg_real, prg_ep, queue):
    system = make_mixed_system(12, 8, seed=812)
    batch = pack_systems([system])
    bufs = upload_batch(prg_real.context, batch)
    evt_real = run_real(prg_real, queue, batch, bufs)
    evt_real.wait()
    base = np.empty_like(batch["aforce"])
    cl.enqueue_copy(queue, base, bufs["aforce"]).wait()
    ev1 = run_split(prg_ep, queue, batch, bufs); ev1.wait()
    once = np.empty_like(batch["aforce"])
    cl.enqueue_copy(queue, once, bufs["aforce"]).wait()
    ev2 = run_split(prg_ep, queue, batch, bufs); ev2.wait()
    twice = np.empty_like(batch["aforce"])
    cl.enqueue_copy(queue, twice, bufs["aforce"]).wait()
    n = batch["natoms"]
    d1 = once[0, :n, :] - base[0, :n, :]
    d2 = twice[0, :n, :] - once[0, :n, :]
    err = np.abs(d2-d1)
    print(f"DOUBLE-RUN: max increment repeat difference={err.max():.3e}; SR pass is additive (second run repeats the increment)", flush=True)
    print(f"ORDER double-run: sr1_end={ev1.get_profiling_info(cl.profiling_info.END)} sr2_start={ev2.get_profiling_info(cl.profiling_info.START)} ordered={ev2.get_profiling_info(cl.profiling_info.START)>=ev1.get_profiling_info(cl.profiling_info.END)}", flush=True)
    if err.max() > 2.0e-6:
        raise AssertionError("double-run increment mismatch")
    return {"max_increment_repeat_diff": float(err.max())}


def test_zero_dummy(prg_real, prg_ep, queue):
    system = make_mixed_system(33, 33, seed=833)
    batch = pack_systems([system])
    bufs = upload_batch(prg_real.context, batch)
    evr = run_real(prg_real, queue, batch, bufs); evr.wait()
    before = np.empty_like(batch["aforce"])
    cl.enqueue_copy(queue, before, bufs["aforce"]).wait()
    evs = run_split(prg_ep, queue, batch, bufs); evs.wait()
    after = np.empty_like(batch["aforce"])
    cl.enqueue_copy(queue, after, bufs["aforce"]).wait()
    same = before.tobytes() == after.tobytes()
    print(f"ZERO-DUMMY launched no-op: bitwise output unchanged={same}; host may also skip dispatch when ndum=0", flush=True)
    if not same:
        raise AssertionError("zero-dummy SR pass changed output")
    return {"bitwise_unchanged": same}


def make_exclusion_trap_system():
    system = make_mixed_system(35, 32, seed=9032)
    add_sym_exclusion(system["rows"], 0, 3)   # row 0 already has 1,2; this creates multiple earlier real IDs 1,2,3
    add_sym_exclusion(system["rows"], 0, 32)  # first dummy source exactly at the nonzero source-span start
    finalize_system(system)
    system["pos"][0] = (0.0, 0.0, 0.0)
    system["pos"][32] = (1.20, 0.0, 0.0)
    system["sr"][0, 2] = 1.0
    system["sr"][32, 0] = 0.9
    system["sr"][32, 1] = 0.35
    return system


def make_cutoff_system():
    system = make_mixed_system(4, 1, seed=8200, nnode=1)
    system["pos"][:] = 0.0
    system["pos"][0] = (0.0, 0.0, 0.0)
    system["pos"][1] = (SRCUT - 1.0e-6, 0.0, 0.0)
    system["pos"][2] = (SRCUT, 0.0, 0.0)
    system["pos"][3] = (SRCUT + 1.0e-6, 0.0, 0.0)
    system["rows"] = [set() for _ in range(4)]
    finalize_system(system)
    return system


def bench_split_variant(prg_real, prg_ep, queue, kernel_name, reps=20, warmup=3):
    """Small parity-qualified timing probe; not an A11 production benchmark."""
    system = make_mixed_system(512, 320, seed=8512, nnode=3, jitter=0.02)
    batch = pack_systems([system])
    bufs = upload_batch(prg_real.context, batch)
    evr = run_real(prg_real, queue, batch, bufs); evr.wait()
    times = []
    for it in range(warmup+reps):
        ev = run_split(prg_ep, queue, batch, bufs, kernel_name=kernel_name)
        ev.wait()
        if it >= warmup:
            dt = ev.get_profiling_info(cl.profiling_info.END) - ev.get_profiling_info(cl.profiling_info.START)
            times.append(float(dt)*1.0e-6)  # ms
    arr = np.asarray(times, dtype=np.float64)
    out = {
        "kernel": kernel_name, "natoms": batch["natoms"], "idum0": batch["idum0"], "reps": reps, "warmup": warmup,
        "median_ms": float(np.median(arr)), "min_ms": float(arr.min()), "max_ms": float(arr.max()),
        "p25_ms": float(np.percentile(arr, 25)), "p75_ms": float(np.percentile(arr, 75)), "times_ms": arr.tolist(),
    }
    print(f"TIMING {kernel_name}: median={out['median_ms']:.6f} ms p25={out['p25_ms']:.6f} p75={out['p75_ms']:.6f} min={out['min_ms']:.6f} max={out['max_ms']:.6f} reps={reps} (correctness-qualified smoke probe, not A11 production benchmark)", flush=True)
    return out


def write_text(path, text):
    path.write_text(text, encoding="utf-8")


def main():
    t0 = time.time()
    OUTDIR.mkdir(parents=True, exist_ok=True)
    print("=== Agent_8 split OpenCL epair validation ===", flush=True)
    print(f"repo={REPO_ROOT}", flush=True)
    print(f"split_source={SPLIT_PATH}", flush=True)
    print(f"real_only_source={REAL_PATH} (read-only interface)", flush=True)
    print(f"tolerances: E atol={ATOL_E:.1e}, F component atol={ATOL_F:.1e}, rtol={RTOL:.1e}; SRcut={SRCUT}, sEpairs={SEPAIRS}", flush=True)

    epair_eval_bytes = EPAIR_EVAL_PATH.read_bytes()
    split_bytes = SPLIT_PATH.read_bytes()
    real_bytes = REAL_PATH.read_bytes()
    print(f"hashes: EpairSR={sha256_bytes(epair_eval_bytes)} relax_epair={sha256_bytes(split_bytes)} relax_nonbond_pn={sha256_bytes(real_bytes)}", flush=True)
    split_text = split_bytes.decode("utf-8")
    print(f"compile-time binding evidence: SR_EVAL call count={split_text.count('SR_EVAL(')} runtime_model_switch={'sr_model' in split_text or 'switch' in split_text}", flush=True)

    platform, device = select_gpu()
    ctx = cl.Context([device])
    queue = cl.CommandQueue(ctx, properties=cl.command_queue_properties.PROFILING_ENABLE)
    print(f"device={device.name} platform={platform.name} version={device.version} driver={device.driver_version} queue=in-order profiling enabled", flush=True)

    real_src = real_bytes.decode("utf-8")
    prg_real = cl.Program(ctx, real_src).build(options="")
    real_log = prg_real.get_build_info(device, cl.program_build_info.LOG)
    write_text(OUTDIR/"build_real_only.log", str(real_log))
    print(f"build real-only: OK kernels={[k.function_name for k in prg_real.all_kernels()]} log saved", flush=True)

    composed = epair_eval_bytes + (b"" if epair_eval_bytes.endswith(b"\n") else b"\n") + split_bytes
    composed_sha = sha256_bytes(composed)
    (OUTDIR/"epair_split_composed.cl").write_bytes(composed)
    options = "-cl-std=CL2.0 -DSR_EVAL=getSR4_EF"
    prg_ep = cl.Program(ctx, composed.decode("utf-8")).build(options=options)
    ep_log = prg_ep.get_build_info(device, cl.program_build_info.LOG)
    write_text(OUTDIR/"build_epair_split.log", str(ep_log))
    actual_opts = prg_ep.get_build_info(device, cl.program_build_info.OPTIONS)
    print(f"build split: OK composed=epair_split_composed.cl sha256={composed_sha} logical_options='{options}' actual_options='{actual_opts}'", flush=True)

    failures = []
    all_rows = []
    artifacts = {"mapping_cases": [], "validation_rows": all_rows}

    # Single-pair energy-accounting proof: one real, one dummy, no real-real contribution.
    pair = make_mixed_system(2, 1, seed=8101, nnode=1)
    pair["pos"][0] = (0.0, 0.0, 0.0)
    pair["pos"][1] = (1.20, 0.0, 0.0)
    pair["rows"] = [set(), set()]
    finalize_system(pair)
    res_pair = validate_case("single-pair-half-energy", [pair], prg_real, prg_ep, queue)
    all_rows += res_pair["rows"]; failures += res_pair["failures"]
    refE = res_pair["refs"][0][0, 3]
    gpuE0 = res_pair["out"][0, 0, 3]
    gpuE1 = res_pair["out"][0, 1, 3]
    print(f"ENERGY-HALF single pair: endpoint energies gpu=({gpuE0:.8e},{gpuE1:.8e}) oracle half={refE:.8e}; sum={gpuE0+gpuE1:.8e}", flush=True)
    artifacts["single_pair_half_energy"] = {"gpu_endpoint": [float(gpuE0), float(gpuE1)], "oracle_half": float(refE), "gpu_sum": float(gpuE0+gpuE1)}

    # Mixed composition cases over boundary tile mappings.
    boundary_specs = [
        ("boundary-64-32-exact-exact", 64, 32, 8401),
        ("boundary-65-32-realexact-dumoff", 65, 32, 8402),
        ("boundary-65-33-realoff-dumexact", 65, 33, 8403),
        ("boundary-66-31-both-nonexact", 66, 31, 8404),
        ("boundary-64-31-both-offbyone", 64, 31, 8406),
        ("small-33-1-real1-dum32", 33, 1, 8405),
    ]
    for name, n, idum0, seed in boundary_specs:
        sys = make_mixed_system(n, idum0, seed=seed)
        res = validate_case(name, [sys], prg_real, prg_ep, queue)
        all_rows += res["rows"]; failures += res["failures"]
        artifacts["mapping_cases"].append({"case": name, "natoms": n, "idum0": idum0, "mapping": {k: v for k, v in split_mapping(n, idum0).items() if k != "mapping"}})

    # Explicit nonzero-source-start exclusion seek trap: row 0 contains real IDs 1,2,3 before excluded dummy 32.
    trap = make_exclusion_trap_system()
    res_trap = validate_case("exclusion-seek-start-dummy-span", [trap], prg_real, prg_ep, queue)
    all_rows += res_trap["rows"]; failures += res_trap["failures"]
    row0 = [int(x) for x in trap["excl"][0] if int(x) >= 0]
    dp_trap = trap["pos"][32].astype(np.float64)-trap["pos"][0].astype(np.float64)
    A_trap = SEPAIRS*float(trap["sr"][32,0])*float(trap["sr"][0,2])
    B_trap = SEPAIRS*float(trap["sr"][32,1])*float(trap["sr"][0,2])
    f_trap, e_trap = eval_sr4_ref(dp_trap, A_trap, B_trap)
    sens = float(np.linalg.norm(f_trap))
    print(f"EXCLUSION-TRAP row0={row0}; pair (real0,dummy32) at r=1.2 inside cutoff is excluded and must contribute exactly zero; would-be |F|={sens:.6e}, E={e_trap:.6e}", flush=True)
    if sens < 1.0e-3:
        failures.append("exclusion trap is insensitive (would-be force too small)")
    artifacts["exclusion_trap"] = {"row0": row0, "pair": [0, 32], "distance": 1.2, "would_be_force_norm": sens, "would_be_energy": float(e_trap), "validated": not res_trap["failures"]}

    # Exact cutoff behavior for three independent mixed pairs sharing one real atom.
    cut = make_cutoff_system()
    res_cut = validate_case("cutoff-exactness", [cut], prg_real, prg_ep, queue)
    all_rows += res_cut["rows"]; failures += res_cut["failures"]
    dpvals = []
    for idx, rr in enumerate((SRCUT-1e-6, SRCUT, SRCUT+1e-6), start=1):
        dp = np.array([rr, 0.0, 0.0], dtype=np.float64)
        A = SEPAIRS*cut["sr"][idx,0]*cut["sr"][0,2]
        B = SEPAIRS*cut["sr"][idx,1]*cut["sr"][0,2]
        _, ee = eval_sr4_ref(dp, A, B)
        dpvals.append(float(ee))
    print(f"CUTOFF pair oracle energies r=cut-1e-6/cut/cut+1e-6: {dpvals}; exact cutoff and beyond are zero", flush=True)
    artifacts["cutoff_oracle_energies"] = dpvals

    # Zero-real and zero-dummy range behavior.
    zero_real = make_mixed_system(33, 0, seed=8433)
    res_zr = validate_case("zero-real-all-dummy", [zero_real], prg_real, prg_ep, queue)
    all_rows += res_zr["rows"]; failures += res_zr["failures"]
    try:
        zd = test_zero_dummy(prg_real, prg_ep, queue)
        artifacts["zero_dummy"] = zd
    except AssertionError as err:
        failures.append(str(err))

    # Multi-replica batch with distinct positions/parameters; final replica is checked explicitly.
    systems_multi = [make_mixed_system(37, 23, seed=8700+i*19) for i in range(3)]
    res_multi = validate_case("multi-replica-final-check", systems_multi, prg_real, prg_ep, queue)
    all_rows += res_multi["rows"]; failures += res_multi["failures"]

    # Dirty-output and additive ordering proof.
    try:
        artifacts["double_run"] = test_double_run(prg_real, prg_ep, queue)
    except AssertionError as err:
        failures.append(str(err))

    # Direct-read diagnostic: first prove oracle parity, then collect the small tiled-vs-direct timing probe.
    if not failures:
        direct_sys = make_mixed_system(66, 31, seed=8866)
        res_direct = validate_case("direct-read-parity-boundary-66-31", [direct_sys], prg_real, prg_ep, queue, kernel_name="addEpairPN_direct_ex2")
        all_rows += res_direct["rows"]; failures += res_direct["failures"]
    if not failures:
        timing_tiled = bench_split_variant(prg_real, prg_ep, queue, "addEpairPN_ex2")
        timing_direct = bench_split_variant(prg_real, prg_ep, queue, "addEpairPN_direct_ex2")
        ratio = timing_direct["median_ms"]/timing_tiled["median_ms"]
        print(f"TIMING-RATIO direct/tiled median={ratio:.3f}; interpretation is device/input specific and not a production benchmark conclusion", flush=True)
        artifacts["timing_variant"] = {"tiled": timing_tiled, "direct": timing_direct, "direct_over_tiled_median": float(ratio)}
    else:
        print("TIMING variant skipped because correctness validation already failed", flush=True)

    summary = {
        "artifact": "Agent_8 split validation",
        "created_unix_time": time.time(),
        "device": {"name": device.name.strip(), "version": device.version.strip(), "driver_version": device.driver_version.strip(), "platform": platform.name.strip()},
        "source_hashes": {"EpairSR": sha256_bytes(epair_eval_bytes), "relax_epair": sha256_bytes(split_bytes), "relax_nonbond_pn": sha256_bytes(real_bytes), "composed": composed_sha},
        "options": options,
        "tolerances": {"ATOL_E": ATOL_E, "ATOL_F": ATOL_F, "RTOL": RTOL},
        "rows": all_rows,
        "artifacts": artifacts,
        "failures": failures,
    }
    (OUTDIR/"validation_results.json").write_text(json.dumps(summary, indent=2), encoding="utf-8")
    print(f"Wrote validation artifact: {OUTDIR/'validation_results.json'}", flush=True)

    if failures:
        print(f"FAILURES count={len(failures)}", flush=True)
        for s in failures:
            print(f"  FAIL {s}", flush=True)
        raise AssertionError("Agent_8 split validation failed")
    print(f"ALL SPLIT VALIDATION ROWS PASSED rows={len(all_rows)} elapsed={time.time()-t0:.3f}s", flush=True)
    print("=== Agent_8 test complete ===", flush=True)


if __name__ == "__main__":
    main()
