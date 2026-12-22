#!/usr/bin/env python3
"""test_ex2_baseline.py — Agent_5 oracle validation and timing smoke for relax_nonbond_pn.cl.

Independent scalar oracle provenance: transcribed from cpp/common_resources/cl/relax_multi.cl::getLJQH
and doc/Tasks/HbondEpair/task_master.md C2/D5. This file intentionally does not import the device implementation.
"""

import os
import sys
import json
import hashlib
import shutil
import subprocess
import time
import re
from pathlib import Path

import numpy as np
import pyopencl as cl

THIS_FILE = Path(__file__).resolve()
REPO_ROOT = THIS_FILE.parents[3]
KERNEL_PATH = REPO_ROOT / "cpp/common_resources/cl/relax_nonbond_pn.cl"
OUTDIR = THIS_FILE.parent / "out_a5"
COULOMB_CONST = 14.3996448915
EXCL_MAX = 16
NLOC = 32

# Float32 system-accumulation gates. The stricter isolated-pair gates in C4 are tighter; these include ordered float32 accumulation noise and are reported explicitly.
ATOL_F = 2.0e-5
RTOL_F = 1.0e-5
ATOL_E = 5.0e-5
RTOL_E = 1.0e-5

np.set_printoptions(linewidth=200, suppress=False)


def round_up(n, m):
    return ((n + m - 1) // m) * m


def sha256_bytes(data):
    return hashlib.sha256(data).hexdigest()


def git_blob_hash(data):
    return hashlib.sha1(b"blob " + str(len(data)).encode("ascii") + b"\0" + data).hexdigest()


def select_gpu():
    platforms = cl.get_platforms()
    gpus = []
    print("OpenCL platforms/devices:")
    for ip, platform in enumerate(platforms):
        print(f"  platform[{ip}] {platform.name} vendor={platform.vendor} version={platform.version}")
        for idv, device in enumerate(platform.get_devices()):
            is_gpu = bool(device.type & cl.device_type.GPU)
            print(f"    device[{idv}] {device.name} vendor={device.vendor} version={device.version} gpu={is_gpu}")
            if is_gpu:
                gpus.append((platform, device))
    if not gpus:
        raise RuntimeError("No OpenCL GPU device found; refusing CPU fallback for this GPU baseline test")
    preferred = [pd for pd in gpus if "nvidia" in (pd[1].vendor + " " + pd[1].name).lower()]
    platform, device = (preferred[0] if preferred else gpus[0])
    print(f"Selected OpenCL device: {device.name} vendor={device.vendor} version={device.version} preferred_nvidia={bool(preferred)}")
    return platform, device


def device_info(device):
    return {
        "name": device.name.strip(),
        "vendor": device.vendor.strip(),
        "version": device.version.strip(),
        "driver_version": device.driver_version.strip(),
        "opencl_c_version": device.opencl_c_version.strip(),
        "max_compute_units": int(device.max_compute_units),
        "max_work_group_size": int(device.max_work_group_size),
    }


def random_positions(rng, natoms, min_distance=1.25):
    side = max(8.0, 3.0 * float(natoms) ** (1.0 / 3.0))
    pts = []
    attempts = 0
    while len(pts) < natoms:
        attempts += 1
        if attempts > 200000:
            raise RuntimeError(f"Could not place {natoms} atoms with min_distance={min_distance}; side={side}")
        p = rng.uniform(-0.5 * side, 0.5 * side, size=3)
        if pts:
            d2 = np.min(np.sum((np.asarray(pts) - p[None, :]) ** 2, axis=1))
            if d2 < min_distance * min_distance:
                continue
        pts.append(p)
    return np.asarray(pts, dtype=np.float32)


def lattice_positions(natoms, spacing=2.3):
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
    excl = np.full((natoms, EXCL_MAX), -1, dtype=np.int32)
    for i, row in enumerate(rows):
        vals = sorted(row)
        if len(vals) > EXCL_MAX:
            raise ValueError(f"exclusion overflow at atom {i}: {len(vals)} > {EXCL_MAX}")
        excl[i, :len(vals)] = np.asarray(vals, dtype=np.int32)
    return excl


def make_system(natoms, seed, idum0=None, nnode=3, bLattice=False):
    if idum0 is None:
        idum0 = natoms
    if not (0 <= idum0 <= natoms):
        raise ValueError(f"invalid idum0={idum0} for natoms={natoms}")
    rng = np.random.default_rng(seed)
    pos = lattice_positions(natoms) if bLattice else random_positions(rng, natoms)
    types = rng.integers(0, 4, size=natoms, dtype=np.int32)
    base_R = np.array([0.95, 1.05, 1.15, 1.25], dtype=np.float32)
    base_sqrtE = np.array([0.07, 0.10, 0.13, 0.16], dtype=np.float32)
    base_Q = np.array([-0.12, 0.08, -0.04, 0.10], dtype=np.float32)
    reqs = np.zeros((natoms, 4), dtype=np.float32)
    reqs[:, 0] = base_R[types] + rng.uniform(-0.015, 0.015, size=natoms)
    reqs[:, 1] = base_sqrtE[types] + rng.uniform(-0.008, 0.008, size=natoms)
    reqs[:, 2] = base_Q[types] + rng.uniform(-0.025, 0.025, size=natoms)
    reqs[:, 3] = rng.uniform(-0.2, 0.2, size=natoms)  # legacy getLJQH ignores this lane; kept as a sentinel against hidden use
    if np.any(reqs[:, 0] <= 0.0) or np.any(reqs[:, 1] <= 0.0) or not np.all(np.isfinite(reqs)):
        raise RuntimeError("invalid generated REQ parameters")
    return {
        "natoms": int(natoms), "nnode": int(nnode), "idum0": int(idum0), "types": types,
        "pos": np.asarray(pos, dtype=np.float32), "reqs": reqs, "excl": chain_exclusions(natoms), "seed": int(seed),
    }


def make_two_active_system(natoms=32, nnode=3):
    pos = np.zeros((natoms, 3), dtype=np.float32)
    pos[:, 0] = np.arange(natoms, dtype=np.float32) * 5.0
    pos[1, 0] = pos[0, 0] + 1.35
    reqs = np.zeros((natoms, 4), dtype=np.float32)
    reqs[0] = (1.10, 0.16, 0.08, 0.0)
    reqs[1] = (1.20, 0.14, -0.05, 0.0)
    excl = np.full((natoms, EXCL_MAX), -1, dtype=np.int32)
    return {"natoms": natoms, "nnode": nnode, "idum0": natoms, "types": np.zeros(natoms, dtype=np.int32), "pos": pos, "reqs": reqs, "excl": excl, "seed": -1}


def pack_systems(systems):
    natoms = systems[0]["natoms"]
    nnode = systems[0]["nnode"]
    if any(s["natoms"] != natoms or s["nnode"] != nnode for s in systems):
        raise ValueError("homogeneous natoms/nnode required by the OpenCL ABI")
    ns = len(systems)
    nvec = natoms + nnode
    apos = np.full((ns, nvec, 4), np.nan, dtype=np.float32)
    aforce = np.full((ns, nvec, 4), np.nan, dtype=np.float32)
    reqs = np.stack([s["reqs"] for s in systems]).astype(np.float32)
    excl = np.stack([s["excl"] for s in systems]).astype(np.int32)
    lvecs = np.zeros((ns, 3, 4), dtype=np.float32)
    for isys in range(ns):
        apos[isys, :natoms, :3] = systems[isys]["pos"]
        apos[isys, :natoms, 3] = 0.0
        lvecs[isys, 0, 0] = 50.0
        lvecs[isys, 1, 1] = 50.0
        lvecs[isys, 2, 2] = 50.0
    return {"ns": ns, "natoms": natoms, "nnode": nnode, "nvec": nvec, "apos": apos, "aforce": aforce, "reqs": reqs, "excl": excl, "lvecs": lvecs}


def upload_batch(ctx, batch):
    mf = cl.mem_flags
    return {
        "apos": cl.Buffer(ctx, mf.READ_WRITE | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["apos"])),
        "aforce": cl.Buffer(ctx, mf.READ_WRITE | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["aforce"])),
        "reqs": cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["reqs"])),
        "excl": cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["excl"])),
        "lvecs": cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["lvecs"])),
    }


def kernel_args(batch, bufs, rdamp, alpha, idum0=None):
    args = [
        np.array([batch["natoms"], batch["nnode"], 0, 0], dtype=np.int32),
        bufs["apos"], bufs["aforce"], bufs["reqs"], bufs["excl"], bufs["lvecs"],
        np.array([0, 0, 0, 0], dtype=np.int32),
        np.array([rdamp, alpha, 0.0, 0.0], dtype=np.float32),
    ]
    if idum0 is not None:
        args.append(np.int32(idum0))
    return args


_KERNEL_CACHE = {}


def get_kernel(prg, kernel_name):
    kernel = _KERNEL_CACHE.get(kernel_name)
    if kernel is None:
        kernel = cl.Kernel(prg, kernel_name)
        _KERNEL_CACHE[kernel_name] = kernel
    return kernel


def extract_kernel_signature(source, kernel_name):
    clean = "\n".join(line.split("//")[0] for line in source.splitlines())
    match = re.search(r"__kernel\s+void\s+" + re.escape(kernel_name) + r"\s*\((.*?)\)\s*\{", clean, flags=re.S)
    if not match:
        raise ValueError(f"kernel signature not found for {kernel_name}")
    return "__kernel void " + kernel_name + "(" + match.group(1).strip() + ")"


def kernel_metadata(prg, device, source):
    out = {}
    for name in ("getNonBondSafe_ex2", "getNonBondReal_ex2"):
        kernel = get_kernel(prg, name)
        out[name] = {
            "signature": extract_kernel_signature(source, name),
            "work_group_size": int(kernel.get_work_group_info(cl.kernel_work_group_info.WORK_GROUP_SIZE, device)),
            "compile_work_group_size": [int(x) for x in kernel.get_work_group_info(cl.kernel_work_group_info.COMPILE_WORK_GROUP_SIZE, device)],
            "preferred_work_group_size_multiple": int(kernel.get_work_group_info(cl.kernel_work_group_info.PREFERRED_WORK_GROUP_SIZE_MULTIPLE, device)),
            "local_mem_size_bytes": int(kernel.get_work_group_info(cl.kernel_work_group_info.LOCAL_MEM_SIZE, device)),
            "private_mem_size_bytes": int(kernel.get_work_group_info(cl.kernel_work_group_info.PRIVATE_MEM_SIZE, device)),
        }
    return out


def run_nonbond_kernel(prg, queue, kernel_name, batch, bufs, rdamp, alpha, idum0=None):
    gx = round_up(batch["natoms"], NLOC)
    gy = batch["ns"]
    args = kernel_args(batch, bufs, rdamp, alpha, idum0=idum0)
    kernel = get_kernel(prg, kernel_name)
    evt = kernel(queue, (gx, gy), (NLOC, 1), *args)
    queue.finish()
    out = np.empty_like(batch["aforce"])
    cl.enqueue_copy(queue, out, bufs["aforce"], is_blocking=True)
    return out, {"global_x": gx, "global_y": gy, "local_x": NLOC, "local_y": 1, "event": evt}


def pair_legacy(dp, req, rdamp):
    r2 = float(np.dot(dp, dp))
    if r2 == 0.0:
        raise FloatingPointError("exact overlap is undefined for the legacy LJ oracle")
    ir2d = 1.0 / (r2 + rdamp * rdamp)
    ec = COULOMB_CONST * req[2] * np.sqrt(ir2d)
    ir2 = 1.0 / r2
    u2 = req[0] * req[0] * ir2
    u6 = u2 * u2 * u2
    vdw = u6 * req[1]
    energy = (u6 - 2.0) * vdw + ec
    fr = -12.0 * (u6 - 1.0) * vdw * ir2 - ec * ir2d
    return dp * fr, energy


def pair_d5(dp, req, rdamp, alpha):
    r2 = float(np.dot(dp, dp))
    if r2 == 0.0:
        raise FloatingPointError("exact overlap is undefined for the D5 oracle")
    r = np.sqrt(r2)
    ir2d = 1.0 / (r2 + rdamp * rdamp)
    u = np.exp(-alpha * (r - req[0]))
    ec = COULOMB_CONST * req[2] * np.sqrt(ir2d)
    sH = 1.0 - min(req[3], 0.0)   # H-bond amplification of the attractive branch, in the kernel since a47004ca (S4)
    emorse = req[1] * (u * u - 2.0 * u * sH)
    fr = -2.0 * alpha * req[1] * u * (u - sH) / r - ec * ir2d
    return dp * fr, emorse + ec


def oracle_nonbond(system, law, rdamp, alpha):
    natoms = system["natoms"]
    idum0 = system["idum0"] if law == "d5" else natoms
    pos = system["pos"].astype(np.float64)
    reqs = system["reqs"].astype(np.float64)
    out = np.zeros((natoms, 4), dtype=np.float64)
    directed_count = 0
    directed_energy = 0.0
    escale = 0.5 if law == "d5" else 1.0
    for i in range(natoms):
        if law == "d5" and i >= idum0:
            continue
        excluded = {int(v & 0xFFFFFF) for v in system["excl"][i] if int(v) != -1}
        for j in range(idum0):
            if j == i or j in excluded:
                continue
            dp = pos[j] - pos[i]
            req = np.array([reqs[i, 0] + reqs[j, 0], reqs[i, 1] * reqs[j, 1], reqs[i, 2] * reqs[j, 2], reqs[i, 3] * reqs[j, 3]], dtype=np.float64)
            if law == "legacy":
                fij, eij = pair_legacy(dp, req, rdamp)
            elif law == "d5":
                fij, eij = pair_d5(dp, req, rdamp, alpha)
            else:
                raise ValueError(f"unknown law {law}")
            out[i, :3] += fij
            out[i, 3] += escale * eij
            directed_count += 1
            directed_energy += eij
    unique_energy = 0.5 * directed_energy
    return out, {"directed_pairs": directed_count, "directed_energy": directed_energy, "unique_pair_energy": unique_energy, "idum0_or_range": idum0}


def count_expected_pairs(system, law):
    natoms = system["natoms"]
    nsrc = system["idum0"] if law == "d5" else natoms
    excluded = 0
    for i in range(nsrc):
        for code in system["excl"][i]:
            if int(code) == -1:
                continue
            j = int(code & 0xFFFFFF)
            if 0 <= j < nsrc and j != i:
                excluded += 1
    return nsrc * (nsrc - 1) - excluded


def compare_outputs(gpu, ref):
    if not np.all(np.isfinite(gpu)):
        raise FloatingPointError("GPU output contains NaN or infinity in atom slots")
    df = np.abs(gpu[:, :3] - ref[:, :3])
    de = np.abs(gpu[:, 3] - ref[:, 3])
    allowed_f = ATOL_F + RTOL_F * np.abs(ref[:, :3])
    allowed_e = ATOL_E + RTOL_E * np.abs(ref[:, 3])
    ratio_f = df / allowed_f
    ratio_e = de / allowed_e
    return {
        "max_abs_force": float(df.max()), "max_abs_energy": float(de.max()),
        "worst_force_ratio": float(ratio_f.max()), "worst_energy_ratio": float(ratio_e.max()),
        "force_pass": bool(ratio_f.max() <= 1.0), "energy_pass": bool(ratio_e.max() <= 1.0),
        "worst_force_index": np.unravel_index(int(np.argmax(ratio_f)), ratio_f.shape),
        "worst_energy_index": int(np.argmax(ratio_e)),
    }


def validate_case(case_name, systems, kernel_name, law, idum0, prg, queue, rdamp, alpha):
    batch = pack_systems(systems)
    bufs = upload_batch(prg.context, batch)
    out, launch = run_nonbond_kernel(prg, queue, kernel_name, batch, bufs, rdamp, alpha, idum0=(idum0 if kernel_name == "getNonBondReal_ex2" else None))
    launch = dict(launch)
    launch.pop("event", None)
    all_rows = []
    tail_nan_all = True
    dummy_zero_all = True
    for isys, system in enumerate(systems):
        ref, meta = oracle_nonbond(system, law, rdamp, alpha)
        expected_pairs = count_expected_pairs(system, law)
        if meta["directed_pairs"] != expected_pairs:
            raise AssertionError(f"oracle pair-count mismatch {case_name} sys{isys}: oracle={meta['directed_pairs']} expected={expected_pairs}")
        gpu_atoms = out[isys, :batch["natoms"], :].astype(np.float64)
        cmp = compare_outputs(gpu_atoms, ref)
        tail_nan = bool(np.all(np.isnan(out[isys, batch["natoms"]:, :]))) if batch["nnode"] > 0 else True
        tail_nan_all &= tail_nan
        dummy_zero = True
        if kernel_name == "getNonBondReal_ex2" and idum0 < batch["natoms"]:
            dummy_zero = bool(np.all(out[isys, idum0:batch["natoms"], :] == 0.0))
        dummy_zero_all &= dummy_zero
        row = {
            "case": case_name, "system": isys, "kernel": kernel_name, "law": law, "natoms": batch["natoms"], "nnode": batch["nnode"],
            "idum0": int(idum0), "launch": launch, "directed_pairs": int(meta["directed_pairs"]), "expected_pairs": int(expected_pairs),
            "sum_energy_gpu": float(gpu_atoms[:, 3].sum()), "sum_energy_ref": float(ref[:, 3].sum()),
            "unique_pair_energy_ref": float(meta["unique_pair_energy"]), "tail_nan_sentinel": tail_nan, "dummy_exact_zero": dummy_zero,
            **cmp,
        }
        wi = tuple(int(x) for x in cmp["worst_force_index"])
        row["worst_force_index"] = list(wi)
        all_rows.append(row)
        print(
            f"CASE {case_name}/sys{isys} {kernel_name} n={batch['natoms']} idum0={idum0} gx={launch['global_x']} "
            f"pairs={meta['directed_pairs']} max|dF|={cmp['max_abs_force']:.3e} max|dE|={cmp['max_abs_energy']:.3e} "
            f"ratioF={cmp['worst_force_ratio']:.3f} ratioE={cmp['worst_energy_ratio']:.3f} tailNaN={tail_nan} dummyZero={dummy_zero} "
            f"sumE gpu={row['sum_energy_gpu']:.8e} ref={row['sum_energy_ref']:.8e} unique={meta['unique_pair_energy']:.8e}",
            flush=True,
        )
    if not tail_nan_all:
        raise AssertionError(f"{case_name}: pi/tail output sentinel overwritten; padded lanes contaminated aforce")
    if not dummy_zero_all:
        raise AssertionError(f"{case_name}: dummy outputs are not exact zero after real-only pass on dirty buffer")
    return all_rows, out, batch, bufs


def validate_pair_energy_convention(prg, queue, rdamp, alpha):
    system = make_two_active_system()
    rows_l, out_l, batch_l, _ = validate_case("energy-convention-two-active", [system], "getNonBondSafe_ex2", "legacy", system["idum0"], prg, queue, rdamp, alpha)
    rows_r, out_r, batch_r, _ = validate_case("energy-convention-two-active", [system], "getNonBondReal_ex2", "d5", system["idum0"], prg, queue, rdamp, alpha)
    pos = system["pos"].astype(np.float64)
    reqs = system["reqs"].astype(np.float64)
    dp = pos[1] - pos[0]
    req = np.array([reqs[0, 0] + reqs[1, 0], reqs[0, 1] * reqs[1, 1], reqs[0, 2] * reqs[1, 2], 0.0], dtype=np.float64)
    _, epair_l = pair_legacy(dp, req, rdamp)
    _, epair_r = pair_d5(dp, req, rdamp, alpha)
    ratio_l0 = float(out_l[0, 0, 3] / epair_l)
    ratio_l1 = float(out_l[0, 1, 3] / epair_l)
    ratio_r0 = float(out_r[0, 0, 3] / epair_r)
    ratio_r1 = float(out_r[0, 1, 3] / epair_r)
    print(f"ENERGY-CONVENTION legacy endpoint/pair ratios=({ratio_l0:.9f},{ratio_l1:.9f}) expected≈1; real endpoint/pair ratios=({ratio_r0:.9f},{ratio_r1:.9f}) expected≈0.5", flush=True)
    for val, target in ((ratio_l0, 1.0), (ratio_l1, 1.0), (ratio_r0, 0.5), (ratio_r1, 0.5)):
        if abs(val - target) > 2.0e-5:
            raise AssertionError(f"energy convention ratio mismatch: got {val}, expected {target}")
    evidence = {
        "legacy_pair_energy": float(epair_l), "real_pair_energy": float(epair_r),
        "legacy_endpoint_ratios": [ratio_l0, ratio_l1], "real_endpoint_ratios": [ratio_r0, ratio_r1],
        "interpretation": "legacy comparator stores unhalved directed pair energy on each endpoint; PN real-only stores half-share directed pair energy on each endpoint",
    }
    return rows_l + rows_r, evidence


def repeatability_check(prg, queue, rdamp, alpha):
    system = make_system(33, seed=9033, idum0=25, nnode=3)
    batch = pack_systems([system])
    bufs = upload_batch(prg.context, batch)
    result = {"natoms": 33, "kernels": {}, "runs": 10}
    for kernel_name, law, idum0 in (("getNonBondSafe_ex2", "legacy", system["idum0"]), ("getNonBondReal_ex2", "d5", system["idum0"])):
        hashes = []
        for irep in range(10):
            out, _ = run_nonbond_kernel(prg, queue, kernel_name, batch, bufs, rdamp, alpha, idum0=(idum0 if kernel_name == "getNonBondReal_ex2" else None))
            atom_bytes = out[:, :batch["natoms"], :].copy().tobytes()
            hashes.append(sha256_bytes(atom_bytes))
        identical = len(set(hashes)) == 1
        print(f"REPEATABILITY {kernel_name}: 10 runs bit-identical={identical} sha256={hashes[0]}", flush=True)
        if not identical:
            raise AssertionError(f"{kernel_name} is not bit-repeatable over 10 identical runs")
        result["kernels"][kernel_name] = {"bit_identical": identical, "sha256": hashes[0]}
    return result


def benchmark_safe(prg, queue, device, rdamp):
    timings = {
        "kernel": "getNonBondSafe_ex2", "device": device_info(device), "reps": 20, "warmup": 3,
        "local_size": [NLOC, 1], "rdamp": rdamp, "cases": [],
    }
    for natoms in (100, 500, 2000):
        system = make_system(natoms, seed=12000 + natoms, idum0=natoms, nnode=0, bLattice=True)
        batch = pack_systems([system])
        bufs = upload_batch(prg.context, batch)
        for _ in range(3):
            run_nonbond_kernel(prg, queue, "getNonBondSafe_ex2", batch, bufs, rdamp, 0.0)
        times_ms = []
        gx = round_up(batch["natoms"], NLOC)
        args = kernel_args(batch, bufs, rdamp, 0.0)
        kernel = get_kernel(prg, "getNonBondSafe_ex2")
        for _ in range(20):
            evt = kernel(queue, (gx, batch["ns"]), (NLOC, 1), *args)
            evt.wait()
            t0 = evt.get_profiling_info(cl.profiling_info.START)
            t1 = evt.get_profiling_info(cl.profiling_info.END)
            times_ms.append((t1 - t0) * 1.0e-6)
        queue.finish()
        arr = np.asarray(times_ms, dtype=np.float64)
        case = {
            "natoms": natoms, "global_x": gx, "global_y": batch["ns"], "median_ms": float(np.median(arr)), "mean_ms": float(arr.mean()),
            "min_ms": float(arr.min()), "max_ms": float(arr.max()), "std_ms": float(arr.std()), "p25_ms": float(np.percentile(arr, 25)), "p75_ms": float(np.percentile(arr, 75)),
            "times_ms": [float(x) for x in arr], "dense_candidate_pairs_per_launch": int(natoms * natoms),
        }
        timings["cases"].append(case)
        print(f"TIMING getNonBondSafe_ex2 n={natoms} gx={gx} median={case['median_ms']:.4f} ms p25={case['p25_ms']:.4f} p75={case['p75_ms']:.4f} min={case['min_ms']:.4f} max={case['max_ms']:.4f}", flush=True)
    return timings


def main():
    t_start = time.time()
    OUTDIR.mkdir(parents=True, exist_ok=True)
    print("=== Agent_5 corrected OpenCL ex2 baseline validation ===", flush=True)
    print(f"kernel_path={KERNEL_PATH}", flush=True)
    print(f"outdir={OUTDIR}", flush=True)
    source_bytes = KERNEL_PATH.read_bytes()
    source_hash = {
        "sha256": sha256_bytes(source_bytes),
        "git_blob_sha1": git_blob_hash(source_bytes),
        "bytes": len(source_bytes),
    }
    git_head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    print(f"source sha256={source_hash['sha256']} git_blob={source_hash['git_blob_sha1']} repo_head={git_head}", flush=True)

    platform, device = select_gpu()
    ctx = cl.Context([device])
    queue = cl.CommandQueue(ctx, properties=cl.command_queue_properties.PROFILING_ENABLE)
    source = source_bytes.decode("utf-8")
    build_options = ""
    print("Compiling relax_nonbond_pn.cl with default build options ...", flush=True)
    prg = cl.Program(ctx, source).build(options=build_options)
    build_log = prg.get_build_info(device, cl.program_build_info.LOG)
    kernels = sorted(k.function_name for k in prg.all_kernels())
    print(f"Compilation complete. kernels={kernels} build_log={build_log!r}", flush=True)
    expected_kernels = ["getNonBondRealStripe", "getNonBondReal_ex2", "getNonBondSafe_ex2"]   # Stripe added in 9bb83b0d
    if kernels != expected_kernels:
        raise AssertionError(f"unexpected kernel inventory {kernels}, expected {expected_kernels}")
    kmeta = kernel_metadata(prg, device, source)
    for kname, meta in kmeta.items():
        print(f"KERNEL-META {kname}: local_mem={meta['local_mem_size_bytes']}B private_mem={meta['private_mem_size_bytes']}B preferred_multiple={meta['preferred_work_group_size_multiple']} max_wg={meta['work_group_size']} compile_wg={meta['compile_work_group_size']}", flush=True)
        print(f"KERNEL-SIGNATURE {kname}: {meta['signature']}", flush=True)

    rdamp = 0.5
    alpha = 2.0
    rows = []
    print(f"Oracle inputs: isolated nPBC=(0,0,0), rdamp={rdamp}, alpha={alpha}, exclusions=symmetric chain 1-2/1-3, positions/REQs float32-exact", flush=True)

    conv_rows, conv_evidence = validate_pair_energy_convention(prg, queue, rdamp, alpha)
    rows.extend(conv_rows)

    sizes = (31, 32, 33, 63, 64, 65, 100)
    for natoms in sizes:
        ndum = max(1, natoms // 4)
        idum0 = natoms - ndum
        system = make_system(natoms, seed=5000 + natoms, idum0=idum0, nnode=3)
        r1, _, _, _ = validate_case(f"size{natoms}", [system], "getNonBondSafe_ex2", "legacy", system["idum0"], prg, queue, rdamp, alpha)
        rows.extend(r1)
        r2, _, _, _ = validate_case(f"size{natoms}", [system], "getNonBondReal_ex2", "d5", idum0, prg, queue, rdamp, alpha)
        rows.extend(r2)

    system_full = make_system(65, seed=8865, idum0=65, nnode=3)
    rfull, _, _, _ = validate_case("real-only-idum0-equals-natoms", [system_full], "getNonBondReal_ex2", "d5", 65, prg, queue, rdamp, alpha)
    rows.extend(rfull)

    systems_multi = [make_system(33, seed=7000 + isys * 17, idum0=25, nnode=3) for isys in range(3)]
    rml, _, _, _ = validate_case("multi-replica-final-check", systems_multi, "getNonBondSafe_ex2", "legacy", 25, prg, queue, rdamp, alpha)
    rows.extend(rml)
    rmr, _, _, _ = validate_case("multi-replica-final-check", systems_multi, "getNonBondReal_ex2", "d5", 25, prg, queue, rdamp, alpha)
    rows.extend(rmr)

    repeatability = repeatability_check(prg, queue, rdamp, alpha)

    checkers = {name: shutil.which(name) for name in ("oclgrind", "clarmor", "compute-sanitizer", "cuda-memcheck")}
    available_checkers = {k: v for k, v in checkers.items() if v}
    if available_checkers:
        print(f"OpenCL memory/race checker candidates found: {available_checkers}; primary correctness evidence remains oracle, guards, sentinels and repeatability", flush=True)
    else:
        print("OpenCL memory/race checker availability: oclgrind/clarmor/compute-sanitizer/cuda-memcheck not found on PATH; using guarded-access inspection, sentinel memory, oracle agreement and 10-run bit repeatability", flush=True)

    failures = [r for r in rows if not (r["force_pass"] and r["energy_pass"])]
    validation = {
        "artifact": "Agent_5 validation", "created_unix_time": time.time(), "repo_head": git_head, "kernel_path": str(KERNEL_PATH), "source_hash": source_hash,
        "device": device_info(device), "build_options": build_options, "build_log": build_log, "kernels": kernels, "kernel_metadata": kmeta,
        "tolerances": {"ATOL_F": ATOL_F, "RTOL_F": RTOL_F, "ATOL_E": ATOL_E, "RTOL_E": RTOL_E},
        "energy_convention": conv_evidence, "repeatability": repeatability, "race_checker": {"paths": checkers, "available": available_checkers},
        "rows": rows, "failures": failures,
    }
    val_path = OUTDIR / "validation_results.json"
    val_path.write_text(json.dumps(validation, indent=2), encoding="utf-8")
    print(f"Wrote validation artifact: {val_path}", flush=True)

    timings = benchmark_safe(prg, queue, device, rdamp)
    timings.update({"repo_head": git_head, "source_hash": source_hash, "kernel_path": str(KERNEL_PATH), "kernel_metadata": {"getNonBondSafe_ex2": kmeta["getNonBondSafe_ex2"]}})
    timing_path = OUTDIR / "baseline_timings.json"
    timing_path.write_text(json.dumps(timings, indent=2), encoding="utf-8")
    print(f"Wrote timing artifact: {timing_path}", flush=True)

    if failures:
        print(f"VALIDATION FAILURES count={len(failures)}", flush=True)
        for r in failures:
            print(f"  FAIL {r['case']} sys{r['system']} {r['kernel']} ratioF={r['worst_force_ratio']:.3f} ratioE={r['worst_energy_ratio']:.3f} maxdF={r['max_abs_force']:.3e} maxdE={r['max_abs_energy']:.3e}", flush=True)
        raise AssertionError(f"{len(failures)} validation rows outside float32 tolerance")
    print(f"ALL VALIDATION ROWS PASSED rows={len(rows)} elapsed={time.time()-t_start:.3f}s", flush=True)
    print("=== Agent_5 test complete ===", flush=True)


if __name__ == "__main__":
    main()
