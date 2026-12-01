#!/usr/bin/env python3
"""test_gpu_fused.py — Agent_7 oracle validation for fused PN OpenCL gather.

Independent scalar oracle provenance:
- D5 real-real law transcribed from doc/Tasks/HbondEpair/task_master.md C2 and A5 getNonBondReal_ex2.
- SR4 law transcribed from doc/DevNotes/Hbond_epair_implementation_review.md §1.3 and EpairSR.cl::getSR4_EF.
The device implementation is not imported; this oracle enumerates the same C3/C5 pair classes independently.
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
SR_PATH = REPO_ROOT / "cpp/common_resources/cl/EpairSR.cl"
OUTDIR = THIS_FILE.parent / "out_a7"
COMPOSED_PATH = OUTDIR / "composed_relax_nonbond_pn.cl"
COULOMB_CONST = 14.3996448915
EXCL_MAX = 16
NLOC = 32
BUILD_OPTIONS = "-cl-std=CL2.0 -DSR_EVAL=getSR4_EF"
RDAMP = 0.5
ALPHA = 2.0
SRCUT = 1.5
ISRcut2 = float(np.float32(1.0 / (SRCUT * SRCUT)))
SEPAIRS = 0.7

# C4 provisional float32 isolated-pair gates, applied per atom/component after system accumulation.
ATOL_F = 1.0e-5
RTOL_F = 1.0e-5
ATOL_E = 1.0e-6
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
    print("OpenCL platforms/devices:", flush=True)
    for ip, platform in enumerate(platforms):
        print(f"  platform[{ip}] {platform.name} vendor={platform.vendor} version={platform.version}", flush=True)
        for idv, device in enumerate(platform.get_devices()):
            is_gpu = bool(device.type & cl.device_type.GPU)
            print(f"    device[{idv}] {device.name} vendor={device.vendor} version={device.version} gpu={is_gpu}", flush=True)
            if is_gpu:
                gpus.append((platform, device))
    if not gpus:
        raise RuntimeError("No OpenCL GPU device found; refusing CPU fallback for this GPU fused test")
    preferred = [pd for pd in gpus if "nvidia" in (pd[1].vendor + " " + pd[1].name).lower()]
    platform, device = (preferred[0] if preferred else gpus[0])
    print(f"Selected OpenCL device: {device.name} vendor={device.vendor} version={device.version} preferred_nvidia={bool(preferred)}", flush=True)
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


def lattice_positions(natoms, spacing=1.17):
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


def make_system_a5(natoms, seed, idum0=None, nnode=3, bLattice=False):
    """Exact A5 generator used only for archived bit-regression hashes."""
    if idum0 is None:
        idum0 = natoms
    rng = np.random.default_rng(seed)
    pos = lattice_positions(natoms, spacing=2.3) if bLattice else random_positions(rng, natoms)
    types = rng.integers(0, 4, size=natoms, dtype=np.int32)
    base_R = np.array([0.95, 1.05, 1.15, 1.25], dtype=np.float32)
    base_sqrtE = np.array([0.07, 0.10, 0.13, 0.16], dtype=np.float32)
    base_Q = np.array([-0.12, 0.08, -0.04, 0.10], dtype=np.float32)
    reqs = np.zeros((natoms, 4), dtype=np.float32)
    reqs[:, 0] = base_R[types] + rng.uniform(-0.015, 0.015, size=natoms)
    reqs[:, 1] = base_sqrtE[types] + rng.uniform(-0.008, 0.008, size=natoms)
    reqs[:, 2] = base_Q[types] + rng.uniform(-0.025, 0.025, size=natoms)
    reqs[:, 3] = rng.uniform(-0.2, 0.2, size=natoms)
    return {
        "natoms": int(natoms), "nnode": int(nnode), "idum0": int(idum0), "types": types,
        "pos": np.asarray(pos, dtype=np.float32), "reqs": reqs, "sr": np.zeros((natoms, 4), dtype=np.float32),
        "excl": chain_exclusions(natoms), "seed": int(seed),
    }


def make_system_pn(natoms, seed, idum0, nnode=3):
    """Homogeneous PN test system with contiguous dummy tail and nonzero SR/REQ channels."""
    if not (0 <= idum0 <= natoms):
        raise ValueError(f"invalid idum0={idum0} for natoms={natoms}")
    rng = np.random.default_rng(seed)
    pos = lattice_positions(natoms, spacing=1.17)
    types = rng.integers(0, 4, size=natoms, dtype=np.int32)
    base_R = np.array([1.00, 1.08, 1.16, 1.24], dtype=np.float32)
    base_sqrtE = np.array([0.045, 0.060, 0.075, 0.090], dtype=np.float32)
    base_Q = np.array([-0.08, 0.05, -0.03, 0.07], dtype=np.float32)
    reqs = np.zeros((natoms, 4), dtype=np.float32)
    reqs[:, 0] = base_R[types] + rng.uniform(-0.010, 0.010, size=natoms)
    reqs[:, 1] = base_sqrtE[types] + rng.uniform(-0.004, 0.004, size=natoms)
    reqs[:, 2] = base_Q[types] + rng.uniform(-0.015, 0.015, size=natoms)
    reqs[:, 3] = 0.0
    sr = np.zeros((natoms, 4), dtype=np.float32)
    real_base = np.array([0.055, 0.075, 0.095, 0.115], dtype=np.float32)
    sr[:idum0, 2] = real_base[types[:idum0]] + rng.uniform(-0.004, 0.004, size=idum0)
    amp0 = np.array([0.32, -0.24, 0.40, -0.18], dtype=np.float32)
    amp1 = np.array([-0.11, 0.16, -0.07, 0.21], dtype=np.float32)
    if idum0 < natoms:
        sr[idum0:, 0] = amp0[types[idum0:]] + rng.uniform(-0.015, 0.015, size=natoms - idum0)
        sr[idum0:, 1] = amp1[types[idum0:]] + rng.uniform(-0.010, 0.010, size=natoms - idum0)
    if np.any(reqs[:, 0] <= 0.0) or np.any(reqs[:, 1] <= 0.0) or not np.all(np.isfinite(reqs)) or not np.all(np.isfinite(sr)):
        raise RuntimeError("invalid generated PN parameters")
    if np.any(sr[:idum0, 2] == 0.0):
        raise RuntimeError("generated zero real weight")
    return {
        "natoms": int(natoms), "nnode": int(nnode), "idum0": int(idum0), "types": types,
        "pos": np.asarray(pos, dtype=np.float32), "reqs": reqs, "sr": sr,
        "excl": chain_exclusions(natoms), "seed": int(seed),
    }


def make_inert_system(natoms=4, idum0=1, nnode=3):
    pos = np.zeros((natoms, 3), dtype=np.float32)
    pos[:, 0] = np.arange(natoms, dtype=np.float32) * 10.0
    return {
        "natoms": int(natoms), "nnode": int(nnode), "idum0": int(idum0), "types": np.zeros(natoms, dtype=np.int32),
        "pos": pos, "reqs": np.zeros((natoms, 4), dtype=np.float32), "sr": np.zeros((natoms, 4), dtype=np.float32),
        "excl": np.full((natoms, EXCL_MAX), -1, dtype=np.int32), "seed": -1,
    }


def activate_mixed_pair(system, ireal=0, idum=1, distance=1.0, realw=0.31, amp0=0.42, amp1=-0.17):
    system["pos"][ireal] = (0.0, 0.0, 0.0)
    system["pos"][idum] = (distance, 0.0, 0.0)
    system["sr"][ireal] = (0.0, 0.0, realw, 0.0)
    system["sr"][idum] = (amp0, amp1, 0.0, 0.0)
    return system


def activate_real_pair(system, i=0, j=1, distance=1.35):
    system["pos"][i] = (0.0, 0.0, 0.0)
    system["pos"][j] = (distance, 0.0, 0.0)
    system["reqs"][i] = (1.10, 0.12, 0.06, 0.0)
    system["reqs"][j] = (1.20, 0.10, -0.04, 0.0)
    return system


def pack_systems(systems):
    natoms = systems[0]["natoms"]
    nnode = systems[0]["nnode"]
    idum0 = systems[0]["idum0"]
    if any(s["natoms"] != natoms or s["nnode"] != nnode or s["idum0"] != idum0 for s in systems):
        raise ValueError("homogeneous natoms/nnode/idum0 required by this OpenCL test batch")
    ns = len(systems)
    nvec = natoms + nnode
    apos = np.full((ns, nvec, 4), np.nan, dtype=np.float32)
    aforce = np.full((ns, nvec, 4), np.nan, dtype=np.float32)
    reqs = np.stack([s["reqs"] for s in systems]).astype(np.float32)
    sr = np.stack([s["sr"] for s in systems]).astype(np.float32)
    excl = np.stack([s["excl"] for s in systems]).astype(np.int32)
    lvecs = np.zeros((ns, 3, 4), dtype=np.float32)
    for isys in range(ns):
        apos[isys, :natoms, :3] = systems[isys]["pos"]
        apos[isys, :natoms, 3] = 0.0
        lvecs[isys, 0, 0] = 50.0
        lvecs[isys, 1, 1] = 50.0
        lvecs[isys, 2, 2] = 50.0
    return {"ns": ns, "natoms": natoms, "nnode": nnode, "nvec": nvec, "idum0": idum0, "apos": apos, "aforce": aforce, "reqs": reqs, "sr": sr, "excl": excl, "lvecs": lvecs}


def upload_batch(ctx, batch):
    mf = cl.mem_flags
    return {
        "apos": cl.Buffer(ctx, mf.READ_WRITE | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["apos"])),
        "aforce": cl.Buffer(ctx, mf.READ_WRITE | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["aforce"])),
        "reqs": cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["reqs"])),
        "sr": cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["sr"])),
        "excl": cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["excl"])),
        "lvecs": cl.Buffer(ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(batch["lvecs"])),
    }


def base_kernel_args(batch, bufs, rdamp=RDAMP, alpha=ALPHA):
    return [
        np.array([batch["natoms"], batch["nnode"], 0, 0], dtype=np.int32),
        bufs["apos"], bufs["aforce"], bufs["reqs"], bufs["excl"], bufs["lvecs"],
        np.array([0, 0, 0, 0], dtype=np.int32),
        np.array([rdamp, alpha, 0.0, 0.0], dtype=np.float32),
    ]


def kernel_args(batch, bufs, kernel_name, idum0=None, sEpairs=SEPAIRS):
    args = base_kernel_args(batch, bufs)
    if kernel_name == "getNonBondReal_ex2":
        args.append(np.int32(idum0))
    elif kernel_name == "getNonBondPN_ex2":
        args.extend([np.int32(idum0), bufs["sr"], np.float32(ISRcut2), np.float32(sEpairs)])
    elif kernel_name != "getNonBondSafe_ex2":
        raise ValueError(f"unknown kernel {kernel_name}")
    return args


def make_kernel(prg, kernel_name):
    return cl.Kernel(prg, kernel_name)


def run_nonbond_kernel(prg, queue, kernel_name, batch, bufs, idum0=None, sEpairs=SEPAIRS):
    gx = round_up(batch["natoms"], NLOC)
    gy = batch["ns"]
    args = kernel_args(batch, bufs, kernel_name, idum0=idum0, sEpairs=sEpairs)
    kernel = make_kernel(prg, kernel_name)
    evt = kernel(queue, (gx, gy), (NLOC, 1), *args)
    queue.finish()
    out = np.empty_like(batch["aforce"])
    cl.enqueue_copy(queue, out, bufs["aforce"], is_blocking=True)
    return out, {"global_x": gx, "global_y": gy, "local_x": NLOC, "local_y": 1, "event": evt}


def extract_kernel_signature(source, kernel_name):
    clean = "\n".join(line.split("//")[0] for line in source.splitlines())
    match = re.search(r"__kernel\s+void\s+" + re.escape(kernel_name) + r"\s*\((.*?)\)\s*\{", clean, flags=re.S)
    if not match:
        raise ValueError(f"kernel signature not found for {kernel_name}")
    return "__kernel void " + kernel_name + "(" + match.group(1).strip() + ")"


def kernel_metadata(prg, device, source, names):
    out = {}
    for name in names:
        kernel = make_kernel(prg, name)
        out[name] = {
            "signature": extract_kernel_signature(source, name),
            "work_group_size": int(kernel.get_work_group_info(cl.kernel_work_group_info.WORK_GROUP_SIZE, device)),
            "compile_work_group_size": [int(x) for x in kernel.get_work_group_info(cl.kernel_work_group_info.COMPILE_WORK_GROUP_SIZE, device)],
            "preferred_work_group_size_multiple": int(kernel.get_work_group_info(cl.kernel_work_group_info.PREFERRED_WORK_GROUP_SIZE_MULTIPLE, device)),
            "local_mem_size_bytes": int(kernel.get_work_group_info(cl.kernel_work_group_info.LOCAL_MEM_SIZE, device)),
            "private_mem_size_bytes": int(kernel.get_work_group_info(cl.kernel_work_group_info.PRIVATE_MEM_SIZE, device)),
        }
    return out


def pair_d5(dp, req, rdamp=RDAMP, alpha=ALPHA):
    r2 = float(np.dot(dp, dp))
    if r2 == 0.0:
        raise FloatingPointError("exact overlap is undefined for the D5 oracle")
    r = np.sqrt(r2)
    ir2d = 1.0 / (r2 + rdamp * rdamp)
    u = np.exp(-alpha * (r - req[0]))
    ec = COULOMB_CONST * req[2] * np.sqrt(ir2d)
    emorse = req[1] * (u * u - 2.0 * u)
    fr = -2.0 * alpha * req[1] * u * (u - 1.0) / r - ec * ir2d
    return dp * fr, emorse + ec


def pair_legacy(dp, req, rdamp=RDAMP):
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


def pair_sr4(dp, A, B, iSRcut2=ISRcut2):
    q = float(np.dot(dp, dp)) * iSRcut2
    if q >= 1.0:
        return np.zeros(3, dtype=np.float64), 0.0
    V = 1.0 - q
    G = A + B * q
    E = G * V * V
    cof = 2.0 * iSRcut2 * V * (B * V - 2.0 * G)
    return dp * cof, E


def mix_req(reqi, reqj):
    return np.array([reqi[0] + reqj[0], reqi[1] * reqj[1], reqi[2] * reqj[2], 0.0], dtype=np.float64)


def oracle_pn(system, mode="full", rdamp=RDAMP, alpha=ALPHA, iSRcut2=ISRcut2, sEpairs=SEPAIRS):
    """Independent directed C5 pair oracle. mode: full, real (zero SR), or sr (SR increment)."""
    if mode not in ("full", "real", "sr"):
        raise ValueError(f"unknown oracle mode {mode}")
    natoms = system["natoms"]
    idum0 = system["idum0"]
    pos = system["pos"].astype(np.float64)
    reqs = system["reqs"].astype(np.float64)
    sr = system["sr"].astype(np.float64)
    out = np.zeros((natoms, 4), dtype=np.float64)
    count_candidate = 0
    count_rr = 0
    count_mixed = 0
    count_dd = 0
    count_sr_inside = 0
    count_rr_eval = 0
    count_sr_eval = 0
    raw_energy = 0.0
    raw_energy_rr = 0.0
    raw_energy_sr = 0.0
    for i in range(natoms):
        excluded = {int(v & 0xFFFFFF) for v in system["excl"][i] if int(v) != -1}
        idum = i >= idum0
        for j in range(natoms):
            if j == i or j in excluded:
                continue
            jdum = j >= idum0
            count_candidate += 1
            if idum and jdum:
                count_dd += 1
                continue
            dp = pos[j] - pos[i]
            if (not idum) and (not jdum):
                count_rr += 1
                if mode in ("full", "real"):
                    fij, eij = pair_d5(dp, mix_req(reqs[i], reqs[j]), rdamp, alpha)
                    out[i, :3] += fij
                    out[i, 3] += 0.5 * eij
                    count_rr_eval += 1
                    raw_energy += eij
                    raw_energy_rr += eij
            else:
                count_mixed += 1
                q = float(np.dot(dp, dp)) * iSRcut2
                if q < 1.0:
                    count_sr_inside += 1
                    if mode in ("full", "sr"):
                        if idum:
                            A = sEpairs * sr[i, 0] * sr[j, 2]
                            B = sEpairs * sr[i, 1] * sr[j, 2]
                        else:
                            A = sEpairs * sr[j, 0] * sr[i, 2]
                            B = sEpairs * sr[j, 1] * sr[i, 2]
                        fij, eij = pair_sr4(dp, A, B, iSRcut2)
                        out[i, :3] += fij
                        out[i, 3] += 0.5 * eij
                        count_sr_eval += 1
                        raw_energy += eij
                        raw_energy_sr += eij
    return out, {
        "candidate_directed": count_candidate,
        "rr_directed": count_rr,
        "mixed_directed": count_mixed,
        "dd_directed": count_dd,
        "sr_inside_directed": count_sr_inside,
        "rr_evaluated": count_rr_eval,
        "sr_evaluated": count_sr_eval,
        "raw_directed_energy": raw_energy,
        "raw_directed_energy_rr": raw_energy_rr,
        "raw_directed_energy_sr": raw_energy_sr,
        "sum_endpoint_energy_expected": 0.5 * raw_energy,
    }


def count_classes_independent(system):
    natoms = system["natoms"]
    idum0 = system["idum0"]
    rr = mixed = dd = inside = 0
    for i in range(natoms):
        excluded = {int(v & 0xFFFFFF) for v in system["excl"][i] if int(v) != -1}
        for j in range(i + 1, natoms):
            if j in excluded:
                continue
            idum = i >= idum0
            jdum = j >= idum0
            if idum and jdum:
                dd += 2
            elif idum != jdum:
                mixed += 2
                dp = system["pos"][j].astype(np.float64) - system["pos"][i].astype(np.float64)
                if float(np.dot(dp, dp)) * ISRcut2 < 1.0:
                    inside += 2
            else:
                rr += 2
    return {"rr_directed": rr, "mixed_directed": mixed, "dd_directed": dd, "sr_inside_directed": inside}


def compare_outputs(gpu, ref, atol_f=ATOL_F, rtol_f=RTOL_F, atol_e=ATOL_E, rtol_e=RTOL_E):
    if not np.all(np.isfinite(gpu)):
        raise FloatingPointError("GPU output contains NaN or infinity in atom slots")
    df = np.abs(gpu[:, :3] - ref[:, :3])
    de = np.abs(gpu[:, 3] - ref[:, 3])
    allowed_f = atol_f + rtol_f * np.abs(ref[:, :3])
    allowed_e = atol_e + rtol_e * np.abs(ref[:, 3])
    ratio_f = df / allowed_f
    ratio_e = de / allowed_e
    return {
        "max_abs_force": float(df.max()), "max_abs_energy": float(de.max()),
        "worst_force_ratio": float(ratio_f.max()), "worst_energy_ratio": float(ratio_e.max()),
        "force_pass": bool(ratio_f.max() <= 1.0), "energy_pass": bool(ratio_e.max() <= 1.0),
        "worst_force_index": [int(x) for x in np.unravel_index(int(np.argmax(ratio_f)), ratio_f.shape)],
        "worst_energy_index": int(np.argmax(ratio_e)),
    }


def class_count_check(system, meta):
    indep = count_classes_independent(system)
    for key in ("rr_directed", "mixed_directed", "dd_directed", "sr_inside_directed"):
        if meta[key] != indep[key]:
            raise AssertionError(f"oracle class-count mismatch {key}: oracle={meta[key]} independent={indep[key]}")
    if meta["candidate_directed"] != meta["rr_directed"] + meta["mixed_directed"] + meta["dd_directed"]:
        raise AssertionError("oracle class-count partition does not sum to candidate count")
    return indep


def row_common(case, rowkind, isys, system, batch, launch, meta, gpu_atoms, ref, cmp, extra=None):
    row = {
        "case": case, "rowkind": rowkind, "system": int(isys), "kernel": "getNonBondPN_ex2", "natoms": batch["natoms"], "nnode": batch["nnode"], "idum0": batch["idum0"],
        "launch": dict(launch), "counts": {k: int(v) for k, v in meta.items() if k.endswith("directed") or k.endswith("evaluated")},
        "sum_energy_gpu": float(gpu_atoms[:, 3].sum()), "sum_energy_ref": float(ref[:, 3].sum()),
        "sum_endpoint_energy_expected": float(meta["sum_endpoint_energy_expected"]),
        **cmp,
    }
    if extra:
        row.update(extra)
    return row


def validate_fused_case(case_name, systems, prg, queue, sEpairs=SEPAIRS, partition=True):
    batch = pack_systems(systems)
    bufs = upload_batch(prg.context, batch)
    out_combined, launch = run_nonbond_kernel(prg, queue, "getNonBondPN_ex2", batch, bufs, idum0=batch["idum0"], sEpairs=sEpairs)
    launch = dict(launch)
    launch.pop("event", None)
    rows = []
    references = []
    tail_nan_all = True
    for isys, system in enumerate(systems):
        ref_full, meta_full = oracle_pn(system, mode="full", sEpairs=sEpairs)
        class_count_check(system, meta_full)
        gpu_atoms = out_combined[isys, :batch["natoms"], :].astype(np.float64)
        cmp = compare_outputs(gpu_atoms, ref_full)
        tail_nan = bool(np.all(np.isnan(out_combined[isys, batch["natoms"]:, :]))) if batch["nnode"] > 0 else True
        tail_nan_all &= tail_nan
        row = row_common(case_name, "combined-full-oracle", isys, system, batch, launch, meta_full, gpu_atoms, ref_full, cmp, {"sEpairs": sEpairs, "tail_nan_sentinel": tail_nan})
        rows.append(row)
        references.append((ref_full, meta_full))
        print(
            f"CASE {case_name}/sys{isys} combined n={batch['natoms']} idum0={batch['idum0']} gx={launch['global_x']} "
            f"RR={meta_full['rr_directed']} mix={meta_full['mixed_directed']} SRin={meta_full['sr_inside_directed']} DD={meta_full['dd_directed']} "
            f"max|dF|={cmp['max_abs_force']:.3e} max|dE|={cmp['max_abs_energy']:.3e} ratioF={cmp['worst_force_ratio']:.3f} ratioE={cmp['worst_energy_ratio']:.3f} "
            f"tailNaN={tail_nan} sumE gpu={row['sum_energy_gpu']:.8e} ref={row['sum_energy_ref']:.8e}",
            flush=True,
        )
    if not tail_nan_all:
        raise AssertionError(f"{case_name}: pi/tail output sentinel overwritten")

    partition_evidence = None
    if partition:
        out_zero, _ = run_nonbond_kernel(prg, queue, "getNonBondPN_ex2", batch, bufs, idum0=batch["idum0"], sEpairs=0.0)
        out_realpass, _ = run_nonbond_kernel(prg, queue, "getNonBondReal_ex2", batch, bufs, idum0=batch["idum0"])
        bitwise_real = []
        numerical_real = []
        for isys, system in enumerate(systems):
            ref_real, meta_real = oracle_pn(system, mode="real", sEpairs=sEpairs)
            ref_sr, meta_sr = oracle_pn(system, mode="sr", sEpairs=sEpairs)
            gpu_zero = out_zero[isys, :batch["natoms"], :].astype(np.float64)
            gpu_realpass = out_realpass[isys, :batch["natoms"], :].astype(np.float64)
            cmp_zero = compare_outputs(gpu_zero, ref_real)
            cmp_zero_vs_realpass = compare_outputs(gpu_zero, gpu_realpass)
            if not (cmp_zero_vs_realpass["force_pass"] and cmp_zero_vs_realpass["energy_pass"]):
                raise AssertionError(f"{case_name}/sys{isys}: zero-scale fused output does not numerically match getNonBondReal_ex2")
            row_zero = row_common(case_name, "zero-scale-real-oracle", isys, system, batch, launch, meta_real, gpu_zero, ref_real, cmp_zero, {"sEpairs": 0.0, "zero_scale_vs_realpass": cmp_zero_vs_realpass})
            rows.append(row_zero)
            srinc_gpu = out_combined[isys, :batch["natoms"], :].astype(np.float64) - out_zero[isys, :batch["natoms"], :].astype(np.float64)
            cmp_srinc = compare_outputs(srinc_gpu, ref_sr)
            row_sr = row_common(case_name, "sr-increment-oracle", isys, system, batch, launch, meta_sr, srinc_gpu, ref_sr, cmp_srinc, {"sEpairs": sEpairs})
            rows.append(row_sr)
            bit_eq = bool(np.array_equal(out_zero[isys, :batch["natoms"], :], out_realpass[isys, :batch["natoms"], :]))
            bitwise_real.append(bit_eq)
            numerical_real.append(cmp_zero_vs_realpass)
            print(
                f"PARTITION {case_name}/sys{isys} zeroScale max|dF|={cmp_zero['max_abs_force']:.3e} ratioF={cmp_zero['worst_force_ratio']:.3f} "
                f"SRinc max|dF|={cmp_srinc['max_abs_force']:.3e} ratioF={cmp_srinc['worst_force_ratio']:.3f} ratioE={cmp_srinc['worst_energy_ratio']:.3f} "
                f"zeroVsReal max|dF|={cmp_zero_vs_realpass['max_abs_force']:.3e} max|dE|={cmp_zero_vs_realpass['max_abs_energy']:.3e} bitZeroVsReal={bit_eq}",
                flush=True,
            )
        if not all(bitwise_real):
            maxdiff = 0.0
            ndiff = 0
            for isys in range(len(systems)):
                diffmask = out_zero[isys, :batch["natoms"], :] != out_realpass[isys, :batch["natoms"], :]
                ndiff += int(diffmask.sum())
                maxdiff = max(maxdiff, float(np.max(np.abs(out_zero[isys, :batch["natoms"], :].astype(np.float64) - out_realpass[isys, :batch["natoms"], :].astype(np.float64)))))
            print(f"ZERO-SCALE-NOTE {case_name}: fused zero-scale and real-pass outputs differ in {ndiff} float lanes at max|diff|={maxdiff:.3e}; numerical comparison passes because different kernel bodies may contract/reorder float32 operations", flush=True)
        partition_evidence = {"zero_scale_bit_identical_to_real_pass": bitwise_real, "zero_scale_numerical_vs_real_pass": numerical_real}
    return rows, {"batch": batch, "bufs": bufs, "combined": out_combined, "references": references, "partition": partition_evidence, "launch": launch}


def validate_endpoint_energy(case_name, out, system, pair_energy, i, j):
    e0 = float(out[0, i, 3])
    e1 = float(out[0, j, 3])
    r0 = e0 / pair_energy
    r1 = e1 / pair_energy
    fnet = float(np.max(np.abs(out[0, i, :3].astype(np.float64) + out[0, j, :3].astype(np.float64))))
    print(f"ENERGY-HALF {case_name}: endpoint/pair ratios=({r0:.9f},{r1:.9f}) expected≈0.5 pairE={pair_energy:.12e} endpointE=({e0:.12e},{e1:.12e}) netForceMax={fnet:.3e}", flush=True)
    if abs(r0 - 0.5) > 2.0e-5 or abs(r1 - 0.5) > 2.0e-5:
        raise AssertionError(f"{case_name}: half-energy endpoint ratio mismatch")
    if fnet > 2.0e-6:
        raise AssertionError(f"{case_name}: endpoint forces are not opposite within float32 tolerance")
    return {"pair_energy": float(pair_energy), "endpoint_ratios": [float(r0), float(r1)], "endpoint_energies": [e0, e1], "net_force_max": fnet}


def validate_special_fixtures(prg, queue):
    rows = []
    evidence = {"energy_half": {}, "exact": {}}

    # Pure real pair: only one nonexcluded contributing pair remains because dummies are inert and dummy-dummy is skipped.
    sreal = make_inert_system(natoms=4, idum0=2)
    activate_real_pair(sreal, 0, 1, distance=1.35)
    rreal, data_real = validate_fused_case("fixture-real-pair", [sreal], prg, queue, partition=False)
    rows.extend(rreal)
    dp = sreal["pos"][1].astype(np.float64) - sreal["pos"][0].astype(np.float64)
    _, epair_real = pair_d5(dp, mix_req(sreal["reqs"][0].astype(np.float64), sreal["reqs"][1].astype(np.float64)))
    evidence["energy_half"]["real_pair"] = validate_endpoint_energy("real-pair", data_real["combined"], sreal, epair_real, 0, 1)

    # Pure mixed SR pair.
    smix = make_inert_system(natoms=4, idum0=1)
    activate_mixed_pair(smix, 0, 1, distance=1.0, realw=0.31, amp0=0.42, amp1=-0.17)
    rmix, data_mix = validate_fused_case("fixture-mixed-sr-pair", [smix], prg, queue, partition=False)
    rows.extend(rmix)
    dp = smix["pos"][1].astype(np.float64) - smix["pos"][0].astype(np.float64)
    A = SEPAIRS * float(smix["sr"][1, 0]) * float(smix["sr"][0, 2])
    B = SEPAIRS * float(smix["sr"][1, 1]) * float(smix["sr"][0, 2])
    _, epair_sr = pair_sr4(dp, A, B)
    evidence["energy_half"]["mixed_sr_pair"] = validate_endpoint_energy("mixed-sr-pair", data_mix["combined"], smix, epair_sr, 0, 1)

    # Exact-overlap SR4 is finite with zero Cartesian force and endpoint half energy.
    sover = make_inert_system(natoms=4, idum0=1)
    activate_mixed_pair(sover, 0, 1, distance=0.0, realw=0.31, amp0=0.42, amp1=-0.17)
    rover, data_over = validate_fused_case("fixture-sr4-exact-overlap", [sover], prg, queue, partition=False)
    rows.extend(rover)
    force_exact_zero = bool(np.all(data_over["combined"][0, :sover["natoms"], :3] == 0.0))
    expected_e = A * 0.5  # reuse A from same coefficients at q=0
    overlap_e0 = float(data_over["combined"][0, 0, 3])
    overlap_e1 = float(data_over["combined"][0, 1, 3])
    print(f"OVERLAP-SR4 forceExactlyZero={force_exact_zero} endpointE=({overlap_e0:.12e},{overlap_e1:.12e}) expectedHalfA={expected_e:.12e}", flush=True)
    if not force_exact_zero:
        raise AssertionError("SR4 exact-overlap force is not exactly zero")
    if abs(overlap_e0 - expected_e) > 1.0e-7 or abs(overlap_e1 - expected_e) > 1.0e-7:
        raise AssertionError("SR4 exact-overlap half energy mismatch")
    evidence["exact"]["sr4_overlap"] = {"force_exact_zero": force_exact_zero, "endpoint_energies": [overlap_e0, overlap_e1], "expected_half_A": float(expected_e)}

    # Cutoff inside/exact/outside as homogeneous replicas.
    scut = []
    for dist in (SRCUT - 1.0e-4, SRCUT, SRCUT + 1.0e-4):
        s = make_inert_system(natoms=4, idum0=1)
        activate_mixed_pair(s, 0, 1, distance=dist, realw=0.31, amp0=0.42, amp1=-0.17)
        scut.append(s)
    rcut, data_cut = validate_fused_case("fixture-sr-cutoff", scut, prg, queue, partition=False)
    rows.extend(rcut)
    exact_zero = bool(np.all(data_cut["combined"][1, :4, :] == 0.0))
    outside_zero = bool(np.all(data_cut["combined"][2, :4, :] == 0.0))
    inside_nonzero = bool(np.any(data_cut["combined"][0, :2, :] != 0.0))
    print(f"CUTOFF exactness insideNonzero={inside_nonzero} atCutoffExactZero={exact_zero} outsideExactZero={outside_zero}", flush=True)
    if not (inside_nonzero and exact_zero and outside_zero):
        raise AssertionError("SR cutoff exactness failed")
    evidence["exact"]["cutoff"] = {"inside_nonzero": inside_nonzero, "at_cutoff_exact_zero": exact_zero, "outside_exact_zero": outside_zero}

    # Excluded mixed pair contributes exactly zero.
    sex = make_inert_system(natoms=4, idum0=1)
    activate_mixed_pair(sex, 0, 1, distance=1.0, realw=0.31, amp0=0.42, amp1=-0.17)
    sex["excl"][0, 0] = 1
    sex["excl"][1, 0] = 0
    rex, data_ex = validate_fused_case("fixture-excluded-mixed-pair", [sex], prg, queue, partition=False)
    rows.extend(rex)
    ex_zero = bool(np.all(data_ex["combined"][0, :4, :] == 0.0))
    print(f"EXCLUSION mixed-pair-output-exact-zero={ex_zero}", flush=True)
    if not ex_zero:
        raise AssertionError("excluded mixed pair contributed nonzero output")
    evidence["exact"]["excluded_mixed_zero"] = ex_zero

    # Close dummy-dummy pair is an exact skip; real weight is zero so no mixed contribution exists.
    sdd = make_inert_system(natoms=4, idum0=1)
    sdd["pos"][1] = (0.0, 0.0, 0.0)
    sdd["pos"][2] = (0.2, 0.0, 0.0)
    sdd["sr"][1] = (0.42, -0.17, 0.0, 0.0)
    sdd["sr"][2] = (0.39, -0.13, 0.0, 0.0)
    rdd, data_dd = validate_fused_case("fixture-dummy-dummy-close", [sdd], prg, queue, partition=False)
    rows.extend(rdd)
    dd_zero = bool(np.all(data_dd["combined"][0, :4, :] == 0.0))
    print(f"DUMMY-DUMMY close-output-exact-zero={dd_zero}", flush=True)
    if not dd_zero:
        raise AssertionError("dummy-dummy close pair contributed nonzero output")
    evidence["exact"]["dummy_dummy_close_zero"] = dd_zero
    return rows, evidence


def feature_off_check(prg_composed, prg_plain, queue):
    system = make_system_a5(33, seed=9033, idum0=25, nnode=3)
    batch = pack_systems([system])
    bufs = upload_batch(prg_composed.context, batch)
    result = {"natoms": 33, "kernels": {}}
    expected = {
        "getNonBondSafe_ex2": "fba1b05f02f73ee19bcf54694355a4d60acf09c48fa775294a565ad4b11f0af1",
        "getNonBondReal_ex2": "8dc804596123d91df705d4b3bb7baf687719c0a89cdd0481608affc800add9b0",
    }
    for kernel_name in ("getNonBondSafe_ex2", "getNonBondReal_ex2"):
        out_plain, _ = run_nonbond_kernel(prg_plain, queue, kernel_name, batch, bufs, idum0=system["idum0"])
        out_comp, _ = run_nonbond_kernel(prg_composed, queue, kernel_name, batch, bufs, idum0=system["idum0"])
        bytes_plain = out_plain[:, :batch["natoms"], :].copy().tobytes()
        bytes_comp = out_comp[:, :batch["natoms"], :].copy().tobytes()
        hash_plain = sha256_bytes(bytes_plain)
        hash_comp = sha256_bytes(bytes_comp)
        same_programs = bytes_plain == bytes_comp
        matches_archive = hash_plain == expected[kernel_name] and hash_comp == expected[kernel_name]
        print(f"FEATURE-OFF {kernel_name}: archiveHashMatch={matches_archive} plain={hash_plain} composed={hash_comp} plainVsComposedBitwise={same_programs}", flush=True)
        if not same_programs:
            raise AssertionError(f"{kernel_name} output differs between plain and composed programs")
        if not matches_archive:
            raise AssertionError(f"{kernel_name} output is not bit-identical to archived A5 baseline hash")
        result["kernels"][kernel_name] = {"expected_a5_sha256": expected[kernel_name], "plain_sha256": hash_plain, "composed_sha256": hash_comp, "bit_identical": True}
    return result


def fused_repeatability_check(prg, queue):
    system = make_system_pn(33, seed=90333, idum0=25, nnode=3)
    batch = pack_systems([system])
    bufs = upload_batch(prg.context, batch)
    hashes = []
    for irep in range(10):
        out, _ = run_nonbond_kernel(prg, queue, "getNonBondPN_ex2", batch, bufs, idum0=system["idum0"], sEpairs=SEPAIRS)
        hashes.append(sha256_bytes(out[:, :batch["natoms"], :].copy().tobytes()))
    identical = len(set(hashes)) == 1
    print(f"REPEATABILITY getNonBondPN_ex2: 10 runs bit-identical={identical} sha256={hashes[0]}", flush=True)
    if not identical:
        raise AssertionError("getNonBondPN_ex2 is not bit-repeatable over 10 identical runs")
    return {"bit_identical": identical, "sha256": hashes[0], "runs": 10, "natoms": 33, "idum0": 25}


def time_kernel(prg, queue, kernel_name, batch, bufs, idum0, sEpairs=SEPAIRS, reps=20, warmup=3):
    args = kernel_args(batch, bufs, kernel_name, idum0=idum0, sEpairs=sEpairs)
    kernel = make_kernel(prg, kernel_name)
    gx = round_up(batch["natoms"], NLOC)
    for _ in range(warmup):
        evt = kernel(queue, (gx, batch["ns"]), (NLOC, 1), *args)
        evt.wait()
    times = []
    for _ in range(reps):
        evt = kernel(queue, (gx, batch["ns"]), (NLOC, 1), *args)
        evt.wait()
        t0 = evt.get_profiling_info(cl.profiling_info.START)
        t1 = evt.get_profiling_info(cl.profiling_info.END)
        times.append((t1 - t0) * 1.0e-6)
    queue.finish()
    arr = np.asarray(times, dtype=np.float64)
    return {
        "kernel": kernel_name, "natoms": batch["natoms"], "idum0": idum0, "global_x": gx, "global_y": batch["ns"], "reps": reps, "warmup": warmup,
        "median_ms": float(np.median(arr)), "mean_ms": float(arr.mean()), "std_ms": float(arr.std()), "min_ms": float(arr.min()), "max_ms": float(arr.max()),
        "p25_ms": float(np.percentile(arr, 25)), "p75_ms": float(np.percentile(arr, 75)), "times_ms": [float(x) for x in arr],
    }


def timing_snapshot(prg, queue):
    system = make_system_pn(500, seed=150500, idum0=375, nnode=0)
    batch = pack_systems([system])
    bufs = upload_batch(prg.context, batch)
    rows = []
    for kernel_name in ("getNonBondSafe_ex2", "getNonBondPN_ex2"):
        row = time_kernel(prg, queue, kernel_name, batch, bufs, idum0=system["idum0"], sEpairs=SEPAIRS)
        rows.append(row)
        print(f"TIMING {kernel_name} n=500 idum0=375 gx={row['global_x']} median={row['median_ms']:.4f} ms mean={row['mean_ms']:.4f} p25={row['p25_ms']:.4f} p75={row['p75_ms']:.4f} min={row['min_ms']:.4f} max={row['max_ms']:.4f}", flush=True)
    ratio = rows[1]["median_ms"] / rows[0]["median_ms"]
    print(f"TIMING-RATIO fused/legacy-safe median={ratio:.4f} note=different physics; smoke input only", flush=True)
    return {"cases": rows, "fused_over_legacy_median_ratio": float(ratio), "note": "different physics; kernel-only smoke comparison for A11, not a production decision"}


def comparison_output_snapshot(prg, queue):
    systems = [make_system_pn(33, seed=73000 + isys * 23, idum0=25, nnode=3) for isys in range(3)]
    batch = pack_systems(systems)
    bufs = upload_batch(prg.context, batch)
    out_combined, _ = run_nonbond_kernel(prg, queue, "getNonBondPN_ex2", batch, bufs, idum0=batch["idum0"], sEpairs=SEPAIRS)
    out_zero, _ = run_nonbond_kernel(prg, queue, "getNonBondPN_ex2", batch, bufs, idum0=batch["idum0"], sEpairs=0.0)
    out_realpass, _ = run_nonbond_kernel(prg, queue, "getNonBondReal_ex2", batch, bufs, idum0=batch["idum0"])
    ref_full = np.stack([oracle_pn(system, mode="full", sEpairs=SEPAIRS)[0] for system in systems]).astype(np.float64)
    ref_real = np.stack([oracle_pn(system, mode="real", sEpairs=SEPAIRS)[0] for system in systems]).astype(np.float64)
    ref_sr = np.stack([oracle_pn(system, mode="sr", sEpairs=SEPAIRS)[0] for system in systems]).astype(np.float64)
    path = OUTDIR / "fused_comparison_outputs.npz"
    np.savez_compressed(
        path,
        natoms=np.array([batch["natoms"]], dtype=np.int32), nnode=np.array([batch["nnode"]], dtype=np.int32), idum0=np.array([batch["idum0"]], dtype=np.int32),
        apos=batch["apos"], reqs=batch["reqs"], srParams=batch["sr"], excl=batch["excl"],
        gpu_combined=out_combined, gpu_zero_scale=out_zero, gpu_real_pass=out_realpass,
        oracle_full_atoms=ref_full, oracle_real_atoms=ref_real, oracle_sr_atoms=ref_sr,
    )
    digest = sha256_bytes(path.read_bytes())
    print(f"COMPARISON-OUTPUTS written: {path} sha256={digest}", flush=True)
    return {"path": str(path), "sha256": digest}


def compose_and_build(ctx, device):
    epair_bytes = SR_PATH.read_bytes()
    pn_bytes = KERNEL_PATH.read_bytes()
    composed = epair_bytes + (b"" if epair_bytes.endswith(b"\n") else b"\n") + pn_bytes
    COMPOSED_PATH.write_bytes(composed)
    hashes = {
        "epair_sha256": sha256_bytes(epair_bytes), "epair_bytes": len(epair_bytes),
        "pn_sha256": sha256_bytes(pn_bytes), "pn_git_blob_sha1": git_blob_hash(pn_bytes), "pn_bytes": len(pn_bytes),
        "composed_sha256": sha256_bytes(composed), "composed_git_blob_sha1": git_blob_hash(composed), "composed_bytes": len(composed),
    }
    print(f"SOURCE-HASHES epair={hashes['epair_sha256']} pn={hashes['pn_sha256']} composed={hashes['composed_sha256']} pn_bytes={len(pn_bytes)} composed_bytes={len(composed)}", flush=True)
    print(f"COMPOSED-SOURCE written: {COMPOSED_PATH}", flush=True)

    pn_source = pn_bytes.decode("utf-8")
    print("Compiling plain relax_nonbond_pn.cl without SR_EVAL; fused kernel must be preprocessor-guarded ...", flush=True)
    prg_plain = cl.Program(ctx, pn_source).build(options="")
    plain_log = prg_plain.get_build_info(device, cl.program_build_info.LOG)
    plain_kernels = sorted(k.function_name for k in prg_plain.all_kernels())
    print(f"PLAIN-BUILD kernels={plain_kernels} build_log={plain_log!r}", flush=True)
    if plain_kernels != ["getNonBondReal_ex2", "getNonBondSafe_ex2"]:
        raise AssertionError(f"plain source without SR_EVAL has unexpected kernel inventory {plain_kernels}")

    source = composed.decode("utf-8")
    print(f"Compiling composed EpairSR.cl+relax_nonbond_pn.cl with logical options: {BUILD_OPTIONS}", flush=True)
    prg = cl.Program(ctx, source).build(options=BUILD_OPTIONS)
    build_log = prg.get_build_info(device, cl.program_build_info.LOG)
    kernels = sorted(k.function_name for k in prg.all_kernels())
    print(f"COMPOSED-BUILD kernels={kernels} build_log={build_log!r}", flush=True)
    expected = ["getNonBondPN_ex2", "getNonBondReal_ex2", "getNonBondSafe_ex2"]
    if kernels != expected:
        raise AssertionError(f"unexpected composed kernel inventory {kernels}, expected {expected}")
    if "SR_EVAL( dp, A, B, iSRcut2 )" not in source:
        raise AssertionError("composed source does not contain direct SR_EVAL(dp,A,B,iSRcut2) call evidence")
    if "getNonBondPN_ex2" not in source:
        raise AssertionError("composed source missing fused kernel source")
    kmeta = kernel_metadata(prg, device, source, expected)
    for kname, meta in kmeta.items():
        print(f"KERNEL-META {kname}: local_mem={meta['local_mem_size_bytes']}B private_mem={meta['private_mem_size_bytes']}B preferred_multiple={meta['preferred_work_group_size_multiple']} max_wg={meta['work_group_size']} compile_wg={meta['compile_work_group_size']}", flush=True)
        print(f"KERNEL-SIGNATURE {kname}: {meta['signature']}", flush=True)
    expected_sig_order = [
        "const int4", "__global float4*", "__global float4*", "__global float4*", "__global int*", "__global cl_Mat3*", "const int4", "const float4", "const int", "__global const float4*", "const float", "const float",
    ]
    sig = kmeta["getNonBondPN_ex2"]["signature"]
    positions = []
    search_pos = 0
    for token in expected_sig_order:
        pos = sig.find(token, search_pos)
        positions.append(pos)
        if pos >= 0:
            search_pos = pos + len(token)
    order_ok = all(pos >= 0 for pos in positions)
    print(f"ARGORDER getNonBondPN_ex2 tokens={expected_sig_order} positions={positions} ordered={order_ok}", flush=True)
    if not order_ok:
        raise AssertionError("getNonBondPN_ex2 argument order does not match C5 tuple")
    build_info = {
        "hashes": hashes, "logical_build_options": BUILD_OPTIONS, "kernel_inventory": kernels, "plain_kernel_inventory": plain_kernels,
        "composed_build_log": build_log, "plain_build_log": plain_log, "kernel_metadata": kmeta, "argument_order_tokens": expected_sig_order, "argument_order_token_positions": positions,
        "sr_macro_evidence": "SR_EVAL( dp, A, B, iSRcut2 )", "composed_path": str(COMPOSED_PATH),
    }
    (OUTDIR / "build_info.json").write_text(json.dumps(build_info, indent=2), encoding="utf-8")
    (OUTDIR / "build_log.txt").write_text("COMPOSED BUILD LOG\n" + build_log + "\nPLAIN BUILD LOG\n" + plain_log, encoding="utf-8")
    print(f"Wrote build artifacts: {OUTDIR / 'build_info.json'} and {OUTDIR / 'build_log.txt'}", flush=True)
    return prg, prg_plain, build_info


def main():
    t_start = time.time()
    OUTDIR.mkdir(parents=True, exist_ok=True)
    print("=== Agent_7 fused OpenCL PN validation ===", flush=True)
    print(f"kernel_path={KERNEL_PATH}", flush=True)
    print(f"sr_path={SR_PATH}", flush=True)
    print(f"outdir={OUTDIR}", flush=True)
    git_head = subprocess.check_output(["git", "rev-parse", "HEAD"], cwd=REPO_ROOT, text=True).strip()
    print(f"repo_head={git_head}", flush=True)
    print(f"Oracle inputs: isolated nPBC=(0,0,0), rdamp={RDAMP}, alpha={ALPHA}, SRcut={SRCUT}, iSRcut2={ISRcut2:.9e}, sEpairs={SEPAIRS}, exclusions=symmetric chain 1-2/1-3", flush=True)

    platform, device = select_gpu()
    ctx = cl.Context([device])
    queue = cl.CommandQueue(ctx, properties=cl.command_queue_properties.PROFILING_ENABLE)
    prg, prg_plain, build_info = compose_and_build(ctx, device)

    rows = []
    fixture_rows, fixture_evidence = validate_special_fixtures(prg, queue)
    rows.extend(fixture_rows)

    sizes = (31, 32, 33, 63, 64, 65)
    for natoms in sizes:
        ndum = max(1, natoms // 4)
        idum0 = natoms - ndum
        system = make_system_pn(natoms, seed=71000 + natoms, idum0=idum0, nnode=3)
        r, _ = validate_fused_case(f"size{natoms}", [system], prg, queue, partition=True)
        rows.extend(r)

    systems_multi = [make_system_pn(33, seed=72000 + isys * 19, idum0=25, nnode=3) for isys in range(3)]
    rmulti, _ = validate_fused_case("multi-replica-final-check", systems_multi, prg, queue, partition=True)
    rows.extend(rmulti)

    repeatability = fused_repeatability_check(prg, queue)
    feature_off = feature_off_check(prg, prg_plain, queue)

    checkers = {name: shutil.which(name) for name in ("oclgrind", "clarmor", "compute-sanitizer", "cuda-memcheck")}
    available_checkers = {k: v for k, v in checkers.items() if v}
    if available_checkers:
        print(f"OpenCL memory/race checker candidates found: {available_checkers}; primary correctness evidence remains oracle, guards, sentinels and repeatability", flush=True)
    else:
        print("OpenCL memory/race checker availability: oclgrind/clarmor/compute-sanitizer/cuda-memcheck not found on PATH; using guarded-access inspection, sentinel memory, oracle agreement and 10-run bit repeatability", flush=True)

    comparison_outputs = comparison_output_snapshot(prg, queue)

    failures = [r for r in rows if not (r["force_pass"] and r["energy_pass"])]
    validation = {
        "artifact": "Agent_7 fused validation", "created_unix_time": time.time(), "repo_head": git_head,
        "kernel_path": str(KERNEL_PATH), "sr_path": str(SR_PATH), "build_info": build_info,
        "device": device_info(device), "build_options": BUILD_OPTIONS,
        "parameters": {"rdamp": RDAMP, "alpha": ALPHA, "SRcut": SRCUT, "iSRcut2": ISRcut2, "sEpairs": SEPAIRS},
        "tolerances": {"ATOL_F": ATOL_F, "RTOL_F": RTOL_F, "ATOL_E": ATOL_E, "RTOL_E": RTOL_E},
        "fixture_evidence": fixture_evidence, "repeatability": repeatability, "feature_off": feature_off,
        "comparison_outputs": comparison_outputs,
        "race_checker": {"paths": checkers, "available": available_checkers},
        "rows": rows, "failures": failures,
    }
    val_path = OUTDIR / "fused_validation_results.json"
    val_path.write_text(json.dumps(validation, indent=2), encoding="utf-8")
    print(f"Wrote validation artifact: {val_path}", flush=True)

    timings = timing_snapshot(prg, queue)
    timings.update({"repo_head": git_head, "device": device_info(device), "build_info_hashes": build_info["hashes"]})
    timing_path = OUTDIR / "fused_timing_snapshot.json"
    timing_path.write_text(json.dumps(timings, indent=2), encoding="utf-8")
    print(f"Wrote timing artifact: {timing_path}", flush=True)

    if failures:
        print(f"VALIDATION FAILURES count={len(failures)}", flush=True)
        for r in failures:
            print(f"  FAIL {r['case']} {r['rowkind']} sys{r['system']} ratioF={r['worst_force_ratio']:.3f} ratioE={r['worst_energy_ratio']:.3f} maxdF={r['max_abs_force']:.3e} maxdE={r['max_abs_energy']:.3e}", flush=True)
        raise AssertionError(f"{len(failures)} validation rows outside float32 tolerance")
    print(f"ALL FUSED VALIDATION ROWS PASSED rows={len(rows)} elapsed={time.time()-t_start:.3f}s", flush=True)
    print("=== Agent_7 test complete ===", flush=True)


if __name__ == "__main__":
    main()
