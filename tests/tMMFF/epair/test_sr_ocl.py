"""
Isolated OpenCL validation of FitREQ_PN short-range radial evaluators SR1..SR9.

Run from this directory:
    PYTHONUNBUFFERED=1 python3 test_sr_ocl.py

The test composes cpp/common_resources/cl/EpairSR.cl byte-for-byte before a tiny scan kernel,
builds one specialized program per model with -DSR_EVAL=getSR<k>_EF, and compares device float32
results with a float64 NumPy transcription of doc/DevNotes/Hbond_epair_implementation_review.md §1.3.
Artifacts are written to out_a2/.
"""

import hashlib
import math
import os
import sys
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pyopencl as cl
import pytest

HERE = Path(__file__).resolve().parent
ROOT = HERE.parents[2]
OUT = HERE / "out_a2"
sys.path.insert(0, str(ROOT))
from pyBall.OCL.OpenCLBase import select_device  # noqa: E402

EPAIRST_PATH = ROOT / "cpp" / "common_resources" / "cl" / "EpairSR.cl"
BASE_OPTIONS = ["-cl-std=CL2.0"]
SRCUT = 1.5
NR = 200
RS = np.linspace(0.05, 2.0, NR, dtype=np.float64)
RADIAL_COMBOS = [(0.5, 0.6), (-0.3, 1.0)]       # (H,R0)
SR4_COMBOS = [(1.0, 0.5), (0.7, -0.4)]          # (A,B)

# Direction contract shared with A1 test_sr_cpu.cpp: +x,+y,+z axes; four body diagonals in A1 order; one fixed random-like raw vector.
DIRECTIONS = np.array([
    [1.0, 0.0, 0.0],
    [0.0, 1.0, 0.0],
    [0.0, 0.0, 1.0],
    [1.0, 1.0, 1.0],
    [1.0, -1.0, 1.0],
    [-1.0, 1.0, 1.0],
    [1.0, 1.0, -1.0],
    [0.23, -0.71, 0.47],
], dtype=np.float64)
DIRECTIONS /= np.linalg.norm(DIRECTIONS, axis=1)[:, None]

# Calibrated float32 parity budget: tighter than the provisional C4 limits (1e-6 eV, 1e-5 eV/A), with >2x margin over measured NVIDIA GTX 1650 maxima.
E_ATOL = 5.0e-7
F_ATOL = 2.0e-6
PARITY_RTOL = 1.0e-5
# FD acceptance covers float32 energy quantization and truncation in the observed h~1e-3..3e-3 convergence window, away from nonsmooth points.
FD_ATOL = 3.0e-4
FD_RTOL = 5.0e-3

ARGEXP_LIMIT = 700.0
UPEXP_LIMIT = 1.0142320547350045e304       # reference stored exp(+700) constant
DOWNEXP_LIMIT = 9.85967654375977e-305      # reference stored exp(-700) constant
ARGEXP3_LIMIT = 233.0
UPEXP3_LIMIT = 1.531774938317012e101       # reference stored exp(+233) constant (not exactly IEEE exp(233))
DOWNEXP3_LIMIT = 6.52879859425664e-102     # reference stored reciprocal constant

SCAN_KERNEL = r"""
#ifndef SR_EVAL
#error "SR_EVAL must be defined to compile the PN radial scan kernel"
#endif

__kernel void scan_sr(
    __global const float4* dp4,
    __global const float4* params,
    __global float4* out
){
    const int gid = get_global_id(0);
    const float4 dp  = dp4[gid];
    const float4 prm = params[gid];
    out[gid] = SR_EVAL( dp.xyz, prm.x, prm.y, prm.z );
}
"""


def safe_exp_ref(x):
    """Reference safe_exp: strict clipping outside +-700 with stored endpoint constants."""
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        ex = np.exp(x)
    return np.where(x > ARGEXP_LIMIT, UPEXP_LIMIT, np.where(x < -ARGEXP_LIMIT, DOWNEXP_LIMIT, ex))


def safe_exp3_ref(x):
    """Reference safe_exp3: strict clipping outside +-233 with stored endpoint constants."""
    with np.errstate(over="ignore", under="ignore", invalid="ignore"):
        ex = np.exp(x)
    return np.where(x > ARGEXP3_LIMIT, UPEXP3_LIMIT, np.where(x < -ARGEXP3_LIMIT, DOWNEXP3_LIMIT, ex))


def sr5_mnorm(R0, SRcut):
    """Host float64 SR5 inverse-normalization denominator M5, transcribed from review §1.3."""
    a = float(R0) / float(SRcut)
    if a < 1.0 / (40.0 * math.sqrt(5.0) - 87.0):
        return 1.0 - a
    z = 0.25 + math.sqrt(6.0 * a * a - 2.0 * a) / (8.0 * a)
    return (1.0 - z) ** 2 * (1.0 - a + 16.0 * a * z * z)


def sr8_mnorm(R0, SRcut):
    """Host float64 SR8 inverse-normalization denominator M8, transcribed from review §1.3."""
    a = float(R0) / float(SRcut)
    if a < math.sqrt(2.0) - 1.0:
        return (1.0 - a * a) ** 2
    z = (1.0 + 2.0 * a - math.sqrt(a * a - 2.0 * a + 4.0)) / 3.0
    return (1.0 - (z - a) ** 2) ** 2 * (1.0 - z) ** 2


def device_params(model, combo, SRcut=SRCUT):
    """Map scan combo to device parameters, folding SR5/8 inverse normalization exactly once."""
    if model == 4:
        return float(combo[0]), float(combo[1]), 1.0
    H, R0 = map(float, combo)
    M = 1.0
    if model == 5:
        M = sr5_mnorm(R0, SRcut)
    elif model == 8:
        M = sr8_mnorm(R0, SRcut)
    return H / M, R0, M


def pack_inputs(dp3, p1, p2, ic2):
    n = dp3.shape[0]
    dp4 = np.zeros((n, 4), dtype=np.float32)
    prm = np.zeros((n, 4), dtype=np.float32)
    dp4[:, :3] = np.asarray(dp3, dtype=np.float32)
    prm[:, 0] = np.asarray(p1, dtype=np.float32)
    prm[:, 1] = np.asarray(p2, dtype=np.float32)
    prm[:, 2] = np.asarray(ic2, dtype=np.float32)
    return np.require(dp4, requirements="C"), np.require(prm, requirements="C")


def radial_frame(dp3, ic2):
    r2 = np.sum(dp3 * dp3, axis=1)
    r = np.sqrt(r2)
    irc = np.sqrt(ic2)
    x = r * irc
    return r2, r, irc, x


def oracle_model(model, dp3, p1, p2, ic2):
    """
    Float64 oracle transcribed from review §1.3 (FitREQH physics oracle), evaluated at the exact
    float32 input values sent to the device. For SR5/SR8 p1 must already be H/M, exactly as on device.
    Returns float4 rows (Fx,Fy,Fz,E); cusp models expose NaN force at exact overlap for nonzero H.
    """
    dp3 = np.asarray(dp3, dtype=np.float64)
    p1 = np.asarray(p1, dtype=np.float64)
    p2 = np.asarray(p2, dtype=np.float64)
    ic2 = np.asarray(ic2, dtype=np.float64)
    n = dp3.shape[0]
    F = np.zeros((n, 3), dtype=np.float64)
    E = np.zeros(n, dtype=np.float64)
    r2, r, irc, x = radial_frame(dp3, ic2)

    if model == 4:
        q = r2 * ic2
        inside = q < 1.0
        idx = np.nonzero(inside)[0]
        if len(idx):
            V = 1.0 - q[idx]
            G = p1[idx] + p2[idx] * q[idx]
            E[idx] = G * V * V
            cof = 2.0 * ic2[idx] * V * (p2[idx] * V - 2.0 * G)
            F[idx] = dp3[idx] * cof[:, None]
        return np.column_stack((F, E))

    inside = x < 1.0
    idx = np.nonzero(inside)[0]
    if len(idx) == 0:
        return np.column_stack((F, E))
    rr = r[idx]; xx = x[idx]; irv = irc[idx]; HH = p1[idx]; RR = p2[idx]
    u = rr / RR
    omx = 1.0 - xx
    S = omx * omx * (1.0 + 2.0 * xx)
    Sx_over_c = -6.0 * xx * omx * irv
    dEdr = np.zeros_like(rr)

    if model == 1:
        z = -u
        C = safe_exp_ref(z)
        iact = ((z >= -ARGEXP_LIMIT) & (z <= ARGEXP_LIMIT)).astype(np.float64)  # equality uses the unclipped reference branch
        E[idx] = HH * C * S
        dEdr = HH * C * (Sx_over_c - S * iact / RR)
    elif model == 2:
        z = -u * u
        C = safe_exp_ref(z)
        iact = ((z >= -ARGEXP_LIMIT) & (z <= ARGEXP_LIMIT)).astype(np.float64)
        E[idx] = HH * C * S
        dEdr = HH * C * (Sx_over_c - 2.0 * u * S * iact / RR)
    elif model in (3, 9):
        ep = safe_exp3_ref(u)
        em = 1.0 / ep
        den = ep + em
        P = 2.0 / den
        T = (ep - em) / den
        iact = (u <= ARGEXP3_LIMIT).astype(np.float64)  # equality uses the unclipped reference branch
        E[idx] = HH * P * S
        dEdr = HH * P * (Sx_over_c - S * T * iact / RR)
    elif model == 5:
        a = RR * irv
        D = 1.0 - xx
        W = 1.0 - a + 16.0 * a * xx * xx
        E[idx] = HH * D * D * W
        dEdr = HH * D * (32.0 * a * xx * D - 2.0 * W) * irv
    elif model == 6:
        c = 1.0 / irv
        s = np.zeros_like(rr)  # s=1-t; use smootherstep symmetry 1-q(t)=q(s) to avoid cancellation near zero-energy endpoints
        dt = np.zeros_like(rr)
        lo = rr < RR
        s[lo] = rr[lo] / RR[lo]
        dt[lo] = -1.0 / RR[lo]
        hi = ~lo
        s[hi] = (c[hi] - rr[hi]) / (c[hi] - RR[hi])
        dt[hi] = 1.0 / (c[hi] - RR[hi])
        t = 1.0 - s
        s2 = s * s
        t2 = t * t
        E[idx] = HH * (1.0 - 10.0 * t2 * t + 15.0 * t2 * t2 - 6.0 * t2 * t2 * t)  # review SR6 transcription; cancellation is negligible in float64 for this comparison
        dEdr = -30.0 * HH * t2 * s2 * dt
    elif model == 7:
        L = 1.0 + u * u
        E[idx] = HH * S / L
        dEdr = HH * (Sx_over_c / L - 2.0 * u * S / (RR * L * L))
    elif model == 8:
        a = RR * irv
        v = xx - a
        P = 1.0 - v * v
        D = 1.0 - xx
        E[idx] = HH * P * P * D * D
        dEdr = -2.0 * HH * P * D * (2.0 * v * D + P) * irv
    else:
        raise ValueError(f"unsupported SR model {model}")

    nz = rr > 0.0
    sub = idx[nz]
    if len(sub):
        cof = dEdr[nz] / rr[nz]
        F[sub] = dp3[sub] * cof[:, None]
    if model in (1, 5, 8):
        zmask = (rr == 0.0) & (HH != 0.0)
        zidx = idx[zmask]
        if len(zidx):
            F[zidx] = np.nan
    return np.column_stack((F, E))


def scan_shape_inputs(model):
    combos = SR4_COMBOS if model == 4 else RADIAL_COMBOS
    nc, nr, nd = len(combos), len(RS), len(DIRECTIONS)
    dp3 = np.empty((nc, nr, nd, 3), dtype=np.float64)
    a1 = np.empty((nc, nr, nd), dtype=np.float64)
    a2 = np.empty((nc, nr, nd), dtype=np.float64)
    ic2 = np.empty((nc, nr, nd), dtype=np.float64)
    ic2_scalar = 1.0 / (SRCUT * SRCUT)
    norm_info = []
    for ci, combo in enumerate(combos):
        dp3[ci] = RS[:, None, None] * DIRECTIONS[None, :, :]
        p1, p2, M = device_params(model, combo)
        a1[ci] = p1
        a2[ci] = p2
        ic2[ci] = ic2_scalar
        norm_info.append((combo, p1, p2, M))
    shape = (nc, nr, nd)
    dp4, prm = pack_inputs(dp3.reshape(-1, 3), a1.reshape(-1), a2.reshape(-1), ic2.reshape(-1))
    return dp4, prm, shape, norm_info, ic2_scalar


def run_eval(prg, queue, dp4, prm):
    n = dp4.shape[0]
    out = np.zeros((n, 4), dtype=np.float32)
    mf = cl.mem_flags
    dp_buf = cl.Buffer(prg.context, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=dp4)
    prm_buf = cl.Buffer(prg.context, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=prm)
    out_buf = cl.Buffer(prg.context, mf.WRITE_ONLY, out.nbytes)
    kern = getattr(prg, "scan_sr_cached", None)
    if kern is None:
        kern = cl.Kernel(prg, "scan_sr")
        prg.scan_sr_cached = kern
    kern(queue, (n,), None, dp_buf, prm_buf, out_buf)
    cl.enqueue_copy(queue, out, out_buf)
    queue.finish()
    return out


def maxrel(diff, ref, floor=1.0e-30):
    mag = np.abs(ref)
    sel = mag > floor
    if not np.any(sel):
        return 0.0, -1
    rel = diff[sel] / mag[sel]
    ii = np.argmax(rel)
    return float(rel[ii]), int(np.nonzero(sel)[0][ii])


def locate_flat(ind, shape):
    return np.unravel_index(ind, shape)


def build_composed(model, ctx, device, epair_src, outdir, emit):
    func = f"getSR{model}_EF"
    opts = BASE_OPTIONS + [f"-DSR_EVAL={func}"]
    composed = epair_src
    if not composed.endswith("\n"):
        composed += "\n"
    composed += SCAN_KERNEL
    cpath = outdir / f"sr{model}_composed.cl"
    cpath.write_text(composed)
    prg = cl.Program(ctx, composed).build(options=opts)
    build_log = prg.get_build_info(device, cl.program_build_info.LOG)
    actual_opts = prg.get_build_info(device, cl.program_build_info.OPTIONS)
    sha = hashlib.sha256(composed.encode("utf-8")).hexdigest()
    (outdir / f"sr{model}_build.log").write_text(
        f"model=SR{model}\nlogical_options={opts}\nactual_options={actual_opts}\ncomposed_sha256={sha}\nbuild_log:\n{build_log}\n"
    )
    emit(f"build SR{model}: OK  composed={cpath.name} sha256={sha[:16]} actual_options={actual_opts!r}")
    return prg, composed, opts, sha


def eval_const_radius(model, prg, queue, rs, combo, direction=(1.0, 0.0, 0.0), SRcut=SRCUT):
    rs = np.asarray(rs, dtype=np.float64)
    direction = np.asarray(direction, dtype=np.float64)
    direction /= np.linalg.norm(direction)
    dp3 = rs[:, None] * direction[None, :]
    p1, p2, _ = device_params(model, combo, SRcut)
    ic2 = 1.0 / (SRcut * SRcut)
    dp4, prm = pack_inputs(dp3, np.full(len(rs), p1), np.full(len(rs), p2), np.full(len(rs), ic2))
    return run_eval(prg, queue, dp4, prm), dp4, prm


def fd_check(model, prg, queue, emit):
    combos = SR4_COMBOS if model == 4 else RADIAL_COMBOS
    base_rs = np.linspace(0.15, 1.35, 80, dtype=np.float64)
    hs = np.array([3.0e-2, 1.0e-2, 3.0e-3, 1.0e-3, 3.0e-4, 1.0e-4], dtype=np.float64)
    failures = []
    best_rows = []
    for combo in combos:
        base_out, base_dp, base_prm = eval_const_radius(model, prg, queue, base_rs, combo)
        fbase = base_out[:, 0].astype(np.float64)  # +x direction: radial force component equals dE/dr by the C2 contract
        rows = []
        for h in hs:
            rp64 = base_rs + h
            rm64 = base_rs - h
            rp32 = rp64.astype(np.float32)
            rm32 = rm64.astype(np.float32)
            rs_pm = np.concatenate((rp32.astype(np.float64), rm32.astype(np.float64)))
            out_pm, _, _ = eval_const_radius(model, prg, queue, rs_pm, combo)
            Ep = out_pm[:len(base_rs), 3].astype(np.float64)
            Em = out_pm[len(base_rs):, 3].astype(np.float64)
            denom = rp32.astype(np.float64) - rm32.astype(np.float64)
            fd = (Ep - Em) / denom
            err = np.abs(fd - fbase)
            valid = np.isfinite(err)
            if model == 6:
                R0 = combo[1]
                valid &= np.abs(base_rs - R0) > max(5.0 * h, 0.05)  # SR6 third derivative is discontinuous at the piecewise join; FD must stay away from the nonsmooth region
            valid &= (base_rs + h < SRCUT)
            if not np.any(valid):
                raise AssertionError(f"SR{model} combo={combo}: no valid FD points for h={h}")
            errv = err[valid]
            refv = np.abs(fbase[valid])
            ratio = errv / (FD_ATOL + FD_RTOL * refv)
            imax = int(np.argmax(ratio))
            rglob = np.nonzero(valid)[0][imax]
            rel, _ = maxrel(errv, refv, floor=1.0e-8)
            row = {
                "h": h, "max_abs": float(np.max(errv)), "max_rel": rel, "max_ratio": float(ratio[imax]),
                "r": float(base_rs[rglob]), "fd": float(fd[rglob]), "f": float(fbase[rglob]), "n": int(np.sum(valid)),
            }
            rows.append(row)
            emit(
                f"FD SR{model} combo={combo} h={h:.1e}: max_abs={row['max_abs']:.3e} max_rel={row['max_rel']:.3e} "
                f"worst_ratio={row['max_ratio']:.3f} at r={row['r']:.6f} fd={row['fd']:.8e} f={row['f']:.8e} n={row['n']}"
            )
        best = min(rows, key=lambda z: z["max_ratio"])
        best_rows.append(best)
        emit(f"FD SR{model} combo={combo} BEST h={best['h']:.1e}: max_abs={best['max_abs']:.3e} max_rel={best['max_rel']:.3e} ratio={best['max_ratio']:.3f}")
        if best["max_ratio"] >= 1.0:
            failures.append(f"SR{model} combo={combo} FD best h={best['h']:.1e} ratio={best['max_ratio']:.3f}")
    return failures, best_rows


def edge_check(model, prg, queue, emit):
    combo = (SR4_COMBOS if model == 4 else RADIAL_COMBOS)[0]
    p1, p2, M = device_params(model, combo)
    ic2 = 1.0 / (SRCUT * SRCUT)
    rs_edge = np.array([0.0, 1.0e-6, SRCUT - 1.0e-6, SRCUT, SRCUT + 1.0e-6], dtype=np.float64)
    out, dp4, prm = eval_const_radius(model, prg, queue, rs_edge, combo)
    oracle = oracle_model(model, dp4[:, :3].astype(np.float64), prm[:, 0].astype(np.float64), prm[:, 1].astype(np.float64), prm[:, 2].astype(np.float64))
    failures = []
    labels = ["origin", "r=1e-6", "cutoff-1e-6", "cutoff", "cutoff+1e-6"]
    for lab, o, ref in zip(labels, out, oracle):
        emit(f"edge SR{model} {lab:12s}: gpu={o!r} oracle={ref!r}")
    cut = out[3:]
    if not np.all(cut == 0.0):
        failures.append(f"SR{model} cutoff outputs are not exact zeros: {cut!r}")
    if not np.all(np.isfinite(out[2])):
        failures.append(f"SR{model} near-cutoff output is not finite: {out[2]!r}")
    if model == 4:
        if not np.isfinite(out[0, 3]) or not np.all(out[0, :3] == 0.0):
            failures.append(f"SR4 origin failed finite-E/zero-F: {out[0]!r}")
    elif model in (1, 5, 8):
        if not np.all(np.isnan(out[0, :3])) or not np.isfinite(out[0, 3]):
            failures.append(f"SR{model} cusp origin did not produce NaN force evidence: {out[0]!r}")
        dpz, prz = pack_inputs(np.zeros((1, 3)), [0.0], [p2], [ic2])
        outz = run_eval(prg, queue, dpz, prz)
        if not np.all(outz[0] == 0.0):
            failures.append(f"SR{model} zero-amplitude cusp origin is not exact zero: {outz[0]!r}")
        emit(f"edge SR{model} zero-amplitude origin: {outz[0]!r}")
    else:
        if not np.isfinite(out[0, 3]) or not np.all(out[0, :3] == 0.0):
            failures.append(f"SR{model} smooth origin failed finite-E/zero-F: {out[0]!r}")

    if model == 6:
        R0 = combo[1]
        join_rs = np.array([R0 - 1.0e-5, R0, R0 + 1.0e-5], dtype=np.float64)
        jout, _, _ = eval_const_radius(model, prg, queue, join_rs, combo)
        dE = max(abs(float(jout[1, 3] - jout[0, 3])), abs(float(jout[2, 3] - jout[1, 3])))
        dF = max(abs(float(jout[1, 0] - jout[0, 0])), abs(float(jout[2, 0] - jout[1, 0])))
        emit(f"edge SR6 join r=R0+-1e-5: out={jout!r} max_dE={dE:.3e} max_dFx={dF:.3e}")
        if not np.all(np.isfinite(jout)) or dE > 2.0e-5 or dF > 2.0e-4:
            failures.append(f"SR6 join continuity failed dE={dE:.3e} dF={dF:.3e}")

    if model in (5, 6, 8):
        dpb, prb = pack_inputs(np.array([[0.5, 0.0, 0.0]]), [p1], [2.0], [ic2])  # R0=2.0 >= SRcut violates the documented SR5/6/8 domain
        outb = run_eval(prg, queue, dpb, prb)
        emit(f"edge SR{model} invalid-domain R0>=SRcut: {outb[0]!r}")
        if not np.all(np.isnan(outb[0])):
            failures.append(f"SR{model} invalid-domain R0>=SRcut did not produce NaN evidence: {outb[0]!r}")
    return failures


def saturation_probe(model, prg, queue, emit):
    if model == 1:
        us = [80.0, 87.3, 88.0, 100.0, 699.999, 700.0, 700.001]
    elif model == 2:
        u0 = math.sqrt(700.0)
        us = [8.0, 9.0, 10.0, 11.0, u0 - 1.0e-5, u0, u0 + 1.0e-5]
    elif model in (3, 9):
        us = [80.0, 88.0, 100.0, 232.99999, 233.0, 233.00001]
    else:
        return []
    SRcut_big = 1000.0
    R0 = 1.0
    H = 1.0
    ic2 = 1.0 / (SRcut_big * SRcut_big)
    dp4, prm = pack_inputs(np.array(us, dtype=np.float64)[:, None] * np.array([[1.0, 0.0, 0.0]]), np.full(len(us), H), np.full(len(us), R0), np.full(len(us), ic2))
    out = run_eval(prg, queue, dp4, prm)
    oracle = oracle_model(model, dp4[:, :3].astype(np.float64), prm[:, 0].astype(np.float64), prm[:, 1].astype(np.float64), prm[:, 2].astype(np.float64))
    failures = []
    emit(f"saturation/underflow SR{model}: H=1 R0=1 SRcut={SRcut_big}; float32 min normal={np.finfo(np.float32).tiny:.3e}, min subnormal={np.nextafter(np.float32(0), np.float32(1)):.3e}")
    for u, o, ref in zip(us, out, oracle):
        emit(f"  u={u:.8g}: gpu_E={o[3]:.8e} oracle_E={ref[3]:.8e} gpu_Fx={o[0]:.8e} oracle_Fx={ref[0]:.8e}")
    if not np.all(np.isfinite(out)):
        failures.append(f"SR{model} saturation probe produced nonfinite GPU values: {out!r}")
    return failures


def compile_time_binding_report(scan_src, emit):
    ncall = scan_src.count("SR_EVAL(")
    has_switch = ("switch" in scan_src) or ("model_id" in scan_src) or ("sr_model" in scan_src)
    emit(f"compile-time binding evidence: scan kernel contains SR_EVAL call count={ncall}, runtime model switch present={has_switch}; binding is supplied only by -DSR_EVAL=getSR<k>_EF")
    if ncall != 1 or has_switch:
        raise AssertionError("scan kernel compile-time binding evidence failed")


def negative_missing_macro_check(ctx, device, epair_src, emit):
    composed = epair_src + "\n" + SCAN_KERNEL
    try:
        cl.Program(ctx, composed).build(options=BASE_OPTIONS)
    except cl.RuntimeError as err:
        text = str(err)
        (OUT / "build_missing_SR_EVAL.log").write_text(text)
        emit(f"negative build without -DSR_EVAL: FAILED AS DESIRED; log saved to build_missing_SR_EVAL.log; first line={text.splitlines()[0] if text else '<empty>'}")
        return []
    raise AssertionError("compose/build without -DSR_EVAL unexpectedly succeeded")


def plot_shapes(results, emit):
    fig, axes = plt.subplots(9, 2, figsize=(13.0, 20.0), sharex=True)
    for i, model in enumerate(range(1, 10)):
        gpu = results[model]["gpu"].reshape(results[model]["shape"] + (4,))
        ref = results[model]["ref"].reshape(results[model]["shape"] + (4,))
        rs = RS
        axE, axF = axes[i]
        axE.plot(rs, ref[0, :, 0, 3], "k--", lw=1.3, label="oracle f64")
        axE.plot(rs, gpu[0, :, 0, 3], "r-", lw=0.9, alpha=0.85, label="GPU f32")
        axF.plot(rs, ref[0, :, 0, 0], "k--", lw=1.3, label="oracle f64")
        axF.plot(rs, gpu[0, :, 0, 0], "r-", lw=0.9, alpha=0.85, label="GPU f32")
        axE.set_ylabel(f"SR{model} E [eV]")
        axF.set_ylabel(f"SR{model} Fx [eV/A]")
        axE.grid(True, alpha=0.25); axF.grid(True, alpha=0.25)
        if i == 0:
            axE.legend(fontsize=8); axF.legend(fontsize=8)
    axes[-1, 0].set_xlabel("r [A] (+x, first parameter combo)")
    axes[-1, 1].set_xlabel("r [A] (+x, first parameter combo)")
    fig.suptitle("EpairSR OpenCL float32 vs float64 oracle")
    fig.tight_layout(rect=(0, 0, 1, 0.985))
    path = OUT / "sr_shapes_gpu.png"
    fig.savefig(path, dpi=160)
    plt.close(fig)
    emit(f"REVIEW: {path.relative_to(ROOT)}")


def write_composition_recipe(epair_sha, device, actual_options_example, emit):
    text = f"""# A2 OpenCL EpairSR composition recipe

Generated by `tests/tMMFF/epair/test_sr_ocl.py` on device `{device.name}` (`{device.version}`).

## Owned source

`cpp/common_resources/cl/EpairSR.cl`
sha256: `{epair_sha}`

## Exact composition

Consumers (A7/A8/A9) must compose source bytes in this order:

1. exact bytes of `cpp/common_resources/cl/EpairSR.cl` (no include preprocessing, no textual model substitution);
2. one newline if the file does not already end in one;
3. the consumer kernel source containing a call to `SR_EVAL(...)`.

Do not use `#include` for this source in v1; concatenation is independent of process cwd and include paths. If a host later chooses `#include`, it must resolve the repository path explicitly and record the same file hash.

## Exact compile definitions and options

Logical options used in this validation:

```text
-cl-std=CL2.0 -DSR_EVAL=getSR<k>_EF
```

Production v1 uses exactly:

```text
-cl-std=CL2.0 -DSR_EVAL=getSR4_EF
```

Isolated model tests use `getSR1_EF` ... `getSR9_EF`. The macro value is a function name, not a numeric runtime model. There must be no runtime model switch in the consumer hot loop. PyOpenCL appends its own implementation include path after these logical options; observed actual options string here: `{actual_options_example}`. That implementation detail is not part of the source contract. C++ `OCLsystem::buildProgram(fname, program, build_options)` accepts the same logical options as one string.

## Evaluator signatures

```c
inline float4 getSR4_EF( float3 dp, float A, float B, float iSRcut2 );
inline float4 getSR<k>_EF( float3 dp, float H, float R0, float iSRcut2 );  // k != 4
```

Return is `(F_i.xyz,E)` for `dp=rj-ri`, with `F_i=dp*(dE/dr)/r`. SR4 call contract: `SR_EVAL(dp,A,B,iSRcut2)`. Other models use the same positional ABI with `(H,R0)` in lanes two and three. `iSRcut2` is the float32 squared inverse cutoff. The operational cutoff is encoded by that value (`x=r*sqrt(iSRcut2)`, or `q=dot(dp,dp)*iSRcut2` for SR4); at or beyond it the evaluators return exact zeros.

## Parameter preparation

- Scale SR4 amplitudes once on host: `A=sEpairs*eAmplitude0*realWeight`, `B=sEpairs*eAmplitude1*realWeight`.
- For other laws pass the already mixed/scaled amplitude in `H`.
- For SR5/SR8 compute `M5`/`M8` once in float64 on host and pass `H/M` to the device. The device must not divide again.
- Validate finite parameters, `SRcut>0`, `R0>0`, and `R0<SRcut` for SR5/SR6/SR8 before enqueue. Device NaNs are error evidence, not a supported result.

## Overlap/domain behavior

SR4 is finite at exact overlap with exactly zero force. SR2/SR3/SR6/SR7/SR9 also have zero Cartesian force at overlap. SR1/SR5/SR8 have a finite nonzero one-sided radial slope at overlap for nonzero amplitude, hence undefined Cartesian direction: the evaluators return NaN force components and finite radial energy. Exactly zero amplitude returns exact zeros. Consumers must treat NaN as a hard validation failure unless an explicit overlap test is being run.

## Cache key

Include device name/driver/version, the above sha256 of the complete concatenated source, logical build options, selected evaluator name, and any future specialized exponents/tile constants. Runtime numeric coefficient updates do not require rebuild.
"""
    path = OUT / "composition_recipe.md"
    path.write_text(text)
    emit(f"wrote {path.relative_to(ROOT)}")


@pytest.mark.gpu
@pytest.mark.slow
def test_sr_ocl_all():
    main()


def main():
    OUT.mkdir(parents=True, exist_ok=True)
    lines = []

    def emit(msg):
        print(msg, flush=True)
        lines.append(str(msg))

    emit("=== EpairSR OpenCL validation start ===")
    emit(f"repo={ROOT}")
    emit(f"epair_source={EPAIRST_PATH}")
    epair_src = EPAIRST_PATH.read_text()
    epair_sha = hashlib.sha256(epair_src.encode("utf-8")).hexdigest()
    emit(f"epair_sha256={epair_sha}")
    emit(f"scan: r in [0.05,2.0] A, NR={NR}, directions={len(DIRECTIONS)}, SRcut={SRCUT}, radial_combos={RADIAL_COMBOS}, SR4_combos={SR4_COMBOS}")
    emit("directions rows (normalized): " + np.array2string(DIRECTIONS, precision=8, suppress_small=False))
    emit(f"calibrated tolerances: E atol={E_ATOL:.1e}, F vector atol={F_ATOL:.1e}, rtol={PARITY_RTOL:.1e}; FD atol={FD_ATOL:.1e}, rtol={FD_RTOL:.1e}")

    ts = np.linspace(0.0, 1.0, 10001, dtype=np.float64)
    ss = 1.0 - ts
    q_orig = 1.0 - 10.0 * ts**3 + 15.0 * ts**4 - 6.0 * ts**5
    q_stable = ss**3 * ((6.0 * ss - 15.0) * ss + 10.0)
    qdiff = np.max(np.abs(q_orig - q_stable))
    emit(f"SR6 stable-energy algebra check: max |q(s)-[1-10t^3+15t^4-6t^5]|={qdiff:.3e} over 10001 float64 points")
    if qdiff > 1.0e-14:
        raise RuntimeError("SR6 stable algebra identity failed before GPU validation")

    ctx, queue = select_device(preferred_vendor="nvidia", bPrint=True, device_index=0, return_queue=True)
    device = queue.context.devices[0]
    emit(f"device={device.name} platform={device.platform.name} version={device.version} driver={device.driver_version}")

    compile_time_binding_report(SCAN_KERNEL, emit)
    failures = []
    failures += negative_missing_macro_check(ctx, device, epair_src, emit)

    results = {}
    actual_options_example = None
    for model in range(1, 10):
        emit(f"--- SR{model} ---")
        prg, composed, opts, comp_sha = build_composed(model, ctx, device, epair_src, OUT, emit)
        if actual_options_example is None:
            actual_options_example = prg.get_build_info(device, cl.program_build_info.OPTIONS)

        dp4, prm, shape, norm_info, ic2_scalar = scan_shape_inputs(model)
        out = run_eval(prg, queue, dp4, prm)
        ref = oracle_model(
            model,
            dp4[:, :3].astype(np.float64),
            prm[:, 0].astype(np.float64),
            prm[:, 1].astype(np.float64),
            prm[:, 2].astype(np.float64),
        )
        results[model] = {"gpu": out, "ref": ref, "shape": shape}
        if not np.all(np.isfinite(out)):
            failures.append(f"SR{model} scan contains nonfinite GPU output")
        emit(f"scan inputs n={dp4.shape[0]} shape={shape} norm_info={norm_info} ic2_float32={np.float32(ic2_scalar)!r}")
        emit(f"finite scan output: {np.all(np.isfinite(out))}; zero rows beyond cutoff count={int(np.sum(dp4[:,0]*dp4[:,0]+dp4[:,1]*dp4[:,1]+dp4[:,2]*dp4[:,2] >= SRCUT*SRCUT))}")

        ediff = np.abs(out[:, 3].astype(np.float64) - ref[:, 3])
        fdiffv = np.linalg.norm(out[:, :3].astype(np.float64) - ref[:, :3], axis=1)
        frefn = np.linalg.norm(ref[:, :3], axis=1)
        etol = E_ATOL + PARITY_RTOL * np.abs(ref[:, 3])
        ftol = F_ATOL + PARITY_RTOL * frefn
        eratio = ediff / etol
        fratio = fdiffv / ftol
        ie = int(np.argmax(eratio)); imf = int(np.argmax(fratio))
        erel, ierel = maxrel(ediff, np.abs(ref[:, 3]), floor=1.0e-12)
        frel, ifrel = maxrel(fdiffv, frefn, floor=1.0e-12)
        ce, cf = locate_flat(ie, shape), locate_flat(imf, shape)
        emit(
            f"parity SR{model}: E max_abs={ediff.max():.3e} max_rel={erel:.3e} worst_ratio={eratio[ie]:.3f} "
            f"at combo/r/dir={ce} gpu={out[ie,3]:.8e} ref={ref[ie,3]:.8e}"
        )
        emit(
            f"parity SR{model}: F max_abs={fdiffv.max():.3e} max_rel={frel:.3e} worst_ratio={fratio[imf]:.3f} "
            f"at combo/r/dir={cf} gpuF={out[imf,:3]!r} refF={ref[imf,:3]!r}"
        )
        if eratio[ie] >= 1.0:
            failures.append(f"SR{model} energy parity worst_ratio={eratio[ie]:.3f}")
        if fratio[imf] >= 1.0:
            failures.append(f"SR{model} force parity worst_ratio={fratio[imf]:.3f}")

        failures += edge_check(model, prg, queue, emit)
        failures += saturation_probe(model, prg, queue, emit)
        fd_fail, fd_best = fd_check(model, prg, queue, emit)
        failures += fd_fail
        results[model]["fd_best"] = fd_best
        results[model]["max_abs_E"] = float(ediff.max())
        results[model]["max_abs_F"] = float(fdiffv.max())
        results[model]["max_ratio_E"] = float(eratio[ie])
        results[model]["max_ratio_F"] = float(fratio[imf])

    plot_shapes(results, emit)

    max_e_obs = max(results[m]["max_abs_E"] for m in range(1, 10))
    max_f_obs = max(results[m]["max_abs_F"] for m in range(1, 10))
    max_fd_abs_obs = max(row["max_abs"] for m in range(1, 10) for row in results[m]["fd_best"])
    max_fd_rel_obs = max(row["max_rel"] for m in range(1, 10) for row in results[m]["fd_best"])
    emit(
        f"calibration summary: observed max_abs_E={max_e_obs:.3e} <= E_ATOL={E_ATOL:.3e} (margin {E_ATOL/max_e_obs:.2f}x); "
        f"observed max_abs_F={max_f_obs:.3e} <= F_ATOL={F_ATOL:.3e} (margin {F_ATOL/max_f_obs:.2f}x); "
        f"observed FD best max_abs={max_fd_abs_obs:.3e} <= FD_ATOL={FD_ATOL:.3e} (margin {FD_ATOL/max_fd_abs_obs:.2f}x), "
        f"max_rel={max_fd_rel_obs:.3e} <= FD_RTOL={FD_RTOL:.3e} (margin {FD_RTOL/max_fd_rel_obs:.2f}x)"
    )
    emit("--- calibrated tolerance evidence (ratios above use the calibrated tolerances) ---")
    for model in range(1, 10):
        fdtxt = "; ".join(f"combo{ic}: h={row['h']:.1e},abs={row['max_abs']:.3e},rel={row['max_rel']:.3e}" for ic, row in enumerate(results[model]["fd_best"]))
        emit(f"SR{model}: max_abs_E={results[model]['max_abs_E']:.3e} max_abs_F={results[model]['max_abs_F']:.3e} ratioE={results[model]['max_ratio_E']:.3f} ratioF={results[model]['max_ratio_F']:.3f}; FD best {fdtxt}")

    cpp_harnesses = []
    for p in ROOT.glob("tests/**/*.cpp"):
        try:
            if "OCL.h" in p.read_text(errors="ignore"):
                cpp_harnesses.append(str(p.relative_to(ROOT)))
        except UnicodeDecodeError:
            pass
    if cpp_harnesses:
        emit(f"C++ host harness candidates found but not used by this packet: {cpp_harnesses}")
    else:
        emit("C++ host build check: no trivial existing tests/**/*.cpp harness including OCL.h found; residual risk assigned to A9. Recipe is host-agnostic byte-level source concatenation plus identical logical options.")

    write_composition_recipe(epair_sha, device, actual_options_example, emit)

    if failures:
        emit("FAILURES:")
        for s in failures:
            emit("  " + s)
        (OUT / "sr_ocl_report.txt").write_text("\n".join(lines) + "\n")
        raise AssertionError(f"EpairSR OpenCL validation failed: {failures}")

    emit("=== EpairSR OpenCL validation PASS ===")
    (OUT / "sr_ocl_report.txt").write_text("\n".join(lines) + "\n")
    print(f"report written to {OUT / 'sr_ocl_report.txt'}", flush=True)


if __name__ == "__main__":
    main()
