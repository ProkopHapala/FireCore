#!/usr/bin/env python3
"""Regression: updateAtomsMMFFf4 unified MDpars ABI (dt,Flim,vdamp,cf) + dt=0 force-only exit.

Before the fix relax_multi.cl read the force limit from MDpars.z, colliding with velocity
damping (UFF.cl already used .y). This test drives the canonical kernel with a single atom:
  A) Flim=1000 must NOT cap a 10 eV/A force (old kernel capped it to z=vdamp)
  B) Flim=0.5  MUST cap it to 0.5 while the stored raw force stays 10
  C) vdamp multiplier comes from .z
  D) dt=0 exits after storing the raw force: velocity/position/cvf untouched (state-neutral force-only)

Run from tests/tMMFF/epair:
    python3 -u test_mmff_mdpars_abi.py
"""
import sys
from pathlib import Path

import numpy as np
import pyopencl as cl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_gpu_fused import select_gpu

CL_DIR = Path(__file__).resolve().parents[3] / 'cpp/common_resources/cl'


def run_case(prg, queue, ctx, mdpars, F=10.0, v0=0.0):
    natoms, nnode, nsys, nloc = 1, 0, 1, 32
    nvec = natoms + nnode
    def buf(arr):
        arr = np.ascontiguousarray(arr, dtype=np.float32)
        return arr, cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=arr)
    apos,  b_pos  = buf(np.zeros((nvec, 4), dtype=np.float32))
    avel,  b_vel  = buf(np.tile(np.array([v0, 0, 0, 0], dtype=np.float32), (nvec, 1)))
    aforce, b_f   = buf(np.tile(np.array([F, 0, 0, 0], dtype=np.float32), (nvec, 1)))
    cvf,   b_cvf  = buf(np.zeros((nvec, 4), dtype=np.float32))
    fneigh, b_fn  = buf(np.zeros((max(nvec, 1) * 4, 4), dtype=np.float32))
    bkn = np.full((nvec, 4), -1, dtype=np.int32)
    b_bk = cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=bkn)
    constr  = np.zeros((nvec, 4), dtype=np.float32)
    b_con   = cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=constr)
    b_conK  = cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=constr.copy())
    mdp = np.array([mdpars], dtype=np.float32)
    b_mdp = cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=mdp)
    td = np.zeros((1, 4), dtype=np.float32)
    b_td = cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=td)
    bbox = np.zeros(12, dtype=np.float32)  # cl_Mat3 = 3 float4 zero -> disabled
    b_bb = cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=bbox)
    sysn = np.full(8, -1, dtype=np.int32)
    b_sn = cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=sysn)
    sysb = np.zeros((1, 4), dtype=np.float32)
    b_sb = cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=sysb)
    n4 = np.array([natoms, nnode, 0, -1], dtype=np.int32)  # n.w<0 disables inter-system interactions

    prg.updateAtomsMMFFf4(queue, (32, nsys), (nloc, 1), n4, b_pos, b_vel, b_f, b_cvf, b_fn, b_bk, b_con, b_conK, b_mdp, b_td, b_bb, b_sn, b_sb, np.int32(0))  # arg15: step counter (Langevin noise; 0=fixed — thermostat not exercised in this test)
    queue.finish()
    for arr, b in ((apos, b_pos), (avel, b_vel), (aforce, b_f), (cvf, b_cvf)):
        cl.enqueue_copy(queue, arr, b)
    queue.finish()
    return apos[0], avel[0], aforce[0], cvf[0]


def main():
    _, device = select_gpu()
    ctx = cl.Context([device])
    queue = cl.CommandQueue(ctx)
    prg = cl.Program(ctx, (CL_DIR / 'relax_multi.cl').read_text()).build(options=['-DDBG_UFF=0'])
    ok = True

    # A) unified ABI: Flim=1000 in .y must not cap F=10 (old kernel read Flim from .z=vdamp=0.9 and capped)
    pos, vel, fraw, cvf = run_case(prg, queue, ctx, mdpars=(0.1, 1000.0, 0.9, 0.0), F=10.0)
    print(f'A) Flim=1000: raw force=({fraw[0]:.4f}) vel=({vel[0]:.6f}) pos=({pos[0]:.6f}) cvf=({cvf[0]:.4f},{cvf[1]:.4f},{cvf[2]:.4f})')
    if abs(vel[0] - 1.0) > 1e-4:
        print(f'FAIL: velocity {vel[0]:.6f} != 1.0 — force was wrongly capped (Flim read from wrong ABI slot?)'); ok = False

    # B) Flim=0.5 caps integration force but stored raw force stays 10
    pos, vel, fraw, cvf = run_case(prg, queue, ctx, mdpars=(0.1, 0.5, 0.9, 0.0), F=10.0)
    print(f'B) Flim=0.5: raw force=({fraw[0]:.4f}) vel=({vel[0]:.6f})')
    if abs(vel[0] - 0.05) > 1e-5:
        print(f'FAIL: velocity {vel[0]:.6f} != 0.05 — force cap in .y not applied'); ok = False
    if abs(fraw[0] - 10.0) > 1e-4:
        print(f'FAIL: stored raw force {fraw[0]:.4f} != 10 — readout must stay unclamped'); ok = False

    # C) velocity damping multiplier comes from .z: v0=1, F=0 -> v_new = 0.9
    pos, vel, fraw, cvf = run_case(prg, queue, ctx, mdpars=(0.1, 1000.0, 0.9, 0.0), F=0.0, v0=1.0)
    print(f'C) vdamp: v0=1.0 -> vel=({vel[0]:.6f}) (expect 0.9)')
    if abs(vel[0] - 0.9) > 1e-5:
        print(f'FAIL: velocity {vel[0]:.6f} != 0.9 — velocity damping not taken from .z'); ok = False

    # D) dt=0 force-only: raw force stored, no integration, cvf untouched
    pos, vel, fraw, cvf = run_case(prg, queue, ctx, mdpars=(0.0, 0.0, 0.0, 0.0), F=10.0, v0=0.3)
    print(f'D) dt=0: raw force=({fraw[0]:.4f}) vel=({vel[0]:.6f}) pos=({pos[0]:.6f}) cvf=({cvf[0]:.4f},{cvf[1]:.4f},{cvf[2]:.4f})')
    if abs(fraw[0] - 10.0) > 1e-4:
        print('FAIL: dt=0 did not store raw force'); ok = False
    if abs(vel[0] - 0.3) > 1e-6 or abs(pos[0]) > 1e-6:
        print(f'FAIL: dt=0 modified velocity/position (vel={vel[0]:.3e} pos={pos[0]:.3e}) — not state-neutral'); ok = False
    if abs(cvf[0]) > 0 or abs(cvf[1]) > 0 or abs(cvf[2]) > 0:
        print(f'FAIL: dt=0 polluted cvf accumulator ({cvf[0]:.3e},{cvf[1]:.3e},{cvf[2]:.3e})'); ok = False

    if not ok:
        return 1
    print('MMFF_MDPARS_ABI PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
