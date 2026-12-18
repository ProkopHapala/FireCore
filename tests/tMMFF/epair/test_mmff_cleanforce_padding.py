#!/usr/bin/env python3
"""Regression: cleanForceMMFFf4 must not write outside per-system force buffers.

Before the fix the kernel wrote aforce[iav] unconditionally while the host
rounded the global size up to a multiple of 32, so padded lanes overwrote the
next replica's forces (and the last replica wrote past the allocation).
This test compiles the canonical kernel, pads the launch to 32 lanes with
nvec=9 (not divisible by 32) and checks sentinel guard rows survive.

Run from tests/tMMFF/epair:
    python3 -u test_mmff_cleanforce_padding.py
"""
import sys
from pathlib import Path

import numpy as np
import pyopencl as cl

sys.path.insert(0, str(Path(__file__).resolve().parent))
from test_gpu_fused import select_gpu

CL_DIR = Path(__file__).resolve().parents[3] / 'cpp/common_resources/cl'


def round_up(n, nloc):
    return ((n + nloc - 1) // nloc) * nloc


def main():
    _, device = select_gpu()
    ctx = cl.Context([device])
    queue = cl.CommandQueue(ctx)
    prg = cl.Program(ctx, (CL_DIR / 'relax_multi.cl').read_text()).build(options=['-DDBG_UFF=0'])

    nloc = 32
    natoms, nnode, nsys = 5, 4, 2          # nvec=9, padded to 32 lanes -> 23 padded lanes per system
    nvec = natoms + nnode
    nlaunch = round_up(nvec, nloc)
    assert nlaunch == 32 and nvec % nloc != 0

    SENT = -777.0
    # Host truth: allocation is exactly nsys*nvec float4. We emulate the padded-launch hazard by
    # giving the kernel a launch grid larger than nvec while the storage rows map 1:1 to iG.
    aforce = np.full((nsys * nlaunch, 4), SENT, dtype=np.float32)
    fneigh = np.full((nsys * nnode * 4, 4), SENT, dtype=np.float32)
    buf_f = cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=aforce)
    buf_n = cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=fneigh)
    n4 = np.array([natoms, nnode, 0, 0], dtype=np.int32)

    prg.cleanForceMMFFf4(queue, (nlaunch, nsys), (nloc, 1), n4, buf_f, buf_n)
    queue.finish()
    cl.enqueue_copy(queue, aforce, buf_f)
    cl.enqueue_copy(queue, fneigh, buf_n)

    # Rows [0:nvec) of each system must be zeroed; rows [nvec:nlaunch) must keep the sentinel.
    # Note: with correct indexing the kernel writes system s at rows [s*nvec, s*nvec+nvec);
    # padded lanes iG in [nvec,nlaunch) must write nothing at all.
    ok = True
    for s in range(nsys):
        interior = aforce[s*nvec : s*nvec + nvec]
        if not np.all(interior == 0.0):
            print(f'FAIL: system {s} interior rows not zeroed'); ok = False
    # Any row outside all valid [s*nvec, s*nvec+nvec) ranges must be untouched.
    valid = np.zeros(nsys * nlaunch, dtype=bool)
    for s in range(nsys):
        valid[s*nvec : s*nvec + nvec] = True
    guard_rows = aforce[~valid]
    n_bad = int(np.sum(np.any(guard_rows != SENT, axis=1)))
    print(f'guard rows outside valid ranges: {len(guard_rows)}, overwritten: {n_bad}')
    if n_bad:
        print('FAIL: padded lanes overwrote memory outside per-system force buffers'); ok = False
    # fneigh rows for iG<nnode must be zeroed
    for s in range(nsys):
        fn = fneigh[s*nnode*4 : (s+1)*nnode*4]
        if not np.all(fn == 0.0):
            print(f'FAIL: system {s} fneigh rows not zeroed'); ok = False

    # Host rounding formula regression: exact multiple must not gain an extra workgroup
    assert round_up(64, 32) == 64, 'rounding adds spurious workgroup when divisible'
    assert round_up(9, 32) == 32 and round_up(33, 32) == 64

    if not ok:
        return 1
    print('MMFF_CLEANFORCE_PADDING PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
