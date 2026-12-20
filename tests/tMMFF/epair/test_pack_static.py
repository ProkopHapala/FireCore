#!/usr/bin/env python3
"""#49 — Static vs dynamic pack: measure and parity-gate.

1. Measure wall time: full pack_system vs bParams=False (apos only) vs NB kernel
2. Energy parity: N frames with full-repack vs static+apos-only must match to float32 noise

Run from tests/tMMFF/epair:
    python3 -u test_pack_static.py
"""
import os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from test_pbc_oracle import load_fixture, make_pbc_carrier
from pyBall.OCL.MolecularDynamics import MolecularDynamics
import pyopencl as cl


def main():
    fx = load_fixture(os.path.join(HERE, 'out_a6', 'fixture_F1_water_dimer.dat'))
    L = 12.0
    lvec = np.eye(3) * L
    pos = fx.pos - fx.pos.min(axis=0) + 4.0
    nPBC = (0, 0, 0)
    mm = make_pbc_carrier(fx, pos, lvec, nPBC, fx.excl)
    n = fx.n
    print(f'#49 pack static: natoms={n} idum0={fx.idum0}')

    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=4, SRcut=fx.SRcut, sEpairs=fx.sEpairs, mode='fused',
        allow_synthetic=True,  # synthetic kernel fixture — explicit opt-in (pack preflight guard)
               idum0=fx.idum0, ndum=mm.ndum, Rdamp=fx.Rdamp, alphaMorse=fx.alpha)

    # Warmup
    md.pack_system(0, mm, bParams=True)
    md.run_cleanForceMMFFf4(); md.run_nonbondPN(); md.queue.finish()

    nrep = 40
    # Measure full pack
    t0 = time.perf_counter()
    for _ in range(nrep):
        md.pack_system(0, mm, bParams=True)
    md.queue.finish()
    t_full = (time.perf_counter() - t0) / nrep * 1e3
    # Measure apos-only
    t0 = time.perf_counter()
    for _ in range(nrep):
        md.pack_system(0, mm, bParams=False)
    md.queue.finish()
    t_apos = (time.perf_counter() - t0) / nrep * 1e3
    # Measure NB kernel
    t0 = time.perf_counter()
    for _ in range(nrep):
        md.run_cleanForceMMFFf4(); md.run_nonbondPN()
    md.queue.finish()
    t_nb = (time.perf_counter() - t0) / nrep * 1e3
    print(f'  pack_full={t_full:.4f} ms  pack_apos={t_apos:.4f} ms  nb_kernel={t_nb:.4f} ms')
    print(f'  apos/full ratio={t_apos/t_full:.3f}  pack_full/nb={t_full/max(t_nb,1e-9):.2f}x')
    if not (t_apos < t_full):
        print('FAIL: apos-only pack not faster than full'); return 1
    print('  PASS timing (apos-only cheaper)')

    # Energy parity: translate second half of atoms (donor-like), compare full vs static path
    def E_at(pos_, bParams_each_frame):
        mm2 = make_pbc_carrier(fx, pos_, lvec, nPBC, fx.excl)
        md.pack_system(0, mm2, bParams=True)
        Es = []
        i0 = n // 2
        for s in [0.0, 0.05, 0.10, 0.15]:
            mm2.apos[:n, :3] = pos_.astype(np.float32)
            mm2.apos[i0:n, 0] += np.float32(s)
            md.pack_system(0, mm2, bParams=bParams_each_frame)
            md.run_cleanForceMMFFf4(); md.run_nonbondPN()
            buf = np.empty((int(mm2.nvecs), 4), dtype=np.float32)
            cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
            Es.append(float(buf[:n, 3].sum()))
        return np.array(Es)

    E_full = E_at(pos, bParams_each_frame=True)
    E_stat = E_at(pos, bParams_each_frame=False)
    dE = np.abs(E_full - E_stat).max()
    print(f'  E_full={E_full}')
    print(f'  E_stat={E_stat}')
    print(f'  max|ΔE|={dE:.3e}  ΔE_scan={E_full[-1]-E_full[0]:+.3e}')
    if abs(E_full[-1] - E_full[0]) < 1e-8:
        print('FAIL: scan produced no energy change (bad displacement)'); return 1
    if dE > 1e-5:
        print('FAIL: static pack path energy mismatch'); return 1
    print('  PASS energy parity')

    # Persist measurement
    out = os.path.join(HERE, 'out_bench'); os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'pack_static.csv'), 'w') as f:
        f.write('pack_full_ms,pack_apos_ms,nb_kernel_ms,apos_over_full,max_dE\n')
        f.write(f'{t_full:.5f},{t_apos:.5f},{t_nb:.5f},{t_apos/t_full:.4f},{dE:.3e}\n')
    print('PACK_STATIC PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
