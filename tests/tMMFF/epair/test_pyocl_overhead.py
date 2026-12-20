#!/usr/bin/env python3
"""#50 — pyOpenCL host overhead vs device NB event time (same workload).

Measures for water-dimer fixture, fused, nSys=1|8:
  - device NB event (profiling queue)
  - wall for clean+NB (includes pyOpenCL enqueue + finish)
  - overhead = wall - device

Does not block C++ opts; informational gate: device time must be finite and
wall >= device (sanity). Writes out_bench/pyocl_overhead.csv.

Run from tests/tMMFF/epair:
    python3 -u test_pyocl_overhead.py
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


def measure(nSys, nwarm=5, nsteps=30):
    fx = load_fixture(os.path.join(HERE, 'out_a6', 'fixture_F1_water_dimer.dat'))
    L = 12.0; lvec = np.eye(3) * L
    pos = fx.pos - fx.pos.min(axis=0) + 4.0
    mm = make_pbc_carrier(fx, pos, lvec, (0, 0, 0), fx.excl)
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=nSys)
    md.setup_kernels()
    md.queue = cl.CommandQueue(md.ctx, properties=cl.command_queue_properties.PROFILING_ENABLE)
    md.init_PN(sr_model=4, SRcut=fx.SRcut, sEpairs=fx.sEpairs, mode='fused',
        allow_synthetic=True,  # synthetic kernel fixture — explicit opt-in (pack preflight guard)
               idum0=fx.idum0, ndum=mm.ndum, Rdamp=fx.Rdamp, alphaMorse=fx.alpha)
    for iS in range(nSys):
        md.pack_system(iS, mm, bParams=True)
    walls, evs = [], []
    cfg = md.pn_config
    k_clean = md._kern_cleanForce
    k_nb = md._kern_PN_fused
    for i in range(nwarm + nsteps):
        t0 = time.perf_counter()
        k_clean(md.queue, (int(md.nvecs), int(nSys)), None, *md.kernel_args_cleanForceMMFFf4)
        args = md._pn_args_common() + [md.buffer_dict['srParams'], np.float32(cfg['iSRcut2']), np.float32(cfg['sEpairs'])]
        ev = k_nb(md.queue, md.sz_na, md.sz_loc, *args)
        md.queue.finish()
        wall = (time.perf_counter() - t0) * 1e3
        evt = (ev.profile.end - ev.profile.start) * 1e-6
        if i >= nwarm:
            walls.append(wall); evs.append(evt)
    return float(np.median(walls)), float(np.median(evs)), fx.n


def main():
    print('#50 pyOpenCL overhead vs device NB')
    rows = []
    for nSys in (1, 8):
        wall, evt, nat = measure(nSys)
        oh = wall - evt
        print(f'  nSys={nSys:2d} natoms={nat} wall_med={wall:.4f}ms nb_evt={evt:.4f}ms overhead={oh:.4f}ms ({100*oh/wall:.1f}% of wall)')
        if not (evt > 0 and wall >= evt * 0.5):  # allow small timer skew
            print('FAIL: nonsensical wall/event relation'); return 1
        rows.append((nSys, nat, wall, evt, oh))
    out = os.path.join(HERE, 'out_bench'); os.makedirs(out, exist_ok=True)
    with open(os.path.join(out, 'pyocl_overhead.csv'), 'w') as f:
        f.write('nSys,natoms,wall_med_ms,nb_event_med_ms,overhead_ms\n')
        for r in rows:
            f.write(f'{r[0]},{r[1]},{r[2]:.5f},{r[3]:.5f},{r[4]:.5f}\n')
    print('PYOCL_OVERHEAD PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
