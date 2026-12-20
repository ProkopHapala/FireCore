"""Interleaved A/B kernel-event benchmark: baseline vs P3 exclusion-cursor caching.
Both variants alternate step-by-step in one process so GPU clock/thermal drift affects both equally.

HISTORICAL artifact (archived 2026-12-20 from /tmp/pn_ab_bench.py, P2.13 benchmark hygiene): reproduces the
exclusion-cursor caching (P3/OPT-3) measurement of the PN kernel optimization campaign. The two kernel snapshot
trees live in bench_pn_ab_snapshots/{base,cur} (pre/post-P3 copies of the PN kernels as they were at measurement
time — they are NOT the current production kernels). NOTE: uses the SYNTHETIC SR4/SRcut=1.5 fixture — kernel-load
benchmarking only, NOT production physics (production is fitted SR3/SRcut=4.0). Run from tests/tMMFF/epair:
    python3 -u bench_pn_ab_historical.py
"""
import os, sys
import numpy as np

sys.path.insert(0, os.path.abspath("/home/prokop/git/FireCore"))
import pyopencl as cl
from pyBall.AtomicSystem import AtomicSystem
from pyBall.OCL.MMFF import MMFF as MMFF_pyocl
from pyBall.OCL.MolecularDynamics import MolecularDynamics

HERE = os.path.dirname(os.path.abspath(__file__))
MOL2 = os.path.join(HERE, "out_a11/waterbox_4x4x4.mol2")
NSYS = 16
NWARM, NSTEPS = 10, 60

def make_md(cl_src_dir, mode):
    mol = AtomicSystem(fname=MOL2)
    mm = MMFF_pyocl(bTorsion=False, verbosity=0)
    mm.nPBC = (0, 0, 0)
    mm.toMMFFsp3_loc_PN(mol=mol, atom_types=mm.atom_types)
    mm.make_back_neighs(b_cap_neighs=False)
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=NSYS)
    md.setup_kernels()
    md.queue = cl.CommandQueue(md.ctx, properties=cl.command_queue_properties.PROFILING_ENABLE)
    md.init_PN(sr_model=4, SRcut=1.5, sEpairs=1.0, mode=mode, idum0=int(mm.idum0), ndum=int(mm.ndum), cl_src_dir=cl_src_dir, allow_synthetic=True)  # synthetic SR4 kernel fixture — opt-in required since the pack preflight guard
    for iS in range(NSYS):
        md.pack_system(iS, mm)
    return md, mm

def step_nonbond(md, mode):
    """Enqueue only the nonbonded evaluation (the kernel affected by P3); return event(s)."""
    base = md._pn_args_common()
    cfg = md.pn_config
    if mode == 'split':
        ev1 = md.prg_pn.getNonBondReal_ex2(md.queue, md.sz_na, md.sz_loc, *base)
        Rpad = ((cfg['idum0'] + md.nloc - 1) // md.nloc) * md.nloc
        Dpad = ((cfg['ndum'] + md.nloc - 1) // md.nloc) * md.nloc
        args = base + [md.buffer_dict['srParams'], np.float32(cfg['iSRcut2']), np.float32(cfg['sEpairs'])]
        ev2 = md.prg_epair.addEpairPN_ex2(md.queue, (Rpad + Dpad, NSYS), md.sz_loc, *args)
        return ev1, ev2
    args = base + [md.buffer_dict['srParams'], np.float32(cfg['iSRcut2']), np.float32(cfg['sEpairs'])]
    ev1 = md.prg_pn.getNonBondPN_ex2(md.queue, md.sz_na, md.sz_loc, *args)
    return ev1, None

def dur(ev):
    ev.wait()
    return (ev.profile.end - ev.profile.start) * 1e-6  # ms

for mode in ('split', 'fused'):
    print(f"===== INTERLEAVED AB mode={mode} nSys={NSYS} waterbox_4x4x4")
    mdA, _ = make_md(os.path.join(HERE, 'bench_pn_ab_snapshots/base'), mode)
    mdB, _ = make_md(os.path.join(HERE, 'bench_pn_ab_snapshots/cur'), mode)
    tA, tB, tAsr, tBsr = [], [], [], []
    for it in range(NWARM + NSTEPS):
        eA1, eA2 = step_nonbond(mdA, mode)
        eB1, eB2 = step_nonbond(mdB, mode)
        if it >= NWARM:
            tA.append(dur(eA1)); tB.append(dur(eB1))
            if eA2 is not None:
                tAsr.append(dur(eA2)); tBsr.append(dur(eB2))
    a, b = np.array(tA), np.array(tB)
    print(f"  real-nonbond  baseline median={np.median(a):.5f} ms  p10={np.percentile(a,10):.5f} p90={np.percentile(a,90):.5f}")
    print(f"  real-nonbond  cursorP3 median={np.median(b):.5f} ms  p10={np.percentile(b,10):.5f} p90={np.percentile(b,90):.5f}")
    print(f"  => speedup x{np.median(a)/np.median(b):.4f}  ({100*(1-np.median(b)/np.median(a)):.1f}% faster)")
    if tAsr:
        asr, bsr = np.array(tAsr), np.array(tBsr)
        print(f"  SR-kernel(ctrl) baseline={np.median(asr):.5f} cursorP3={np.median(bsr):.5f} ratio={np.median(asr)/np.median(bsr):.4f} (should be ~1: unchanged kernel)")
    print(f"AB_{mode.upper()} DONE")
print("INTERLEAVED AB ALL DONE")
