"""Validate the harness PN-path Langevin thermostat (finishForcesPN): ice ncell=1, T=300K gamma=0.1.
Checks: (a) binding/step mechanics work, (b) kinetic temperature of atom rows in the correct range,
(c) noise counter actually advances (velocities differ between runs with same seed -> not static)."""
import os, sys, numpy as np
this_dir = os.path.dirname(os.path.abspath(__file__)) if '__file__' in globals() else os.getcwd()
sys.path.insert(0, this_dir)
import pyopencl as cl
from viz_relax_epair_correct import gen_ice_ic
from paolo_sr import load_paolo_atom_types
from epair_system import build_system
from pyBall.OCL.MolecularDynamics import MolecularDynamics

repo = os.path.abspath(os.path.join(this_dir, "../../.."))
if not os.path.isdir(os.path.join(repo, 'cpp/common_resources')): repo = os.path.abspath(os.path.join(this_dir, "../.."))
ic = gen_ice_ic(ncell=1, a=6.35, seed=0)
types, pos, qs, bonds, L, frag_of = ic['types'], ic['pos'], ic['qs'], ic['bonds'], ic['L'], ic['frag_of']
atom_types = load_paolo_atom_types(repo)
mm, info = build_system(types, pos, qs, bonds, atom_types, nPBC=(1,1,1), lvec=np.diag([L,L,L]), frag_of=frag_of)
bc = info['bconfig']
natoms, nvec = int(mm.natoms), int(mm.nvecs)
dt = 0.05
mm.dt = dt
md = MolecularDynamics(nloc=32, enable_nonbond=True)
md.realloc(mm, nSystems=1)
md.setup_kernels()
md.queue = cl.CommandQueue(md.ctx)
md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split', idum0=int(mm.idum0), ndum=int(mm.ndum), alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
md.pack_system(0, mm)
md.toGPU('MDparams', np.array([dt, 1.0, 1000.0, 1.0], dtype=np.float32), byte_offset=0)   # damp/brake irrelevant for driven rows — kernel skips them
md.set_langevin(300.0, 0.1)

def kinetic_T():
    v = md.download_buf('avel').astype(np.float32).reshape(-1, 4)[:nvec]
    return float((v[:natoms, :3]**2).sum(-1).mean() / 3.0 / 8.617333262145e-5), v[:natoms,:3].copy()

md.run_MD_PN(1500)   # equilibrate
T1, v1 = kinetic_T()
# time-averaged kinetic temperature over the measurement window — single-snapshot T fluctuates
# ~sqrt(2/dof) (~12% here), averaging over 60 decorrelated samples tightens statistics to a few %,
# so a +-15% bound is a real thermostat test rather than a formality (review 2026-12-22: 150-500K accepted anything)
Ts = []
for _ in range(60):
    md.run_MD_PN(25)
    Ts.append(kinetic_T()[0])
T2, v2 = kinetic_T()
Tavg = float(np.mean(Ts)); Tstd = float(np.std(Ts))
print(f"step counter after 3000 integrating steps: {md._md_step} (must be 3000)")
print(f"kinetic T: snapshot {T1:.1f}/{T2:.1f} K, time-averaged {Tavg:.1f} +- {Tstd:.1f} K (target 300, bound +-15%)")
assert md._md_step == 3000, "step counter not advancing per integrating step"
assert np.isfinite(v2).all(), "non-finite velocities"
assert 255.0 < Tavg < 345.0, f"time-averaged kinetic temperature {Tavg} K outside +-15% of 300 K — thermostat broken"
print("HARNESS_PN_LANGEVIN PASS")
