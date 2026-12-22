"""N1 verification — ice thermalization with correctly replicated per-replica parameters/lattice.

The 2026-12-22 "ice thermalization anomaly" (real atoms at 2-3 K) was a TEST SETUP BUG: replicate_params
copied parameter buffers but not lvecs/ilvecs/pbc_shifts, so replicas 1+ had a zero lattice — all PBC
images coincide including each atom with itself, forces NaN, movers silently skip non-finite rows.
T_real = 300 K / nSys exactly. With the lattice replicated the thermostat is correct in ice too.

Tests:
  1. ice ncell=1, 128 replicas, 300 K: ensemble T_real AND T_dummy within 300 +- 10 K
  2. zeroed lvecs/pbc_shifts in replica 1 -> run_MD_PN must raise (no silent freeze)
"""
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

NS = 128
ic = gen_ice_ic(ncell=1, a=6.35, seed=0)
types, pos, qs, bonds, L, frag_of = ic['types'], ic['pos'], ic['qs'], ic['bonds'], ic['L'], ic['frag_of']
atom_types = load_paolo_atom_types(repo)
mm, info = build_system(types, pos, qs, bonds, atom_types, nPBC=(1, 1, 1), lvec=np.diag([L, L, L]), frag_of=frag_of)
bc = info['bconfig']
natoms, nvec = int(mm.natoms), int(mm.nvecs)
NR, ND = int(mm.idum0), int(mm.ndum)
print(f"ice ncell=1: natoms={natoms} (real={NR} dummy={ND}) nvec={nvec}, {NS} replicas")

dt = 0.05
mm.dt = dt
md = MolecularDynamics(nloc=32, enable_nonbond=True)
md.realloc(mm, nSystems=NS)
md.setup_kernels()
md.queue = cl.CommandQueue(md.ctx)
md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split', idum0=int(mm.idum0), ndum=int(mm.ndum), alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
md.pack_system(0, mm)
md.replicate_system0(seed=0, jitter=0.02, bState=True)   # N1: includes lvecs/ilvecs/pbc_shifts; raises on missing buffer
md.toGPU('MDparams', np.tile(np.array([dt, 1.0, 1000.0, 1.0], dtype=np.float32), NS))
md.set_langevin(300.0, 0.1)

# equilibrate + measure ensemble kinetic T per row class (real atoms vs dummy rows)
md.run_MD_PN(1500)
Ts_real, Ts_dum = [], []
for _ in range(30):
    md.run_MD_PN(25)
    v = md.download_buf('avel', dtype=np.float32).reshape(NS, nvec, 4)
    # ensemble average over replicas: instantaneous per-replica DOF count is small, but 128 replicas x rows is large
    v2r = (v[:, :NR, :3] ** 2).sum(-1)   # [NS, NR] real rows (atoms); dummy rows are NR..NR+ND of atoms? — dummies are atom rows [idum0:natoms]; pi rows are [natoms:nvec]
    # careful row classes: atoms [0:natoms] split real [0:idum0] / dummy [idum0:natoms]; pi rows [natoms:nvec]
    nat = natoms
    v2d = (v[:, NR:nat, :3] ** 2).sum(-1)
    kB = 8.617333262145e-5
    Ts_real.append(float(v2r.mean() / 3.0 / kB))
    Ts_dum.append(float(v2d.mean() / 3.0 / kB) if v2d.size else float('nan'))
T_real, T_dum = float(np.mean(Ts_real)), float(np.mean(Ts_dum))
print(f"TEST1 ice 128 replicas @300K: T_real={T_real:.1f} K  T_dummy={T_dum:.1f} K (bound 300+-10 K)")
ok1 = abs(T_real - 300.0) < 10.0 and abs(T_dum - 300.0) < 10.0
print("TEST1:", "PASS" if ok1 else "FAIL")

# TEST2: zero the lattice of replica 1 — run must raise (no silent freeze)
lvecs = md.download_buf('lvecs', dtype=np.float32).reshape(NS, -1)
shifts = md.download_buf('pbc_shifts', dtype=np.float32).reshape(NS, -1)
lvecs[1] = 0; shifts[1] = 0
md.toGPU('lvecs', lvecs.reshape(-1)); md.toGPU('pbc_shifts', shifts.reshape(-1))
raised = False
try:
    md.run_MD_PN(5)
except RuntimeError as e:
    raised = True
    print(f"TEST2 zero-lattice raise OK: {str(e)[:110]}")
ok2 = raised
print("TEST2:", "PASS" if ok2 else "FAIL — non-finite forces did not raise")

print(f"=== N1 ICE {'PASS' if (ok1 and ok2) else 'FAIL'} ===")
sys.exit(0 if (ok1 and ok2) else 1)
