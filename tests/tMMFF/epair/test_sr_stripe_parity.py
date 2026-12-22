import sys, time, numpy as np
sys.path.insert(0, "/home/prokop/git/FireCore/tests/tMMFF/epair")
import pyopencl as cl
from viz_relax_epair_correct import gen_ice_ic
from paolo_sr import load_paolo_atom_types
from epair_system import build_system
from pyBall.OCL.MolecularDynamics import MolecularDynamics

repo = "/home/prokop/git/FireCore"
ic = gen_ice_ic(ncell=2, a=6.35, seed=0)
types, pos, qs, bonds, L, frag_of = ic['types'], ic['pos'], ic['qs'], ic['bonds'], ic['L'], ic['frag_of']
atom_types = load_paolo_atom_types(repo)
mm, info = build_system(types, pos, qs, bonds, atom_types, nPBC=(1,1,1), lvec=np.diag([L,L,L]), frag_of=frag_of)
bc = info['bconfig']

def run_once(use_stripe, tag):
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.queue = cl.CommandQueue(md.ctx)
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split',
               idum0=int(mm.idum0), ndum=int(mm.ndum), alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
    md.pack_system(0, mm)
    md.toGPU('MDparams', np.array([0.15, 0.98, 1000.0, 1.0], dtype=np.float32), byte_offset=0)
    md.pn_use_stripe = use_stripe
    # single force evaluation path: mimic one MD step but read forces after step 1
    md.run_MD_PN(5)
    F = np.empty((mm.natoms, 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, F, md.buffer_dict['aforce']).wait()
    t0 = time.perf_counter()
    md.run_MD_PN(200)
    w = (time.perf_counter()-t0)/200*1e6
    print(f"{tag}: {w:.0f} us/step")
    del md
    return F.copy()

F_leg = run_once(False, 'ice64 legacy both ')
F_str = run_once(True,  'ice64 striped both')
d = np.abs(F_str - F_leg)[:,:3].max()
print(f"force parity max|dF| = {d:.3e} eV/A after 5 identical steps")
print("SR_PARITY", "PASS" if d < 1e-3 else "FAIL")
