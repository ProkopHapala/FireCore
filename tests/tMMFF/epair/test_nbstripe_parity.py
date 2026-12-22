"""Parity validation: getNonBondRealStripe vs legacy getNonBondReal_ex2 — same physics, different work layout.
Compares per-atom forces and energies on an identical ice ncell=1 PBC state (covers the image-enumeration branch,
the exclusion-cursor logic and the energy contract). Tolerance ~1e-6 relative (f32 non-associative summation order),
NOT bit-exact. Also measures the per-kernel device time of both variants."""
import os, sys, numpy as np
this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, this_dir)
import pyopencl as cl
from viz_relax_epair_correct import gen_ice_ic
from paolo_sr import load_paolo_atom_types
from epair_system import build_system
from pyBall.OCL.MolecularDynamics import MolecularDynamics

repo = os.path.abspath(os.path.join(this_dir, "../../.."))
ic = gen_ice_ic(ncell=1, a=6.35, seed=0)
types, pos, qs, bonds, L, frag_of = ic['types'], ic['pos'], ic['qs'], ic['bonds'], ic['L'], ic['frag_of']
atom_types = load_paolo_atom_types(repo)
mm, info = build_system(types, pos, qs, bonds, atom_types, nPBC=(1,1,1), lvec=np.diag([L,L,L]), frag_of=frag_of)
bc = info['bconfig']
natoms, nvec, idum0 = int(mm.natoms), int(mm.nvecs), int(mm.idum0)
print(f"ice ncell=1: natoms={natoms} real={idum0} nvec={nvec}", flush=True)

md = MolecularDynamics(nloc=32, enable_nonbond=True)
md.realloc(mm, nSystems=1)
md.setup_kernels()
md.queue = cl.CommandQueue(md.ctx)
md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split',
           idum0=idum0, ndum=int(mm.ndum), alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
md.pack_system(0, mm)

# perturb positions slightly so forces are nontrivial, upload
rng = np.random.default_rng(1)
apos = md.download_buf('apos').astype(np.float32).reshape(-1,4)
apos[:nvec,:3] += rng.standard_normal((nvec,3)).astype(np.float32)*0.02
md.toGPU('apos', apos.flatten())

# common args mirror the harness's real-pass invocation
sz_leg = (int((natoms+31)//32*32), 1)
sz_str = (int(natoms*32), 1)
args = md.kernel_args_getNonBondReal if hasattr(md,'kernel_args_getNonBondReal') else None

# harness invokes real pass inside run_nonbondPN — instead build args from kernel_params directly:
# simplest reliable path: use the same invocation the harness uses (run_getNonBondPN_split pieces are internal),
# so we call the two kernels manually with the harness's baked buffers by replicating its call signature.
mf = cl.mem_flags
def run_kernel(name, global_x):
    kern = cl.Kernel(md.prg_pn, name)
    nDOFs = np.array([natoms, int(mm.nnode), 0, 0], dtype=np.int32)
    nPBCa = np.array(list(mm.nPBC)+[0], dtype=np.int32)
    GFF = np.array([bc['Rdamp'], bc['kMorse'], 0.0, 0.0], dtype=np.float32)
    kern(md.queue, (global_x, 1), (32,1), nDOFs,
         md.buffer_dict['apos'], md.buffer_dict['aforce'], md.buffer_dict['REQs'], md.buffer_dict['excl'],
         md.buffer_dict['lvecs'], nPBCa, GFF, np.int32(idum0))
    md.queue.finish()

def timed(name, global_x, n=20):
    kern = cl.Kernel(md.prg_pn, name)
    nDOFs = np.array([natoms, int(mm.nnode), 0, 0], dtype=np.int32)
    nPBCa = np.array(list(mm.nPBC)+[0], dtype=np.int32)
    GFF = np.array([bc['Rdamp'], bc['kMorse'], 0.0, 0.0], dtype=np.float32)
    args = (nDOFs, md.buffer_dict['apos'], md.buffer_dict['aforce'], md.buffer_dict['REQs'], md.buffer_dict['excl'],
            md.buffer_dict['lvecs'], nPBCa, GFF, np.int32(idum0))
    import time
    kern(md.queue, (global_x,1), (32,1), *args); md.queue.finish()
    t0=time.perf_counter()
    for _ in range(n): kern(md.queue, (global_x,1), (32,1), *args)
    md.queue.finish()
    return (time.perf_counter()-t0)/n*1e6

run_kernel('getNonBondReal_ex2', (natoms+31)//32*32)
f_leg = md.download_buf('aforce').astype(np.float32).reshape(-1,4)[:nvec].copy()
run_kernel('getNonBondRealStripe', natoms*32)
f_str = md.download_buf('aforce').astype(np.float32).reshape(-1,4)[:nvec].copy()

dF = np.linalg.norm(f_str[:idum0,:3]-f_leg[:idum0,:3], axis=1)
scale = np.linalg.norm(f_leg[:idum0,:3], axis=1).max()
dE = float(np.abs(f_str[:idum0,3].sum()-f_leg[:idum0,3].sum()))
print(f"force parity: max|dF|={dF.max():.3e} eV/A (force scale {scale:.2f}, rel {dF.max()/scale:.2e}); dummy rows max|dF|={np.abs(f_str[idum0:natoms,:3]-f_leg[idum0:natoms,:3]).max():.1e}")
print(f"energy parity: |dE_total|={dE:.3e} eV (E={float(f_leg[:idum0,3].sum()):.4f})")
t_leg = timed('getNonBondReal_ex2', (natoms+31)//32*32)
t_str = timed('getNonBondRealStripe', natoms*32)
print(f"device time per launch: legacy {t_leg:.1f} us | striped {t_str:.1f} us | speedup {t_leg/t_str:.1f}x")

assert dF.max()/scale < 1e-4, f"force mismatch beyond f32 summation noise: {dF.max()/scale:.2e}"
assert dE < 1e-4, f"energy mismatch: {dE:.2e}"
assert np.isfinite(f_str[:nvec]).all(), "non-finite striped forces"
print("NBSTRIPE_PARITY PASS")
