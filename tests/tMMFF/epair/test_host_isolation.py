#!/usr/bin/env python3
"""Decisive isolation test: are host-packed buffers correct for the fused PN kernel?

1. Run the C++ multi-world host (PN fused) for a few steps, dump ALL host-packed buffers.
2. Re-pack the same buffers through the A7-style pyopencl standalone launch of the
   same composed kernel, at the INITIAL positions.
3. Compare: if standalone nonzero but host bonded-only => host C++ wiring broken.
   If standalone also zero => buffer content/layout broken.
"""
import sys, os
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.join(this_dir, "out_a9")
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))

MOL2 = os.path.join(this_dir, "out_a6", "water_dimer_close.mol2")

# ---------------- Phase 1: host run, dump buffers
from pyBall import MMFF_multi as mmff
mmff.setVerbosity(verbosity=0, idebug=0)
mmff.setPNLayout(True); mmff.setPNConfig(4, 1.5, 1.0); mmff.setPnGpuMode(1)
mmff.setExclusion2(1)
mmff.init(nSys_=1, xyz_name=MOL2, surf_name=None, bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0,0,0), gridStep=-1.0)
mmff.getBuffs()
mmff.setSubtractNonBond(0,0)
natoms = mmff.natoms; nnode = mmff.nnode; nvecs = mmff.nvecs
apos0   = mmff.gpu_atoms[0].copy()
reqs    = mmff.gpu_REQs[0].copy()
sr      = mmff.gpu_srParams[0].copy()
excl    = mmff.gpu_excl[0].copy()
print(f"ISO host: natoms={natoms} nnode={nnode} nvecs={nvecs}")
np.savez(os.path.join(out_dir, "host_bufs.npz"), apos=apos0, reqs=reqs, sr=sr, excl=excl, natoms=natoms, nnode=nnode, nvecs=nvecs)

# host forces at initial positions appear after warmup (positions still ~initial at step2)
for i in range(3):
    mmff.run(1, iParalel=2, Fconv=1e-12)
f_host = mmff.gpu_aforces[0].copy()
print(f"ISO host forces at ~initial: Esum={f_host[:,3].sum():.4f} Fmax={np.abs(f_host[:,:3]).max():.4f}")
print("ISO host F rows 0-9:")
for i in range(natoms):
    print(f"  host F[{i}] {f_host[i,0]:+.4f} {f_host[i,1]:+.4f} {f_host[i,2]:+.4f}  E={f_host[i,3]:+.4f}")

# ---------------- Phase 2: standalone pyopencl launch with the same buffers
import pyopencl as cl
REPO = os.path.abspath(os.path.join(this_dir, "../../.."))
def compose(pa, pb):
    a = open(pa, "rb").read(); b = open(pb, "rb").read()
    return a + (b"" if a.endswith(b"\n") else b"\n") + b
src = compose(os.path.join(REPO, "cpp/common_resources/cl/EpairSR.cl"),
              os.path.join(REPO, "cpp/common_resources/cl/relax_nonbond_pn.cl"))
platforms = cl.get_platforms()
dev = None
for p in platforms:
    for d in p.get_devices():
        if "nvidia" in (d.vendor + d.name).lower(): dev = d
if dev is None: raise RuntimeError("no nvidia device")
ctx = cl.Context([dev]); queue = cl.CommandQueue(ctx)
prg = cl.Program(ctx, src.decode()).build(options="-cl-std=CL2.0 -DSR_EVAL=getSR4_EF")
print("ISO standalone: composed program built")

# pack exactly like the harness: vector-stride apos, atom-stride reqs/sr/excl
apos_v = np.zeros((nvecs, 4), dtype=np.float32); apos_v[:] = apos0   # initial positions, vector rows
aforce = np.zeros((nvecs, 4), dtype=np.float32)
lvecs = np.zeros((1, 3, 4), dtype=np.float32)
mf = cl.mem_flags
b_apos   = cl.Buffer(ctx, mf.READ_WRITE | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(apos_v.reshape(1, nvecs, 4)))
b_aforce = cl.Buffer(ctx, mf.READ_WRITE | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(aforce.reshape(1, nvecs, 4)))
b_reqs   = cl.Buffer(ctx, mf.READ_ONLY  | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(reqs.reshape(1, natoms, 4)))
b_sr     = cl.Buffer(ctx, mf.READ_ONLY  | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(sr.reshape(1, natoms, 4)))
b_excl   = cl.Buffer(ctx, mf.READ_ONLY  | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(excl.reshape(1, natoms, 16)))
b_lvecs  = cl.Buffer(ctx, mf.READ_ONLY  | mf.COPY_HOST_PTR, hostbuf=np.ascontiguousarray(lvecs))
idum0 = 6
ISRcut2 = np.float32(1.0 / (1.5 * 1.5))
args = [
    np.array([natoms, nnode, 0, 0], dtype=np.int32),
    b_apos, b_aforce, b_reqs, b_excl, b_lvecs,
    np.array([0, 0, 0, 0], dtype=np.int32),
    np.array([1.0, 1.5, 0.0, 0.0], dtype=np.float32),   # GFFParams as host passes them
    np.int32(idum0), b_sr, ISRcut2, np.float32(1.0),
]
kn = cl.Kernel(prg, "getNonBondPN_ex2")
gx = ((natoms + 31) // 32) * 32
kn(queue, (gx, 1), (32, 1), *args)
queue.finish()
out = np.empty((1, nvecs, 4), dtype=np.float32)
cl.enqueue_copy(queue, out, b_aforce, is_blocking=True)
f = out[0]
print(f"ISO standalone forces at initial: Esum={f[:,3].sum():.4f} Fmax={np.abs(f[:,:3]).max():.4f}")
print("ISO standalone F rows 0-9:")
for i in range(natoms):
    print(f"  stan F[{i}] {f[i,0]:+.4f} {f[i,1]:+.4f} {f[i,2]:+.4f}  E={f[i,3]:+.4f}")
print("ISO_DONE")
