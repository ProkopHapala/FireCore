#!/usr/bin/env python3
"""T4 experiment — mdReplica kernel (one workgroup = one whole replica, MD loop in local memory).

EXPERIMENTAL — not production. Validates the design doc (replica_kernel_and_thermostat_design_2026-12-22):
  composed source = preamble(#defines) + relax_multi.cl (REPLICA_LOCAL build, DYN_AS=__local) + EpairSR.cl
                  + getRealRealD5_pn (extracted from relax_nonbond_pn.cl) + mdReplica kernel.
Physics is reused from production sources — the ONLY hand-written kernel logic is the pair-rotation loop,
the local-memory caching and the in-kernel MD loop. The mover follows finishForcesPN (harness mover),
which is exactly what the harness reference path uses — so trajectory parity is meaningful.

Subcommands:
  parity   — force parity (dt=0, move=False) + damped-trajectory parity vs harness production path, nSys=1
  bench    — throughput at nSys replicas, nsub steps per launch; compares against harness-tiled reference timing
  dump     — just write the composed kernel source for inspection

Usage: python3 test_mdreplica_experiment.py [parity|bench|dump] [nSys] [nsub]
"""
import os, sys, time
import numpy as np
import pyopencl as cl

this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, this_dir)
repo = os.path.abspath(os.path.join(this_dir, "../../.."))

OUT = os.path.join(this_dir, 'out_mdreplica')
os.makedirs(OUT, exist_ok=True)

# --------------------------------------------------------------------------------------
# kernel composition
# --------------------------------------------------------------------------------------

MDREPLICA_KERNEL = r"""
// mdReplica — one workgroup (32 lanes) per replica; whole replica state in local memory; nsub MD steps per launch.
// Prototype adapted from doc/Tasks/HbondEpair/replica_kernel_and_thermostat_design_2026-12-22 Appendix A.
// Mover follows finishForcesPN (harness mover): gather recoil -> pi projection -> force clamp -> BAOA-or-damped update (no constraints/walls/metrics — valid for gas-phase xylitol experiment).
__attribute__((reqd_work_group_size(32,1,1)))
__kernel void mdReplica( const int4 nDOFs, __global float4* apos, __global float4* avel, __global float4* aforce,
  __global const float4* REQs, __global const float4* srP, __global const uint2* exclM,
  __global int4* neighs, __global int4* neighCell, __global float4* apars, __global float4* bLs, __global float4* bKs, __global float4* Ksp, __global float4* Kpp,
  __global cl_Mat3* lvecs, __global float4* shifts, __global const int4* bk, __global const float4* MDparams, __global const float4* TDrives,
  const float Rdamp, const float alpha, const float iSRcut2, const float sEp, const int step0, const int nsub, const int bMove ){
  __local float4 P[NV]; __local float4 V[NV]; __local float4 F[NV]; __local float4 FN[NN*8];
  const int iL=get_local_id(0), iS=get_global_id(1), i0=iS*NV;
  for(int v=iL;v<NV;v+=32){ P[v]=apos[i0+v]; V[v]=avel[i0+v]; }
  const float4 md=MDparams[iS], TD=TDrives[iS]; const float dt=md.x;
  const bool bR=iL<NR; const float4 Ri=REQs[bR?iL:0]; const float wi=srP[bR?iL:0].z*sEp; const uint2 ex=exclM[bR?iL:0];
  __local float4 LR[NR]; __local float2 LS[ND];
  if(bR) LR[iL]=REQs[iL]; if(iL<ND) LS[iL]=srP[NR+iL].xy;
  const float4 GP=(float4)(Rdamp,alpha,0.f,0.f);
  for(int is=0; is<nsub; is++){
    for(int v=iL;v<NV;v+=32) F[v]=float4Zero;
    for(int v=iL;v<NN*8;v+=32) FN[v]=float4Zero;
    barrier(CLK_LOCAL_MEM_FENCE);
    float3 fi=float3Zero; const float3 pi=P[bR?iL:0].xyz;
    for(int t=0;t<NR;t++){            // rotation: at fixed t every lane talks to a different partner, so reaction forces need no atomics
      if(bR){
        int j=iL+t; if(j>=NR) j-=NR;
        if( (t>0) && (2*t<=NR) && !((2*t==NR)&&(2*iL>=NR)) && !((ex.x>>j)&1u) ){
          float4 q=LR[j]; q.x+=Ri.x; q.yz*=Ri.yz; q.w*=Ri.w; const float3 f=getRealRealD5_pn(P[j].xyz-pi,q,GP).xyz; fi+=f; F[j].xyz-=f; }
        if( (j<ND) && !((ex.y>>j)&1u) ){ const float3 d=P[NR+j].xyz-pi;
          if(dot(d,d)*iSRcut2<1.f){ const float2 s=LS[j]; const float3 f=SR_EVAL(d,s.y*wi,s.x,iSRcut2).xyz; fi+=f; F[NR+j].xyz-=f; } }
      }
      barrier(CLK_LOCAL_MEM_FENCE);
    }
    if(bR) F[iL].xyz+=fi;
    barrier(CLK_LOCAL_MEM_FENCE);
    evalMMFFf4(nDOFs,P,F,FN,neighs,neighCell,0,apars,bLs,bKs,Ksp,Kpp,lvecs,lvecs,shifts,1,0,true);
    barrier(CLK_LOCAL_MEM_FENCE);
    for(int v=iL;v<NV;v+=32){
      float4 pe=P[v]; float3 p=pe.xyz; const bool bPi=v>=NA; float3 f=F[v].xyz; const int4 g=bk[v];
      if(g.x>=0)f+=FN[g.x].xyz; if(g.y>=0)f+=FN[g.y].xyz; if(g.z>=0)f+=FN[g.z].xyz; if(g.w>=0)f+=FN[g.w].xyz;
      if(bPi) f-=p*dot(p,f);
      F[v]=(float4)(f,0.f); if(!bMove) continue;
      const float f2=dot(f,f); if(md.z>0.f && f2>md.z*md.z) f*=md.z/sqrt(f2);
      float3 u=V[v].xyz; if(bPi) u-=p*dot(p,u); float3 lo=bPi?float3Zero:lo_unpack(pe.w); float3 pn;
      if(TD.z>0.5f){ u+=f*dt; pn=comp_drift(p,u*(dt*.5f),&lo); u=u*TD.x+langevin_noise3(as_uint(TD.w),step0+is,iS,v)*TD.y; if(bPi)u-=p*dot(p,u); pn=comp_drift(pn,u*(dt*.5f),&lo); }
      else { u=md.y*u+dt*f; if(dot(u,f)<0.f) u*=clamp(md.w,0.f,1.f); pn=comp_drift(p,u*dt,&lo); }
      if(bPi) pn=normalize(pn);
      V[v]=(float4)(u,0.f); P[v]=(float4)(pn,bPi?0.f:lo_pack(lo));
    }
    barrier(CLK_LOCAL_MEM_FENCE);
  }
  for(int v=iL;v<NV;v+=32){ apos[i0+v]=P[v]; avel[i0+v]=V[v]; aforce[i0+v]=F[v]; }
}
"""


def extract_function(src, fname):
    """Extract one inline function body by brace counting. Fails loudly if not found."""
    i = src.find(fname)
    if i < 0: raise RuntimeError(f"extract_function: {fname} not found")
    # back up to start of line containing the signature
    i = src.rfind('\n', 0, i) + 1
    j = src.find('{', i)
    depth = 0; k = j
    while True:
        c = src[k]
        if c == '{': depth += 1
        elif c == '}':
            depth -= 1
            if depth == 0: break
        k += 1
    return src[i:k+1] + '\n'


def compose_source(mm, bc, dims):
    """Compose the replica-build source from production files. dims=(NR,ND,NN,NV,NA)."""
    NR, ND, NN, NV, NA = dims
    cl_dir = os.path.join(repo, 'cpp', 'common_resources', 'cl')
    src_multi  = open(os.path.join(cl_dir, 'relax_multi.cl')).read()
    src_epair  = open(os.path.join(cl_dir, 'EpairSR.cl')).read()
    src_nb     = open(os.path.join(cl_dir, 'relax_nonbond_pn.cl')).read()
    sr_eval = 'getSR3_EF' if int(bc['sr_model']) == 3 else 'getSR4_EF'
    pre = f"""// --- mdReplica experiment preamble: REPLICA_LOCAL build of production relax_multi.cl ---
#define REPLICA_LOCAL 1
#define DYN_AS __local
#define BOND_IG get_local_id(0)
#define BOND_IS 0
#define NR {NR}
#define ND {ND}
#define NN {NN}
#define NV {NV}
#define NA {NA}
#define SR_EVAL {sr_eval}
#define SR_MIX_SR3 1
"""
    rr = extract_function(src_nb, 'getRealRealD5_pn')
    composed = pre + src_multi + "\n" + src_epair + "\n" + rr + "\n" + MDREPLICA_KERNEL
    return composed


def build_exclusion_masks(mm, NR, ND):
    """uint2 per real atom: bit j of .x set if real j excluded with i; bit j of .y if dummy NR+j excluded.
    Production exclusion rows are symmetrized (union of both directions) because the rotation loop
    evaluates each pair exactly once — the evaluating lane's mask must know the exclusion either way."""
    excl = np.asarray(mm.excl, dtype=np.int32)
    natoms = excl.shape[0]
    masks = np.zeros((NR, 2), dtype=np.uint32)
    nsym_added = 0
    pairs = set()
    for i in range(natoms):
        for j in excl[i]:
            if j < 0: break
            pairs.add((int(i), int(j)))
    # symmetrize
    for (i, j) in list(pairs):
        if (j, i) not in pairs:
            pairs.add((j, i)); nsym_added += 1
    for (i, j) in pairs:
        # exclusion matters only when one side is a real atom < NR (the evaluating lane)
        for a, b in ((i, j), (j, i)):
            if a < NR:
                if b < NR: masks[a, 0] |= np.uint32(1) << np.uint32(b)
                elif b < NR + ND: masks[a, 1] |= np.uint32(1) << np.uint32(b - NR)
    if nsym_added: print(f"exclusion masks: symmetrization added {nsym_added} reverse entries (production rows were asymmetric!)")
    return masks


# --------------------------------------------------------------------------------------
# system construction — xylitol Paolo-typed, gas phase (no PBC)
# --------------------------------------------------------------------------------------

def build_xylitol():
    from epair_system import load_fragment, build_system
    from paolo_sr import load_paolo_atom_types
    atom_types = load_paolo_atom_types(repo)
    XY = os.path.join(this_dir, 'Paolos_Data', 'mol_xyzs_scale', 'xylitol_paolo.xyz')
    fr = load_fragment(XY, atom_types)
    mm, info = build_system(fr['types'], fr['pos'], fr['qs'], fr['bonds'], atom_types, nPBC=(0, 0, 0), frag_of=[0]*len(fr['types']))
    return mm, info


def setup_harness(mm, bc, nSys):
    pass  # cl imported globally
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=nSys)
    md.setup_kernels()
    md.queue = cl.CommandQueue(md.ctx)
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split',
               idum0=int(mm.idum0), ndum=int(mm.ndum), alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
    md.pack_system(0, mm)
    return md


def replicate_state(md, nSys, nvec, seed=0):
    """Fill replica slots 1.. with jittered copies of system-0 positions; zero velocities."""
    apos = md.download_buf('apos').astype(np.float32).reshape(nSys, nvec, 4)
    rng = np.random.default_rng(seed)
    for iS in range(1, nSys):
        apos[iS] = apos[0]
        apos[iS, :, :3] += rng.standard_normal((nvec, 3)).astype(np.float32) * 0.05
    md.toGPU('apos', apos.reshape(-1))
    avel = np.zeros((nSys, nvec, 4), dtype=np.float32)
    md.toGPU('avel', avel.reshape(-1))
    # MDparams/TDrives are per-system — replicate system-0 entries
    for name in ('MDparams', 'TDrives'):
        arr = md.download_buf(name).astype(np.float32).reshape(nSys, 4).copy()
        arr[1:] = arr[0]
        arr[1:, 3] = np.arange(1, nSys, dtype=np.float32) if name == 'TDrives' else arr[0, 3]  # distinct seeds for noise
        md.toGPU(name, arr.reshape(-1))


def compile_replica(md, mm, bc):
    pass  # cl imported globally
    dims = (int(mm.idum0), int(mm.ndum), int(mm.nnode), int(mm.nvecs), int(mm.natoms))
    src = compose_source(mm, bc, dims)
    with open(os.path.join(OUT, 'mdreplica_composed.cl'), 'w') as f:
        f.write(src)
    t0 = time.perf_counter()
    prg = cl.Program(md.ctx, src).build(options="-cl-std=CL2.0")
    print(f"replica program compiled in {time.perf_counter()-t0:.1f}s (dims NR,ND,NN,NV,NA={dims})")
    return prg, dims


def launch_replica(md, prg, excl_buf, shifts_buf, nSys, nsub, step0, bMove, bc):
    kern = cl.Kernel(prg, 'mdReplica')
    natoms, nnode = int(md.natoms), int(md.nnode)
    nDOFs = np.array([natoms, nnode, 0, 0], dtype=np.int32)
    bd = md.buffer_dict
    kern(md.queue, (32, nSys), (32, 1), nDOFs,
         bd['apos'], bd['avel'], bd['aforce'],
         bd['REQs'], bd['srParams'], excl_buf,
         bd['neighs'], bd['neighCell'], bd['apars'], bd['bLs'], bd['bKs'], bd['Ksp'], bd['Kpp'],
         bd['lvecs'], shifts_buf, bd['bkNeighs'], bd['MDparams'], bd['TDrives'],
         np.float32(bc['Rdamp']), np.float32(bc['kMorse']), np.float32(1.0/(bc['SRcut']**2)), np.float32(bc['sEpairs']),
         np.int32(step0), np.int32(nsub), np.int32(bMove))
    md.queue.finish()


def make_aux_bufs(md, mm, NR, ND):
    pass  # cl imported globally
    mf = cl.mem_flags
    masks = build_exclusion_masks(mm, NR, ND)
    excl_buf = cl.Buffer(md.ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=masks)
    shifts_buf = cl.Buffer(md.ctx, mf.READ_ONLY | mf.COPY_HOST_PTR, hostbuf=np.zeros(4, dtype=np.float32))
    return excl_buf, shifts_buf


# --------------------------------------------------------------------------------------
# subcommands
# --------------------------------------------------------------------------------------

def cmd_dump():
    mm, info = build_xylitol()
    bc = info['bconfig']
    dims = (int(mm.idum0), int(mm.ndum), int(mm.nnode), int(mm.nvecs), int(mm.natoms))
    src = compose_source(mm, bc, dims)
    p = os.path.join(OUT, 'mdreplica_composed.cl')
    with open(p, 'w') as f: f.write(src)
    print(f"wrote {p} ({len(src)} bytes), dims NR,ND,NN,NV,NA={dims}")
    print(f"xylitol: natoms={mm.natoms} nnode={mm.nnode} nvecs={mm.nvecs} idum0={mm.idum0} ndum={mm.ndum}")


def cmd_parity():
    pass  # cl imported globally
    mm, info = build_xylitol()
    bc = info['bconfig']
    nvec, natoms = int(mm.nvecs), int(mm.natoms)
    NR, ND = int(mm.idum0), int(mm.ndum)
    print(f"xylitol: natoms={natoms} real={NR} ndum={ND} nnode={mm.nnode} nvec={nvec}")
    md = setup_harness(mm, bc, 1)
    prg, dims = compile_replica(md, mm, bc)
    excl_buf, shifts_buf = make_aux_bufs(md, mm, NR, ND)

    # perturb positions slightly (nontrivial forces), same state for both paths
    rng = np.random.default_rng(1)
    apos0 = md.download_buf('apos').astype(np.float32).reshape(1, nvec, 4).copy()
    apos0[0, :nvec, :3] += rng.standard_normal((nvec, 3)).astype(np.float32) * 0.02
    md.toGPU('apos', apos0.reshape(-1))

    # ---- 1. force parity: harness reference evaluation ----
    md._run_PN(move=False)
    f_ref = md.download_buf('aforce').astype(np.float32).reshape(1, nvec, 4)[0].copy()

    # replica kernel, same positions, nsub=1 bMove=0
    md.toGPU('apos', apos0.reshape(-1))
    launch_replica(md, prg, excl_buf, shifts_buf, 1, 1, 0, 0, bc)
    f_rep = md.download_buf('aforce').astype(np.float32).reshape(1, nvec, 4)[0].copy()

    dF = np.linalg.norm(f_rep[:, :3] - f_ref[:, :3], axis=1)
    scale = np.linalg.norm(f_ref[:, :3], axis=1).max()
    print(f"FORCE PARITY: max|dF|={dF.max():.3e} eV/A (force scale {scale:.2f}, rel {dF.max()/scale:.2e})")
    iworst = int(np.argmax(dF))
    print(f"  worst vec {iworst}: ref={f_ref[iworst,:3]} rep={f_rep[iworst,:3]}")
    assert np.isfinite(f_rep).all(), "non-finite replica forces"

    # ---- 2. damped trajectory parity: 200 steps ----
    dt, damp, flim, wbrake = 0.1, 0.98, 1000.0, 0.0
    md.toGPU('MDparams', np.array([dt, damp, flim, wbrake], dtype=np.float32), byte_offset=0)
    # reference: harness production path
    md.toGPU('apos', apos0.reshape(-1))
    md.toGPU('avel', np.zeros(nvec*4, dtype=np.float32))
    md.run_MD_PN(200)
    p_ref = md.download_buf('apos').astype(np.float32).reshape(1, nvec, 4)[0].copy()
    f_ref2 = md.download_buf('aforce').astype(np.float32).reshape(1, nvec, 4)[0].copy()
    # replica: same start, one launch nsub=200
    md.toGPU('apos', apos0.reshape(-1))
    md.toGPU('avel', np.zeros(nvec*4, dtype=np.float32))
    launch_replica(md, prg, excl_buf, shifts_buf, 1, 200, 0, 1, bc)
    p_rep = md.download_buf('apos').astype(np.float32).reshape(1, nvec, 4)[0].copy()
    f_rep2 = md.download_buf('aforce').astype(np.float32).reshape(1, nvec, 4)[0].copy()

    dp = np.linalg.norm(p_rep[:, :3] - p_ref[:, :3], axis=1)
    dF2 = np.linalg.norm(f_rep2[:, :3] - f_ref2[:, :3], axis=1)
    print(f"TRAJECTORY PARITY after 200 damped steps: max|dp|={dp.max():.3e} A, max|dF|={dF2.max():.3e} eV/A (positions converge to same minimum => contractive)")
    fmax_ref = np.linalg.norm(f_ref2[:, :3], axis=1).max()
    print(f"  reference maxF at end: {fmax_ref:.3e}")

    ok1 = dF.max()/scale < 5e-4   # f32 non-associative summation order; strict-ish
    ok2 = dp.max() < 5e-2         # contractive relaxation — loose but sensitive to real physics errors
    print(f"verdict: force parity {'PASS' if ok1 else 'FAIL'} | trajectory parity {'PASS' if ok2 else 'FAIL'}")
    assert ok1, "force parity FAIL"
    assert ok2, "trajectory parity FAIL"
    print("MDREPLICA_PARITY PASS")


def cmd_bench(nSys=1024, nsub=100):
    pass  # cl imported globally
    mm, info = build_xylitol()
    bc = info['bconfig']
    nvec = int(mm.nvecs)
    NR, ND = int(mm.idum0), int(mm.ndum)
    est_mb = nSys * nvec * 16 * 8 / 1e6
    print(f"bench: nSys={nSys} nsub={nsub} — state footprint ~{est_mb:.0f} MB")
    md = setup_harness(mm, bc, nSys)
    prg, dims = compile_replica(md, mm, bc)
    excl_buf, shifts_buf = make_aux_bufs(md, mm, NR, ND)
    replicate_state(md, nSys, nvec)
    dt, damp, flim, wbrake = 0.1, 0.98, 1000.0, 0.0
    arr = np.tile(np.array([dt, damp, flim, wbrake], dtype=np.float32), nSys)
    md.toGPU('MDparams', arr)

    # warmup + timed runs
    launch_replica(md, prg, excl_buf, shifts_buf, nSys, nsub, 0, 1, bc)
    nrep = 5
    t0 = time.perf_counter()
    for i in range(nrep):
        launch_replica(md, prg, excl_buf, shifts_buf, nSys, nsub, (i+1)*nsub, 1, bc)
    wall = (time.perf_counter() - t0) / nrep
    rs = nSys * nsub / wall
    print(f"mdReplica: {wall*1e3:.1f} ms/launch ({nsub} steps x {nSys} replicas) = {rs/1e6:.2f} M replica-steps/s")

    # reference: harness tiled path throughput (python-orchestrated — upper bound on overhead, but kernel-dominated at high nSys)
    nsteps = max(20, nsub//5)
    md.run_MD_PN(5)  # warmup
    t0 = time.perf_counter()
    md.run_MD_PN(nsteps)
    wall2 = time.perf_counter() - t0
    rs2 = nSys * nsteps / wall2
    print(f"harness tiled reference: {wall2/nsteps*1e6:.0f} us/batch-step = {rs2/1e6:.2f} M replica-steps/s (python-orchestrated, NOT the C++ loop)")
    print(f"speedup vs harness-orchestrated tiled: {rs/rs2:.2f}x")
    print("MDREPLICA_BENCH DONE")


if __name__ == '__main__':
    mode = sys.argv[1] if len(sys.argv) > 1 else 'parity'
    if mode == 'dump':
        cmd_dump()
    elif mode == 'parity':
        cmd_parity()
    elif mode == 'bench':
        nSys = int(sys.argv[2]) if len(sys.argv) > 2 else 1024
        nsub = int(sys.argv[3]) if len(sys.argv) > 3 else 100
        cmd_bench(nSys, nsub)
    else:
        print(f"unknown mode {mode}"); sys.exit(1)
