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
  const int i0a=iS*NA, i0n=iS*NN;   // per-replica parameter strides (T4.9 rule 4: sharing gains only 3%, per-replica is simpler + allows different charges)
  for(int v=iL;v<NV;v+=32){ P[v]=apos[i0+v]; V[v]=avel[i0+v]; }
  const float4 md=MDparams[iS], TD=TDrives[iS]; const float dt=md.x;
  const bool bR=iL<NR; const float4 Ri=REQs[i0a+(bR?iL:0)]; const float wi=srP[i0a+(bR?iL:0)].z*sEp; const uint2 ex=exclM[bR?iL:0];
  __local float4 LR[NR]; __local float2 LS[ND];
  if(bR) LR[iL]=REQs[i0a+iL]; if(iL<ND) LS[iL]=srP[i0a+NR+iL].xy;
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
    evalMMFFf4(nDOFs,P,F,FN,neighs,neighCell,0,apars,bLs,bKs,Ksp,Kpp,lvecs+iS,lvecs+iS,shifts,1,0,true);   // bonded/topology params SHARED (system-0 copy — identical molecule is already a hard restriction; per-replica bonded params cost ~20% because 12MB of param traffic misses L2, measured 2026-12-22). REQs/srParams stay per-replica (cached in LR/LS once per launch — different charges allowed at zero runtime cost).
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
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=nSys)
    md.setup_kernels()
    md.queue = cl.CommandQueue(md.ctx)
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split',
               idum0=int(mm.idum0), ndum=int(mm.ndum), alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
    md.pack_system(0, mm)
    return md


def replicate_params(md, nSys):
    """DEPRECATED shim — canonical implementation moved to MolecularDynamics.replicate_system0 (N1 2026-12-22:
    now includes lvecs/ilvecs/pbc_shifts, missing buffers raise instead of skip)."""
    md.replicate_system0(seed=0, jitter=0.0, bState=False)


def replicate_state(md, nSys, nvec, seed=0):
    """DEPRECATED shim — see replicate_system0."""
    apos = md.download_buf('apos', dtype=np.float32).reshape(nSys, nvec, 4)
    rng = np.random.default_rng(seed)
    for iS in range(1, nSys):
        apos[iS] = apos[0]
        apos[iS, :, :3] += rng.standard_normal((nvec, 3)).astype(np.float32) * 0.05
    md.toGPU('apos', apos.reshape(-1))
    md.toGPU('avel', np.zeros((nSys, nvec, 4), dtype=np.float32).reshape(-1))
    for name in ('MDparams', 'TDrives'):
        arr = md.download_buf(name, dtype=np.float32).reshape(nSys, 4).copy()
        arr[1:] = arr[0]
        if name == 'TDrives': arr[1:, 3] = np.arange(1, nSys, dtype=np.float32)
        md.toGPU(name, arr.reshape(-1))


def compile_replica(md, mm, bc):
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
    mm, info = build_xylitol()
    bc = info['bconfig']
    nvec, natoms = int(mm.nvecs), int(mm.natoms)
    NR, ND = int(mm.idum0), int(mm.ndum)
    print(f"xylitol: natoms={natoms} real={NR} ndum={ND} nnode={mm.nnode} nvec={nvec}")
    NS = 4
    md = setup_harness(mm, bc, NS)
    replicate_params(md, NS)
    prg, dims = compile_replica(md, mm, bc)
    excl_buf, shifts_buf = make_aux_bufs(md, mm, NR, ND)

    # distinct distorted geometry per replica (sigma=0.05 A) — catches system-index errors (T4.8 test 1)
    rng = np.random.default_rng(1)
    apos0 = md.download_buf('apos').astype(np.float32).reshape(NS, nvec, 4).copy()
    for iS in range(NS):
        apos0[iS] = apos0[0]
        apos0[iS, :, :3] = md.download_buf('apos').astype(np.float32).reshape(NS, nvec, 4)[0, :, :3] + rng.standard_normal((nvec, 3)).astype(np.float32) * 0.05
    # note: row .w (compensated-position low bits) copied along; velocities zero
    vzero = np.zeros((NS, nvec, 4), dtype=np.float32)

    def upload_state():
        md.toGPU('apos', apos0.reshape(-1))
        md.toGPU('avel', vzero.reshape(-1))

    # ---- TEST 1: force parity on all replicas, all rows incl pi orbitals ----
    upload_state()
    md._run_PN(move=False)
    f_ref = md.download_buf('aforce').astype(np.float32).reshape(NS, nvec, 4).copy()
    upload_state()
    launch_replica(md, prg, excl_buf, shifts_buf, NS, 1, 0, 0, bc)
    f_rep = md.download_buf('aforce').astype(np.float32).reshape(NS, nvec, 4).copy()
    dF = np.linalg.norm(f_rep[:, :, :3] - f_ref[:, :, :3], axis=2)
    scale = np.linalg.norm(f_ref[:, :, :3], axis=2).max()
    dF_atoms = dF[:, :natoms].max(); dF_pi = dF[:, natoms:].max()
    print(f"TEST1 FORCE PARITY ({NS} non-identical replicas): max|dF|={dF.max():.3e} eV/A (scale {scale:.1f}) | atom rows {dF_atoms:.2e}, pi rows {dF_pi:.2e}")
    assert np.isfinite(f_rep).all(), "non-finite replica forces"
    ok1 = dF.max()/scale < 5e-4

    # ---- TEST 2: damped trajectory parity, 200 steps, 2 replicas ----
    dt, damp, flim, wbrake = 0.1, 0.98, 1000.0, 0.0
    md.toGPU('MDparams', np.tile(np.array([dt, damp, flim, wbrake], dtype=np.float32), NS))
    upload_state()
    md.run_MD_PN(200)
    p_ref = md.download_buf('apos').astype(np.float32).reshape(NS, nvec, 4).copy()
    upload_state()
    launch_replica(md, prg, excl_buf, shifts_buf, NS, 200, 0, 1, bc)
    p_rep = md.download_buf('apos').astype(np.float32).reshape(NS, nvec, 4).copy()
    dp = np.linalg.norm(p_rep[:, :, :3] - p_ref[:, :, :3], axis=2)
    print(f"TEST2 TRAJECTORY PARITY 200 damped steps: max|dp|={dp.max():.3e} A over {NS} replicas")
    ok2 = dp.max() < 1e-5   # tightened from 5e-2 (third review): real error is 1e-6 — a loose bound passes real bugs

    # ---- TEST 3: chunking invariance, thermostatted — same total steps must give same positions for nsub=1/10/100 ----
    md.set_langevin(300.0, 0.1)
    td = md.download_buf('TDrives').astype(np.float32).reshape(NS, 4).copy()   # set_langevin filled all systems with distinct seeds
    def thermal_run(launches):
        upload_state()
        md.toGPU('TDrives', td.reshape(-1))
        step0 = 0
        for nsub in launches:
            launch_replica(md, prg, excl_buf, shifts_buf, NS, nsub, step0, 1, bc)
            step0 += nsub
        return md.download_buf('apos').astype(np.float32).reshape(NS, nvec, 4).copy()
    dt_th = 0.05
    md.toGPU('MDparams', np.tile(np.array([dt_th, 1.0, 1000.0, 1.0], dtype=np.float32), NS))
    p_a = thermal_run([100])
    p_b = thermal_run([10]*10)
    p_c = thermal_run([1]*100)
    d_ab = np.abs(p_a[:, :, :3] - p_b[:, :, :3]).max()
    d_ac = np.abs(p_a[:, :, :3] - p_c[:, :, :3]).max()
    print(f"TEST3 CHUNKING INVARIANCE (thermostatted 100 steps): |dp| 1x100 vs 10x10 = {d_ab:.3e}, vs 100x1 = {d_ac:.3e}")
    ok3 = d_ab < 1e-5 and d_ac < 1e-5

    # ---- TEST 4: thermostatted trajectory parity vs harness, 20 steps (chaotic divergence limit) ----
    upload_state()
    md.toGPU('TDrives', td.reshape(-1))
    step0 = int(md._md_step)
    md.run_MD_PN(20)
    p_refT = md.download_buf('apos').astype(np.float32).reshape(NS, nvec, 4).copy()
    upload_state()
    md.toGPU('TDrives', td.reshape(-1))
    launch_replica(md, prg, excl_buf, shifts_buf, NS, 20, step0, 1, bc)
    p_repT = md.download_buf('apos').astype(np.float32).reshape(NS, nvec, 4).copy()
    dpT = np.linalg.norm(p_repT[:, :, :3] - p_refT[:, :, :3], axis=2)
    print(f"TEST4 THERMAL TRAJECTORY PARITY 20 steps: max|dp|={dpT.max():.3e} A (chaotic — loose bound)")
    ok4 = dpT.max() < 1e-5   # tightened from 2e-1 (third review) — real error 1e-6

    print(f"verdict: forces {'PASS' if ok1 else 'FAIL'} | damped {'PASS' if ok2 else 'FAIL'} | chunking {'PASS' if ok3 else 'FAIL'} | thermal {'PASS' if ok4 else 'FAIL'}")
    assert ok1, "force parity FAIL"
    assert ok2, "damped trajectory parity FAIL"
    assert ok3, "chunking invariance FAIL"
    assert ok4, "thermal trajectory parity FAIL"
    print("MDREPLICA_PARITY PASS")


def cmd_bench(nSys=1024, nsub=100):
    mm, info = build_xylitol()
    bc = info['bconfig']
    nvec = int(mm.nvecs)
    NR, ND = int(mm.idum0), int(mm.ndum)
    est_mb = nSys * nvec * 16 * 8 / 1e6
    print(f"bench: nSys={nSys} nsub={nsub} — state footprint ~{est_mb:.0f} MB")
    md = setup_harness(mm, bc, nSys)
    replicate_params(md, nSys)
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


def xylitol_torsions(apos0):
    """Heavy-atom torsion definitions for xylitol in HARNESS row order (third review 2026-12-22): the old version
    used xyz-order indices directly against harness rows, whose order differs (node/cap reordering) — most 'torsions'
    did not follow real bonds. Now: harness rows are matched to xyz atoms by initial position (bit-identical at load),
    the xyz-order bond list is remapped through that permutation, and every torsion link is asserted a real bond.
    Element labels may be Paolo type labels (C_R, H8, H_) — first character is the element.
    apos0: (NR, >=3) initial harness positions (before any dynamics)."""
    from epair_system import load_fragment
    from paolo_sr import load_paolo_atom_types
    atom_types = load_paolo_atom_types(repo)
    XY = os.path.join(this_dir, 'Paolos_Data', 'mol_xyzs_scale', 'xylitol_paolo.xyz')
    fr = load_fragment(XY, atom_types)
    xyzpos, xyzel = [], []
    for ln in open(XY).readlines()[2:]:
        ws = ln.split()
        if len(ws) >= 4:
            xyzel.append(ws[0][0])
            xyzpos.append([float(ws[1]), float(ws[2]), float(ws[3])])
    xyzpos = np.array(xyzpos)
    NR = apos0.shape[0]
    perm = np.zeros(NR, dtype=np.int32)   # harness row -> xyz index
    used = set()
    for i in range(NR):
        d = np.linalg.norm(xyzpos - apos0[i, :3].astype(np.float64), axis=1)
        j = int(np.argmin(d))
        assert d[j] < 1e-3, f"harness row {i} has no xyz position match (dmin={d[j]:.4f}) — extraction invalid"
        assert j not in used, f"xyz atom {j} matched twice — degenerate positions"
        used.add(j); perm[i] = j
    zxyz = np.array([1 if e == 'H' else 8 for e in xyzel], dtype=np.int32)
    inv = np.zeros(xyzpos.shape[0], dtype=np.int32)   # xyz index -> harness row
    for r, x in enumerate(perm): inv[x] = r
    bonds_xyz = np.asarray(fr['bonds'])
    bonds_h = np.array([[inv[a], inv[b]] for a, b in bonds_xyz], dtype=np.int32)
    z_h = zxyz[perm]   # element class per harness row
    from sampling_stats import heavy_torsions_from_bonds
    tors = heavy_torsions_from_bonds(bonds_h, z_h)
    bondset = set((min(int(a), int(b)), max(int(a), int(b))) for a, b in bonds_h)
    for i, j, k, l in tors:
        for a, b in ((i, j), (j, k), (k, l)):
            assert (min(a, b), max(a, b)) in bondset, f"torsion link {a}-{b} not a real bond — extraction broken"
    print(f"xylitol_torsions: {len(tors)} heavy torsions, position-matched harness<->xyz, all links asserted real bonds")
    return tors


def cmd_thermal(nSys=1024, nsub=10, nlaunch=200):
    """T5/N4: honest thermal sampling benchmark — thermostat ON at 300 K.
    Metric per next_steps_after_T4 N4 (2026-12-22): observables are cos/sin of ALL heavy-atom torsions;
    global mean/variance over all replicas and times (never per-replica means); NOT CONVERGED reported
    when correlation does not die within a third of the run; speed reported with AND without downloads."""
    import sampling_stats as ss
    mm, info = build_xylitol()
    bc = info['bconfig']
    nvec = int(mm.nvecs)
    NR = int(mm.idum0)
    ND = int(mm.ndum)
    md = setup_harness(mm, bc, nSys)
    replicate_params(md, nSys)
    prg, dims = compile_replica(md, mm, bc)
    excl_buf, shifts_buf = make_aux_bufs(md, mm, NR, ND)
    replicate_state(md, nSys, nvec)
    apos0 = md.download_buf('apos').astype(np.float32).reshape(nSys, nvec, 4)[0, :NR, :3].copy()   # before dynamics — bit-identical to load
    tors = xylitol_torsions(apos0)
    ntors = len(tors)
    est_series_mb = nlaunch * nSys * ntors * 2 * 4 / 1e6
    print(f"thermal bench: nSys={nSys} nsub={nsub} nlaunch={nlaunch} ({nsub*nlaunch} steps/replica) — {ntors} heavy torsions, series {est_series_mb:.0f} MB")
    dt = 0.05
    mm.dt = dt
    if hasattr(md, 'mmff_list') and md.mmff_list:
        for m in md.mmff_list: m.dt = dt
    md.toGPU('MDparams', np.tile(np.array([dt, 1.0, 1000.0, 1.0], dtype=np.float32), nSys))
    md.set_langevin(300.0, 0.1)

    for i in range(50):
        launch_replica(md, prg, excl_buf, shifts_buf, nSys, 10, i*10, 1, bc)

    # --- raw speed WITHOUT downloads (pure kernel throughput) ---
    step0 = 500
    t0 = time.perf_counter()
    for il in range(nlaunch):
        launch_replica(md, prg, excl_buf, shifts_buf, nSys, nsub, step0, 1, bc)
        step0 += nsub
    md.queue.finish()
    wall_nodl = time.perf_counter() - t0
    rsps_nodl = nSys * nsub * nlaunch / wall_nodl

    # --- measurement pass WITH downloads: collect torsion cos/sin per launch ---
    series = np.zeros((nlaunch, nSys, ntors, 2), dtype=np.float32)
    t0 = time.perf_counter()
    for il in range(nlaunch):
        launch_replica(md, prg, excl_buf, shifts_buf, nSys, nsub, step0, 1, bc)
        step0 += nsub
        apos = md.download_buf('apos').astype(np.float32).reshape(nSys, nvec, 4)
        series[il] = ss.torsion_cos_sin(apos[:, :NR, :3], tors)
    md.queue.finish()
    wall_dl = time.perf_counter() - t0
    rsps_dl = nSys * nsub * nlaunch / wall_dl
    total_steps = nsub * nlaunch

    # kinetic temperature — atom rows 3 DOF (pi rows have 2 tangent DOF — N3 battery lesson; atoms are the physical T)
    avel = md.download_buf('avel').astype(np.float32).reshape(nSys, nvec, 4)
    v2 = (avel[:, :NR, :3]**2).sum(-1)
    Tkin = float(v2.mean() / 3.0 / 8.617333262145e-5)

    # --- N4 autocorrelation per torsion: mean/variance over all replicas and times (never per-replica).
    # The honest worst case is the SLOWEST torsion channel — pooling all channels into one curve would dilute
    # slow backbone modes with fast-decorrelating ones and fake convergence (xylitol: 51 heavy torsions, very different timescales).
    nlag = nlaunch // 2
    ac_max = np.zeros(nlag)
    ac_mean = np.zeros(nlag)
    for it in range(ntors):
        ch = series[:, :, it, :]   # (nlaunch, nSys, 2) — per-channel means subtracted inside pooled_autocorr (third review: cos/sin must not share one mean)
        ac_it = ss.pooled_autocorr(ch, nlag)
        ac_max = np.maximum(ac_max, ac_it)
        ac_mean += ac_it / ntors
    tau, conv, detail = ss.estimate_tau(ac_max, nsub, total_steps)
    detail = "[slowest torsion] " + detail

    # --- first-half vs second-half torsion populations ---
    ang = np.arctan2(series[..., 1], series[..., 0])   # (nlaunch, nSys, ntors)
    half = nlaunch // 2
    maxpopdiff = 0.0
    for it in range(ntors):
        h1, _ = np.histogram(ang[:half, :, it].ravel(), bins=12, range=(-np.pi, np.pi), density=True)
        h2, _ = np.histogram(ang[half:, :, it].ravel(), bins=12, range=(-np.pi, np.pi), density=True)
        maxpopdiff = max(maxpopdiff, float(np.abs(h1 - h2).max() / (h1.max() + 1e-12)))

    print(f"THROUGHPUT: {rsps_nodl/1e6:.1f}M replica-steps/s without downloads, {rsps_dl/1e6:.1f}M with downloads")
    print(f"Tkinetic(real atoms) = {Tkin:.1f} K (target 300)")
    print(f"TORSION AUTOCORRELATION: {detail}")
    print(f"FIRST vs SECOND HALF torsion populations: max relative bin difference {maxpopdiff:.2f}")
    if conv:
        print(f"INDEPENDENT SAMPLES: total {nSys * total_steps / tau / 1e3:.1f}k (tau={tau:.0f} steps) — valid because runlen/ntau >= 10")
    print(f"THERMAL_N4 {'CONVERGED' if conv else 'NOT_CONVERGED'}")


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
    elif mode == 'thermal':
        nSys = int(sys.argv[2]) if len(sys.argv) > 2 else 1024
        nsub = int(sys.argv[3]) if len(sys.argv) > 3 else 10
        nl   = int(sys.argv[4]) if len(sys.argv) > 4 else 200
        cmd_thermal(nSys, nsub, nl)
    else:
        print(f"unknown mode {mode}"); sys.exit(1)
