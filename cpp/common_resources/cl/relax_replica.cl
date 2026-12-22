// relax_replica.cl — mdReplica production kernel: one workgroup (32 lanes) per replica, whole replica state in
// workgroup-local memory, nsub complete MD steps inside the kernel, single writeback. See
// doc/Tasks/HbondEpair/replica_kernel_and_thermostat_design_2026-12-22 (T4) for design, measured design rules (T4.9)
// and acceptance tests (T4.8).
//
// COMPOSITION CONTRACT (REPLICA_LOCAL build):
//   1) preamble: #define REPLICA_LOCAL, DYN_AS=__local, BOND_IG=get_local_id(0), BOND_IS=0, NR/ND/NN/NV/NA, SR_EVAL, [SR_MIX_SR3]
//   2) relax_multi.cl   — bonded helpers, comp_drift/lo_pack/lo_unpack, evalMMFFf4 (local-memory build), langevin_noise3
//   3) EpairSR.cl       — SR_EVAL
//   4) relax_nonbond_pn.cl (REPLICA_LOCAL-guarded) — getRealRealD5_pn
//   5) this file
// Physics is NOT copied — evalMMFFf4/getRealRealD5_pn/SR_EVAL are the production functions. Kernel-specific logic is
// only the pair rotation, local-memory! caching, the in-kernel step loop and the convergence-metrics reduction.
//
// MOVER FIDELITY (T4.4): the move exactly reproduces updateAtomsMMFFf4, INCLUDING:
//   - MDpars layout is the C++ one (dt, Flimit, velocity-damping, cf) — NOT the harness layout (dt,damp,Flimit,brake);
//     there is NO per-atom FIRE brake in production (the harness has one — do not copy it)
//   - order: gather recoil -> store raw force -> dt==0 force-only return -> Flimit clamp (finite only) -> z-wall +
//     constraints (atoms only) -> pi projection of fe and ve -> cvf metrics -> BAOA exact-Langevin or damped move ->
//     pi renormalize -> lo_pack into pe.w
//   - no inter-system bonds (host guard exits if nMaxSysNeighs>0)
//   - noise key langevin_noise3(seed, step0+is, iS, v): identical sequence to the tiled path when step0=nloop
//
// CONVERGENCE METRICS: writes cvfsum in reduceClearCVF layout — [2*iS]=(sum_ff,sum_vv,sum_fv,ibad) accumulated over
// nsub steps and all rows, [2*iS+1]=(max obj_f2 over rows of the LAST step,0,0,0). evalVFs/FIRE/brakes work unchanged;
// the host skips task_reduceCVF in replica mode.
//
// LAUNCH: global=(32,nSystems), local=(32,1). Compile-time constants NR=idum0, ND=ndum, NN=nnode, NV=nvecs, NA=natoms.
// Local memory budget (T4.9 rule 3): bytes = 16*(3*NV + 8*NN + NR) + 8*ND + 32*(16+4) reduction — xylitol nnode=15: ~5.9 kB.

__attribute__((reqd_work_group_size(32,1,1)))
__kernel void mdReplica(
    const int4 nDOFs,                    // 1  (natoms,nnode,?,?)
    __global float4*  apos,              // 2  [nSystems*NV] positions (compensated low bits in .w)
    __global float4*  avel,              // 3  [nSystems*NV] velocities
    __global float4*  aforce,            // 4  [nSystems*NV] forces out (raw force-field force of last step, recoil-gathered, pre-clamp)
    __global float4*  cvfsum,            // 5  [nSystems*2]  convergence summary in reduceClearCVF layout (overwrite)
    __global const float4* REQs,         // 6  [nSystems*NA] per-replica nonbonded params — charges may differ per replica (T4.9 rule 4)
    __global const float4* srP,          // 7  [nSystems*NA] per-replica SR records (eAmp0,eAmp1,realWeight,0)
    __global const uint2*  exclM,        // 8  [NR] exclusion bitmasks, SHARED (identical connectivity): .x real partners, .y dummy partners
    __global int4*    neighs,            // 9  [nnode] SHARED bonded topology (system-0 copy — identical molecule is a hard restriction)
    __global int4*    neighCell,         // 10 [nnode] SHARED (unused with npbc=1 — no PBC in replica mode)
    __global float4*  apars,             // 11 [nnode] SHARED angular params
    __global float4*  bLs,               // 12 [nnode] SHARED bond lengths
    __global float4*  bKs,               // 13 [nnode] SHARED bond stiffnesses
    __global float4*  Ksp,               // 14 [nnode] SHARED sigma-pi stiffnesses
    __global float4*  Kpp,               // 15 [nnode] SHARED pi-pi stiffnesses
    __global cl_Mat3* lvecs,             // 16 [nSystems] lattice vectors (npbc=1 — only lvecs[iS] read, no image loop)
    __global float4*  shifts,            // 17 [>=1] pbc shift table, shifts[0]=0
    __global const int4* bk,             // 18 [NV] back-neighbor recoil indices, SHARED system-0 copy (zero-based — correct indices into local FN)
    __global const float4* constr,       // 19 [nSystems*NA] per-replica constraints (x,y,z,K)
    __global const float4* constrK,      // 20 [nSystems*NA] per-replica constraint stiffnesses
    __global cl_Mat3* bboxes,            // 21 [nSystems] per-replica z-wall bounding boxes
    __global const float4* MDparams,     // 22 [nSystems] per-replica (dt,Flimit,velocity-damping,cf) — C++ layout
    __global const float4* TDrives,      // 23 [nSystems] per-replica (c1,c2,bDrive,seed)
    const float Rdamp,                   // 24 nonbonded damping radius (production PN: 0)
    const float alpha,                   // 25 Morse alpha (kMorse)
    const float iSRcut2,                 // 26 1/SRcut^2
    const float sEp,                     // 27 sEpairs scale
    const int step0,                     // 28 noise step-counter base = nloop (same sequence as tiled path)
    const int nsub,                      // 29 MD steps inside this launch
    const int bConstr                    // 30 0 = skip constraint/z-wall code entirely (no replica uses them)
){
    __local float4 P[NV]; __local float4 V[NV]; __local float4 F[NV]; __local float4 FN[NN*8];
    __local float4 red[32];              // cross-lane reduction scratch for convergence metrics (end of launch)
    __local int    rdb[32];
    const int iL=get_local_id(0), iS=get_global_id(1), i0=iS*NV;
    const int i0a=iS*NA;
    for(int v=iL;v<NV;v+=32){ P[v]=apos[i0+v]; V[v]=avel[i0+v]; }
    const float4 md=MDparams[iS], TD=TDrives[iS];
    const float dt=md.x, Flimit=md.y, damp=md.z;
    const bool bR=iL<NR; const float4 Ri=REQs[i0a+(bR?iL:0)]; const float wi=srP[i0a+(bR?iL:0)].z*sEp; const uint2 ex=exclM[bR?iL:0];
    __local float4 LR[NR]; __local float2 LS[ND];
    if(bR) LR[iL]=REQs[i0a+iL]; if(iL<ND) LS[iL]=srP[i0a+NR+iL].xy;
    const float4 GP=(float4)(Rdamp,alpha,0.f,0.f);
    const bool bDrive = TD.z > 0.5f;
    const uint  seed  = as_uint(TD.w);

    // per-lane convergence accumulators — lane owns rows v=iL+32k exclusively in the mover loop, so no per-step cross-lane reduction is needed
    float acc_ff=0.f, acc_vv=0.f, acc_fv=0.f;   // sums over owned rows AND steps — commutative with production row-order sum
    float maxf2=0.f;                            // max obj_f2 over owned rows, overwritten per step (ends as last-step value)
    int   ibad=0;                               // 1-based index of first row with nonfinite metric contribution (reduceClearCVF semantics)

    for(int is=0; is<nsub; is++){
        for(int v=iL;v<NV;v+=32) F[v]=float4Zero;
        for(int v=iL;v<NN*8;v+=32) FN[v]=float4Zero;
        barrier(CLK_LOCAL_MEM_FENCE);

        // ---- nonbonded: rotation scheme — at fixed t every lane talks to a different partner, reaction forces need no atomics
        float3 fi=float3Zero; const float3 pi=P[bR?iL:0].xyz;
        for(int t=0;t<NR;t++){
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

        // ---- bonded terms: production evalMMFFf4, REPLICA_LOCAL build reads P/F/FN, lane=node, shared params (BOND_IS=0)
        evalMMFFf4(nDOFs,P,F,FN,neighs,neighCell,0,apars,bLs,bKs,Ksp,Kpp,lvecs+iS,lvecs+iS,shifts,1,0,true);
        barrier(CLK_LOCAL_MEM_FENCE);

        // ---- mover: exact updateAtomsMMFFf4 semantics (see header) — gather recoil -> raw force -> clamp -> walls/constraints -> pi projection -> metrics -> move
        float maxf2_step=0.f;
        for(int v=iL;v<NV;v+=32){
            float4 pe=P[v]; const bool bPi=v>=NA;
            float4 ve=V[v];
            float3 fe=F[v].xyz;
            {   // gather recoil — bk is the zero-based system-0 copy: correct indices into local FN
                const int4 g=bk[v];
                float3 frec=(float3)(0.f);
                if(g.x>=0)frec+=FN[g.x].xyz; if(g.y>=0)frec+=FN[g.y].xyz; if(g.z>=0)frec+=FN[g.z].xyz; if(g.w>=0)frec+=FN[g.w].xyz;
                fe+=frec;
            }
            F[v]=(float4)(fe,0.f);   // raw force-field force store (pre-clamp) — final writeback at kernel end = last step's raw force
            if( dt!=0.0f ){
                if(Flimit>0.f){ const float fr2=dot(fe,fe); if( isfinite(fr2) && (fr2>Flimit*Flimit) ){ fe*=(Flimit/sqrt(fr2)); } }   // finite-only clamp — NaN must propagate into metrics
                if( bConstr && !bPi ){
                    const cl_Mat3 B=bboxes[iS];
                    if(B.c.z>0.0f){ if(pe.z<B.a.z){ fe.z+=(B.a.z-pe.z)*B.c.z; }else if(pe.z>B.b.z){ fe.z+=(B.b.z-pe.z)*B.c.z; }; }
                    const float4 cons=constr[i0a+v];
                    if( cons.w>0.f ){
                        float4 cK=constrK[i0a+v]; cK=max(cK,(float4){0.f,0.f,0.f,0.f});
                        fe += (cons.xyz-pe.xyz)*cK.xyz;
                    }
                }
                float obj_f2;
                if(bPi){
                    fe += pe.xyz * -dot( pe.xyz, fe );   // pi tangent projection of force
                    ve.xyz += pe.xyz * -dot( pe.xyz, ve.xyz );   // pi tangent projection of velocity
                    obj_f2 = dot(fe,fe);
                }else{
                    obj_f2 = dot(fe,fe);
                }
                const float ff=dot(fe,fe), vv=dot(ve.xyz,ve.xyz), fv=dot(fe,ve.xyz);
                acc_ff+=ff; acc_vv+=vv; acc_fv+=fv;
                if(obj_f2>maxf2_step) maxf2_step=obj_f2;
                if( !(isfinite(ff)&&isfinite(vv)&&isfinite(fv)&&isfinite(obj_f2)) ){ if( (ibad==0)||(v+1<ibad) ) ibad=v+1; }

                float3 plo = bPi ? (float3)(0.0f) : lo_unpack(pe.w);   // compensated low bits persist in P[v].w across steps (exactly like production apos)
                if( bDrive ){
                    const float c1=TD.x, c2=TD.y;
                    const float3 xi = langevin_noise3( seed, step0+is, iS, v );
                    ve.xyz += fe*dt;                                                  // B: full kick (T1)
                    pe.xyz = comp_drift( pe.xyz, ve.xyz*(dt*0.5f), &plo );            // A: half-drift
                    ve.xyz  = ve.xyz*c1 + xi*c2;                                      // O: exact OU
                    if( bPi ){ ve.xyz -= pe.xyz*dot( pe.xyz, ve.xyz ); }              // planar projection after OU
                    pe.xyz = comp_drift( pe.xyz, ve.xyz*(dt*0.5f), &plo );            // A: half-drift
                }else{
                    ve.xyz *= damp;                                                   // velocity damping (FIRE cv) — NO per-atom brake (C++ semantics)
                    ve.xyz += fe*dt;
                    pe.xyz = comp_drift( pe.xyz, ve.xyz*dt, &plo );                   // full drift
                }
                if(bPi){ pe.xyz=normalize(pe.xyz); }
                pe.w = bPi ? 0.0f : lo_pack(plo);
                ve.w = 0.f;
                V[v]=ve; P[v]=pe;
            }
        }
        barrier(CLK_LOCAL_MEM_FENCE);   // F written for rows owned by this lane; positions must not race the next step's pair loop
        maxf2=maxf2_step;               // overwrite per step — ends as last-step max over owned rows
    }

    // ---- writeback + convergence reduction (reduceClearCVF layout)
    for(int v=iL;v<NV;v+=32){ apos[i0+v]=P[v]; avel[i0+v]=V[v]; aforce[i0+v]=F[v]; }
    red[iL]=(float4)(acc_ff,acc_vv,acc_fv,maxf2); rdb[iL]=ibad;
    barrier(CLK_LOCAL_MEM_FENCE);
    if(iL==0){
        float4 acc=red[0]; int bb=rdb[0];
        for(int l=1;l<32;l++){ const float4 q=red[l]; acc.x+=q.x; acc.y+=q.y; acc.z+=q.z; if(q.w>acc.w)acc.w=q.w; const int lb=rdb[l]; if((bb==0)||((lb!=0)&&(lb<bb)))bb=lb; }
        cvfsum[2*iS  ]=(float4)(acc.x,acc.y,acc.z,(float)bb);
        cvfsum[2*iS+1]=(float4)(acc.w,0.f,0.f,0.f);
    }
}
