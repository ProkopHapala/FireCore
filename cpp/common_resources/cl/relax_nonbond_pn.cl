// relax_nonbond_pn.cl — corrected nonbonded ex2 traversal for the PN baseline and real-only pass.
// Legacy comparator provenance: cpp/common_resources/cl/relax_multi.cl::getNonBond_ex2 and getLJQH.
// D5 real-real law provenance: doc/Tasks/HbondEpair/task_master.md contract v4, section C2.

#ifndef REPLICA_LOCAL   // REPLICA_LOCAL composition: relax_multi.cl compiled before this file already provides cl_Mat3/float4Zero/float3Zero/COULOMB_CONST/EXCL_MAX
typedef struct __attribute__ ((packed)){
    float4 a;
    float4 b;
    float4 c;
} cl_Mat3;

#define EXCL_MAX 16
#ifndef PN_TILE_WIDTH
#define PN_TILE_WIDTH 32
#endif
#define COULOMB_CONST 14.3996448915f       // [ eV*Ang/e^2 ]
#define float4Zero  (float4){0.f,0.f,0.f,0.f}
#define float3Zero  (float3){0.f,0.f,0.f}
#endif // REPLICA_LOCAL (header typedef/macros)

// Legacy device pair law copied from relax_multi.cl::getLJQH; REQ.x is additive radius, REQ.yz are multiplicative epsilon-root and charge products. REQ.w is intentionally unused by this legacy kernel.
inline float4 getLJQH_legacy_pn( float3 dp, float4 REQ, float4 GFFParams ){
    const float R2damp = GFFParams.x*GFFParams.x;
    float   r2    = dot(dp,dp);
    float   ir2_  = 1.f/(  r2 +  R2damp);
    float   Ec    =  COULOMB_CONST*REQ.z*sqrt( ir2_ );
    float  ir2 = 1.f/r2;
    float  u2  = REQ.x*REQ.x*ir2;
    float  u6  = u2*u2*u2;
    float vdW  = u6*REQ.y;
    float E    =       (u6-2.f)*vdW     + Ec;
    float fr   = -12.f*(u6-1.f)*vdW*ir2 - Ec*ir2_;
    return  (float4){ dp*fr, E };
}

// D5 Morse plus damped-Coulomb pair law. REQ.x=Ri+Rj, REQ.y=sqrt(eps_i)*sqrt(eps_j), REQ.z=Qi*Qj; GFFParams.x=Rdamp, GFFParams.y=alpha.
// REQ.w = Hb_i*Hb_j (premixed product of per-type H-bond amplitudes) drives the H2 correction (Paolo's production iHbond=2,
// reference FitREQ.h: E_Hcorr = eps*H*fH2*fA with fH2=2 for Morse, active only when H<0 — donor x acceptor sign structure).
// Algebraically the correction is exactly an amplification of the attractive Morse branch by sH=(1-min(H,0)); dummies carry Hb=0 => sH=1 => no correction.
inline float4 getRealRealD5_pn( float3 dp, float4 REQ, float4 GFFParams ){
    const float r2     = dot(dp,dp);
    const float Rdamp2 = GFFParams.x*GFFParams.x;
    const float alpha  = GFFParams.y;
    const float sH     = 1.f - min(REQ.w, 0.f);   // attractive-branch amplification: 1+|H| for donor-acceptor pairs, exactly 1 otherwise
    float r, Ec, fr, EMorse;
    if(Rdamp2 == 0.f){                             // warp-uniform: production PN (Rdamp==0) uses 1 rsqrt, 0 sqrt, 0 div
        const float ir = rsqrt(r2);
        r              = r2*ir;
        const float u  = exp( -alpha*(r-REQ.x) );
        EMorse         = REQ.y*(u*u - 2.f*u*sH);
        Ec             = COULOMB_CONST*REQ.z*ir;
        fr             = (-2.f*alpha*REQ.y*u*(u - sH) - Ec*ir)*ir;
    }else{                                         // Rdamp>0: bitwise-identical to 65a1c078 baseline
        r              = sqrt(r2);
        const float u  = exp( -alpha*(r-REQ.x) );
        const float ir2d = 1.f/(r2+Rdamp2);
        EMorse         = REQ.y*(u*u - 2.f*u*sH);
        Ec             = COULOMB_CONST*REQ.z*sqrt(ir2d);
        fr             = -2.f*alpha*REQ.y*u*(u - sH)/r - Ec*ir2d;
    }
    return (float4){ dp*fr, EMorse+Ec };
}

#ifndef REPLICA_LOCAL   // tiled-traversal kernels are not part of the replica build — mdReplica has its own rotation pair loop
// Shared corrected tiled traversal. All lanes, including padded and inactive destination lanes, execute every tile iteration and both barriers.
// The launch contract is local x=32, y=1; global x is rounded up to 32 and global y is the system count. jlimit is uniform within each workgroup.
// Exclusion rows are sorted by atom id. Entries outside the source range cannot be candidates in a range-limited pass and are skipped before comparison.
#ifdef PN_NO_PBC
#define PN_EX2_PBC_INIT
#else
#define PN_EX2_PBC_INIT \
    const bool bPBC = (nPBC.x+nPBC.y+nPBC.z)>0; \
    const cl_Mat3 lvec = lvecs[iS]; \
    const float3 shift0  = lvec.a.xyz*-nPBC.x + lvec.b.xyz*-nPBC.y + lvec.c.xyz*-nPBC.z; \
    const float3 shift_a = lvec.b.xyz + lvec.a.xyz*(nPBC.x*-2.f-1.f); \
    const float3 shift_b = lvec.c.xyz + lvec.b.xyz*(nPBC.y*-2.f-1.f); \
    const int nxim = nPBC.x*2+1; \
    const int nyim = nPBC.y*2+1; \
    const int nzim = nPBC.z*2+1; \
    const int ipbc0 = nPBC.x + nxim*(nPBC.y + nyim*nPBC.z)
#endif

#define PN_EX2_PROLOGUE \
    const int iG = get_global_id  (0); \
    const int iS = get_global_id  (1); \
    const int iL = get_local_id   (0); \
    const int nL = get_local_size (0); \
    const int natoms = nDOFs.x; \
    const int nnode  = nDOFs.y; \
    const int nvec   = natoms+nnode; \
    const int i0a = iS*natoms; \
    const int i0v = iS*nvec; \
    const int iaa = iG+i0a; \
    const int iav = iG+i0v; \
    const bool bActiveDest = iG<natoms; \
    float4 REQKi = float4Zero; \
    float3 posi  = float3Zero; \
    int iex     = 0; \
    int iex_end = 0; \
    int jex     = -1; \
    if(bActiveDest){ \
        REQKi   = REQs[iaa]; \
        posi    = apos[iav].xyz; \
        iex     = iaa*EXCL_MAX; \
        iex_end = iex+EXCL_MAX-1; \
        jex     = excl[iex]; \
    } \
    PN_EX2_PBC_INIT; \
    float4 fe = float4Zero

#ifdef PN_NO_PBC
#define PN_EX2_EVAL_PAIR(PAIR_EVAL, energyScale) \
                if((jex!=ja) && (ja!=iG)){ \
                    float4 fij = PAIR_EVAL( dp, REQK, GFFParams ); \
                    fij.w *= energyScale; \
                    fe += fij; \
                }
#else
#define PN_EX2_EVAL_PAIR(PAIR_EVAL, energyScale) \
                if(bPBC){ \
                    int ipbc=0; \
                    dp += shift0; \
                    for(int iz=0; iz<nzim; iz++){ \
                        for(int iy=0; iy<nyim; iy++){ \
                            for(int ix=0; ix<nxim; ix++){ \
                                const uint jac = (((uint)(ipbc+1))<<24)|(uint)ja; \
                                while((jex!=-1) && ((jex&0xFFFFFF)==ja) && (((uint)jex)<jac)){ \
                                    if(iex<iex_end){ iex++; jex=excl[iex]; }else{ jex=-1; break; } \
                                } \
                                if((((uint)jex)!=jac) && !((ja==iG) && (ipbc==ipbc0))){ \
                                    float4 fij = PAIR_EVAL( dp, REQK, GFFParams ); \
                                    fij.w *= energyScale; \
                                    fe += fij; \
                                } \
                                ipbc++; \
                                dp += lvec.a.xyz; \
                            } \
                            dp += shift_a; \
                        } \
                        dp += shift_b; \
                    } \
                }else{ \
                    if((jex!=ja) && (ja!=iG)){ \
                        float4 fij = PAIR_EVAL( dp, REQK, GFFParams ); \
                        fij.w *= energyScale; \
                        fe += fij; \
                    } \
                }
#endif

#define PN_EX2_TILE_TRAVERSE(jlimit, bEvaluate, PAIR_EVAL, energyScale) \
    for(int j0=0; j0<(jlimit); j0+=nL){ \
        const int i=j0+iL; \
        if(i<(jlimit)){ \
            LATOMS[iL] = apos[i+i0v]; \
            LCLJS [iL] = REQs[i+i0a]; \
        } \
        barrier(CLK_LOCAL_MEM_FENCE); \
        for(int jl=0; jl<nL; jl++){ \
            const int ja=j0+jl; \
            if((bEvaluate) && (ja<(jlimit))){ \
                const float4 aj = LATOMS[jl]; \
                float4 REQK     = LCLJS [jl]; \
                float3 dp       = aj.xyz-posi; \
                REQK.x  += REQKi.x; \
                REQK.yz *= REQKi.yz; \
                REQK.w  *= REQKi.w; \
                while(jex!=-1){ \
                    const int jax = jex&0xFFFFFF; \
                    if((jax<ja) || (jax>=(jlimit))){ \
                        if(iex<iex_end){ iex++; jex=excl[iex]; }else{ jex=-1; break; } \
                    }else{ break; } \
                } \
                PN_EX2_EVAL_PAIR(PAIR_EVAL, energyScale) \
            } \
        } \
        barrier(CLK_LOCAL_MEM_FENCE); \
    }

// Corrected legacy comparator: same ABI, pair law and unhalved directed-energy convention as relax_multi.cl::getNonBond_ex2, with guarded i-side access and complete tile barriers.
__kernel void getNonBondSafe_ex2(
    const int4        nDOFs,        // 1 // (natoms,nnode) dimensions of the system
    __global float4*  apos,         // 2 // positions of atoms and pi-orbitals, vector stride nvec
    __global float4*  aforce,       // 3 // output force xyz and directed energy w, vector stride nvec
    __global float4*  REQs,         // 4 // non-bonded parameters, atom stride natoms
    __global int*     excl,         // 5 // packed sorted exclusion rows, 16 atom stride
    __global cl_Mat3* lvecs,        // 6 // lattice vectors for each system
    const int4        nPBC,         // 7 // number of PBC images in each direction
    const float4      GFFParams     // 8 // x is Coulomb damping radius in the legacy comparator
){
    __local float4 LATOMS[PN_TILE_WIDTH];
    __local float4 LCLJS [PN_TILE_WIDTH];
    PN_EX2_PROLOGUE;
    PN_EX2_TILE_TRAVERSE(natoms, bActiveDest, getLJQH_legacy_pn, 1.0f);
    if(bActiveDest){ aforce[iav] = fe; }
}

// PN real-only initialization pass: real destinations gather real sources using D5 and half-share directed pair energy; all dummy destinations are overwritten with exact zero.
__kernel void getNonBondReal_ex2(
    const int4        nDOFs,        // 1 // (natoms,nnode) dimensions of the system
    __global float4*  apos,         // 2 // positions of atoms and pi-orbitals, vector stride nvec
    __global float4*  aforce,       // 3 // output force xyz and half-share pair energy w, vector stride nvec
    __global float4*  REQs,         // 4 // non-bonded parameters, atom stride natoms
    __global int*     excl,         // 5 // packed sorted exclusion rows, 16 atom stride
    __global cl_Mat3* lvecs,        // 6 // lattice vectors for each system
    const int4        nPBC,         // 7 // number of PBC images in each direction
    const float4      GFFParams,    // 8 // x=Rdamp, y=alpha, z=w=0 for PN D5
    const int         idum0         // 9 // first dummy atom index; real range is [0,idum0)
){
    __local float4 LATOMS[PN_TILE_WIDTH];
    __local float4 LCLJS [PN_TILE_WIDTH];
    PN_EX2_PROLOGUE;
    // Workgroup-uniform skip: pure-dummy workgroups (when launched over natoms) skip all tile loads & barriers.
    if((get_group_id(0)*nL) >= idum0){
        if(bActiveDest){ aforce[iav] = float4Zero; }
        return;
    }
    PN_EX2_TILE_TRAVERSE(idum0, (bActiveDest && (iG<idum0)), getRealRealD5_pn, 0.5f);
    if(bActiveDest){
        if(iG<idum0){ aforce[iav] = fe; }
        else        { aforce[iav] = float4Zero; }
    }
}

// ==================================================================================================================================
// getNonBondRealStripe — striped-workgroup rewrite of getNonBondReal_ex2 (2026-12-22, performance analysis validated prototype)
// ==================================================================================================================================
// RATIONALE — why the legacy layout is slow and why this one is not:
//   Legacy getNonBondReal_ex2 maps one WORKGROUP per 32 destination atoms (lane = destination) and tiles all sources through
//   local memory. For ice64 (192 real atoms, PBC 27 images) that is only 192/32 = 6 busy workgroups on a GPU with 82 SMs —
//   each lane then serially evaluates ~192 sources x 27 images ~ 5200 pairs. Measured: 85% of the whole MD step, 778 us for ice64.
//   This kernel flips the mapping: ONE WORKGROUP PER DESTINATION ATOM, the 32 lanes stripe over the SOURCE atoms
//   (lane l owns sources ja = l, l+32, l+64, ...). Effects:
//     1. Parallelism: 192 workgroups instead of 6 — the GPU is actually filled. Prototype measured 778 -> 25 us (32x) on ice64,
//        and 3-13x in multi-system batches; identical speedup is expected here because pair count per lane drops 32x.
//     2. Coalescing is preserved by construction: at iteration t the lanes read atoms 32t..32t+31 — 32 consecutive float4s.
//     3. NO local-memory tiling and NO per-tile barriers at all — each source is used by exactly one lane per workgroup, so the
//        tile machinery of the legacy kernel is pure overhead here. One single barrier before the final cross-lane reduction.
//     4. Cost: sources are re-read once per destination workgroup instead of being shared within a 32-destination tile —
//        memory traffic grows ~32x in principle, but at scientific system sizes (hundreds of atoms = a few kB) everything
//        sits in L2 and the kernel was measured memory-LATENCY/occupancy-bound, not bandwidth-bound. For very large systems
//        (>>10k atoms) the legacy tiled layout may win again — hence BOTH kernels are kept, selectable at runtime.
//   PHYSICS IS IDENTICAL BY CONSTRUCTION: same pair evaluator (getRealRealD5_pn), same mixing rule, same exclusion semantics,
//   same image enumeration arithmetic, same per-pair energy halving, same output contract (real rows overwritten with fe,
//   dummy rows written zero). The only difference is the ORDER of summation across lanes — f32 addition is non-associative,
//   so results agree with legacy within rounding (~1e-6 relative), NOT bit-exactly.
//   EXCLUSIONS: the production exclusion rows are sorted by atom id and encode the image as ((ipbc+1)<<24)|atom. Within one
//   lane the source atoms increase monotonically, so each lane can walk its own private cursor over the same sorted row with
//   exactly the legacy comparison logic — no bitmask approximation, no atom-count limit, no lost image exclusions.
//   Since pair (i,ja) is evaluated by exactly one lane (ja%32), exclusions belonging to other lanes are stepped over cheaply.
//   LIMITS: none beyond the legacy ones (EXCL_MAX row length). Launch contract: global.x = natoms*32 (exact), local (32,1),
//   y = nSystems. Legacy getNonBondReal_ex2 remains in this file unchanged — select via MMFFmulti_lib.setNbStripeMode().
// ==================================================================================================================================
__kernel void getNonBondRealStripe(
    const int4        nDOFs,        // 1 // (natoms,nnode) dimensions of the system
    __global float4*  apos,         // 2 // positions of atoms and pi-orbitals, vector stride nvec
    __global float4*  aforce,       // 3 // output force xyz and half-share pair energy w, vector stride nvec
    __global float4*  REQs,         // 4 // non-bonded parameters, atom stride natoms
    __global int*     excl,         // 5 // packed sorted exclusion rows, 16 atom stride
    __global cl_Mat3* lvecs,        // 6 // lattice vectors for each system
    const int4        nPBC,         // 7 // number of PBC images in each direction
    const float4      GFFParams,    // 8 // x=Rdamp, y=alpha, z=w=0 for PN D5
    const int         idum0         // 9 // first dummy atom index; real range is [0,idum0)
){
    const int iG = get_group_id  (0);   // destination atom — one workgroup each
    const int iS = get_global_id (1);
    const int iL = get_local_id  (0);
    const int natoms = nDOFs.x;
    const int nnode  = nDOFs.y;
    const int nvec   = natoms+nnode;
    const int i0a = iS*natoms;
    const int i0v = iS*nvec;
    const int iaa = iG+i0a;
    const int iav = iG+i0v;
    __local float4 red[PN_TILE_WIDTH];
    if( iG>=idum0 ){                      // dummy destination rows keep the legacy write-zero contract (additive addEpairPN_ex2 depends on it)
        if( (iL==0) && (iG<natoms) ) aforce[iav] = float4Zero;
        return;
    }
#ifndef PN_NO_PBC
    const bool bPBC = (nPBC.x+nPBC.y+nPBC.z)>0;
    const cl_Mat3 lvec = lvecs[iS];
    const float3 shift0  = lvec.a.xyz*-nPBC.x + lvec.b.xyz*-nPBC.y + lvec.c.xyz*-nPBC.z;
    const float3 shift_a = lvec.b.xyz + lvec.a.xyz*(nPBC.x*-2.f-1.f);
    const float3 shift_b = lvec.c.xyz + lvec.b.xyz*(nPBC.y*-2.f-1.f);
    const int nxim = nPBC.x*2+1;
    const int nyim = nPBC.y*2+1;
    const int nzim = nPBC.z*2+1;
    const int ipbc0 = nPBC.x + nxim*(nPBC.y + nyim*nPBC.z);
#else
    const bool bPBC = false;
#endif
    const float4 REQKi = REQs[iaa];
    const float3 posi  = apos[iav].xyz;
    int   iex     = iaa*EXCL_MAX;
    int   iex_end = iex+EXCL_MAX-1;
    int   jex     = excl[iex];
    float4 fe     = float4Zero;
    for( int ja=iL; ja<idum0; ja+=PN_TILE_WIDTH ){
        const float4 aj = apos[ja+i0v];
        float4 REQK     = REQs[ja+i0a];
        float3 dp0      = aj.xyz - posi;
        REQK.x  += REQKi.x;
        REQK.yz *= REQKi.yz;
        REQK.w  *= REQKi.w;
        // per-lane exclusion cursor: advance past entries that can never match again for this lane (atom behind the stripe position, or out of real range)
        while(jex!=-1){
            const int jax = jex&0xFFFFFF;
            if( (jax<ja) || (jax>=idum0) ){
                if(iex<iex_end){ iex++; jex=excl[iex]; }else{ jex=-1; break; }
            }else{ break; }
        }
#ifndef PN_NO_PBC
        if(bPBC){
            int ipbc=0;
            float3 dp = dp0 + shift0;
            for(int iz=0; iz<nzim; iz++){
                for(int iy=0; iy<nyim; iy++){
                    for(int ix=0; ix<nxim; ix++){
                        const uint jac = (((uint)(ipbc+1))<<24)|(uint)ja;
                        while( (jex!=-1) && ((jex&0xFFFFFF)==ja) && (((uint)jex)<jac) ){
                            if(iex<iex_end){ iex++; jex=excl[iex]; }else{ jex=-1; break; }
                        }
                        if( (((uint)jex)!=jac) && !((ja==iG) && (ipbc==ipbc0)) ){
                            float4 fij = getRealRealD5_pn( dp, REQK, GFFParams );
                            fij.w *= 0.5f;
                            fe += fij;
                        }
                        ipbc++;
                        dp += lvec.a.xyz;
                    }
                    dp += shift_a;
                }
                dp += shift_b;
            }
        }else
#endif
        {
            if( (jex!=ja) && (ja!=iG) ){
                float4 fij = getRealRealD5_pn( dp0, REQK, GFFParams );
                fij.w *= 0.5f;
                fe += fij;
            }
        }
    }
    red[iL] = fe;
    barrier(CLK_LOCAL_MEM_FENCE);
    if( iL==0 ){
        for(int k=1; k<PN_TILE_WIDTH; k++) fe += red[k];
        aforce[iav] = fe;
    }
}

#ifdef SR_EVAL
// Fused PN pair evaluation for one displacement image. Dummy-dummy pairs are an exact skip before any parameter work.
// Real-real pairs mix REQ only inside the D5 branch. Mixed pairs reject q>=1 before fetching the source SR record, then mix unmixed role records once with sEpairs.
inline float4 evalPNPairImage_pn(
    float3 dp,
    float4 REQj,
    float4 REQKi,
    float4 srDest,
    bool bDestDummy,
    bool bSrcDummy,
    __global const float4* srParams,
    int jaa,
    float4 GFFParams,
    float iSRcut2,
    float sEpairs
){
    if(bDestDummy && bSrcDummy){ return float4Zero; }
    if(!bDestDummy && !bSrcDummy){
        float4 REQK = REQj;
        REQK.x  += REQKi.x;
        REQK.yz *= REQKi.yz;
        REQK.w  *= REQKi.w;
        float4 fij = getRealRealD5_pn( dp, REQK, GFFParams );
        fij.w *= 0.5f;
        return fij;
    }
    const float q = dot(dp,dp)*iSRcut2;
    if(q>=1.0f){ return float4Zero; }
    const float4 srSrc = srParams[jaa];
    float A, B;
#ifdef SR_MIX_SR3
    if(bDestDummy){
        A = sEpairs*srDest.y*srSrc.z;  // SR3: H  = w_epair(dummy dest)*w_real(source)
        B = srDest.x;                  // SR3: R0 = x_epair only, no mixing, no scaling
    }else{
        A = sEpairs*srSrc.y*srDest.z;  // SR3: H  = w_epair(dummy source)*w_real(dest)
        B = srSrc.x;                   // SR3: R0 = x_epair only
    }
#else
    if(bDestDummy){
        A = sEpairs*srDest.x*srSrc.z;  // dummy destination amplitudes, real source weight
        B = sEpairs*srDest.y*srSrc.z;
    }else{
        A = sEpairs*srSrc.x*srDest.z;  // dummy source amplitudes, real destination weight
        B = sEpairs*srSrc.y*srDest.z;
    }
#endif
    float4 fij = SR_EVAL( dp, A, B, iSRcut2 );
    fij.w *= 0.5f;
    return fij;
}

// Fused PN nonbonded pass: one destination owner per atom, dense all-source tiles, exact class partition, no atomics.
// Compile-time evaluator binding is required through -DSR_EVAL=getSR4_EF; there is no runtime model branch.
__kernel void getNonBondPN_ex2(
    const int4              nDOFs,        // 1  // (natoms,nnode) dimensions of the system
    __global float4*        apos,         // 2  // positions of atoms and pi-orbitals, vector stride nvec
    __global float4*        aforce,       // 3  // output force xyz and half-share pair energy w, vector stride nvec
    __global float4*        REQs,         // 4  // real-real D5 parameters, atom stride natoms
    __global int*           excl,         // 5  // packed sorted exclusion rows, 16 atom stride
    __global cl_Mat3*       lvecs,        // 6  // lattice vectors for each system
    const int4              nPBC,         // 7  // number of PBC images in each direction
    const float4            GFFParams,    // 8  // x=Rdamp, y=alpha, z=w=0 for PN D5
    const int               idum0,        // 9  // first dummy atom index
    __global const float4*  srParams,     // 10 // unmixed per-atom SR records (eAmp0,eAmp1,realWeight,0), atom stride natoms
    const float             iSRcut2,      // 11 // squared inverse SR cutoff
    const float             sEpairs       // 12 // global SR scale
){
    __local float4 LATOMS[PN_TILE_WIDTH];
    __local float4 LCLJS [PN_TILE_WIDTH];
    PN_EX2_PROLOGUE;
    float4 srDest = float4Zero;
    bool bDestDummy = false;
    if(bActiveDest){
        srDest     = srParams[iaa];
        bDestDummy = iG>=idum0;
    }
    for(int j0=0; j0<natoms; j0+=nL){
        const int i=j0+iL;
        if(i<natoms){
            LATOMS[iL] = apos[i+i0v];
            LCLJS [iL] = REQs[i+i0a];
        }
        barrier(CLK_LOCAL_MEM_FENCE);
        for(int jl=0; jl<nL; jl++){
            const int ja=j0+jl;
            if(bActiveDest && (ja<natoms)){
                const float4 aj  = LATOMS[jl];
                const float4 REQj = LCLJS[jl];
                const bool bSrcDummy = ja>=idum0;
                float3 dp = aj.xyz-posi;
                while(jex!=-1){
                    const int jax = jex&0xFFFFFF;
                    if((jax<ja) || (jax>=natoms)){
                        if(iex<iex_end){ iex++; jex=excl[iex]; }else{ jex=-1; break; }
                    }else{ break; }
                }
                const int jaa = ja+i0a;
#ifdef PN_NO_PBC
                if((jex!=ja) && (ja!=iG)){
                    fe += evalPNPairImage_pn( dp, REQj, REQKi, srDest, bDestDummy, bSrcDummy, srParams, jaa, GFFParams, iSRcut2, sEpairs );
                }
#else
                if(bPBC){
                    int ipbc=0;
                    dp += shift0;
                    for(int iz=0; iz<nzim; iz++){
                        for(int iy=0; iy<nyim; iy++){
                            for(int ix=0; ix<nxim; ix++){
                                const uint jac = (((uint)(ipbc+1))<<24)|(uint)ja;
                                while((jex!=-1) && ((jex&0xFFFFFF)==ja) && (((uint)jex)<jac)){
                                    if(iex<iex_end){ iex++; jex=excl[iex]; }else{ jex=-1; break; }
                                }
                                if((((uint)jex)!=jac) && !((ja==iG) && (ipbc==ipbc0))){
                                    fe += evalPNPairImage_pn( dp, REQj, REQKi, srDest, bDestDummy, bSrcDummy, srParams, jaa, GFFParams, iSRcut2, sEpairs );
                                }
                                ipbc++;
                                dp += lvec.a.xyz;
                            }
                            dp += shift_a;
                        }
                        dp += shift_b;
                    }
                }else{
                    if((jex!=ja) && (ja!=iG)){
                        fe += evalPNPairImage_pn( dp, REQj, REQKi, srDest, bDestDummy, bSrcDummy, srParams, jaa, GFFParams, iSRcut2, sEpairs );
                    }
                }
#endif
            }
        }
        barrier(CLK_LOCAL_MEM_FENCE);
    }
    if(bActiveDest){ aforce[iav] = fe; }
}
#endif
#endif // REPLICA_LOCAL (traversal kernels)
