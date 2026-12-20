// relax_epair.cl — split PN short-range epair gather. Compose after EpairSR.cl and build with -DSR_EVAL=getSR4_EF.
// PBC: image traversal is generalized over nPBC extents (x-inner,y-mid,z-outer enumeration matching
// relax_nonbond_pn.cl). Exclusion rows carry image-aware keys (ipbc<<24)|atom in PBC mode and plain
// atom ids in non-PBC mode; rows are sorted atom-major then image-minor. Limitation: at most one
// exclusion entry per (destination,source-atom) pair can match — multi-image exclusions of the same
// atom pair (cells smaller than bond lengths) are not yet supported by the single-cursor comparison.

typedef struct __attribute__ ((packed)){
    float4 a;
    float4 b;
    float4 c;
} cl_Mat3;

#define EXCL_MAX 16
#define PN_TILE_WIDTH 32
#define float4Zero  (float4){0.f,0.f,0.f,0.f}
#define float3Zero  (float3){0.f,0.f,0.f}

// SR-only split gather. Destination mapping and workgroup-uniformity proof:
// Let R=idum0, D=natoms-idum0, L=PN_TILE_WIDTH, Rpad=ceil(R/L)*L and Dpad=ceil(D/L)*L.
// Launch x is exactly Rpad+Dpad. Lanes x<Rpad map to real destination i=x and are valid when x<R.
// Lanes x>=Rpad map to dummy destination i=R+(x-Rpad) and are valid when x-Rpad<D.
// Rpad and Dpad are multiples of L, so the boundary x=Rpad is also a workgroup boundary:
// workgroups [0,Rpad/L) lie entirely in the real padded span and workgroups [Rpad/L,Rpad/L+Dpad/L)
// lie entirely in the dummy padded span. Consequently every lane in one workgroup has the same
// destination class, hence the same source range [jmin,jend), the same tile-loop trip count and
// the same barrier count. Padded lanes do not read/write i-side data but execute all tile loads
// and both barriers. Real destinations gather dummy sources [idum0,natoms); dummy destinations
// gather real sources [0,idum0), including heavy atoms whose realWeight is nonzero. Dummy-dummy
// pairs cannot occur because the source ranges are disjoint from the destination class.
// The kernel ADDS the gathered contribution to aforce[i].xyzw; the host must first complete
// getNonBondReal_ex2 through an in-order queue or explicit event dependency. Energy is half
// per directed visit; forces are full endpoint gathers. Exclusion rows contain sorted absolute
// atom IDs. For real destinations the source range starts at idum0, so the row cursor first seeks
// past every excluded real ID before comparing the first dummy source ID.
__kernel void addEpairPN_ex2(
    const int4        nDOFs,        // 1 // (natoms,nnode) dimensions of the system
    __global float4*  apos,         // 2 // positions of atoms and pi-orbitals, vector stride nvec
    __global float4*  aforce,       // 3 // force xyz and half-share pair energy w, vector stride nvec; accumulated by +=
    __global float4*  REQs,         // 4 // common ABI, intentionally unused by the SR-only pass
    __global int*     excl,         // 5 // packed sorted exclusion rows, 16 atom stride, plain absolute atom ids
    __global cl_Mat3* lvecs,        // 6 // common ABI, unused in isolated v1
    const int4        nPBC,         // 7 // must be zero in isolated v1
    const float4      GFFParams,    // 8 // common ABI, unused by SR4
    const int         idum0,        // 9 // first dummy atom index
    __global const float4* srParams,// 10// atom-stride SR records xyz=(eAmplitude0,eAmplitude1,realWeight)
    const float       iSRcut2,      // 11// squared inverse SR cutoff
    const float       sEpairs       // 12// global SR scale
){
    __local float4 LATOMS[PN_TILE_WIDTH];
    __local float4 LSR   [PN_TILE_WIDTH];
    const int x      = get_global_id  (0);
    const int iS     = get_global_id  (1);
    const int iL     = get_local_id   (0);
    const int nL     = get_local_size (0);
    const int natoms = nDOFs.x;
    const int nnode  = nDOFs.y;
    const int nvec   = natoms+nnode;
    const int i0a    = iS*natoms;
    const int i0v    = iS*nvec;
    const int ndum   = natoms-idum0;
    const int rpad   = ((idum0+PN_TILE_WIDTH-1)/PN_TILE_WIDTH)*PN_TILE_WIDTH;
    const bool bRealSpan = x<rpad;
    const int xoff   = bRealSpan ? x : x-rpad;
    const int i      = bRealSpan ? x : idum0+xoff;
    const bool bValidDest = bRealSpan ? (x<idum0) : (xoff<ndum);
    const int jmin   = bRealSpan ? idum0 : 0;
    const int jend   = bRealSpan ? natoms : idum0;
    const bool bPBC  = (nPBC.x+nPBC.y+nPBC.z)>0;
    const bool bBadConfig = (nL!=PN_TILE_WIDTH) || (idum0<0) || (idum0>natoms);
    const cl_Mat3 lvec = lvecs[iS];
    const float3 shift0  = lvec.a.xyz*-nPBC.x + lvec.b.xyz*-nPBC.y + lvec.c.xyz*-nPBC.z;
    const float3 shift_a = lvec.b.xyz + lvec.a.xyz*(nPBC.x*-2.f-1.f);
    const float3 shift_b = lvec.c.xyz + lvec.b.xyz*(nPBC.y*-2.f-1.f);
    const int nxim = nPBC.x*2+1;
    const int nyim = nPBC.y*2+1;
    const int nzim = nPBC.z*2+1;

    float3 posi = float3Zero;
    float4 srpi = float4Zero;
    int iex = 0;
    int iex_end = 0;
    int jex = -1;
    if(bValidDest && !bBadConfig){
        const int iaa = i+i0a;
        posi    = apos[i+i0v].xyz;
        srpi    = srParams[iaa];
        iex     = iaa*EXCL_MAX;
        iex_end = iex+EXCL_MAX-1;
        jex     = excl[iex];
        while(jex!=-1 && (jex&0xFFFFFF)<jmin){  // seek past all exclusions before a nonzero source-range start; rows sorted atom-major (image bits high)
            if(iex<iex_end){ iex++; jex=excl[iex]; }
            else           { jex=-1; }
        }
    }

    float4 fe = float4Zero;
    if(bBadConfig){
        const float qnan = nan(0u);
        fe = (float4)(qnan,qnan,qnan,qnan);  // uniform invalid-configuration evidence; host must reject nonzero PBC and wrong launch width
    }else{
        for(int j0=jmin; j0<jend; j0+=nL){
            const int j=j0+iL;
            if(j<jend){
                LATOMS[iL] = apos[j+i0v];
                LSR   [iL] = srParams[j+i0a];
            }
            barrier(CLK_LOCAL_MEM_FENCE);
            for(int jl=0; jl<nL; jl++){
                const int ja=j0+jl;
                if(bValidDest && ja<jend){
                    while(jex!=-1 && (jex&0xFFFFFF)<ja){
                        if(iex<iex_end){ iex++; jex=excl[iex]; }
                        else           { jex=-1; }
                    }
                    const float4 aj  = LATOMS[jl];
                    const float4 srj = LSR   [jl];
                    const float wreal = bRealSpan ? srpi.z : srj.z;
                    const float e0    = bRealSpan ? srj.x  : srpi.x;
                    const float e1    = bRealSpan ? srj.y  : srpi.y;
#ifdef SR_MIX_SR3
                    const float A     = sEpairs*e1*wreal;   // SR3: H  = w_epair*w_real (first evaluator arg)
                    const float B     = e0;                 // SR3: R0 = x_epair only, no mixing, no scaling
#else
                    const float A     = sEpairs*e0*wreal;   // SR4: eps1 = x_epair*w_real
                    const float B     = sEpairs*e1*wreal;   // SR4: eps2 = w_epair*w_real
#endif
                    float3 dp0        = aj.xyz-posi;
                    if(bPBC){
                        int ipbc=0;
                        float3 dp = dp0 + shift0;
                        for(int iz=0; iz<nzim; iz++){
                            for(int iy=0; iy<nyim; iy++){
                                for(int ix=0; ix<nxim; ix++){
                                    const int jac = ((ipbc+1)<<24)|ja;
                                    while((jex!=-1) && ((jex&0xFFFFFF)==ja) && (jex<jac)){
                                        if(iex<iex_end){ iex++; jex=excl[iex]; }else{ jex=-1; break; }
                                    }
                                    if(jex!=jac){
                                        if(dot(dp,dp)*iSRcut2 < 1.0f){  // squared-distance pre-filter, same test as the fused kernel and SR4 evaluator; saves sqrt+evaluator entry for out-of-cutoff pairs
                                            float4 fij  = SR_EVAL( dp, A, B, iSRcut2 );
                                            fij.w      *= 0.5f;  // half per directed visit; force lanes remain full endpoint contributions
                                            fe         += fij;
                                        }
                                    }
                                    ipbc++;
                                    dp += lvec.a.xyz;
                                }
                                dp += shift_a;
                            }
                            dp += shift_b;
                        }
                    }else{
                        if(jex!=ja){
                            if(dot(dp0,dp0)*iSRcut2 < 1.0f){  // squared-distance pre-filter, same test as the fused kernel and SR4 evaluator
                                float4 fij  = SR_EVAL( dp0, A, B, iSRcut2 );
                                fij.w      *= 0.5f;  // half per directed visit; force lanes remain full endpoint contributions
                                fe         += fij;
                            }
                        }
                    }
                }
            }
            barrier(CLK_LOCAL_MEM_FENCE);
        }
    }
    if(bValidDest && ((jend>jmin) || bBadConfig)){
        aforce[i+i0v] = aforce[i+i0v] + fe;
    }
}

// Experimental direct-read variant for the A11 performance comparison. It uses the same destination
// mapping, pair classification, exclusion seek, accumulation and energy scaling as addEpairPN_ex2,
// but reads source positions/SR records directly from global memory instead of staging 32-wide tiles.
// This kernel is not the production entry point; it exists so parity-qualified timing can isolate
// local-memory tiling cost/benefit without changing physics or launch geometry.
__kernel void addEpairPN_direct_ex2(
    const int4        nDOFs,
    __global float4*  apos,
    __global float4*  aforce,
    __global float4*  REQs,
    __global int*     excl,
    __global cl_Mat3* lvecs,
    const int4        nPBC,
    const float4      GFFParams,
    const int         idum0,
    __global const float4* srParams,
    const float       iSRcut2,
    const float       sEpairs
){
    const int x      = get_global_id  (0);
    const int iS     = get_global_id  (1);
    const int nL     = get_local_size (0);
    const int natoms = nDOFs.x;
    const int nnode  = nDOFs.y;
    const int nvec   = natoms+nnode;
    const int i0a    = iS*natoms;
    const int i0v    = iS*nvec;
    const int ndum   = natoms-idum0;
    const int rpad   = ((idum0+PN_TILE_WIDTH-1)/PN_TILE_WIDTH)*PN_TILE_WIDTH;
    const bool bRealSpan = x<rpad;
    const int xoff   = bRealSpan ? x : x-rpad;
    const int i      = bRealSpan ? x : idum0+xoff;
    const bool bValidDest = bRealSpan ? (x<idum0) : (xoff<ndum);
    const int jmin   = bRealSpan ? idum0 : 0;
    const int jend   = bRealSpan ? natoms : idum0;
    const bool bPBC  = (nPBC.x+nPBC.y+nPBC.z)>0;
    const bool bBadConfig = bPBC || (nL!=PN_TILE_WIDTH) || (idum0<0) || (idum0>natoms);
    if(!bValidDest) return;  // no barriers in this direct-read diagnostic kernel

    float3 posi = float3Zero;
    float4 srpi = float4Zero;
    int iex = 0;
    int iex_end = 0;
    int jex = -1;
    if(!bBadConfig){
        const int iaa = i+i0a;
        posi    = apos[i+i0v].xyz;
        srpi    = srParams[iaa];
        iex     = iaa*EXCL_MAX;
        iex_end = iex+EXCL_MAX-1;
        jex     = excl[iex];
        while(jex!=-1 && jex<jmin){
            if(iex<iex_end){ iex++; jex=excl[iex]; }
            else           { jex=-1; }
        }
    }

    float4 fe = float4Zero;
    if(bBadConfig){
        const float qnan = nan(0u);
        fe = (float4)(qnan,qnan,qnan,qnan);
    }else{
        for(int ja=jmin; ja<jend; ja++){
            while(jex!=-1 && jex<ja){
                if(iex<iex_end){ iex++; jex=excl[iex]; }
                else           { jex=-1; }
            }
            if(jex!=ja){
                const float4 aj  = apos[ja+i0v];
                const float4 srj = srParams[ja+i0a];
                const float3 dp  = aj.xyz-posi;
                const float wreal = bRealSpan ? srpi.z : srj.z;
                const float e0    = bRealSpan ? srj.x  : srpi.x;
                const float e1    = bRealSpan ? srj.y  : srpi.y;
#ifdef SR_MIX_SR3
                const float A     = sEpairs*e1*wreal;   // SR3: H  = w_epair*w_real
                const float B     = e0;                 // SR3: R0 = x_epair only
#else
                const float A     = sEpairs*e0*wreal;
                const float B     = sEpairs*e1*wreal;
#endif
                float4 fij        = SR_EVAL( dp, A, B, iSRcut2 );
                fij.w            *= 0.5f;
                fe               += fij;
            }
        }
    }
    if((jend>jmin) || bBadConfig){
        aforce[i+i0v] = aforce[i+i0v] + fe;
    }
}
