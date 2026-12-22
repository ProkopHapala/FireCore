// relax_epair.cl — split PN short-range epair gather. Compose after EpairSR.cl and build with -DSR_EVAL=getSR4_EF.
// PBC: image traversal is generalized over nPBC extents (x-inner,y-mid,z-outer enumeration matching
// relax_nonbond_pn.cl). Exclusion rows carry image-aware keys ((uint)(ipbc+1)<<24)|atom in PBC mode and plain
// atom ids in non-PBC mode; rows are sorted atom-major then image-minor (unsigned uint key order, npbc<=254).

typedef struct __attribute__ ((packed)){
    float4 a;
    float4 b;
    float4 c;
} cl_Mat3;

#define EXCL_MAX 16
#ifndef PN_TILE_WIDTH
#define PN_TILE_WIDTH 32
#endif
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
    const bool bBadConfig = (nL!=PN_TILE_WIDTH) || (idum0<0) || (idum0>natoms);
#ifndef PN_NO_PBC
    const bool bPBC  = (nPBC.x+nPBC.y+nPBC.z)>0;
    const cl_Mat3 lvec = lvecs[iS];
    const int nxim = nPBC.x*2+1;
    const int nyim = nPBC.y*2+1;
    // Exact triclinic fractional-box image culling: for r = dp0 + ix*a + iy*b + iz*c to satisfy |r|<SRcut,
    // Cauchy-Schwarz requires |inv_k . r| = |inv_k . dp0 + i_k| < |inv_k|*SRcut. Zero ABI change, exact for any cell.
    float3 inv_a = float3Zero, inv_b = float3Zero, inv_c = float3Zero;
    float3 fpad  = (float3)(1e9f, 1e9f, 1e9f);
    bool bHaveInv = false;
    if(bPBC && (iSRcut2 > 0.0f)){
        const float3 bc = cross(lvec.b.xyz, lvec.c.xyz);
        const float det = dot(lvec.a.xyz, bc);
        if(fabs(det) > 1e-12f){
            const float idet = 1.0f / det;
            inv_a = bc * idet;
            inv_b = cross(lvec.c.xyz, lvec.a.xyz) * idet;
            inv_c = cross(lvec.a.xyz, lvec.b.xyz) * idet;
            const float SRcut = rsqrt(iSRcut2);
            fpad = (float3)(length(inv_a), length(inv_b), length(inv_c)) * SRcut + 1e-4f;
            bHaveInv = true;
        }
    }
#endif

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
                    const float3 dp0 = LATOMS[jl].xyz - posi;
#ifdef PN_NO_PBC
                    // Distance pre-filter FIRST: skip excl cursor, LSR load, and A/B mixing for >90% out-of-cutoff pairs; surviving ja stay strictly monotonic.
                    if(dot(dp0,dp0)*iSRcut2 < 1.0f){
                        while(jex!=-1 && (jex&0xFFFFFF)<ja){
                            if(iex<iex_end){ iex++; jex=excl[iex]; }
                            else           { jex=-1; }
                        }
                        if(jex!=ja){
                            const float4 srj  = LSR[jl];
                            const float wreal = bRealSpan ? srpi.z : srj.z;
                            const float e0    = bRealSpan ? srj.x  : srpi.x;
                            const float e1    = bRealSpan ? srj.y  : srpi.y;
#ifdef SR_MIX_SR3
                            const float A     = sEpairs*e1*wreal;
                            const float B     = e0;
#else
                            const float A     = sEpairs*e0*wreal;
                            const float B     = sEpairs*e1*wreal;
#endif
                            float4 fij  = SR_EVAL( dp0, A, B, iSRcut2 );
                            fij.w      *= 0.5f;
                            fe         += fij;
                        }
                    }
#else
                    if(bPBC){
                        int ix0 = -nPBC.x, ix1 = nPBC.x;
                        int iy0 = -nPBC.y, iy1 = nPBC.y;
                        int iz0 = -nPBC.z, iz1 = nPBC.z;
                        if(bHaveInv){
                            const float fx = -dot(inv_a, dp0);
                            const float fy = -dot(inv_b, dp0);
                            const float fz = -dot(inv_c, dp0);
                            ix0 = max(ix0, (int)ceil (fx - fpad.x));
                            ix1 = min(ix1, (int)floor(fx + fpad.x));
                            iy0 = max(iy0, (int)ceil (fy - fpad.y));
                            iy1 = min(iy1, (int)floor(fy + fpad.y));
                            iz0 = max(iz0, (int)ceil (fz - fpad.z));
                            iz1 = min(iz1, (int)floor(fz + fpad.z));
                        }
                        if((ix0 <= ix1) && (iy0 <= iy1) && (iz0 <= iz1)){
                            for(int iz=iz0; iz<=iz1; iz++){
                                const float3 dp_z = dp0 + lvec.c.xyz*(float)iz;
                                const int iz_off = (iz + nPBC.z)*nyim;
                                for(int iy=iy0; iy<=iy1; iy++){
                                    const float3 dp_zy = dp_z + lvec.b.xyz*(float)iy;
                                    const int iy_off = ((iy + nPBC.y) + iz_off)*nxim;
                                    for(int ix=ix0; ix<=ix1; ix++){
                                        const float3 dp = dp_zy + lvec.a.xyz*(float)ix;
                                        if(dot(dp,dp)*iSRcut2 < 1.0f){
                                            while(jex!=-1 && (jex&0xFFFFFF)<ja){
                                                if(iex<iex_end){ iex++; jex=excl[iex]; }
                                                else           { jex=-1; }
                                            }
                                            const int ipbc = (ix + nPBC.x) + iy_off;
                                            const uint jac = (((uint)(ipbc+1))<<24)|(uint)ja;
                                            while((jex!=-1) && ((jex&0xFFFFFF)==ja) && (((uint)jex)<jac)){
                                                if(iex<iex_end){ iex++; jex=excl[iex]; }else{ jex=-1; break; }
                                            }
                                            if(((uint)jex)!=jac){
                                                const float4 srj  = LSR[jl];
                                                const float wreal = bRealSpan ? srpi.z : srj.z;
                                                const float e0    = bRealSpan ? srj.x  : srpi.x;
                                                const float e1    = bRealSpan ? srj.y  : srpi.y;
#ifdef SR_MIX_SR3
                                                const float A     = sEpairs*e1*wreal;
                                                const float B     = e0;
#else
                                                const float A     = sEpairs*e0*wreal;
                                                const float B     = sEpairs*e1*wreal;
#endif
                                                float4 fij  = SR_EVAL( dp, A, B, iSRcut2 );
                                                fij.w      *= 0.5f;
                                                fe         += fij;
                                            }
                                        }
                                    }
                                }
                            }
                        }
                    }else{
                        if(dot(dp0,dp0)*iSRcut2 < 1.0f){
                            while(jex!=-1 && (jex&0xFFFFFF)<ja){
                                if(iex<iex_end){ iex++; jex=excl[iex]; }
                                else           { jex=-1; }
                            }
                            if(jex!=ja){
                                const float4 srj  = LSR[jl];
                                const float wreal = bRealSpan ? srpi.z : srj.z;
                                const float e0    = bRealSpan ? srj.x  : srpi.x;
                                const float e1    = bRealSpan ? srj.y  : srpi.y;
#ifdef SR_MIX_SR3
                                const float A     = sEpairs*e1*wreal;
                                const float B     = e0;
#else
                                const float A     = sEpairs*e0*wreal;
                                const float B     = sEpairs*e1*wreal;
#endif
                                float4 fij  = SR_EVAL( dp0, A, B, iSRcut2 );
                                fij.w      *= 0.5f;
                                fe         += fij;
                            }
                        }
                    }
#endif
                }
            }
            barrier(CLK_LOCAL_MEM_FENCE);
        }
    }
    if(bValidDest && ((jend>jmin) || bBadConfig)){
        aforce[i+i0v] = aforce[i+i0v] + fe;
    }
}

// ================================================================================================================
// addEpairPNStripe — performance redesign of addEpairPN_ex2, same physics exactly.
// Rationale (2026-12-22; mirrors getNonBondRealStripe in relax_nonbond_pn.cl):
//   * One workgroup per destination ATOM (x launch = natoms*nL), sources striped across the nL lanes
//     (ja = jmin+lane, stride nL). Occupancy scales with natoms instead of nvec/32, lifting all the
//     low-occupancy penalties documented for the real-real pass; small systems gain most.
//   * The legacy rpad/dpad dual-span launch geometry existed ONLY to keep workgroups destination-class
//     uniform for tile staging. Striping needs no tile staging (global latency hides under lane-level
//     parallelism), so both classes are simply handled per-workgroup: destination class is uniform
//     within a workgroup by construction (single destination atom).
//   * Identical arithmetic per pair: same fractional-box image culling, same image enumeration order,
//     same SR_EVAL call, same 0.5 energy scaling, same exclusion-cursor semantics (per-lane cursors over
//     lane-local monotonic source subsequences), same class-dependent mixing (wreal/e0/e1 selection).
//     Output remains ADDITIVE: aforce[i] += fe — must still run after the real pass in an in-order queue.
//   * Legacy addEpairPN_ex2 remains compiled and selectable; fall back instantly if a regression appears.
// ================================================================================================================
__kernel void addEpairPNStripe(
    const int4        nDOFs,        // same ABI as addEpairPN_ex2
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
    const int iL     = get_local_id   (0);
    const int nL     = get_local_size (0);
    const int natoms = nDOFs.x;
    const int nnode  = nDOFs.y;
    const int nvec   = natoms+nnode;
    const int i0a    = iS*natoms;
    const int i0v    = iS*nvec;
    const int i      = get_group_id(0);
    if(iL!=x-i*nL) return;   // defensive: requires contiguous x-major workgroup layout
    if(i>=natoms)    return;
    const bool bRealSpan = (i<idum0);            // destination class (same meaning as legacy bRealSpan)
    const int jmin = bRealSpan ? idum0 : 0;
    const int jend = bRealSpan ? natoms : idum0;
#ifndef PN_NO_PBC
    const bool bPBC  = (nPBC.x+nPBC.y+nPBC.z)>0;
    const cl_Mat3 lvec = lvecs[iS];
    const int nxim = nPBC.x*2+1;
    const int nyim = nPBC.y*2+1;
    float3 inv_a = float3Zero, inv_b = float3Zero, inv_c = float3Zero;
    float3 fpad  = (float3)(1e9f, 1e9f, 1e9f);
    bool bHaveInv = false;
    if(bPBC && (iSRcut2 > 0.0f)){
        const float3 bc = cross(lvec.b.xyz, lvec.c.xyz);
        const float det = dot(lvec.a.xyz, bc);
        if(fabs(det) > 1e-12f){
            const float idet = 1.0f / det;
            inv_a = bc * idet;
            inv_b = cross(lvec.c.xyz, lvec.a.xyz) * idet;
            inv_c = cross(lvec.a.xyz, lvec.b.xyz) * idet;
            const float SRcut = rsqrt(iSRcut2);
            fpad = (float3)(length(inv_a), length(inv_b), length(inv_c)) * SRcut + 1e-4f;
            bHaveInv = true;
        }
    }
#endif

    const int iaa   = i+i0a;
    const int iav   = i+i0v;
    const float3 posi = apos[iav].xyz;
    const float4 srpi = srParams[iaa];
    int iex     = iaa*EXCL_MAX;
    int iex_end = iex+EXCL_MAX-1;
    int jex     = excl[iex];
    while(jex!=-1 && (jex&0xFFFFFF)<jmin){  // same initial seek as legacy (rows sorted atom-major, image bits high)
        if(iex<iex_end){ iex++; jex=excl[iex]; }
        else           { jex=-1; }
    }

    float4 fe = float4Zero;
    for(int ja=jmin+iL; ja<jend; ja+=nL){
        const float4 aj  = apos[ja+i0v];
        const float4 srj = srParams[ja+i0a];
        const float3 dp0 = aj.xyz - posi;
#ifdef PN_NO_PBC
        if(dot(dp0,dp0)*iSRcut2 < 1.0f){
            while(jex!=-1 && (jex&0xFFFFFF)<ja){
                if(iex<iex_end){ iex++; jex=excl[iex]; }
                else           { jex=-1; }
            }
            if(jex!=ja){
                const float wreal = bRealSpan ? srpi.z : srj.z;
                const float e0    = bRealSpan ? srj.x  : srpi.x;
                const float e1    = bRealSpan ? srj.y  : srpi.y;
#ifdef SR_MIX_SR3
                const float A     = sEpairs*e1*wreal;
                const float B     = e0;
#else
                const float A     = sEpairs*e0*wreal;
                const float B     = sEpairs*e1*wreal;
#endif
                float4 fij  = SR_EVAL( dp0, A, B, iSRcut2 );
                fij.w      *= 0.5f;
                fe         += fij;
            }
        }
#else
        if(bPBC){
            int ix0 = -nPBC.x, ix1 = nPBC.x;
            int iy0 = -nPBC.y, iy1 = nPBC.y;
            int iz0 = -nPBC.z, iz1 = nPBC.z;
            if(bHaveInv){
                const float fx = -dot(inv_a, dp0);
                const float fy = -dot(inv_b, dp0);
                const float fz = -dot(inv_c, dp0);
                ix0 = max(ix0, (int)ceil (fx - fpad.x));
                ix1 = min(ix1, (int)floor(fx + fpad.x));
                iy0 = max(iy0, (int)ceil (fy - fpad.y));
                iy1 = min(iy1, (int)floor(fy + fpad.y));
                iz0 = max(iz0, (int)ceil (fz - fpad.z));
                iz1 = min(iz1, (int)floor(fz + fpad.z));
            }
            if((ix0 <= ix1) && (iy0 <= iy1) && (iz0 <= iz1)){
                for(int iz=iz0; iz<=iz1; iz++){
                    const float3 dp_z = dp0 + lvec.c.xyz*(float)iz;
                    const int iz_off = (iz + nPBC.z)*nyim;
                    for(int iy=iy0; iy<=iy1; iy++){
                        const float3 dp_zy = dp_z + lvec.b.xyz*(float)iy;
                        const int iy_off = ((iy + nPBC.y) + iz_off)*nxim;
                        for(int ix=ix0; ix<=ix1; ix++){
                            const float3 dp = dp_zy + lvec.a.xyz*(float)ix;
                            if(dot(dp,dp)*iSRcut2 < 1.0f){
                                while(jex!=-1 && (jex&0xFFFFFF)<ja){
                                    if(iex<iex_end){ iex++; jex=excl[iex]; }
                                    else           { jex=-1; }
                                }
                                const int ipbc = (ix + nPBC.x) + iy_off;
                                const uint jac = (((uint)(ipbc+1))<<24)|(uint)ja;
                                while((jex!=-1) && ((jex&0xFFFFFF)==ja) && (((uint)jex)<jac)){
                                    if(iex<iex_end){ iex++; jex=excl[iex]; }else{ jex=-1; break; }
                                }
                                if(((uint)jex)!=jac){
                                    const float wreal = bRealSpan ? srpi.z : srj.z;
                                    const float e0    = bRealSpan ? srj.x  : srpi.x;
                                    const float e1    = bRealSpan ? srj.y  : srpi.y;
#ifdef SR_MIX_SR3
                                    const float A     = sEpairs*e1*wreal;
                                    const float B     = e0;
#else
                                    const float A     = sEpairs*e0*wreal;
                                    const float B     = sEpairs*e1*wreal;
#endif
                                    float4 fij  = SR_EVAL( dp, A, B, iSRcut2 );
                                    fij.w      *= 0.5f;
                                    fe         += fij;
                                }
                            }
                        }
                    }
                }
            }
        }else{
            if(dot(dp0,dp0)*iSRcut2 < 1.0f){
                while(jex!=-1 && (jex&0xFFFFFF)<ja){
                    if(iex<iex_end){ iex++; jex=excl[iex]; }
                    else           { jex=-1; }
                }
                if(jex!=ja){
                    const float wreal = bRealSpan ? srpi.z : srj.z;
                    const float e0    = bRealSpan ? srj.x  : srpi.x;
                    const float e1    = bRealSpan ? srj.y  : srpi.y;
#ifdef SR_MIX_SR3
                    const float A     = sEpairs*e1*wreal;
                    const float B     = e0;
#else
                    const float A     = sEpairs*e0*wreal;
                    const float B     = sEpairs*e1*wreal;
#endif
                    float4 fij  = SR_EVAL( dp0, A, B, iSRcut2 );
                    fij.w      *= 0.5f;
                    fe         += fij;
                }
            }
        }
#endif
    }

    // workgroup reduction; lane 0 applies the additive destination update (sole owner of row i)
    __local float4 LRED[PN_TILE_WIDTH];
    LRED[iL]=fe;
    barrier(CLK_LOCAL_MEM_FENCE);
    if(iL==0){
        for(int l=1; l<PN_TILE_WIDTH; l++){ fe+=LRED[l]; }
        aforce[iav] = aforce[iav] + fe;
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
