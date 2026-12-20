/// @file PNNonBond.h
/// @brief Shared CPU PN nonbonded evaluator (MMFFsp3_loc + UFF). #55 — one implementation, both backends.
#ifndef PNNonBond_h
#define PNNonBond_h

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include "Vec3.h"
#include "Mat3.h"
#include "quaternion.h"
#include "Forces.h"
#include "EpairSR.h"
#include "globals.h" // EXCL_MAX

/// D5 Morse + damped Coulomb + H2 attractive-branch (mirrors relax_nonbond_pn.cl::getRealRealD5_pn).
/// REQ.w carries per-type Hb; product H=Hb_i*Hb_j; sH=1-min(H,0) amplifies the attractive Morse branch.
inline double getMorseQ_PN( const Vec3d& dp, Vec3d& f, const Quat4d& REQi, const Quat4d& REQj, double alpha, double R2damp ){
    const double r2=dp.norm2();
    if(r2==0.0){ printf("ERROR getMorseQ_PN(): exact real-real overlap => Exit()\n"); exit(EXIT_FAILURE); }
    const double r=sqrt(r2);
    const double u=exp(-alpha*(r-(REQi.x+REQj.x)));
    const double eps=REQi.y*REQj.y; // REQ.y already stores sqrt(EvdW)
    const double Ec=COULOMB_CONST*REQi.z*REQj.z/sqrt(r2+R2damp);
    const double Hprod=REQi.w*REQj.w;
    const double sH=1.0 - fmin(Hprod, 0.0);
    const double E=eps*u*(u-2.0*sH)+Ec;
    f.set_mul( dp, -2.0*alpha*eps*u*(u-sH)/r - Ec/(r2+R2damp) );
    return E;
}

/// Direct-exclusion PN nonbond for one atom. Returns half of the directed sum so sum_ia counts each pair once.
/// Uses the same buffers the owning FF would (apos/fapos/REQs/srParams/excl + PN scalars).
inline double evalPNNonBond_ex2_atom_shared(
    int ia, int natoms, int idum0, int sr_model,
    const Vec3d* apos, Vec3d* fapos, const Quat4d* REQs, const Quat4d* srParams, const int* excl,
    const Mat3d& lvec, Vec3i nPBC, double SRcut, double sEpairs, double alphaMorse, double Rdamp
){
    if(!apos || !fapos || !REQs || !srParams || !excl){ printf("ERROR evalPNNonBond_ex2_atom_shared(): null buffer => Exit()\n"); exit(EXIT_FAILURE); }
    if(sr_model!=3 && sr_model!=4){ printf("ERROR evalPNNonBond_ex2_atom_shared(): unsupported sr_model=%i => Exit()\n", sr_model); exit(EXIT_FAILURE); }
    const double R2damp=Rdamp*Rdamp;
    const Vec3d pi=apos[ia];
    const Quat4d REQi=REQs[ia];
    const bool idum=(ia>=idum0);
    const int* exclRow=excl+ia*EXCL_MAX;
    Vec3d fi=Vec3dZero;
    double E=0.0;
    const int nxim = 2*nPBC.x+1;
    const int nyim = 2*nPBC.y+1;
    const int nzim = 2*nPBC.z+1;
    const int ipbc0 = nPBC.x + nxim*( nPBC.y + nyim*nPBC.z );
    for(int ja=0; ja<natoms; ja++){
        const bool jdum=(ja>=idum0);
        if(idum && jdum) continue;
        // Collect image exclusions for this (ia,ja) pair into a small list (typically 0-2 entries) instead of
        // clearing a 512-entry bitmap per pair — for a 1000-atom system the bitmap version did ~512 MB of useless
        // clearing per evaluation. Row scan order gives increasing image index for a fixed atom (keys are packed
        // atom-major/image-minor), and ipbc increases monotonically through the ix/iy/iz nest, so a merge cursor suffices.
        int eximgs[EXCL_MAX]; int nex=0;
        bool bPlainSelf = false;
        for(int k=0; k<EXCL_MAX; k++){
            const int jx=exclRow[k];
            if(jx==-1) break;   // exact-terminator: valid image-encoded keys ((ipbc+1)<<24)|atom are negative as signed int32 for image bytes >=128 (npbc>=128), only -1 (0xFFFFFFFF, reserved) terminates the row
            const int jax = jx & 0xFFFFFF;
            if(jax!=ja) continue;
            const int imgbits = (int)(((unsigned int)jx)>>24);
            if(imgbits==0){ bPlainSelf=true; }
            else{ eximgs[nex++]=imgbits-1; }
        }
        int iex=0;
        for(int iz=-nPBC.z; iz<=nPBC.z; iz++){
            for(int iy=-nPBC.y; iy<=nPBC.y; iy++){
                for(int ix=-nPBC.x; ix<=nPBC.x; ix++){
                    const int ipbc = (ix+nPBC.x) + nxim*( (iy+nPBC.y) + nyim*(iz+nPBC.z) );
                    if( (ja==ia) && (ipbc==ipbc0) ) continue;
                    while( iex<nex && eximgs[iex]<ipbc ) iex++;
                    const bool bexcl = ( iex<nex && eximgs[iex]==ipbc ) || ( bPlainSelf && (ipbc==ipbc0) );
                    if( bexcl ) continue;
                    Vec3d fij=Vec3dZero;
                    const Vec3d dp = apos[ja] + lvec.a*ix + lvec.b*iy + lvec.c*iz - pi;
                    if(idum != jdum){
                        const int ie=idum?ia:ja;
                        const int ir=idum?ja:ia;
                        const Quat4d sre=srParams[ie];
                        const double rw=srParams[ir].z;
                        if(sr_model==3){
                            const double H=sEpairs*sre.y*rw;
                            const double R0=sre.x;
                            E += getSR3_EF( dp, fij, H, R0, SRcut );
                        }else{
                            const double A=sEpairs*sre.x*rw;
                            const double B=sEpairs*sre.y*rw;
                            E += getSR4_EF( dp, fij, A, B, SRcut );
                        }
                    }else{
                        E += getMorseQ_PN( dp, fij, REQi, REQs[ja], alphaMorse, R2damp );
                    }
                    fi.add(fij);
                }
            }
        }
    }
    fapos[ia].add(fi);
    return E*0.5;
}

#endif // PNNonBond_h
