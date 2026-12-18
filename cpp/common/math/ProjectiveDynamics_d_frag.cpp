
#ifndef  ProjectiveDynamics_d_cpp
#define  ProjectiveDynamics_d_cpp

#include <stdio.h>
#include <string.h>

#include "Vec2.h"
#include "Vec3.h"
#include "Mat3.h"
#include "quaternion.h"
//#include "datatypes.h"  
#include "VecN.h"
#include "Buckets.h"
#include "raytrace.h"
#include "geom3D.h"
#include "Interfaces.h"
#include "Cholesky.h"
#include "CG.h"
#include "arrayAlgs.h"
#include "SparseMatrix.h"
#include "SparseMatrix2.h"
#include "ProjectiveDynamics_d.h"
#include "IO_utils.h"
#include "testUtils.h"



// ============ Functions of ProjectiveDynamics_d ============

    void ProjectiveDynamics_d::recalloc( int nPoint_, int nNeighMax_, int nBonds_){
        nPoint = nPoint_; nNeighMax = nNeighMax_;
        nNeighTot = nPoint*nNeighMax;
        _realloc0( points, nPoint   , Quat4dZero );
        _realloc0( forces, nPoint   , Quat4dZero );
        _realloc0( vel,    nPoint   , Quat4dZero );
        _realloc0( vel0,    nPoint   , Quat4dZero );
        _realloc0( bvec,   nPoint   , Quat4dZero );
        _realloc0( bvec0,  nPoint   , Vec3dZero  );
        _realloc0( ps_0,   nPoint   , Vec3dZero  );
        _realloc0( ps_cor       ,nPoint, Vec3dZero );
        _realloc0( ps_pred      ,nPoint, Vec3dZero );
        _realloc0( linsolve_yy , nPoint, Vec3dZero ); // used also to store momentum in MomentumDiff solver
        //_realloc( impuls, nPoint  , Quat4dZero ); );
        _realloc0( params,  nNeighTot , Quat4dZero );
        _realloc0( neighs,  nNeighTot , 0 );
        _realloc0( neighBs, nNeighTot , Vec2iZero );
        _realloc0( neighB2s,nNeighTot , 0 );

        if(nBonds_>0){
            nBonds=nBonds_;
            _realloc0( bonds,     nBonds, Vec2iZero );
            _realloc0( strain,    nBonds, 0.0 );
            //_realloc( l0s,       nBonds );
            _realloc0( maxStrain, nBonds, Vec2dZero );
            _realloc0( bparams,   nBonds, Quat4dZero );
        }
    }

    void ProjectiveDynamics_d::realloc_LinearSystem( bool bCholesky, int nNeighMaxLDLT_, bool bDens ){
        printf( "ProjectiveDynamics_d_d::realloc_LinearSystem() nPoint=%i nNeighMaxLDLT=%i nNeighMax=%i\n", nPoint, nNeighMaxLDLT_, nNeighMax );
        nNeighMaxLDLT = nNeighMaxLDLT_;  if(nNeighMaxLDLT<nNeighMax){ printf("ERROR in ProjectiveDynamics_d::prepare_Cholesky(): nNeighMaxLDLT(%i)<nNeighMax(%i) \n", nNeighMaxLDLT, nNeighMax); exit(0); }
        int n2 = nPoint*nPoint;
        // --- sparse Linear system Matrix and its Cholesky L*D*L^T decomposition
        if(bDens){ _realloc0( PDmat,  n2,     0.0 ); }
        _realloc0( linsolve_b ,nPoint, Vec3dZero );
        if(bCholesky){
            _realloc0( LDLT_L,      n2,     0.0             );
            _realloc0( LDLT_D,      nPoint, 0.0             );
            _realloc0( neighsLDLT, nPoint*nNeighMaxLDLT, -1 );
        }
    }

    double ProjectiveDynamics_d::norm_butFixed( Vec3d* ps ){
        double r2 = 0.0;
        for (int i=0; i<nPoint; i++){ 
            if(kFix){ if(kFix[i]>1e-8) continue; }
            r2 += ps[i].norm2();
        }
        return sqrt(r2);;
    }
    double ProjectiveDynamics_d::norm_butFixed( Quat4d* ps ){
        double r2 = 0.0;
        for (int i=0; i<nPoint; i++){ 
            if(kFix){ if(kFix[i]>1e-8) continue; }
            r2 += ps[i].f.norm2();
        }
        return sqrt(r2);;
    }

    __attribute__((hot)) 
    void ProjectiveDynamics_d::make_PD_Matrix( double* A, double dt ) {
        printf( "ProjectiveDynamics_d_d::make_PD_Matrix() dt=%g\n", dt );
        int n = nPoint;
        int n2 = n*n;
        double idt2 = 1.0 / (dt * dt);
        for (int i = 0; i < n; ++i) { // point i
            double   Aii  = points[i].w * idt2; // Assuming points[i].w stores the mass
            if(kFix) Aii += kFix[i];            // fixed point
            //printf( "==i,i %i %g %g %g \n", i, Aii, points[i].w, idt2  );
            Vec2i* ngi = neighBs + (i*nNeighMax);
            for( int ing=0; ing<nNeighMax; ing++ ){
                Vec2i  ng = ngi[ing];
                int   ib = ng.y;
                if(ib<0) break;
                Vec2i   b = bonds[ib];
                //int j  = neighs[b.x];
                int j    = b.y;
                double k = getLinearBondStiffness( ib );  
                Aii += k;
                if     ( b.y > i ){
                    A[i  *n+b.y] = -k;
                    A[b.y*n+i  ] = -k;
                }else if ( b.x > i ){
                    A[i  *n+b.x] = -k;
                    A[b.x*n+i  ] = -k;
                }
            }
            A[i+i*n] += Aii;
        }
    }

    __attribute__((hot)) 
    void ProjectiveDynamics_d::make_PDmat_sparse( SparseMatrix<double>& A, double dt, bool bRealloc ) {
        printf( "ProjectiveDynamics_d_d::make_PDmat_sparse() dt=%g nNeighMax=%i \n", dt, nNeighMax );
        double idt2 = 1.0 / (dt * dt);
        // --- count neighbors
        if( bRealloc ){ A.realloc( nPoint, nNeighMax+1 ); }
        
        for (int i=0; i<nPoint; i++) {
            double   Aii  = points[i].w * idt2; 
            if(kFix) Aii += kFix[i];  // fixed point
            Vec2i* ngi = neighBs + (i*nNeighMax);
            for( int ing=0; ing<nNeighMax; ing++ ){
                Vec2i  ng = ngi[ing];
                int   ib = ng.y;
                if(ib<0) break;
                Vec2i   b = bonds[ib];
                int j    = b.y;
                double k = getLinearBondStiffness( ib );  
                //printf( "i,ib %i %i %g \n", i, ib+1, k  );
                Aii += k;
                if       ( b.y > i ){
                    A.set( i,   b.y, -k );
                    A.set( b.y, i  , -k );
                }else if ( b.x > i ){
                    A.set( i,   b.x, -k );
                    A.set( b.x, i  , -k );
                }
            }
            A.set(i,i, Aii );
        }
    }


    __attribute__((hot)) 
    void ProjectiveDynamics_d::rhs_ProjectiveDynamics(const Vec3d* pnew, Vec3d* b) {
        double idt2 = 1.0 / (dt * dt);
        for (int i=0; i<nPoint; i++) {
            double   Ii  = points[i].w*idt2; 
            if(kFix) Ii += kFix[i];
            Vec3d bi; bi.set_mul(pnew[i], Ii );  // points[i].w is the mass
            Vec2i* ngi = neighBs + (i*nNeighMax);
            int ni = 0;
            for( int ing=0; ing<nNeighMax; ing++ ){
                Vec2i  ng = ngi[ing];
                int   ib = ng.y;
                if(ib<0) break;
                double k  = getLinearBondStiffness( ib );  
                double l0 = bparams[ib].x;
                Vec2i   b  = bonds[ib];
                int j     = (b.x == i) ? b.y : b.x;
                //printf( "rhs[i=%2i,ib=%2i,j=%i] k=%g l0=%g\n", i, ib, j, k, l0 );
                Vec3d d = pnew[i] -  pnew[j];
                bi.add_mul(d, k * l0 / d.norm());  // params[ib].x is l0
                ni++;
            }
            //printf( "rhs[i=%2i] ni=%i bi(%g,%g,%g)\n", i, ni, bi.x,bi.y,bi.z );
            b[i] = bi;
        }
    }

    __attribute__((hot)) 
    Vec3d ProjectiveDynamics_d::rhs_ProjectiveDynamics_i(int i, const Vec3d* pnew) {
        double idt2 = 1.0 / (dt * dt);
        double   Ii  = points[i].w*idt2; 
        if(kFix) Ii += kFix[i];
        Vec3d bi; bi.set_mul(pnew[i], Ii );  // points[i].w is the mass
        Vec2i* ngi = neighBs + (i*nNeighMax);
        int ni = 0;
        for( int ing=0; ing<nNeighMax; ing++ ){
            Vec2i  ng = ngi[ing];
            int   ib = ng.y;
            if(ib<0) break;
            double k  = getLinearBondStiffness( ib );  
            double l0 = bparams[ib].x;
            Vec2i   b  = bonds[ib];
            int j     = (b.x == i) ? b.y : b.x;
            //printf( "rhs[i=%2i,ib=%2i,j=%i] k=%g l0=%g\n", i, ib, j, k, l0 );
            Vec3d d = pnew[i] -  pnew[j];
            bi.add_mul(d, k * l0 / d.norm());  // params[ib].x is l0
            ni++;
        }
        //printf( "rhs[i=%2i] ni=%i bi(%g,%g,%g)\n", i, ni, bi.x,bi.y,bi.z );
        return bi;
    }

    __attribute__((hot)) 
    void ProjectiveDynamics_d::rhs_ProjectiveDynamics_(const Vec3d* pnew, Vec3d* b) {
        double idt2 = 1.0 / (dt * dt);
        for (int i=0; i<nPoint; i++) {
            b[i] = rhs_ProjectiveDynamics_i(i,pnew);
        }
    }

    void ProjectiveDynamics_d::updatePD_RHS( const Vec3d* pnew, Quat4d* bvec ){  // RHS for projective dynamics
        for(int i=0; i<nPoint; i++){
            const Vec3d    pi = pnew[i];
            const double idt2 = 1.0 / (dt * dt);
            double         Ii = points[i].w*idt2; 
            if(kFix)       Ii += kFix[i];
            Vec3d bi; bi.set_mul(pi, Ii );   // b_i    =  M_i/dt^2 p'_i   +  \sum_j ( K_{ij} d_{ij} )         
            double Aii = Ii;                 // A_{ii} =  M_i/dt^2        +  \sum_j   K_{ij} 
            const int j0 = i * nNeighMax;
            for(int jj=0; jj<nNeighMax; jj++){
                const int j  = j0 + jj;
                const int jG = neighs[j];
                if(jG == -1) break;
                const Quat4d par = params[j];
                const Vec3d  pj  = pnew[jG];
                const Vec3d  dij = pi - pj;
                const double l   = dij.norm();
                const double k   = par.z;
                bi   .add_mul( dij, k*par.x/l );   // RHS      bi  = \sum_j K_{ij} d_{ij} (+ inertial term M_i/dt^2 p'_i )
                Aii  += k;                         // diagonal Aii =  \sum_j k_{ij}       (+ inertial term M_i/dt^2      )
            }
            bvec[i].f = bi;  // use forces array to store RHS vector
            bvec[i].w = Aii;
        }
    }

    // evaluate f = A p
    void ProjectiveDynamics_d::dotPD( const Vec3d* p, Vec3d* f ){  // RHS for projective dynamics
        for(int i=0; i<nPoint; i++){
            const Vec3d    pi = p[i];
            const double idt2 = 1.0 / (dt * dt);
            double         Ii = points[i].w*idt2; 
            if(kFix)       Ii += kFix[i];
            Vec3d fi           = Vec3dZero;   // sum_j  =  \sum_j ( K_{ij} p_j} )   + Aii * pi        
            double Aii  = Ii;                 // A_{ii} =  \sum_j   K_{ij}          + M_i/dt^2 
            const int j0 = i * nNeighMax;
            for(int jj=0; jj<nNeighMax; jj++){
                const int j  = j0 + jj;
                const int jG = neighs[j];
                if(jG == -1) break;
                const Quat4d par = params[j];
                const Vec3d  pj  = p[jG];
                const double k   = par.z;
                fi.add_mul( pj, -k ); 
                Aii  += k;                  
            }
            fi .add_mul( pi, Aii );
            f[i] = fi;
        }
    }

    void ProjectiveDynamics_d::updatePD_dRHS( const Vec3d* pnew, Quat4d* bvec ){  // RHS for projective dynamics
        // Calculates db = b - A p0 ( i.e. combines dotPD and updatePD_RHS into a single loop) 
        for(int i=0; i<nPoint; i++){
            const Vec3d    pi = pnew[i];
            const double idt2 = 1.0 / (dt * dt);
            double         Ii = points[i].w*idt2; 
            if(kFix)       Ii += kFix[i];
            Vec3d bi = Vec3dZero; 
            //bi.set_mul(pi,  Ii );   // b_i    =  M_i/dt^2 p'_i   +  \sum_j ( K_{ij} d_{ij} )   
            //bi.add_mul(pi, -Ii ); 
            double Aii = Ii;                 // A_{ii} =  M_i/dt^2        +  \sum_j   K_{ij} 
            const int j0 = i * nNeighMax;
            for(int jj=0; jj<nNeighMax; jj++){
                const int j  = j0 + jj;
                const int jG = neighs[j];
                if(jG == -1) break;
                const Quat4d par = params[j];
                const Vec3d  pj  = pnew[jG];
                const Vec3d  dij = pi - pj;
                const double l   = dij.norm();
                const double k   = par.z;
                //bi   .add_mul( pi, -k ); 
                //bi   .add_mul( pj,  k ); 
                //bi   .add_mul( dij,-k );
                //bi   .add_mul( dij, k*par.x/l );   // RHS      bi  = \sum_j K_{ij} d_{ij} (+ inertial term M_i/dt^2 p'_i )
                bi   .add_mul( dij, k*(par.x/l - 1) ); 
                Aii  += k;                         // diagonal Aii =  \sum_j k_{ij}       (+ inertial term M_i/dt^2      )
            }
            //bi .add_mul( pi, -Aii );
            bvec[i].f = bi;  // use forces array to store RHS vector
            bvec[i].w = Aii;
        }
    }

    void ProjectiveDynamics_d::updateJacobi_lin( Vec3d* ps_in, Vec3d* ps_out, Quat4d* bvec, Vec3d* rs ){
        for(int i=0; i<nPoint; i++){
            const int j0 = i * nNeighMax;
            Vec3d sum_j  = Vec3dZero;
            for(int jj=0; jj<nNeighMax; jj++){
                const int j  = j0 + jj;
                const int jG = neighs[j];
                if(jG == -1) break;
                sum_j.add_mul( ps_in[jG],  params[j].z );   // kPull
            }
            const Quat4d bi     = bvec[i];  // forces array stores RHS vector
            if(ps_out ) ps_out[i] = (bi.f + sum_j       )*(1/bi.w);
            if(rs     ) rs    [i] = (bi.f + sum_j - ps_in[i]*bi.w );
        }
    }

    void ProjectiveDynamics_d::updateGaussSeidel_lin( Vec3d* ps, Quat4d* bvec ){
        for(int i=0; i<nPoint; i++){
            const int j0 = i * nNeighMax;
            Vec3d sum_j  = Vec3dZero;
            for(int jj=0; jj<nNeighMax; jj++){
                const int j  = j0 + jj;
                const int jG = neighs[j];
                if(jG == -1) break;
                sum_j.add_mul( ps[jG],  params[j].z );   // kPull
            }
            const Quat4d bi     = bvec[i];  // forces array stores RHS vector
            ps[i]  = (bi.f + sum_j)*(1/bi.w);
        }
    }

    void ProjectiveDynamics_d::evalTrussForce( Vec3d* ps_in, Vec3d* force ){
        // This solver calculates bi and Aii on-the fly, preventing updatePD_RHS call and possibly improving numerical stability (?)
        // NOTE: this is goes beyond linar solution of Ap=b because we update b every iteration, and use non-linear operations like d_{ij}=(pi-pj)/|pi-pj| 
        for(int i=0; i<nPoint; i++){
            const Vec3d    pi = ps_in[i];
            Vec3d          fi = Vec3dZero;
            const int j0 = i * nNeighMax;
            for(int jj=0; jj<nNeighMax; jj++){
                const int j  = j0 + jj;
                const int jG = neighs[j];
                if(jG == -1) break;
                
                const Quat4d par = params[j];
                const Vec3d  pj  = ps_in[jG];
                const Vec3d  dij = pi - pj;
                const double l   = dij.norm();
                const double dl  = l - par.x; 
                const double k   = par.z;
                fi.add_mul( dij, k*dl/l ); 
            }
            force[i]  = fi;
        }
    }

    void ProjectiveDynamics_d::updateJacobi_fly( Vec3d* ps_in, Vec3d* ps_out ){
        // This solver calculates bi and Aii on-the fly, preventing updatePD_RHS call and possibly improving numerical stability (?)
        // NOTE: this is goes beyond linar solution of Ap=b because we update b every iteration, and use non-linear operations like d_{ij}=(pi-pj)/|pi-pj| 
        for(int i=0; i<nPoint; i++){
            const Vec3d    pi = ps_in[i];
            const double idt2 = 1.0 / (dt * dt);
            double         Ii = points[i].w*idt2; 
            if(kFix)       Ii += kFix[i];
            Vec3d sum_j; sum_j.set_mul(pi, Ii );   // b_i    =  M_i/dt^2 p'_i   +  \sum_j ( K_{ij} d_{ij} )         
            double Aii = Ii;                       // A_{ii} =  M_i/dt^2        +  \sum_j   K_{ij} 
            const int j0 = i * nNeighMax;
            for(int jj=0; jj<nNeighMax; jj++){
                const int j  = j0 + jj;
                const int jG = neighs[j];
                if(jG == -1) break;
                
                //   update RHS bi
                const Quat4d par = params[j];
                const Vec3d  pj  = ps_in[jG];
                const Vec3d  dij = pi - pj;
                const double l   = dij.norm();
                const double k   = par.z;
                sum_j.add_mul( dij, k*par.x/l );   //  b_i  +=  \sum_j ( K_{ij} d_{ij} )   
                sum_j.add_mul( pj , k         );   //  s_j  +=  \sum_j ( K_{ij} p_j    )
                Aii  += k;

            }
            sum_j.mul( 1/Aii );
            ps_out[i]  = sum_j;
        }
    }

    void ProjectiveDynamics_d::updateGaussSeidel_fly( Vec3d* ps ){
        // This solver calculates bi and Aii on-the fly, preventing updatePD_RHS call and possibly improving numerical stability (?)
        // NOTE: this is goes beyond linar solution of Ap=b because we update b every iteration, and use non-linear operations like d_{ij}=(pi-pj)/|pi-pj| 
        for(int i=0; i<nPoint; i++){
            const Vec3d    pi = ps[i];
            const double idt2 = 1.0 / (dt * dt);
            double         Ii = points[i].w*idt2; 
            if(kFix)       Ii += kFix[i];
            Vec3d sum_j; sum_j.set_mul(pi, Ii );   // b_i    =  M_i/dt^2 p'_i   +  \sum_j ( K_{ij} d_{ij} )         
            double Aii = Ii;                       // A_{ii} =  M_i/dt^2        +  \sum_j   K_{ij} 
            const int j0 = i * nNeighMax;
            for(int jj=0; jj<nNeighMax; jj++){
                const int j  = j0 + jj;
                const int jG = neighs[j];
                if(jG == -1) break;
                
                //   update RHS bi
                const Quat4d par = params[j];
                const Vec3d  pj  = ps[jG];
                const Vec3d  dij = pi - pj;
                const double l   = dij.norm();
                const double k   = par.z;
                sum_j.add_mul( dij, k*par.x/l );   //  b_i  +=  \sum_j ( K_{ij} d_{ij} )   
                sum_j.add_mul( pj , k         );   //  s_j  +=  \sum_j ( K_{ij} p_j    )
                Aii  += k;

            }
            sum_j.mul( 1/Aii );
            ps[i]  = sum_j;
        }
    }

    void ProjectiveDynamics_d::updateIterativeMomentum( Vec3d* psa, Vec3d* psb ){
        updatePD_RHS(psa, bvec ); // TODO: we need to calculate this only whem we use linear solvers, not if we use _fly solvers
        //}
        for (int i = 0; i < nSolverIters; i++) {  
            switch( (LinSolveMethod)linSolveMethod ){
                case LinSolveMethod::JacobiMomentum:    { updateJacobi_lin( psa, psb, bvec ); } break;
                case LinSolveMethod::JacobiFlyMomentum: { updateJacobi_fly( psa, psb );       } break;
                case LinSolveMethod::GSMomentum:     { 
                    for (int j=0; j<nPoint; j++){ psb[j]=psa[j]; }
                    updateGaussSeidel_lin( psb, bvec ); 
                } break; 
                case LinSolveMethod::GSFlyMomentum:     { 
                    for (int j=0; j<nPoint; j++){ psb[j]=psa[j]; }
                    updateGaussSeidel_fly( psb ); 
                } break; 
            }
            //updateJacobi_lin( psa, psb, bvec );      //    p'_{k+1}    = Solve(A,p_k,b)
            double bmix = mixer.get_bmix( i );       //    bmix_k = bmix(k)
            if( (i==0) || (i>=(nSolverIters-1) ) ) bmix = 0.0; // make sure we stop momentum mixing for the last iteration      
            for(int j=0; j<nPoint; j++){ 
                Vec3d p = psb[j]; 
                p.add_mul( linsolve_yy[j], bmix );   //    p_{k+1} = p'_k + bmix d_k
                linsolve_yy[j] = p - psa[j];         //    d_{k+1} = p_{k+1} - p_k
                psa[j]         = p;
            }   // we use linsolve_yy to store momentu
        }

        if( bApplyResudualForce ){
            double dt2 = dt * dt;
            evalTrussForce( psa, linsolve_b );
        }

        for (int i=0; i<nPoint; i++){ psb[i]=psa[i]; }
    }

    void ProjectiveDynamics_d::updateIterativeJacobi( Vec3d* psa, Vec3d* psb ){
        updatePD_RHS(psa, bvec );
        for (int i = 0; i < nSolverIters; i++) {  
            updateJacobi_lin( psa, psb, bvec ); 
            for (int i=0; i<nPoint; i++){ psa[i]=psb[i]; }
        }
    }

    // Here we replace Ap=b   by    A(p-p0) = b-Ap0
    void ProjectiveDynamics_d::updateIterativeJacobiDiff( Vec3d* psa, Vec3d* psb ){
        //printf( "updateIterativeJacobiDiff() \n" );
        const bool bUse_dRHS = true; 
        //const bool bUse_dRHS = false; 
        if(bUse_dRHS){
            updatePD_dRHS( psa, bvec  );    // b = Kd - Ap' = \sum_j{ k_{ij} ( l0_{ij}/l_{ij} - 1 ) ( p_i - p_j )
        }else{
            dotPD       ( psa, bvec0 );     // b0 = Ap0
            updatePD_RHS( psa, bvec  );     // b = Kd + Ip'
            for (int i=0; i<nPoint; i++){ bvec[i].f.sub(bvec0[i]);  }       //  db = b - b0 
        }

        for (int i=0; i<nPoint; i++){ ps_0[i]=psa[i]; psa[i]=Vec3dZero; }   //  dp = p - p0      
        for (int i = 0; i < nSolverIters; i++) {  
            updateJacobi_lin( psa, psb, bvec );
            for (int i=0; i<nPoint; i++){ psa[i]=psb[i]; }
        }
        for (int i=0; i<nPoint; i++){ psb[i].add(ps_0[i]); }   //  p = p0 + dp 
    }

    void ProjectiveDynamics_d::updateIterativeMomentumDiff( Vec3d* psa, Vec3d* psb ){
        const bool bUse_dRHS = true; 
        updatePD_dRHS( psa, bvec  );    // b = Kd - Ap' = \sum_j{ k_{ij} ( l0_{ij}/l_{ij} - 1 ) ( p_i - p_j )
        for (int i=0; i<nPoint; i++){ ps_0[i]=psa[i]; psa[i]=Vec3dZero; }   //  dp = p - p0 , start with zero      
        for (int i = 0; i < nSolverIters; i++) {  
            updateJacobi_lin( psa, psb, bvec );
            double bmix = mixer.get_bmix( i );       //    bmix_k = bmix(k)
            if( (i==0) || (i>=(nSolverIters-1) ) ) bmix = 0.0; // make sure we stop momentum mixing for the last iteration      
            for(int j=0; j<nPoint; j++){ 
                Vec3d p = psb[j]; 
                p.add_mul( linsolve_yy[j], bmix );   //    p_{k+1} = p'_k + bmix d_k
                linsolve_yy[j] = p - psa[j];         //    d_{k+1} = p_{k+1} - p_k
                psa[j]         = p;
            }
        }
        for (int i=0; i<nPoint; i++){ psb[i].add(ps_0[i]); }   //  p = p0 + dp 
    }

    // Here we replace Ap=b   by    A(p-p0) = b-Ap0
    void ProjectiveDynamics_d::updateIterativeExternDiff( Vec3d* psa, Vec3d* psb ){
        dotPD       ( psa, bvec0 );     // b0 = Ap0
        updatePD_RHS( psa, bvec  );     // b = Kd + Ip'
        for (int i=0; i<nPoint; i++){ Quat4d b=bvec[i]; b.f.sub(bvec0[i]); extern_b[i]=(Quat4f)b; }   //  db = b - b0 
        for (int i=0; i<nPoint; i++){ extern_x[i] = Quat4fZero;           }       //  dp = p - p0   
        extern_solve();
        for (int i=0; i<nPoint; i++){ psb[i] = (Vec3d)extern_x[i].f + psa[i]; }   //  p = p0 + dp 
    }

    void ProjectiveDynamics_d::prepare_LinearSystem( bool bRealloc, bool bCholesky, int nNeighMaxLDLT_, bool bDens ){ 
        double dt = this->dt;
        printf( "ProjectiveDynamics_d_d::prepare_LinearSystem() nPoint=%i dt=%g nNeighMaxLDLT_=%i\n", nPoint, dt, nNeighMaxLDLT_ );
        //nNeighMaxLDLT=nNeighMaxLDLT_;
        if(bRealloc)realloc_LinearSystem( bCholesky, nNeighMaxLDLT_, bDens );
        this->dt = dt;
        int n2 = nPoint*nPoint;
        mat2file<int>   ( "PDsparse_inds.log",  nPoint, nNeighMax+1, (int*)   PDsparse.inds, "%5i " );
        mat2file<double>( "PDsparse_vals.log",  nPoint, nNeighMax+1, (double*)PDsparse.vals );
        if(bDens){
            //timeit( "TIME make_PD_Matrix()    t= %g [MTicks]\n", 1e-6, [&](){ make_PD_Matrix(    PDmat,    dt );       });
            if( PDsparse.checkDens( PDmat, 1e-16, true ) ){ printf("ERROR in ProjectiveDynamics_d_d::prepare_LinearSystem() PDsparse does not match PDmat => exit \n"); exit(0); }
        }        
        if( bCholesky ){
            for(int i=0; i<nPoint; i++){  for(int j=0; j<nNeighMaxLDLT; j++){ if(j>=nNeighMax){neighsLDLT[i*nNeighMaxLDLT+j]=-1;}else{ neighsLDLT[i*nNeighMaxLDLT+j]=neighs[i*nNeighMax+j]; };  } }
            bool bSparse = false;
            //bool bSparse = true;
            if(bSparse){
                Lingebra::CholeskyDecomp_LDLT_sparse( PDmat, LDLT_L, LDLT_D, neighsLDLT, nPoint, nNeighMaxLDLT );
                sortNeighs( nPoint, nNeighMaxLDLT, neighsLDLT);
            }else{
                Lingebra::CholeskyDecomp_LDLT( PDmat, LDLT_L, LDLT_D, nPoint );
                Lsparse.fromDense( nPoint, LDLT_L, 1e-300 );
                LsparseT.fromFwdSubT( nPoint, LDLT_L);
            }
            //mat2file<double>( "LDLT_L.log", nPoint,nPoint, LDLT_L );
            Lsparse.fprint_inds("Lsparse_inds.log");
            //Lsparse.fprint_vals("Lsparse_vals.log");
            LsparseT.fprint_inds("LsparseT_inds.log");
            //LsparseT.fprint_vals("LsparseT_vals.log");
            //exit(0);
            double* L_reconstructed  = Lsparse .reconstruct_dense( );
            double* LT_reconstructed = LsparseT.reconstruct_dense( );
            mat2file<double>( "LDLT_L_dense.log", nPoint,nPoint, LDLT_L );
            mat2file<double>( "LDLT_LT_reconstructed.log", nPoint,nPoint, LT_reconstructed );
            mat2file<double>( "LDLT_L_reconstructed.log", nPoint,nPoint,  L_reconstructed );
            delete[] L_reconstructed;
            delete[] LT_reconstructed;
        }


    }

    __attribute__((hot)) 
    void ProjectiveDynamics_d::run_LinSolve(int niter) {
        const int m=3;
        memcpy(ps_cor, points, nPoint * sizeof(Vec3d));
        double dt2 = dt * dt;
        double inv_dt = 1/dt;
        cleanForce();
        for (int iter = 0; iter < niter; iter++) {
            // Evaluate forces (assuming you have a method for this
            // ---- Update Forces
            cleanForce();
            if (user_update){ user_update(dt);}
            for (int i=0;i<nPoint;i++){ 
                forces[i].f.add( getPointForce( i ) );
                ps_pred[i] = points[i].f + vel[i].f*dt + forces[i].f*(dt2/points[i].w); 
            }
            // Apply fixed constraints
            if(kFix) for (int i = 0; i < nPoint; i++) { if (kFix[i] > 1e-8 ) { ps_pred[i] = points[i].f; } }
            // Compute right-hand side
            long t0 = getCPUticks();
            switch( (LinSolveMethod)linSolveMethod ){
                case LinSolveMethod::Jacobi:{
                    //printf( "Jacobi nSolverIters=%i \n", nSolverIters  );
                    updateIterativeJacobi( ps_pred, ps_cor  );
                } break;
                case LinSolveMethod::JacobiDiff:{
                    updateIterativeJacobiDiff( ps_pred, ps_cor );
                } break;
                case LinSolveMethod::MomentumDiff:{
                    updateIterativeMomentumDiff( ps_pred, ps_cor );
                }break;
                case LinSolveMethod::ExternDiff:{
                    updateIterativeExternDiff( ps_pred, ps_cor );
                } break;
                case LinSolveMethod::GaussSeidel:{
                    //printf( "Jacobi nSolverIters=%i \n", nSolverIters  );
                    for (int i=0; i<nPoint; i++){ ps_cor[i]=ps_pred[i]; }
                    updatePD_RHS(ps_cor, bvec );
                    for (int i = 0; i < nSolverIters; i++) {  
                        updateGaussSeidel_lin( ps_cor, bvec ); 
                    }
                } break;
                case LinSolveMethod::JacobiMomentum:
                case LinSolveMethod::GSMomentum: 
                case LinSolveMethod::JacobiFlyMomentum:
                case LinSolveMethod::GSFlyMomentum:
                    updateIterativeMomentum( ps_pred, ps_cor );
                    break;
                case LinSolveMethod::CholeskySparse:{
                    rhs_ProjectiveDynamics(ps_pred, linsolve_b );
                    Lingebra::forward_substitution_sparse           ( nPoint,m,  LDLT_L, (double*)linsolve_b,  (double*)linsolve_yy, neighsLDLT, nNeighMaxLDLT );
                    for (int i=0; i<nPoint; i++){ linsolve_yy[i].mul(1/LDLT_D[i]); } // Diagonal 
                    Lingebra::forward_substitution_transposed_sparse( nPoint,m,  LDLT_L, (double*)linsolve_yy, (double*)ps_cor,      neighsLDLT, nNeighMaxLDLT );
                } break;
                case LinSolveMethod::Cholesky:{
                    rhs_ProjectiveDynamics(ps_pred, linsolve_b );
                    Lsparse.fwd_subs_m( m,  (double*)linsolve_b,  (double*)linsolve_yy );
                    for (int i=0; i<nPoint; i++){ linsolve_yy[i].mul(1/LDLT_D[i]); } // Diagonal 
                    LsparseT.fwd_subs_T_m( m,  (double*)linsolve_yy,  (double*)ps_cor );
                } break;
            }
    
            for (int i=0;i<nPoint;i++) {
                // position-based velocity update
                double vr2 = vel[i].norm2();
                Vec3d v    = ps_cor[i] - points[i].f;
                v.mul(inv_dt);
                //v.mul( sqrt(  vel[i].norm2()/( v.norm2() + 1e-8 ) ) ); // This is unphysicsl
                if(kFix){ if( kFix[i] > 1e-8){ v=Vec3dZero; } }
                vel[i].f = v;
                // update positions
                points[i].f = ps_cor[i];
            }            
            time += dt;
        } // for iter ( time stepping )
    }

#endif
