
#ifndef UFF_h
#define UFF_h
/// @file UFF.h @brief Implements universal forcefield accodring to article J. Am. Chem. Soc. 1992, 114, 25, 10024–10035 @link https://doi.org/10.1021/ja00051a040 [ref] @endlink, or generally any bond-topology forcefield composed of bonds, angles, torsions (proper-dihedrals) and plane-inversions (improper-dihedrals)
/// @ingroup Classical_Molecular_Mechanics

#include "globals.h"

#include <omp.h>
#include "fastmath.h"   // fast math operations
#include "Vec2.h"       // 2D vector
#include "Vec3.h"       // 3D vector
#include "quaternion.h" // quaternions
#include "Forces.h"     // various physical interactions
#include "SMat3.h"             // Symmetric Matrix
#include "molecular_utils.h"   // various molecular utilities
#include "NBFF.h" // Non-Bonded Force Field
#include "PNNonBond.h" // #55 shared CPU PN nonbond (same as MMFFsp3_loc)
#include "GOpt.h"
#include "Buckets.h" // Buckets

//#include "Draw3D.h"  // just for debug

// ========================
// ====       UFF      ====
// ========================
//
//    This is an implementation of Universal Force Field. It was made using MMFFsp3_loc as a template.
//

bool checkVec3Match( Vec3d f, Vec3d f_, const char* label, int iPrint=1 ){
    double l  = f.norm();
    double l_ = f_.norm();
    double r = l/l_;
    double c = f.dot(f_)/(l*l_);
    if(iPrint>0){
        printf( "%s : cos(f,f_)=%g |f|/|f_|=%g \n", label,  c, r );
    }else if(iPrint>1){
        printf( "%s : cos(f,f_)=%g |f|/|f_|=%g | f(%g,%g,%g) f_ref(%g,%g,%g) \n", label,  c, r,  f.x, f.y, f.z, f_.x, f_.y, f_.z );
    }
    return  ( fabs(c-1)<1e-6 ) && ( fabs(r-1)<1e-6 );
}

bool checkVec3Matches( int n, Vec3d* v, Vec3d* v_, const char* label, int iPrint=1 ){
    char strbuf[256];
    bool bMatch = true;
    for(int i=0; i<n; i++){
        sprintf( strbuf, "%s_%i ", label, i );
        checkVec3Match( v[i], v_[i], strbuf, iPrint );
    }
    return bMatch;
}

/// @brief Implements universal forcefield accodring to article J. Am. Chem. Soc. 1992, 114, 25, 10024–10035 @link https://doi.org/10.1021/ja00051a040 [ref] @endlink, or generally any bond-topology forcefield composed of bonds, angles, torsions (proper-dihedrals) and plane-inversions (improper-dihedrals)
/// NOTE (user directive 2026-12-03 — see doc/Tasks/HbondEpair/design_axioms_and_architecture.md):
/// MMFFsp3 is a simplification of this model replacing the costly 4-center terms — proper torsions by pi-pi
/// alignment (Kpp), plane-inversions by pi-sigma orthogonalization (Ksp). Consequently the MMFFsp3 conjugation
/// rule (pi-orbitals on O_3/N_3 adjacent to pi-systems) is NOT needed here — torsions/inversions enforce the
/// same planarity directly. The epair/H-bond correction is a pure nonbonded spherical term, independent of
/// which bonded model is used; porting it here requires only restraint parameters for epairs/sigma holes,
/// no re-derivation.
class UFF : public NBFF { public:

    // === inherited
    //int natoms;            // number of atoms
    //Vec3d *   apos  =0;    // [natoms] // from Atoms
    //Vec3d *  fapos  =0;    // [natoms] // from NBFF
    //Quat4i*  neighs =0;    // [natoms] // from NBFF
    //Quat4i*  neighCell=0;  // [natoms] // from NBFF

    bool bDoBond=true, bDoAngle=true, bDoDihedral=true, bDoInversion=true, bDoAssemble=true;
    int  iDBG_bond   = 0;  // selected DOF ids to trace
    int  iDBG_angle  = 0;
    int  iDBG_dih    = 0;
    int  iDBG_inv    = 0;

    // ---- PN (epair/sigma-hole) metadata — same contract as MMFFsp3_loc; active when idum0 < natoms
    int     idum0=0, ndum=0;
    int     sr_model=0;
    double  SRcut=4.0, sEpairs=1.0;
    int*    epairHost=0;   // [ndum] host atom index per dummy
    int*    atom2orig=0;   // [natoms]
    int*    orig2atom=0;   // [natoms]
    Quat4d* srParams=0;    // [natoms]

    // dimensions of the system
    double Etot, Eb, Ea, Ed, Ei;                          // total, bond, angle, dihedral, inversion energies
    int    _natoms, nbonds, nangles, ndihedrals, ninversions, nf; // number of bonds, angles, dihedrals, inversions, number of force pieces
    int i0dih,i0inv,i0ang,i0bon;
    //Vec3d * vapos __attribute__((aligned(64))) = 0;      // [natoms] velocities of atoms

    Mat3d   invLvec;    // inverse lattice vectors
    double  SubNBTorsionFactor   = 0.0;    // if >0 we subtract torsion energy from non-bonded energy

    // Auxiliary Variables

    Quat4d* hneigh __attribute__((aligned(64))) = 0;  // [natoms*4]     bond vectors (normalized in .xyz=f ) and their inverse length in .w=e
                        //                for each atom and each neighbor (the array in already unrolled)
    // Vec3d * fbon __attribute__((aligned(64))) = 0;  // [nbonds*2]     temporary store of forces on atoms from bonds (before the assembling step)
    // Vec3d * fang __attribute__((aligned(64))) = 0;  // [nangles*3]    temporary store of forces on atoms from bonds (before the assembling step)
    // Vec3d * fdih __attribute__((aligned(64))) = 0;  // [ndihedrals*4] temporary store of forces on atoms from bonds (before the assembling step)
    // Vec3d * finv __attribute__((aligned(64))) = 0;  // [nimpropers*4] temporary store of forces on atoms from bonds (before the assembling step)

    Vec3d * fint __attribute__((aligned(64))) = 0;  // [ndihedrals+nimpropers+nangles*3+nbonds]  temporary store of forces on atoms from bonds (before the assembling step)
    Vec3d * fbon = 0;  // [nbonds      ] store forces from bonds     (before the assembling step) - Note: Maybe we should not use this for bonds, instead we do per-atom loop as in MMFFsp3_loc
    Vec3d * fang = 0;  // [nangles*3   ] store forces from angles    (before the assembling step) - Note: Maybe we should not use this for angles, instead we do per-atom loop as in MMFFsp3_loc
    Vec3d * fdih = 0;  // [ndihedrals*4] store forces from dihedrals (before the assembling step)
    Vec3d * finv = 0;  // [nimpropers*4] store forces from imporper  (before the assembling step)

    // Params
    Quat4i *  neighBs   __attribute__((aligned(64))) = 0; // [natoms]      bond indices for each neighbor
    Vec2i  *  bonAtoms  __attribute__((aligned(64))) = 0; // [nbonds]      bonds atoms
    Vec2d  *  bonParams __attribute__((aligned(64))) = 0; // [nbonds]      bonds parameters
    double *  bonOrders __attribute__((aligned(64))) = 0; // [nbonds]      inferred/input bond orders used to derive bonParams (diagnostic)
    Vec3i  *  angAtoms  __attribute__((aligned(64))) = 0; // [nangles]     angles atoms
    double5*  angParams __attribute__((aligned(64))) = 0; // [nangles]     angles parameters
    Quat4i *  dihAtoms  __attribute__((aligned(64))) = 0; // [ndihedrals]  dihedrals atoms
    Vec3d  *  dihParams __attribute__((aligned(64))) = 0; // [ndihedrals]  dihedrals parameters
    Quat4i *  invAtoms  __attribute__((aligned(64))) = 0; // [ninversions] inversions atoms
    Quat4d *  invParams __attribute__((aligned(64))) = 0; // [ninversions] inversions parameters

    Vec2i * angNgs __attribute__((aligned(64))) = 0; // [nangles]     angles neighbor index
    Vec3i * dihNgs __attribute__((aligned(64))) = 0; // [ndihedrals]  dihedrals neighbor index
    Vec3i * invNgs __attribute__((aligned(64))) = 0; // [ninversions] inversions neighbor index

    /*
    // TBD this can be done on interactions e.g. f from bonds, f from angles...
    Vec3d * fneigh  =0;  // [nnode*4]     temporary store of forces on atoms form neighbors (before assembling step)
    Vec3d * fneighpi=0;  // [nnode*4]     temporary store of forces on pi    form neighbors (before assembling step)
    */

    Buckets a2f; // mapping from atoms to force pieces (bonds, angles, dihedrals, inversions) for fast force assembling

    GOpt* go=0;

    // =========================== Functions

    // reallocate UFF
    void realloc( int natoms_, int nbonds_, int nangles_, int ndihedrals_, int ninversions_ ){

        natoms=natoms_;  _natoms=natoms;
        nbonds=nbonds_;
        nangles=nangles_;
        ndihedrals=ndihedrals_;
        ninversions=ninversions_;
        // ---- For assembly of forces
        nf    = ndihedrals*4+ninversions*4+nangles*3+nbonds;
        i0dih = 0;
        i0inv = i0dih + 4*ndihedrals;
        i0ang = i0inv + 4*ninversions;
        i0bon = i0ang + 3*nangles;

        printf( "UFF::realloc natoms %i nbonds %i nangles %i ndihedrals %i ninversions %i \n", natoms, nbonds, nangles, ndihedrals, ninversions );
        printf( "UFF::realloc nf %i i0dihedrals %i i0inv %i i0ang %i i0bon %i \n", nf, i0dih, i0inv, i0ang, i0bon );

        //nDOFs = natoms*3;
        // _realloc0(  DOFs, nDOFs, (double)NAN );
        // _realloc0( fDOFs, nDOFs, (double)NAN );
        // apos   = (Vec3d*) DOFs;
        // fapos  = (Vec3d*)fDOFs;

        _realloc0( apos    , natoms, Vec3dNAN );
        _realloc0( fapos   , natoms, Vec3dNAN );
        _realloc0( vapos   , natoms, Vec3dNAN );
        bOwnArrays=true; bOwnFapos=true; bOwnVapos=true; bOwnNeighs=true; bOwnNeighCell=true;

        _realloc0( neighs    , natoms,   Quat4iMinusOnes );  // neighbor indices for each atom
        _realloc0( neighBs   , natoms,   Quat4iMinusOnes );  // bond indices for each neighbor
        _realloc0( neighCell , natoms,   Quat4iMinusOnes );  // cell indices for each neighbor
        _realloc0( hneigh    , natoms*4, Quat4dNAN );
        _realloc0( atypes    , natoms,   -1        );
        // ---- Aux
        // NOTE : size is n = ndihedrals*4+ninversions*4+nangles*3+nbonds;    this means that fang and fbon are not nicely aligned in memory (by 64 bytes), this can be a problem for SIMD => we should maybe avoid assembling bonds and angles, instead we should do per-atom loop as in MMFFsp3_loc
        _realloc0( fint, nf, Vec3dNAN );
        fdih=fint + i0dih;
        finv=fint + i0inv;
        fang=fint + i0ang;
        fbon=fint + i0bon;


        //_realloc0( fbon  , nbonds*2,      Vec3dNAN );
        //_realloc0( fang  , nangles*3,     Vec3dNAN );
        //_realloc0( fdih  , ndihedrals*4,  Vec3dNAN );
        //_realloc0( finv  , ninversions*4, Vec3dNAN );
        // ----- Params
        _realloc0( bonAtoms  , nbonds,    Vec2iZero );
        _realloc0( bonParams , nbonds,    Vec2dNAN  );
        _realloc0( bonOrders , nbonds,    (double)NAN );
        _realloc0( angAtoms  , nangles,   Vec3iZero );
        //_realloc0( angParams , nangles,   (double5){(double)NAN,(double)NAN,(double)NAN,(double)NAN,(double)NAN}  );
        _realloc0( angParams , nangles,   double5NAN  );
        _realloc0( dihAtoms  , ndihedrals,  Quat4iZero );
        _realloc0( dihParams , ndihedrals,  Vec3dNAN   );
        _realloc0( invAtoms  , ninversions, Quat4iZero );
        _realloc0( invParams , ninversions, Quat4dNAN  );

        _realloc0( angNgs    , nangles,     Vec2iZero  );
        _realloc0( invNgs    , ninversions, Vec3iZero  );
        _realloc0( dihNgs    , ndihedrals,  Vec3iZero  );

        // PN metadata owned with the UFF arrays (invalidated/rebuilt by next realloc/export)
        _realloc0( epairHost, natoms, -1 );
        _realloc0( atom2orig, natoms, -1 );
        _realloc0( orig2atom, natoms, -1 );
        _realloc0( srParams , natoms, Quat4dZero );
        idum0=natoms; ndum=0;

    }

    // deallocate UFF
    void dealloc(){
        natoms=0;
        nbonds=0;
        nangles=0;
        ndihedrals=0;
        ninversions=0;
        // nDOFs= 0;
        // _dealloc(DOFs );
        // _dealloc(fDOFs);
        if(bOwnArrays){ _dealloc(apos); _dealloc(atypes); }else{ apos=0; atypes=0; }
        if(bOwnFapos ){ _dealloc(fapos); }else{ fapos=0; }
        if(bOwnVapos ){ _dealloc(vapos); }else{ vapos=0; }
        _dealloc(neighs);
        _dealloc(neighCell);
        _dealloc(hneigh);
        _dealloc(fint); // fbon/fang/fdih/finv are interior pointers into fint — do not _dealloc them
        fbon=0; fang=0; fdih=0; finv=0;
        _dealloc(bonAtoms);
        _dealloc(bonParams);
        _dealloc(bonOrders);
        _dealloc(angAtoms);
        _dealloc(angParams);
        _dealloc(dihAtoms);
        _dealloc(dihParams);
        _dealloc(invAtoms);
        _dealloc(invParams);

        _dealloc(angNgs);
        _dealloc(dihNgs);
        _dealloc(invNgs);
        _dealloc(epairHost); _dealloc(atom2orig); _dealloc(orig2atom); _dealloc(srParams);
        idum0=0; ndum=0;
        if(bOwnREQs){ _dealloc(REQs); }else{ REQs=0; }
        if(bOwnPLQs){ _dealloc(PLQs); }else{ PLQs=0; }
        if(bOwnPLQd){ _dealloc(PLQd); }else{ PLQd=0; }
        _dealloc(excl);
        _dealloc(BBs);
        pointBBs.dealloc();
        a2f.dealloc();
        nBBs=0; nf=0; i0dih=0; i0inv=0; i0ang=0; i0bon=0;
        shifts=0; npbc=0; bPBC=false;
        bOwnArrays=true; bOwnFapos=true; bOwnVapos=false; bOwnREQs=false; bOwnPLQs=false; bOwnPLQd=false; bOwnNeighs=true; bOwnNeighCell=true; bOwnShifts=false;

    }

    // set lattice vectors
    void setLvec(const Mat3d& lvec_){ lvec=lvec_; lvec.invert_T_to( invLvec ); }

    /// Opt-in PN nonbonded — same shared evaluator as MMFFsp3_loc (#55); uses UFF buffers (not ffl).
    __attribute__((hot))
    double evalPNNonBond_ex2_atom( int ia ){
        return evalPNNonBond_ex2_atom_shared( ia, natoms, idum0, sr_model, apos, fapos, REQs, srParams, excl, lvec, nPBC, SRcut, sEpairs, alphaMorse, Rdamp );
    }

    /// Same PN config checks as MMFFsp3_loc::validatePNConfig (sr_model, dummy Q=0, excl, srParams).
    void validatePNConfig() const {
        if(sr_model==0) return;
        if(sr_model!=3 && sr_model!=4){ printf("ERROR UFF::validatePNConfig(): unsupported sr_model=%i => Exit()\n", sr_model); exit(EXIT_FAILURE); }
        if(!std::isfinite(SRcut) || SRcut<=0.0){ printf("ERROR UFF::validatePNConfig(): invalid SRcut=%.17g => Exit()\n", SRcut); exit(EXIT_FAILURE); }
        if(!std::isfinite(sEpairs)){ printf("ERROR UFF::validatePNConfig(): non-finite sEpairs=%.17g => Exit()\n", sEpairs); exit(EXIT_FAILURE); }
        if(!std::isfinite(alphaMorse) || alphaMorse<=0.0){ printf("ERROR UFF::validatePNConfig(): invalid alphaMorse=%.17g => Exit()\n", alphaMorse); exit(EXIT_FAILURE); }
        if(!std::isfinite(Rdamp) || Rdamp<0.0){ printf("ERROR UFF::validatePNConfig(): invalid Rdamp=%.17g => Exit()\n", Rdamp); exit(EXIT_FAILURE); }
        if(!srParams){ printf("ERROR UFF::validatePNConfig(): srParams missing => Exit()\n"); exit(EXIT_FAILURE); }
        if(!excl){ printf("ERROR UFF::validatePNConfig(): excl missing => Exit()\n"); exit(EXIT_FAILURE); }
        if(!REQs){ printf("ERROR UFF::validatePNConfig(): REQs missing => Exit()\n"); exit(EXIT_FAILURE); }
        if(idum0<0 || idum0>natoms || ndum<0 || idum0+ndum!=natoms){ printf("ERROR UFF::validatePNConfig(): invalid dummy tail idum0=%i ndum=%i natoms=%i => Exit()\n", idum0, ndum, natoms); exit(EXIT_FAILURE); }
        for(int ia=0; ia<natoms; ia++){
            const Quat4d sr=srParams[ia];
            if(!std::isfinite(sr.x) || !std::isfinite(sr.y) || !std::isfinite(sr.z) || !std::isfinite(sr.w)){ printf("ERROR UFF::validatePNConfig(): non-finite srParams[%i] => Exit()\n", ia); exit(EXIT_FAILURE); }
            if(ia>=idum0){
                if(REQs[ia].z!=0.0){ printf("ERROR UFF::validatePNConfig(): dummy REQ.z[%i]=%.17g is not exactly zero (D4) => Exit()\n", ia, REQs[ia].z); exit(EXIT_FAILURE); }
                if(epairHost){ const int ih=epairHost[ia-idum0]; if(ih<0 || ih>=idum0){ printf("ERROR UFF::validatePNConfig(): invalid epairHost[%i]=%i => Exit()\n", ia-idum0, ih); exit(EXIT_FAILURE); } }
            }
        }
    }

    // ============== Evaluation

    void mapAtomInteractions(){
        a2f.resizeCells( natoms );
        a2f.resizeObjs ( nf     );
        a2f.clean();
        for(int i=0; i<ndihedrals; i++){ const Quat4i& d = dihAtoms[i]; a2f.cellNs[d.x]++; a2f.cellNs[d.y]++; a2f.cellNs[d.z]++; a2f.cellNs[d.w]++; }
        for(int i=0; i<ninversions;i++){ const Quat4i& v = invAtoms[i]; a2f.cellNs[v.x]++; a2f.cellNs[v.y]++; a2f.cellNs[v.z]++; a2f.cellNs[v.w]++; }
        for(int i=0; i<nangles;    i++){ const Vec3i&  a = angAtoms[i]; a2f.cellNs[a.x]++; a2f.cellNs[a.y]++; a2f.cellNs[a.z]++;                    }
        // --- We do not need to map bonds, because we calculate them for all atoms ( i.e. from both sides of the bond )
        //for(int i=0; i<nbonds;     i++){ const Vec2i&  b = bonAtoms[i]; a2f.cellNs[b.y]++;                                                        }
        a2f.updateOffsets();
        for(int i=0; i<ndihedrals; i++){
            const Quat4i& d = dihAtoms[i];
            int i0 = i*4 + i0dih;
            a2f.addToCell( d.x, i0   );
            a2f.addToCell( d.y, i0+1 );
            a2f.addToCell( d.z, i0+2 );
            a2f.addToCell( d.w, i0+3 );
        }
        for(int i=0; i<ninversions;i++){
            const Quat4i& v = invAtoms[i];
            int i0 = i*4 + i0inv;
            a2f.addToCell( v.x, i0   );
            a2f.addToCell( v.y, i0+1 );
            a2f.addToCell( v.z, i0+2 );
            a2f.addToCell( v.w, i0+3 );
        }
        for(int i=0; i<nangles;    i++){
            const Vec3i&  a = angAtoms[i];
            int i0 = i*3 + i0ang;
            a2f.addToCell( a.x, i0   );
            a2f.addToCell( a.y, i0+1 );
            a2f.addToCell( a.z, i0+2 );
        }
        // --- We do not need to map bonds, because we calculate them for all atoms ( i.e. from both sides of the bond )
        // for(int i=0; i<nbonds;     i++){
        //     const Vec2i&  b = bonAtoms[i];
        //     //a2f.addToCell( b.x, i+i0bon );   // this is already done in evalAtomBonds()
        //     a2f.addToCell( b.y, i+i0bon );
        // }
    }

    void makeNeighBs(){
        for(int ia=0; ia<natoms; ia++){
            for(int j=0; j<4; j++){ neighBs[ia].array[j]=-1; neighs[ia].array[j]=-1; };
        }
        for(int ib=0; ib<nbonds; ib++){
            const Vec2i& b = bonAtoms[ib];
            int* ngi  = neighs [b.x].array;
            int* ngj  = neighs [b.y].array;
            int* ngbi = neighBs[b.x].array;
            int* ngbj = neighBs[b.y].array;
            for(int j=0; j<4; j++){ if(ngi[j]<0){ ngi[j]=b.y; ngbi[j]=ib; break; } }
            for(int j=0; j<4; j++){ if(ngj[j]<0){ ngj[j]=b.x; ngbj[j]=ib; break; } }
        }
    };

    void bakeDihedralNeighs(){
        for( int id=0; id<ndihedrals; id++){
            int i = dihAtoms[id].x;
            int j = dihAtoms[id].y;
            int k = dihAtoms[id].z;
            int l = dihAtoms[id].w;
            const int* ingsj = neighs[j].array; // neighbors
            const int* ingsk = neighs[k].array; // neighbors
            //Vec3d  r12, r32;
            //double l12, l32;
            for(int in=0; in<4; in++){
                int ing = ingsj[in];
                if(ing<0) { break; }
                if     (ing==i) {
                    //r12 = hneigh[j*4+in].f;
                    dihNgs[id].x = j*4+in;   // j-i
                }
                else if(ing==k) {
                    //r32 = hneigh[j*4+in].f;
                    dihNgs[id].y = j*4+in;  // j-k
                }
            }
            Vec3d r43;
            double l43;
            for(int in=0; in<4; in++){
                int ing = ingsk[in];
                if(ing<0) { break; }
                if     (ing==l) {
                    //r43 = hneigh[k*4+in].f;
                    dihNgs[id].z = k*4+in; // k-l
                }
            }
        }
    }

    void bakeAngleNeighs(){
        for( int ia=0; ia<nangles; ia++){
            int i = angAtoms[ia].x;
            int j = angAtoms[ia].y;
            int k = angAtoms[ia].z;
            const int*  ings = neighs   [j].array; // neighbors
            //Vec3d  rij, rkj;
            //double lij, lkj;
            for(int in=0; in<4; in++){
                int ing = ings[in];
                if(ing<0) { break; }
                if     (ing==i) {
                    //rij = hneigh[j*4+in].f;
                    //lij = hneigh[j*4+in].e;
                    angNgs[ia].x = j*4+in; // j-i

                }else if(ing==k) {
                    //rkj = hneigh[j*4+in].f;
                    //lkj = hneigh[j*4+in].e;
                    angNgs[ia].y = j*4+in; // j-k
                }
            }
        }
    }

    void bakeInversionNeighs(){
        for(int ii = 0; ii<ninversions; ii++){
            int i = invAtoms[ii].x;
            int j = invAtoms[ii].y;
            int k = invAtoms[ii].z;
            int l = invAtoms[ii].w;
            const int*    ings = neighs   [i].array; // neighbors
            //Vec3d  r21, r31, r41;
            //double l21, l31, l41;
            for(int in=0; in<3; in++){
                int ing = ings[in];
                if     (ing==j) {
                    //r21 = hneigh[i*4+in].f; l21 = 1.0/hneigh[i*4+in].e;
                    invNgs[ii].x = i*4+in; // i-j
                } else if(ing==k) {
                    //r31 = hneigh[i*4+in].f; l31 = 1.0/hneigh[i*4+in].e;
                    invNgs[ii].y = i*4+in; // i-k
                } else if(ing==l) {
                    //r41 = hneigh[i*4+in].f; l41 = 1.0/hneigh[i*4+in].e;
                    invNgs[ii].z = i*4+in; // i-l
                }
            }
        }
    }

    // clear forces on all atoms and other DOFs
    //void cleanForce(){ Etot=0.0; for(int i=0; i<nDOFs; i++){ fDOFs[i]=0.0; } }
    void cleanForce(){
        Etot=0.0;
        for(int i=0; i<natoms;        i++){ fapos[i]=Vec3d{0.0,0.0,0.0}; }
        //for(int i=0; i<nbonds*2;      i++){ fbon [i]=Vec3d{0.0,0.0,0.0}; }
        for(int i=0; i<nangles*3;     i++){ fang [i]=Vec3d{0.0,0.0,0.0}; }
        for(int i=0; i<ndihedrals*4;  i++){ fdih [i]=Vec3d{0.0,0.0,0.0}; }
        for(int i=0; i<ninversions*4; i++){ finv [i]=Vec3d{0.0,0.0,0.0}; }
    }

    // make list of neighbors cell index (in periodic boundary conditions), by going through all periodic images
    void makeNeighCells( const Vec3i nPBC_ ){
        nPBC=nPBC_;
        for(int ia=0; ia<natoms; ia++){
            Quat4i ngC = Quat4i{-1,-1,-1,-1};
            for(int j=0; j<4; j++){
                const int ja = neighs[ia].array[j];
                if( ja<0 )continue;
                const Vec3d d0 = apos[ja] - apos[ia];
                int ipbc =  0;
                int imin = -1;
                double r2min = 1e+300;
                // go through all periodic images and find nearest distance
                for(int iz=-nPBC.z; iz<=nPBC.z; iz++){ for(int iy=-nPBC.y; iy<=nPBC.y; iy++){ for(int ix=-nPBC.x; ix<=nPBC.x; ix++){
                    Vec3d d = d0 + (lvec.a*ix) + (lvec.b*iy) + (lvec.c*iz);
                    double r2 = d.norm2();
                    if(r2<r2min){   // find nearest distance
                        r2min = r2;
                        imin  = ipbc;
                    }
                    ipbc++;
                }}}
                ngC.array[j] = imin;
            }
            neighCell[ia]=ngC; // set neighbor cell index
        }
    }

    // make list of neighbors cell index (in periodic boundary conditions) using precomputed pbc_shifts
    void makeNeighCells( int npbc, Vec3d* pbc_shifts ){
        for(int ia=0; ia<natoms; ia++){
            for(int j=0; j<4; j++){
                int ja = neighs[ia].array[j];
                if( ja<0 )continue;
                const Vec3d d = apos[ja] - apos[ia];
                // ------- Brute Force method
                int imin=-1;
                float r2min = 1.e+300;
                for( int ipbc=0; ipbc<npbc; ipbc++ ){
                    Vec3d shift = pbc_shifts[ipbc];
                    shift.add(d);
                    float r2 = shift.norm2();
                    if(r2<r2min){   // find nearest distance
                        r2min=r2;
                        imin=ipbc;
                    }
                }
                neighCell[ia].array[j] = imin;
            }
        }
    }


    void assembleForcesDebug(bool bbonds, bool bangles, bool bdihedrals, bool binversions){
        printf("UFF::assembleForcesDebug(bonds(%i|%i) angles(%i|%i) dihedrals(%i|%i) inversions(%i|%i) )\n", bbonds,nbonds, bangles, nangles, bdihedrals, ndihedrals, binversions, ninversions );
        if(bbonds){
            // bonds
            for(int i=0; i<nbonds; i++){
                printf("bond[%i]\n",i);
                //int ia1 = bonAtoms[i].x;
                int ia2 = bonAtoms[i].y;
                //fapos[ia1].add( fbon[i*2] );
                fapos[ia2].add( fbon[i*2+1] );
            }
        }
        if(bangles){
            // angles
            for(int i=0; i<nangles; i++){
                printf("angle[%i]\n",i);
                int ia1 = angAtoms[i].x;
                int ia2 = angAtoms[i].y;
                int ia3 = angAtoms[i].z;
                fapos[ia1].add( fang[i*3] );
                fapos[ia2].add( fang[i*3+1] );
                fapos[ia3].add( fang[i*3+2] );
            }
        }
        if(bdihedrals){
            // dihedrals
            for(int i=0; i<ndihedrals; i++){
                printf("dihedral[%i]\n",i);
                int ia1 = dihAtoms[i].x;
                int ia2 = dihAtoms[i].y;
                int ia3 = dihAtoms[i].z;
                int ia4 = dihAtoms[i].w;
                fapos[ia1].add( fdih[i*4] );
                fapos[ia2].add( fdih[i*4+1] );
                fapos[ia3].add( fdih[i*4+2] );
                fapos[ia4].add( fdih[i*4+3] );
            }
        }
        if(binversions){
            // inversions
            for(int i=0; i<ninversions; i++){
                printf("inversion[%i]\n",i);
                int ia1 = invAtoms[i].x;
                int ia2 = invAtoms[i].y;
                int ia3 = invAtoms[i].z;
                int ia4 = invAtoms[i].w;
                fapos[ia1].add( finv[i*4] );
                fapos[ia2].add( finv[i*4+1] );
                fapos[ia3].add( finv[i*4+2] );
                fapos[ia4].add( finv[i*4+3] );
            }
        }
        printf("UFF::assembleForcesDebug() DONE\n");
    }

    __attribute__((hot))
    void assembleForces(){
        // Deprecated, perhaps not working, not sure why
        printf("UFF::assembleForces() bDoBond %i bDoAngle %i bDoDihedral %i bDoInversion %i\n", bDoBond, bDoAngle, bDoDihedral, bDoInversion);
        // NOTE: this is not parallelized ( wee need somethig which loops over atoms otherwise we would need atomic add )
        //printf("assembleForces() bonds %i \n" , nbonds );
        if(bDoBond)for(int i=0; i<nbonds; i++){
            //int ia1 = bonAtoms[i].x;
            int ia2 = bonAtoms[i].y;
            printf("assembleForces() bonds i %i ia2 %i fbon %+12.6e \n", i, ia2, fbon[i] );
            //fapos[ia1].add( fbon[i*2] );  // this is already done in evalAtomBonds()
            fapos[ia2].add( fbon[i] );
        }
        // angles
        //printf("assembleForces() angles %i \n" , nangles );
        if(bDoAngle)for(int i=0; i<nangles; i++){
            const int i3 = i*3;
            const Vec3i ii = angAtoms[i];
            //printf("assembleForces() angles %i = %i \n", i, i3+2+i0ang );
            fapos[ii.x].add( fang[i3  ] );
            fapos[ii.y].add( fang[i3+1] );
            fapos[ii.z].add( fang[i3+2] );
        }
        // dihedrals
        //printf("assembleForces() dihedrals %i \n" , ndihedrals );
        if(bDoDihedral)for(int i=0; i<ndihedrals; i++){
            const int i4 = i*4;
            const Quat4i ii = dihAtoms[i];
            //printf("assembleForces() dihedrals[%i] = %i \n", i, i4+3+i0dih );
            fapos[ii.x].add( fdih[i4  ] );
            fapos[ii.y].add( fdih[i4+1] );
            fapos[ii.z].add( fdih[i4+2] );
            fapos[ii.w].add( fdih[i4+3] );
        }
        // inversions
        //printf("assembleForces() inversions %i \n" , ninversions );
        if(bDoInversion)for(int i=0; i<ninversions; i++){
            const int i4 = i*4;
            const Quat4i ii = invAtoms[i];
            //printf("assembleForces() inversions[%i] = %i \n", i, i4+3+i0inv );
            fapos[ii.x].add( finv[i4  ] );
            fapos[ii.y].add( finv[i4+1] );
            fapos[ii.z].add( finv[i4+2] );
            fapos[ii.w].add( finv[i4+3] );
        }
        printf("UFF::assembleForces() DONE\n");
    }

    void printForcePieces(){
        printf("printForcePieces()\n");
        int j = 0;
        printf("assembleForces() dihedrals %i \n" , ndihedrals );
        for(int i=0; i<ndihedrals; i++){
            printf("printForcePieces() dihedrals[%i,%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
            printf("printForcePieces() dihedrals[%i,%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
            printf("printForcePieces() dihedrals[%i,%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
            printf("printForcePieces() dihedrals[%i,%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
        }
        printf("assembleForces() inversions %i \n" , ninversions );
        for(int i=0; i<ninversions; i++){
            printf("printForcePieces() inversions[%i,%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
            printf("printForcePieces() inversions[%i,%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
            printf("printForcePieces() inversions[%i,%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
            printf("printForcePieces() inversions[%i,%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
        }
        printf("assembleForces() angles %i \n" , nangles );
        for(int i=0; i<nangles; i++){
            printf("printForcePieces() angles[%i,%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
            printf("printForcePieces() angles[%i,%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
            printf("printForcePieces() angles[%i,%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
        }
        printf("assembleForces() bonds %i \n" , nbonds );
        for(int i=0; i<nbonds; i++){
            printf("printForcePieces() bonds[%i=%i] f(%g,%g,%g) \n", i, j, fint[j].x, fint[j].y, fint[j].z ); j++;
        }
        printf("printForcePieces() DONE\n");
    }

    __attribute__((hot))
    void assembleAtomForce(const int ia){

        if( (idebug> 0) && (ia==iDBG_bond) ){
            // Dump per-atom mapping and current fapos before assembly
            printf("CPU assembleAtomForce() ia=%3d natoms=%3d\n", ia, natoms);
            printf("CPU A2F TABLE natoms=%3d\n", natoms);
            for(int ia=0; ia<natoms; ia++){
                const int off = a2f.cellI0s[ia];
                const int cnt = a2f.cellNs[ia];
                const Vec3d f = fapos[ia];
                printf("CPU A2F ia=%3d f=(% .6e % .6e % .6e) off=%6d cnt=%4d idxs:", ia, f.x, f.y, f.z, off, cnt);
                for(int k=0;k<cnt;k++){ int j = a2f.cell2obj[off+k]; printf(" %d", j); }
                printf("\n");
            }
            // Dump fint components grouped per atom via mapping
            printf("CPU FINT BY ATOM natoms=%3d\n", natoms);
            for(int ia=0; ia<natoms; ia++){
                const int off = a2f.cellI0s[ia];
                const int cnt = a2f.cellNs[ia];
                printf("CPU FINT ia=%3d:", ia);
                for(int k=0;k<cnt;k++){
                    int j = a2f.cell2obj[off+k];
                    const Vec3d v = fint[j];
                    printf(" [%3d](% .6e % .6e % .6e)", j, v.x, v.y, v.z);
                }
                printf("\n");
            }
        }
        int i0  = a2f.cellI0s[ia];
        int i1  = i0 + a2f.cellNs[ia];
        Vec3d f = fapos[ia];
        for(int i=i0; i<i1; i++){
            int j = a2f.cell2obj[i];
            //Vec3d fi = fint[j];
            //f.add(fi);
            f.add( fint[j] );
        }
        fapos[ia] = f;
    }

    __attribute__((hot))
    void assembleAtomsForces(){
        //printf("UFF::assembleAtomsForces() \n");
        for(int ia=0; ia<natoms; ia++){ assembleAtomForce(ia); }
        //printf("UFF::assembleAtomsForces() DONE\n");
    }

    __attribute__((hot))
    inline double evalAtomBonds(const int ia, const double R2damp, const double Fmax2){
        //printf("UFF::evalAtomBonds(%i) ings{%i,%i,%i,%i} inbs{%i,%i,%i,%i} ingC{%i,%i,%i,%i} \n", ia,   neighs[ia].x,neighs[ia].y,neighs[ia].z,neighs[ia].w,  neighBs[ia].x,neighBs[ia].y,neighBs[ia].z,neighBs[ia].w,   neighCell[ia].x,neighCell[ia].y,neighCell[ia].z,neighCell[ia].w );
        double E=0.0;
        const Vec3d   pa   = apos     [ia];
        const Quat4d& REQi = REQs     [ia];
        const int*    ings = neighs   [ia].array; // neighbors
        const int*    ingC = neighCell[ia].array; // neighbors cell index
        const int*    inbs = neighBs  [ia].array; // neighbors bond index
        for(int in=0; in<4; in++){
            const int ing = ings[in];
            //printf("UFF::evalAtomBonds(%i) ing %i\n", ia, ing);
            if(ing<0) break;
            // --- Bond vectors
            const int inn=ia*4+in;
            const Vec3d pi = apos[ing];
            Vec3d dp;
            dp.set_sub( pi, pa );
            // Periodic Boundary Conditions
            if(bPBC){
                if(shifts){ // if we have bond shifts vectors we use them
                    int ipbc = ingC[in];
                    dp.add( shifts[ipbc] );
                }else{ // if we don't have bond shifts vectors we use lattice vectors
                    Vec3i g  = invLvec.nearestCell( dp );
                    Vec3d sh = lvec.a*(double)g.x + lvec.b*(double)g.y + lvec.c*(double)g.z;
                    dp.add( sh );
                }
            }
            const double l = dp.norm();
            hneigh[inn].f.set_mul( dp, 1.0/l );
            hneigh[inn].e = 1.0/l;
            // --- Bond Energy
            //if(ing<ia) continue; // avoid double computing - NOTE: but we do double computing (in order to make it better parallelizable)
            //int ib;
            // ToDo: this should be optimized !!!!!!!!!!!!!!!!
            // for(int i=0; i<nbonds; i++){
            //     if( ( bonAtoms[i].x == ia && bonAtoms[i].y == ing ) || ( bonAtoms[i].y == ia && bonAtoms[i].x == ing ) ) { ib = i; break; }
            // }
            const int   ib  = inbs[in];
            const Vec2d par = bonParams[ib];
            const double dl = l-par.y;
            if(!bDoBond) continue; // hneigh unit vectors above must still be computed for angles; bond energy/force respect the switch
            E += 0.5*par.x*dl*dl; // half-share: per-atom loop counts each bond twice (same convention as evalLJQs_atom_omp)
            const double fr = 2.0*par.x*dl; // force magnitude along unit h
            Vec3d f; f.set_mul( dp, fr*hneigh[inn].e );

            double Enb_loc = 0.0;
            if(bSubtractBondNonBond){ // This is not a debug print, but a conditional calculation
                const Quat4d& REQj  = REQs[ing];
                const Quat4d  REQij = _mixREQ(REQi,REQj);
                Vec3d fnb;
                Enb_loc = getLJQH( dp, fnb, REQij, R2damp );
                E -= 0.5*Enb_loc;  // half-share: pair counted from both atoms
                if(bClampNonBonded)[[likely]] { clampForce( fnb, Fmax2 ); }
                f.sub( fnb );
            }

            // CPU per-DOF concise debug print
            if(idebug > 2){
                if( ib == iDBG_bond ){
                    const Vec2i aij = bonAtoms[ib];
                    const Vec3d fi = f;
                    const Vec3d fj = f*-1.0;
                    printf("CPU BOND %3d : ia=%3d ja=%3d  k=% .4e l0=% .4e  l=% .4e dl=% .4e  fr=% .4e  Enb=% .4e  fi=(% .4e % .4e % .4e)  fj=(% .4e % .4e % .4e)  E=% .4e\n",
                           ib, aij.x, aij.y,
                           par.x, par.y, l, dl, fr, Enb_loc,
                           fi.x,fi.y,fi.z,
                           fj.x,fj.y,fj.z,
                           (E));
                }
            }

            // //E+= evalBond( h.f, l-bL[i], bK[i], f1 );
            // if(bSubtractBondNonBond) [[likely]] { // subtract non-bonded interactions between atoms which have common neighbor
            //     Vec3d fij=Vec3dZero;
            //     //Quat4d REQij; combineREQ( REQs[ing],REQs[jng], REQij );
            //     Quat4d REQij = _mixREQ(REQs[ia],REQs[ing]);  // combine van der Waals parameters for the pair of atoms
            //     Vec3d dp = h.f*l;
            //     E -= getLJQH( dp, fij, REQij, R2damp ); // subtract non-bonded interactions
            //     if(bClampNonBonded)[[likely]] { clampForce( fij, Fmax2 ); }
            //     //if(ia==ia_DBG)printf( "ffl:LJQ[%i|%i,%i] r=%g REQ(%g,%g,%g) fij(%g,%g,%g)\n", ia,ing,jng, dp.norm(), REQij.x,REQij.y,REQij.z, fij.x,fij.y,fij.z );
            //     //bErr|=ckeckNaN( 1,3, (double*)&fij, [&]{ printf("atom[%i]fLJ2[%i,%i]",ia,i,j); } );
            //     f1.sub(fij);
            //     //printf( "ffl:SubtractBondNonBond[%i|%i] r=%g fij(%g,%g,%g) REQ(%g,%g,%g)\n", ia,ing, dp.norm(), fij.x,fij.y,fij.z,  REQij.x,REQij.y,REQij.z);
            // }
            //fbs[i].sub(f1);  fa.add(f1);

            //fbon[ib*2  ]=f; // force on atom i
            //f.mul(-1.0);
            //fbon[ib*2+1]=f;
            //fbon [ib]=f*-1.;
            fapos[ia].add(f);
            //f.mul(-1.0); fbon[ib]=f; // should we do this ?   if we commented out if(ing<ia) continue; we don't need this
            // TBD exclude non-bonded interactions between 1-2 neighbors
        }
        return E;
    }
    __attribute__((hot))
    double evalBonds(){
        //printf("UFF::evalBonds() \n");
        double E=0.0;
        const double R2damp = Rdamp*Rdamp;
        const double Fmax2  = FmaxNonBonded*FmaxNonBonded;
        if(idebug > 0){
            printf("CPU evalBonds natoms=%d nbonds=%d i0bon=%d Rdamp=% .6e Fmax=% .6e bSubtractBondNonBond=%d bClampNonBonded=%d iDBG=%d\n", natoms, nbonds, i0bon, Rdamp, FmaxNonBonded, bSubtractBondNonBond, bClampNonBonded, iDBG_bond );
            printf("CPU ATOM-TABLE   ia   ng   ngC   [k,l]... \n");
            //if(N>64) N=64;
            //for(int ib=0; ib<N; ++ib){ Vec2i a=bonAtoms[ib]; Vec2d p=bonParams[ib]; printf("CPU BOND ib=%3d ia=%3d ja=%3d % .4e % .4e\n", ib, a.x, a.y, p.x, p.y); }
            for (int ia=0; ia<natoms; ++ia){
                Quat4i ng = neighs[ia];
                Quat4i ngC= neighCell[ia];
                printf("CPU ATOM %3d : ng={%2d,%2d,%2d,%2d} ngC={%2d,%2d,%2d,%2d} pos{%8.4f,%8.4f,%8.4f} ", ia, ng.x, ng.y, ng.z, ng.w, ngC.x, ngC.y, ngC.z, ngC.w, apos[ia].x, apos[ia].y, apos[ia].z);
                for(int in=0; in<4; ++in){
                    int ing = ng.array[in];
                    if(ing<0) break;
                    // bond params
                    Vec2d bp = bonParams[neighBs[ia].array[in]]; // neighBs = bond indices (ing is ATOM index => OOB)
                    printf(" k,l[%i](%8.4f,%8.4f)", in, bp.x, bp.y);
                }
                printf("\n");
            }
            printf("CPU evalBonds().eval \n");
        }
        for(int ia=0; ia<natoms; ia++){
            E += evalAtomBonds(ia, R2damp, Fmax2 );
        }
        return E;
    }
    __attribute__((hot))
    inline double evalAngle_Prokop( const int ia, const double R2damp, const double Fmax2 ){
        const Vec2i  ngs = angNgs[ia];
        const Quat4d qij = hneigh[ngs.x];  // ji
        const Quat4d qkj = hneigh[ngs.y];  // jk
        // ---- Angle ( cos, sin )
        const Vec3d  h = qij.f + qkj.f;
        const double c = 0.5*(h.norm2()-2.0);
        const Vec2d  cs{ c, sqrt(1.0-c*c+1e-14) };
        const double inv_sin = 1.0/cs.y;
        const double5 par    = angParams[ia];
        // ---- Energy & Force Fourier
        //double E = par.k * ( par.c0 + par.c1*cs.x +     par.c2*cs2.x         +     par.c3*cs3.x         );
        //double f = par.k * (          par.c1      + 2.0*par.c2*cs2.y*inv_sin + 3.0*par.c3*cs3.y*inv_sin );
        double E  = par.c0 + par.c1*cs.x;  // BUGFIX: c1*cos(theta) term was missing (f had it, E did not)
        double f  = par.c1;
        Vec2d csn = cs;
        csn.mul_cmplx(cs);
        E += par.c2*csn.x;
        f += par.c2*csn.y*inv_sin*2.0;
        csn.mul_cmplx(cs);
        E += par.c3*csn.x;
        f += par.c3*csn.y*inv_sin*3.0;
        E *= par.k;
        f *= par.k;
        // --- Force Vectors
        const double fi  = f*qij.w;
        const double fk  = f*qkj.w;
        const double fic = fi*c;
        const double fkc = fk*c;
        Vec3d fpi; fpi.set_lincomb(  fic,    qij.f, -fi,     qkj.f );
        Vec3d fpk; fpk.set_lincomb( -fk,     qij.f,  fkc,    qkj.f );
        Vec3d fpj; fpj.set_lincomb(  fk-fic, qij.f,  fi-fkc, qkj.f );
        const int i3=ia*3;

        double Enb = 0.0;
        // TBD exclude non-bonded interactions between 1-3 neighbors
        if(bSubtractAngleNonBond){
            const Vec3i ijk = angAtoms[ia];
            const Quat4d  REQij = _mixREQ( REQs[ijk.x], REQs[ijk.z]);
            Vec3d fnb;
            //Vec3d dp = apos[ijk.x]-apos[ijk.z];   //  There may be problem in PBC
            Vec3d dp; dp.set_lincomb( (1./qij.w), qij.f, (-1./qkj.w), qkj.f );
            Enb = getLJQH( dp, fnb, REQij, R2damp );
            E  -= Enb;
            if(bClampNonBonded)clampForce( fnb, Fmax2 );
            fpi.add( fnb );
            fpk.sub( fnb );
        }

        fang[i3  ]=fpi;
        fang[i3+1]=fpj;
        fang[i3+2]=fpk;

        if( (idebug > 0) && (ia==iDBG_angle) ){
            const Vec3i ijk = angAtoms[ia];
            double theta = acos( clamp(c, -1.0, 1.0) );
            printf("CPU ANGL %3d : ia=%3d ja=%3d ka=%3d  K=% .4e c0=% .4e c1=% .4e c2=% .4e c3=% .4e  theta=% .4e  Enb=% .4e  fi=(% .4e % .4e % .4e)  fj=(% .4e % .4e % .4e)  fk=(% .4e % .4e % .4e)  E=% .4e\n",
                   ia, ijk.x, ijk.y, ijk.z,
                   par.k, par.c0, par.c1, par.c2, par.c3,
                   theta, Enb,
                   fpi.x,fpi.y,fpi.z,
                   fpj.x,fpj.y,fpj.z,
                   fpk.x,fpk.y,fpk.z,
                   E);
        }
        // TBD exclude non-bonded interactions between 1-3 neighbors
        // { // Debug Draw
        //     glColor3f(1.0,0.0,1.0);
        //     const Vec3i ijk = angAtoms[id];
        //     const Vec3d pi = apos[ijk.x];
        //     const Vec3d pj = apos[ijk.y];
        //     const Vec3d pk = apos[ijk.z];
        //     Draw3D::drawArrow( pi, pi+fpi, 0.03 );
        //     Draw3D::drawArrow( pj, pj+fpj, 0.03 );
        //     Draw3D::drawArrow( pk, pk+fpk, 0.03 );
        //     //glColor3f(0.0,0.0,1.0); Draw3D::drawArrow( pj, pj+qij.f*(1/qij.w), 0.03 );
        //     //glColor3f(1.0,0.0,0.0); Draw3D::drawArrow( pj, pj+qkj.f*(1/qkj.w), 0.03 );
        //     //Draw3D::drawArrow( pk, pk+fpk, 0.03 );
        // }


        return E;
    }
    __attribute__((hot))
    inline double evalAngle_Paolo( const int ia, const double R2damp, const double Fmax2 ){
        int i = angAtoms[ia].x;
        int j = angAtoms[ia].y;
        int k = angAtoms[ia].z;
        const int*    ings = neighs   [j].array; // neighbors
        Vec3d  rij, rkj;
        double lij, lkj;
        for(int in=0; in<4; in++){
            int ing = ings[in];
            if(ing<0) { break; }
            if     (ing==i) { rij = hneigh[j*4+in].f; lij = hneigh[j*4+in].e; }
            else if(ing==k) { rkj = hneigh[j*4+in].f; lkj = hneigh[j*4+in].e; }
        }
        Vec3d h;
        h.set_add( rij, rkj );
        double cos = 0.5*(h.norm2()-2.0);
        double sin = sqrt(1.0-cos*cos+1e-14); // must be positive number !!!
        Vec2d cs{cos,sin};
        Vec2d cs2{cos,sin};
        cs2.mul_cmplx(cs);
        Vec2d cs3{cos,sin};
        cs3.mul_cmplx(cs2);
        double5 par = angParams[ia];
        double E    = par.k * ( par.c0 + par.c1*cs.x +     par.c2*cs2.x      +     par.c3*cs3.x      );
        double fact = par.k * (          par.c1      + 2.0*par.c2*cs2.y/cs.y + 3.0*par.c3*cs3.y/cs.y );
        Vec3d vec_i, vec_k;
        vec_i.set_mul(rij,cs.x);
        vec_i.set_sub(vec_i,rkj);
        vec_k.set_mul(rkj,cs.x);
        vec_k.set_sub(vec_k,rij);
        Vec3d fpi = vec_i*(fact*lij);
        Vec3d fpk = vec_k*(fact*lkj);
        Vec3d fpj = (fpi + fpk)*(-1.0);

        // TBD exclude non-bonded interactions between 1-3 neighbors
        if(bSubtractAngleNonBond){
            const Vec3i ijk = angAtoms[ia];
            const Quat4d  REQij = _mixREQ( REQs[ijk.x], REQs[ijk.z]);
            Vec3d fnb;
            //Vec3d dp = apos[ijk.x]-apos[ijk.z];   //  There may be problem in PBC
            Vec3d dp; dp.set_lincomb( (1./lij), rij, (-1./lkj), rkj );
            E -= getLJQH( dp, fnb, REQij, R2damp );
            if(bClampNonBonded)clampForce( fnb, Fmax2 );
            fpi.add( fnb );
            fpk.sub( fnb );
        }

        fang[ia*3]  =fpi;
        fang[ia*3+2]=fpk;
        fang[ia*3+1]=fpj;
        // { // Debug Draw
        //     glColor3f(0.0,1.0,0.0);
        //     const Vec3i ijk = angAtoms[id];
        //     const Vec3d pi = apos[ijk.x];
        //     const Vec3d pj = apos[ijk.y];
        //     const Vec3d pk = apos[ijk.z];
        //     Draw3D::drawArrow( pi, pi+fpi, 0.03 );
        //     Draw3D::drawArrow( pj, pj+fpj, 0.03 );
        //     Draw3D::drawArrow( pk, pk+fpk, 0.03 );
        // }

        return E;
    }
    __attribute__((hot))
    double evalAngles(){
        //printf("UFF::evalAngles() \n");
        double E=0.0;
        const double R2damp = Rdamp*Rdamp;
        const double Fmax2  = FmaxNonBonded*FmaxNonBonded;
        if(idebug > 0){
            printf("CPU evalAngles() nangles=%d i0ang=%d Rdamp=% .6e Fmax=% .6e bSubtractAngleNonBond=%d iDBG=%d\n", nangles, i0ang, Rdamp, FmaxNonBonded, (int)bSubtractAngleNonBond, iDBG_angle);
            printf("CPU ANG-TABLE  id   ia   ja   ka            K          c0          c1          c2          c3\n");
            int N=nangles; if(N>64)N=64;
            for(int i=0;i<N;i++){
                Vec3i a=angAtoms[i];
                double5 p=angParams[i];
                printf("CPU ANG %3d : ia=%3d ja=%3d ka=%3d  K=% .4e c0=% .4e c1=% .4e c2=% .4e c3=% .4e\n", i, a.x,a.y,a.z, p.k,p.c0,p.c1,p.c2,p.c3);
            }
            printf("CPU evalAngles().eval \n");
        }
        for( int ia=0; ia<nangles; ia++){
            E+= evalAngle_Prokop(ia, R2damp, Fmax2 );
            //E+= evalAngle_Paolo(ia, R2damp, Fmax2 );
        }
        return E;
    }

    // ====================== Dihedrals
    __attribute__((hot))
    double evalDihedral_Prokop( const int id, const bool bSubNonBond, const double R2damp, const double Fmax2 ){
        //double E=0.0;
        const Vec3i ngs = dihNgs[id];   // {ji, jk, kl}
        const Quat4d q12 =    hneigh[ngs.x];  // ji
        const Quat4d q32 =    hneigh[ngs.y];  // jk
        const Quat4d q43 =    hneigh[ngs.z];  // kl
        // --- normals
        Vec3d n123; n123.set_cross( q12.f, q32.f );   //  |n123| = sin( r12, r32 )
        Vec3d n234; n234.set_cross( q43.f, q32.f );   //  |n234| = sin( r43, r32 )
        const double il2_123 = 1/n123.norm2();        //  il2_123 =  1/ ( sin( r12, r32 ) )^2
        const double il2_234 = 1/n234.norm2();        //  il2_234 =  1/ ( sin( r43, r32 ) )^2
        const double inv_n12 = sqrt(il2_123*il2_234); //  inv_n12 =  1/ ( sin( r12, r32 ) * sin( r43, r32 ) )
        // --- Energy
        const Vec2d cs{
             n123.dot(n234 )*inv_n12,
            -n123.dot(q43.f)*inv_n12
        };
        Vec2d csn = cs;
        const Vec3d par = dihParams[id];
        const int n = (int)par.z;
        for(int i=1; i<n; i++){ csn.mul_cmplx(cs); }
        double E  =  par.x * ( 1.0 + par.y * csn.x );
        // --- Force on end atoms
        const double f = -par.x * par.y * par.z * csn.y;
        Vec3d fp1; fp1.set_mul(n123,-f*il2_123*q12.w );
        Vec3d fp4; fp4.set_mul(n234, f*il2_234*q43.w );
        // --- Recoil forces on axis atoms
        const double c123   = q32.f.dot(q12.f)*(q32.w/q12.w);
        const double c432   = q32.f.dot(q43.f)*(q32.w/q43.w);
        Vec3d fp3; fp3.set_lincomb( -c123,   fp1, -c432-1., fp4 );   // from condition torq_p2=0  ( conservation of angular momentum )
        Vec3d fp2; fp2.set_lincomb( +c123-1, fp1, +c432   , fp4 );   // from condition torq_p3=0  ( conservation of angular momentum )

        double Enb = 0.0;
        if(bSubNonBond){
            const Quat4i ijkl  = dihAtoms[id];
            const Quat4d REQij = _mixREQ( REQs[ijkl.x], REQs[ijkl.w]);
            Vec3d fnb;
            //Vec3d dp = apos[ijkl.x]-apos[ijkl.w];   //  There may be problem in PBC
            Vec3d dp; dp.set_lincomb( (1./q12.w), (-1./q43.w), (-1./q32.w), q12.f, q43.f, q32.f );
            Enb = getLJQH( dp, fnb, REQij, R2damp );
            E  -= Enb;
            if(bClampNonBonded)clampForce( fnb, Fmax2 );
            fnb.mul( SubNBTorsionFactor );
            fp1.add( fnb );
            fp4.sub( fnb );
        }

        const int i4=id*4;
        fdih[i4  ]=fp1;
        fdih[i4+1]=fp2;
        fdih[i4+2]=fp3;
        fdih[i4+3]=fp4;

        // { // Debug Draw
        //     glColor3f(1.0,0.0,0.0);
        //     const Quat4i ijkl = dihAtoms[id];
        //     const Vec3d p1 = apos[ijkl.x];
        //     const Vec3d p2 = apos[ijkl.y];
        //     const Vec3d p3 = apos[ijkl.z];
        //     const Vec3d p4 = apos[ijkl.w];
        //     Draw3D::drawArrow( p1, p1+fp1, 0.1 );
        //     Draw3D::drawArrow( p2, p2+fp2, 0.1 );
        //     Draw3D::drawArrow( p3, p3+fp3, 0.1 );
        //     Draw3D::drawArrow( p4, p4+fp4, 0.1 );
        // }
        if( (idebug > 0) && (id==iDBG_dih) ){
            const Quat4i ijkl  = dihAtoms[id];
            double cphi = clamp( n123.dot(n234)*inv_n12, -1.0, 1.0 );
            double phi = acos(cphi);
            printf("CPU DIH %4d : ia=%3d ja=%3d ka=%3d la=%3d  V=% .4e d=% .4e n=% .3f  phi=% .4e  Enb=% .4e  fi=(% .4e % .4e % .4e)  fj=(% .4e % .4e % .4e)  fk=(% .4e % .4e % .4e)  fl=(% .4e % .4e % .4e)  E=% .4e\n",
                   id, ijkl.x, ijkl.y, ijkl.z, ijkl.w,
                   par.x, par.y, par.z,
                   phi, Enb,
                   fp1.x,fp1.y,fp1.z,
                   fp2.x,fp2.y,fp2.z,
                   fp3.x,fp3.y,fp3.z,
                   fp4.x,fp4.y,fp4.z,
                   E);
        }
        return E;
    }
    __attribute__((hot))
    double evalDihedral_Prokop_Old( const int id, const bool bSubNonBond, const double R2damp, const double Fmax2 ){
        //double E=0.0;
        const Quat4i ijkl = dihAtoms[id];
        const Vec3d p2  = apos[ijkl.y];
        const Vec3d p3  = apos[ijkl.z];
        const Vec3d r32 = p3-p2;
        const Vec3d r12 = apos[ijkl.x]-p2;
        const Vec3d r43 = apos[ijkl.w]-p3;
        Vec3d n123; n123.set_cross( r12, r32 );  //  |n123| = |r12| |r32| * sin( r12, r32 )
        Vec3d n234; n234.set_cross( r43, r32 );  //  |n234| = |r43| |r32| * sin( r43, r32 )

        // ===== Prokop's
        const double l32     = r32   .norm ();   // we can avoid this sqrt() if we read it from hneigh
        const double il2_123 = 1/n123.norm2();   //  il2_123 =  1/ (   |r12| |r32| * sin( r12, r32 ) )^2
        const double il2_234 = 1/n234.norm2();   //  il2_234 =  1/ (   |r43| |r32| * sin( r43, r32 ) )^2
        const double inv_n12 = sqrt(il2_123*il2_234); // inv_n12 = 1/ ( |r12| |r32| * sin( r12, r32 ) * |r43| |r32| * sin( r43, r32 ) )
        // --- Energy
        const Vec2d cs{
             n123.dot(n234)*inv_n12     ,
            -n123.dot(r43 )*inv_n12*l32
        };
        Vec2d csn = cs;
        Vec3d par = dihParams[id];
        const int n = (int)par.z;
        for(int i=1; i<n; i++){ csn.mul_cmplx(cs); }
        double E  =  par.x * ( 1.0 + par.y * csn.x );
        // --- Force on end atoms
        double f = -par.x * par.y * par.z * csn.y;
        f*=l32;
        Vec3d fp1; fp1.set_mul(n123,-f*il2_123 );
        Vec3d fp4; fp4.set_mul(n234, f*il2_234 );
        // --- Recoil forces on axis atoms
        double il2_32 = -1/(l32*l32);
        double c123   = r32.dot(r12)*il2_32;
        double c432   = r32.dot(r43)*il2_32;
        Vec3d fp3; fp3.set_lincomb(  c123,   fp1,  c432-1., fp4 );   // from condition torq_p2=0  ( conservation of angular momentum )
        Vec3d fp2; fp2.set_lincomb( -c123-1, fp1, -c432   , fp4 );   // from condition torq_p3=0  ( conservation of angular momentum )
        //Vec3d fp2_ = (fp1_ + fp4_ + fp3_ )*-1.0;                   // from condition ftot=0     ( conservation of linear  momentum )
        //Vec3d fp3_ = (fp1_ + fp4_ + fp2_ )*-1.0;                   // from condition ftot=0     ( conservation of linear  momentum )

        if(bSubNonBond){
            const Quat4i ijkl  = dihAtoms[id];
            const Quat4d REQij = _mixREQ( REQs[ijkl.x], REQs[ijkl.w]);
            Vec3d fnb;
            Vec3d dp = apos[ijkl.w] - apos[ijkl.x];   //  There may be problem in PBC
            //Vec3d dp; dp.set_lincomb( (1./q12.w), (-1./q43.w), (-1./q32.w), q12.f, q43.f, q32.f );
            E -= getLJQH( dp, fnb, REQij, R2damp );
            if(bClampNonBonded)clampForce( fnb, Fmax2 );
            fnb.mul( SubNBTorsionFactor );
            fp1.add( fnb );
            fp4.sub( fnb );
        }

        const int i4=id*4;
        fdih[i4  ]=fp1;
        fdih[i4+1]=fp2;
        fdih[i4+2]=fp3;
        fdih[i4+3]=fp4;

        // { // Debug Draw
        //     glColor3f(1.0,0.0,1.0);
        //     const Quat4i ijkl = dihAtoms[id];
        //     const Vec3d p1 = apos[ijkl.x];
        //     const Vec3d p2 = apos[ijkl.y];
        //     const Vec3d p3 = apos[ijkl.z];
        //     const Vec3d p4 = apos[ijkl.w];
        //     Draw3D::drawArrow( p1, p1+fp1, 0.01 );
        //     Draw3D::drawArrow( p2, p2+fp2, 0.01 );
        //     Draw3D::drawArrow( p3, p3+fp3, 0.01 );
        //     Draw3D::drawArrow( p4, p4+fp4, 0.01 );
        // }
        return E;
    }
    __attribute__((hot))
    double evalDihedral_Paolo( const int id, const bool bSubNonBond, const double R2damp, const double Fmax2 ){
        // int i = dihAtoms[id].x;
        // int j = dihAtoms[id].y;
        // int k = dihAtoms[id].z;
        // int l = dihAtoms[id].w;
        // const int*    ingsj = neighs   [j].array; // neighbors
        // const int*    ingsk = neighs   [k].array; // neighbors
        // Vec3d  r12, r32;
        // double l12, l32;
        // for(int in=0; in<4; in++){
        //     int ing = ingsj[in];
        //     if(ing<0) { break; }
        //     if     (ing==i) { r12 = hneigh[j*4+in].f; l12 = 1.0/hneigh[j*4+in].e; }
        //     else if(ing==k) { r32 = hneigh[j*4+in].f; l32 = 1.0/hneigh[j*4+in].e; }
        // }
        // Vec3d r43;
        // double l43;
        // for(int in=0; in<4; in++){
        //     int ing = ingsk[in];
        //     if(ing<0) { break; }
        //     if     (ing==l) { r43 = hneigh[k*4+in].f; l43 = 1.0/hneigh[k*4+in].e; }
        // }

        //{ // we need to read the normalized vectros for hneigh because of PBC
        //printf( "evalDihedral_Paolo() id %i \n", id );
        const Vec3i ngs = dihNgs[id];   // {ji, jk, kl}
        //printf( "evalDihedral_Paolo() ngs %i %i %i \n", ngs.x, ngs.y, ngs.z );
        const Vec3d  r32 =    hneigh[ngs.y].f;  // jk
        const double l32 = 1./hneigh[ngs.y].e;
        const Vec3d  r12 =    hneigh[ngs.x].f;  // ji
        const double l12 = 1./hneigh[ngs.x].e;
        const Vec3d  r43 =    hneigh[ngs.z].f;  // kl
        const double l43 = 1./hneigh[ngs.z].e;
        //}

        //printf( "evalDihedral_Paolo() l12 %g l32 %g l43 %g \n", l12, l32, l43 );

        Vec3d r12abs; r12abs.set_mul( r12, l12 );
        Vec3d r32abs; r32abs.set_mul( r32, l32 );
        Vec3d r43abs; r43abs.set_mul( r43, l43 );
        Vec3d n123; n123.set_cross( r12abs, r32abs );
        Vec3d n234; n234.set_cross( r43abs, r32abs );
        double l123 = n123.normalize();
        double l234 = n234.normalize();
        double cos = n123.dot(n234);
        double sin = sqrt(1.0-cos*cos+1e-14); // must be positive number !!!
        Vec3d par = dihParams[id];
        int n = (int)par.z;
        Vec2d cs{cos,sin};
        Vec2d csn{cos,sin};
        for(int i=1; i<n; i++){
            csn.mul_cmplx(cs);
        }
        double E = par.x * ( 1.0 + par.y * csn.x );
        Vec3d scaled_123; scaled_123.set_mul( n123, cos );
        Vec3d scaled_234; scaled_234.set_mul( n234, cos );
        Vec3d tmp_123; tmp_123.set_sub( n123, scaled_234 );
        Vec3d tmp_234; tmp_234.set_sub( n234, scaled_123 );
        Vec3d f_12; f_12.set_cross( r32, tmp_234 );
        Vec3d f_43; f_43.set_cross( r32, tmp_123 );
        Vec3d tmp1_32; tmp1_32.set_mul( tmp_234, l12/l123 );
        Vec3d tmp2_32; tmp2_32.set_mul( tmp_123, l43/l234 );
        Vec3d vec1_32; vec1_32.set_cross( tmp1_32, r12 );
        Vec3d vec2_32; vec2_32.set_cross( tmp2_32, r43 );
        Vec3d vec_32; vec_32.set_add( vec1_32, vec2_32 );
        double fact = -par.x * par.y * par.z * csn.y / sin ;
        Vec3d f_32; f_32.set_mul(vec_32,fact);

        Vec3d fp1 = f_12 * ( fact*l32/l123 );
        Vec3d fp4 = f_43 * ( fact*l32/l234 );
        Vec3d fp2 = ( f_32 + fp1 )*-1.0;
        Vec3d fp3 = ( f_32 - fp4 );
        const int i4=id*4;

        if(bSubNonBond){
            const Quat4i ijkl  = dihAtoms[id];
            const Quat4d REQij = _mixREQ( REQs[ijkl.x], REQs[ijkl.w]);
            Vec3d fnb;
            //Vec3d dp = apos[ijkl.x]-apos[ijkl.w];   //  There may be problem in PBC
            Vec3d dp = r12abs -r43abs - r32abs;
            E -= getLJQH( dp, fnb, REQij, R2damp );
            if(bClampNonBonded)clampForce( fnb, Fmax2 );
            fnb.mul( SubNBTorsionFactor );
            fp1.add( fnb );
            fp4.sub( fnb );
        }

        fdih[i4  ]=fp1;
        fdih[i4+1]=fp2;
        fdih[i4+2]=fp3;
        fdih[i4+3]=fp4;
        // fdih[id*4  ].set_mul(f_12,fact*l32/l123);
        // fdih[id*4+3].set_mul(f_43,fact*l32/l234);
        // fdih[id*4+1].set_add(fdih[id*4],f_32);
        // fdih[id*4+1].set_mul(fdih[id*4+1],-1.0);
        // fdih[id*4+2].set_sub(f_32,fdih[id*4+3]);
        // { // Debug Draw
        //     glColor3f(0.0,0.8,0.0);
        //     const Quat4i ijkl = dihAtoms[id];
        //     const Vec3d p1 = apos[ijkl.x];
        //     const Vec3d p2 = apos[ijkl.y];
        //     const Vec3d p3 = apos[ijkl.z];
        //     const Vec3d p4 = apos[ijkl.w];
        //     Draw3D::drawArrow( p1, p1+fp1, 0.02 );
        //     Draw3D::drawArrow( p2, p2+fp2, 0.02 );
        //     Draw3D::drawArrow( p3, p3+fp3, 0.02 );
        //     Draw3D::drawArrow( p4, p4+fp4, 0.02 );

        //     // glColor3f(1.0f,0.0f,0.0f); Draw3D::drawVecInPos( r12abs, p2 );
        //     // glColor3f(0.0f,1.0f,0.0f); Draw3D::drawVecInPos( r32abs, p2 );
        //     // glColor3f(0.0f,0.0f,1.0f); Draw3D::drawVecInPos( r43abs, p3 );
        //     //Draw3D::drawVecInPos( r12abs, p2 )
        // }
        return E;
    }
    __attribute__((hot))
    double evalDihedrals(){
        //printf("UFF::evalDihedrals() \n");
        double E=0.0;
        const double R2damp    = Rdamp*Rdamp;
        const double Fmax2     = FmaxNonBonded*FmaxNonBonded;
        const bool bSubNonBond = SubNBTorsionFactor>0;
        if(idebug > 0){
            printf("CPU evalDihedrals() ndihedrals=%d i0dih=%d Rdamp=% .6e Fmax=% .6e SubNBTorsionFactor=% .6e iDBG=%d\n", ndihedrals, i0dih, Rdamp, FmaxNonBonded, SubNBTorsionFactor, iDBG_dih);
            printf("CPU DIH-TABLE:  id   ia   ja   ka   la            V           d           n\n");
            int N=ndihedrals; if(N>64)N=64;
            for(int i=0;i<N;i++){
                Quat4i a=dihAtoms[i];
                Vec3d  p=dihParams[i];
                printf("CPU DIH %3d : %3d %3d %3d %3d % .4e % .4e % .3f\n", i, a.x,a.y,a.z,a.w, p.x,p.y,p.z);
            }
            printf("CPU evalDihedrals().eval: \n");
        }
        for( int id=0; id<ndihedrals; id++){
            E+= evalDihedral_Prokop(id, bSubNonBond, R2damp, Fmax2 );
            //E+= evalDihedral_Paolo(id, bSubNonBond, R2damp, Fmax2 );
        }
        return E;
    }
    __attribute__((hot))
    inline double evalInversion_Prokop( const int ii ){
        const Vec3i ngs  = invNgs[ii];  // {ji, ki, li}
        Quat4d q21 =    hneigh[ngs.x];  // ji
        Quat4d q31 =    hneigh[ngs.y];  // ki
        Quat4d q41 =    hneigh[ngs.z];  // li
        // --- normal to plane jkl
        Vec3d  n123;  n123.set_cross( q21.f, q31.f );         //  |n123| = sin( r21, r31 )
        const double il123  = 1/n123.normalize();
        // --- energy and force
        const double s     = -n123.dot(q41.f);                // sin = -n123*q41
        const double c     =  sqrt(1.0-s*s+1e-14);            // must be positive number !!!
        const Quat4d par   =  invParams[ii];
        Vec2d cs {c,s};
        Vec2d cs2{c,s};
        cs2.mul_cmplx(cs);
        const double E =  par.x * ( par.y + par.z * c +       par.w * cs2.x );
        const double f = -par.x * (         par.z * s + 2.0 * par.w * cs2.y ) / c;
        // --- Force on end atoms
        const double fq41  = f*q41.w;
        const double fi123 = f*il123;
        Vec3d tq ; tq .set_lincomb( s*fi123, n123,  fi123, q41.f );
        Vec3d fp4; fp4.set_lincomb(    fq41, n123, s*fq41, q41.f );
        Vec3d fp2; fp2.set_cross( q31.f, tq );  fp2.mul( q21.e );
        Vec3d fp3; fp3.set_cross( tq, q21.f );  fp3.mul( q31.e );
        // --- Recoil forces on fulcrum and output
        Vec3d fp1 = ( fp2 + fp3 + fp4 ) * -1.0;
        finv[ii*4  ]=fp1;
        finv[ii*4+1]=fp2;
        finv[ii*4+2]=fp3;
        finv[ii*4+3]=fp4;

        if( (idebug > 0) && (ii==iDBG_inv) ){
            const Quat4i ijkl  = invAtoms[ii];
            double w = asin( clamp(s, -1.0, 1.0) );
            printf("CPU INV %4d : ia=%3d ja=%3d ka=%3d la=%3d  K=% .4e c0=% .4e c1=% .4e c2=% .4e  w=% .4e  fi=(% .9e % .9e % .9e)  fj=(% .9e % .9e % .9e)  fk=(% .9e % .9e % .9e)  fl=(% .9e % .9e % .9e)  E=% .9e\n",
                   ii, ijkl.x, ijkl.y, ijkl.z, ijkl.w,
                   par.x, par.y, par.z, par.w,
                   w,
                   fp1.x,fp1.y,fp1.z,
                   fp2.x,fp2.y,fp2.z,
                   fp3.x,fp3.y,fp3.z,
                   fp4.x,fp4.y,fp4.z,
                   E);
        }

        // { // Debug Draw
        //     double fsc = 20.0;
        //     glColor3f(1.0,0.0,1.0);
        //     const Quat4i ijkl = invAtoms[id];
        //     const Vec3d p1 = apos[ijkl.x];
        //     const Vec3d p2 = apos[ijkl.y];
        //     const Vec3d p3 = apos[ijkl.z];
        //     const Vec3d p4 = apos[ijkl.w];
        //     Draw3D::drawArrow( p1, p1+fp1*fsc, 0.02 );
        //     Draw3D::drawArrow( p2, p2+fp2*fsc, 0.02 );
        //     Draw3D::drawArrow( p3, p3+fp3*fsc, 0.02 );
        //     Draw3D::drawArrow( p4, p4+fp4*fsc, 0.02 );
        //     //Draw3D::drawArrow( p2, p2+f_21, 0.02 );
        //     //Draw3D::drawArrow( p3, p3+f_31, 0.02 );
        //     // Draw3D::drawArrow( p2, p2+f_21, 0.02 );
        //     // Draw3D::drawArrow( p3, p3+f_31, 0.02 );
        //     //Draw3D::drawArrow( p1, p1+tmp_41, 0.01 );
        //     //Draw3D::drawArrow( p4, p4+tmp_123, 0.01 );
        //     //glColor3f(0.0f,0.0f,0.0f); Draw3D::drawArrow( p1, p1+n123*il123, 0.02 );
        //     //glColor3f(0.0f,0.0f,0.0f); Draw3D::drawArrow( p1, p1+q41.f     , 0.02 );
        //     Vec3d r21abs =  q21.f *( 1/q21.w);
        //     Vec3d r31abs =  q31.f *( 1/q31.w);
        //     Vec3d r41abs =  q41.f *( 1/q41.w);
        //     glColor3f(1.0f,0.0f,0.0f); Draw3D::drawVecInPos( r21abs, p1 );
        //     glColor3f(0.0f,1.0f,0.0f); Draw3D::drawVecInPos( r31abs, p1 );
        //     glColor3f(0.0f,0.0f,1.0f); Draw3D::drawVecInPos( r41abs, p1 );
        //     //Draw3D::drawVecInPos( r12abs, p2 )
        // }
        return E;
    }
    __attribute__((hot))
    inline double evalInversion_Paolo( const int ii ){
        int i = invAtoms[ii].x;
        int j = invAtoms[ii].y;
        int k = invAtoms[ii].z;
        int l = invAtoms[ii].w;
        const int*    ings = neighs   [i].array; // neighbors
        Vec3d  r21, r31, r41;
        double l21, l31, l41;
        for(int in=0; in<3; in++){
            int ing = ings[in];
            if     (ing==j) { r21 = hneigh[i*4+in].f; l21 = 1.0/hneigh[i*4+in].e; }
            else if(ing==k) { r31 = hneigh[i*4+in].f; l31 = 1.0/hneigh[i*4+in].e; }
            else if(ing==l) { r41 = hneigh[i*4+in].f; l41 = 1.0/hneigh[i*4+in].e; }
        }

        // const Vec3i ngs  = invNgs[ii];   // {ji, ki, li}
        // const Vec3d  r21 =    hneigh[ngs.y].f;  // ji
        // const double l21 = 1./hneigh[ngs.y].e;
        // const Vec3d  r31 =    hneigh[ngs.x].f;  // ki
        // const double l31 = 1./hneigh[ngs.x].e;
        // const Vec3d  r41 =    hneigh[ngs.z].f;  // li
        // const double l41 = 1./hneigh[ngs.z].e;


        Vec3d r21abs; r21abs.set_mul( r21, l21 );
        Vec3d r31abs; r31abs.set_mul( r31, l31 );
        Vec3d n123; n123.set_cross( r21abs, r31abs );
        double l123 = n123.normalize();
        double sin = -n123.dot(r41);
        double cos = sqrt(1.0-sin*sin+1e-14); // must be positive number !!!
        Quat4d par = invParams[ii];
        Vec2d cs{cos,sin};
        Vec2d cs2{cos,sin};
        cs2.mul_cmplx(cs);
        double E = par.x * ( par.y + par.z * cos + par.w * cs2.x );
        Vec3d scaled_123; scaled_123.set_mul( n123, -sin );
        Vec3d scaled_41;  scaled_41 .set_mul( r41,  -sin );
        Vec3d tmp_123;    tmp_123   .set_sub( n123, scaled_41  );

        Vec3d tmp_123_ = n123 - r41*-sin;
        Vec3d tmp_41_  = r41 + n123*sin;

        Vec3d tmp_41;     tmp_41    .set_sub  ( r41,  scaled_123 );
        Vec3d f_21;       f_21      .set_cross( r31,  tmp_41 );
        Vec3d f_31;       f_31      .set_cross( tmp_41, r21 );
        double fact = -par.x * ( par.z * sin + 2.0 * par.w * cs2.y ) / cos ;

        //printf( "Paolo: f %g l31 %g l123 %g \n", fact, l31, l123 );

        Vec3d fp2 = f_21 * ( fact*l31/l123 );
        Vec3d fp3 = f_31 * ( fact*l21/l123 );
        Vec3d fp4 = ( tmp_123 * fact ) * ( 1.0/l41 );
        Vec3d fp1 = ( fp2 + fp3 + fp4 ) * -1.0;
        finv[ii*4  ]=fp1;
        finv[ii*4+1]=fp2;
        finv[ii*4+2]=fp3;
        finv[ii*4+3]=fp4;
        // finv[ii*4+1].set_mul(f_21,   fact*l31/l123);
        // finv[ii*4+2].set_mul(f_31,   fact*l21/l123);
        // finv[ii*4+3].set_mul(tmp_123,fact/l41     );
        // finv[ii*4  ].set_lincomb(-1.0,-1.0,-1.0,finv[ii*4+1],finv[ii*4+2],finv[ii*4+3]);

        // { // Debug Draw
        //     double fsc = 20.0;
        //     glColor3f(0.0,0.8,0.0);
        //     const Quat4i ijkl = invAtoms[id];
        //     const Vec3d p1 = apos[ijkl.x];
        //     const Vec3d p2 = apos[ijkl.y];
        //     const Vec3d p3 = apos[ijkl.z];
        //     const Vec3d p4 = apos[ijkl.w];
        //     Draw3D::drawArrow( p1, p1+fp1*fsc, 0.03 );
        //     Draw3D::drawArrow( p2, p2+fp2*fsc, 0.03 );
        //     Draw3D::drawArrow( p3, p3+fp3*fsc, 0.03 );
        //     Draw3D::drawArrow( p4, p4+fp4*fsc, 0.03 );

        //     //Draw3D::drawArrow( p2, p2+f_21, 0.03 );
        //     //Draw3D::drawArrow( p3, p3+f_31, 0.03 );

        //     //Draw3D::drawArrow( p1, p1+tmp_41, 0.05 );
        //     //glColor3f(0.0,0.0,0.0);
        //     //Draw3D::drawArrow( p1, p1+tmp_41_, 0.03 );

        //     // Draw3D::drawArrow( p4, p4+tmp_123, 0.03 );
        //     // Draw3D::drawArrow( p4, p4+tmp_123_, 0.05 );
        //     // glColor3f(0.5f,0.5f,0.5f); Draw3D::drawArrow( p1, p1+n123, 0.03 );
        //     // glColor3f(0.5f,0.5f,0.5f); Draw3D::drawArrow( p1, p1+r41 , 0.03 );

        //     // Vec3d r41abs = q41.f * l41;
        //     // glColor3f(1.0f,0.0f,0.0f); Draw3D::drawVecInPos( r21abs, p1 );
        //     // glColor3f(0.0f,1.0f,0.0f); Draw3D::drawVecInPos( r31abs, p1 );
        //     // glColor3f(0.0f,0.0f,1.0f); Draw3D::drawVecInPos( r41abs, p1 );
        //     //Draw3D::drawVecInPos( r12abs, p2 )
        // }

        return E;
    }
    __attribute__((hot))
    double evalInversions(){
        //printf("UFF::evalInversions() \n");
        double E=0.0;
        if(idebug > 0){
            printf("CPU evalInversions() ninversions=%d i0inv=%d iDBG=%d\n", ninversions, i0inv, iDBG_inv);
            printf("CPU [INV-TABLE]  ia   ja   ka   la            K          c0          c1          c2\n");
            int N=ninversions; if(N>64)N=64;
            for(int i=0;i<N;i++){
                Quat4i a=invAtoms[i];
                Quat4d p=invParams[i];
                printf("CPU INV %3d : %3d %3d %3d %3d % .4e % .4e % .4e % .4e\n", i, a.x,a.y,a.z,a.w, p.x,p.y,p.z,p.w);
            }
            printf("CPU evalInversions().eval\n" );
        }
        for( int ii=0; ii<ninversions; ii++){
            E+= evalInversion_Prokop(ii);
        }
        return E;
    }
//E+=evalInversion_Paolo(ii);
    // constrain atom to fixed position
    /*
    void constrainAtom( int ia, double Kfix=1.0 ){
        printf( "constrainAtom(i=%i,K=%g)\n", ia, Kfix );
        constr[ia].f=apos[ia];
        constr[ia].w=Kfix;
    };
    */


    // Full evaluation of UFF intramolecular force-field
    __attribute__((hot))
    double eval( bool bClean=true ){
        if(idebug > 0) printf("UFF::eval() bClean=%i bDoBond=%i bDoAngle=%i bDoDihedral=%i bDoInversion=%i bDoAssemble=%i \n", bClean, bDoBond, bDoAngle, bDoDihedral, bDoInversion, bDoAssemble );
        Eb=0; Ea=0; Ed=0; Ei=0;
        if(bClean)cleanForce();
        if(bDoBond     ){Eb = evalBonds();      } else { for(int i=0; i<nbonds;        i++){ fbon[i]=Vec3dZero; } } // fbon has nbonds slots (see realloc/nf layout) - nbonds*2 was heap-buffer-overflow
        if(bDoAngle    ){Ea = evalAngles();     } else { for(int i=0; i<nangles*3;     i++){ fang[i]=Vec3dZero; } }
        if(bDoDihedral ){Ed = evalDihedrals();  } else { for(int i=0; i<ndihedrals*4;  i++){ fdih[i]=Vec3dZero; } }
        if(bDoInversion){Ei = evalInversions(); } else { for(int i=0; i<ninversions*4; i++){ finv[i]=Vec3dZero; } }
        Etot = Eb + Ea + Ed + Ei;
        //printForcePieces();
        //if(bDoAssemble ){ assembleForces(); } // Deprecated, perhaps not working, not sure why
        if(bDoAssemble){assembleAtomsForces();}
        // //Etot = Eb;
        // //assembleForcesDebug(true,false,false,false);
        // //Etot = Ea;
        // //assembleForcesDebug(false,true,false,false);
        // Etot = Ed;
        // assembleForcesDebug(false,false,true,false);
        // //Etot = Ei;
        // //assembleForcesDebug(false,false,false,true);
        // double tokcal = 60.2214076*1.602176634/4.1840;
        // FILE *file = fopen("out","w");
        // fprintf( file, "%g\n", Etot*tokcal );
        // fprintf( file, "%i\n", natoms );
        // for(int ia=0; ia<natoms; ia++){
        //     fprintf( file, "%i %g %g %g %g %g %g\n", ia+1, apos[ia].x, apos[ia].y, apos[ia].z, fapos[ia].x*tokcal, fapos[ia].y*tokcal, fapos[ia].z*tokcal );
        // }
        // fclose(file);
        // //printf("ADES SON ARIVA' FIN QUA -> UFF.h::eval()\n");exit(0);
        return Etot;
    }
    __attribute__((hot))
    double eval_omp_old( bool bClean=true ){
        printf("UFF::eval_omp() \n");
        if(bClean)cleanForce();
        Eb = evalBonds();
        Ea = evalAngles();
        Ed = evalDihedrals();
        Ei = evalInversions();
        Etot = Eb + Ea + Ed + Ei;
        //assembleForces();
        assembleAtomsForces();
        return Etot;
    }
    __attribute__((hot))
    double eval_omp( bool bClean=true ){
        //#pragma omp for reduction(+:Ei) nowait   // to remove implicit barrier
        //printf("UFF::eval_omp() \n");
        const double R2damp    = Rdamp*Rdamp;
        const double Fmax2     = FmaxNonBonded*FmaxNonBonded;
        const bool bSubNonBond = SubNBTorsionFactor>0;
        double Enb=0;
        #pragma omp parallel shared(Enb,Eb,Ea,Ed,Ei)
        {
            #pragma omp single
            { Enb=0; Eb=0; Ea=0; Ed=0; Ei=0; }
            #pragma omp for reduction(+:Eb)
            for(int ia=0; ia<natoms; ia++){
                fapos[ia]=Vec3dZero;
                Eb +=evalAtomBonds(ia, R2damp, Fmax2 );
                // Non-Bonded
                if(bPBC){ Eb+=evalLJQs_PBC_atom_omp( ia, Fmax2 ); }
                else    { Eb+=evalLJQs_atom_omp    ( ia, Fmax2 ); }
                // // if(bPBC){ E+=evalLJQs_ng4_PBC_atom_omp( ia ); }
                // // else    { E+=evalLJQs_ng4_atom_omp    ( ia ); }
            }
            #pragma omp barrier   // all hneigh[] must be computed before computing other interactions
            if(bDoAngle){
            #pragma omp for reduction(+:Ea) nowait  // angles and dihedrals can be computed in parallel (are independent)
            for(int i=0; i<nangles; i++){
                Ea+=evalAngle_Prokop(i, R2damp, Fmax2 );
                //Ea+=evalAngle_Paolo(i, R2damp, Fmax2 );
            }
            }
            if(bDoDihedral){
            #pragma omp for reduction(+:Ed) nowait  // dihedrals and inversions can be computed in parallel (are independent)
            for(int i=0; i<ndihedrals; i++){
                Ed+=evalDihedral_Prokop(i, bSubNonBond, R2damp, Fmax2 );
            }
            }
            if(bDoInversion){
            #pragma omp for reduction(+:Ei)
            for(int i=0; i<ninversions; i++){
                Ei+=evalInversion_Prokop(i);
            }
            }
            #pragma omp barrier  // all force pieves in fint must be computed before assembling
            #pragma omp for
            for(int ia=0; ia<natoms; ia++){
                assembleAtomForce(ia);
            }
        }
        Etot = Eb + Ea + Ed + Ei;
        return Etot;
    }

    void printSimulationSetup(){
        //printf("UFF::printSimulationSetup() \n");
        printf("UFF::printSimulationSetup() bDoBond %i bDoAngle %i bDoDihedral %i bDoInversion %i bDoAngle %i bDoDihedral %i bDoInversion %i bDoAssemble %i\n", bDoBond, bDoAngle, bDoDihedral, bDoInversion, bDoAngle, bDoDihedral, bDoInversion, bDoAssemble );
        printf("UFF::printSimulationSetup() bNonBonded %i bNonBondNeighs %i bSubtractBondNonBond %i bSubtractAngleNonBond %i bClampNonBonded %i\n", bNonBonded, bNonBondNeighs, bSubtractBondNonBond, bSubtractAngleNonBond, bClampNonBonded);
    }

   // ============== Move atoms in order to minimize energy
    __attribute__((hot))
    int run( int niter, double dt, double Fconv, double Flim, double damping=0.1, double* outE=0, double* outF=0, double* outV=0, double* outVF=0 ){

        //printSizes();
        double F2conv = Fconv*Fconv;
        double E=0,ff=0,vv=0,vf=0;
        double cdamp = 1-damping; if(cdamp<0)cdamp=0;
        //double cdamp = colDamp.update( dt );
        const double Fmax2     = FmaxNonBonded*FmaxNonBonded;
        if(idebug > 0){
            printf( "UFF::run() natoms %i niter %i dt %g Fconv %g Flim %g damping %g cdamp %g \n", natoms, niter, dt, Fconv, Flim, damping, cdamp );
            printf( "UFF::run() bDoBond=%i bDoAngle=%i bDoDihedral=%i bDoInversion=%i bDoAssemble=%i\n", bDoBond, bDoAngle, bDoDihedral, bDoInversion, bDoAssemble);
        }
        //printf( "UFF::run(niter=%i,bCol(B=%i,A=%i,NB=%i)) dt %g damp(cM=%g,cB=%g,cA=%g,cNB=%g)\n", niter, colDamp.bBond, colDamp.bAng, colDamp.bNonB, dt, 1-cdamp, colDamp.cdampB*dt, colDamp.cdampAng*dt, colDamp.cdampNB*dt );
        //setNonBondStrategy();

        // --- Non-Bonded using ng4-strategy (i.e. check for neighbors in NBFF)
        // bNonBonded            = true;
        // bNonBondNeighs        = true;
        // bSubtractBondNonBond  = false;
        // bSubtractAngleNonBond = true;
        // bClampNonBonded       = false;
        // //SubNBTorsionFactor   = -1.0;

        // // --- Non-Bonded using clamp-and-subtract strategy (i.e. no check for neighbors in NBFF)
        // bNonBonded            = true;
        // bNonBondNeighs        = true;
        // bSubtractBondNonBond  = true;
        // bSubtractAngleNonBond = true;
        // bClampNonBonded       = true;
        // //SubNBTorsionFactor   = -1.0;


        // //bSubNonBond         = false;
        // bNonBondNeighs        = false;
        // bSubtractBondNonBond  = false;
        // bSubtractAngleNonBond = false;
        // SubNBTorsionFactor   = -1.0;
        //printf( "UFF::run() cdamp=%g \n", cdamp );

        ForceField::setNonBondStrategy( bNonBondNeighs*2-1, bExclusion2 );
        //printf( "UFF::run_no_omp() bNonBonded=%i bNonBondNeighs=%i bSubtractBondNonBond=%i bSubtractAngleNonBond=%i bClampNonBonded=%i\n", bNonBonded, bNonBondNeighs, bSubtractBondNonBond, bSubtractAngleNonBond, bClampNonBonded );
        const bool bExploring = go->bExploring;
        int    itr=0;
        //if(itr_DBG==0)print_pipos();
        //bool bErr=0;
        //long T0 = getCPUticks();
        for(itr=0; itr<niter; itr++){
            //printf( "UFF::run() itr %i / %i \n", itr, niter );
            E=0;
            // ------ eval UFF
            //if(bClean)
            cleanForce();
            if( bDoBond      ) Eb = evalBonds();
            if( bDoAngle     ) Ea = evalAngles();
            if( bDoDihedral  ) Ed = evalDihedrals();
            if( bDoInversion ) Ei = evalInversions();
            // ---- assemble (we need to wait when all atoms are evaluated)
            for(int ia=0; ia<natoms; ia++){
                if(bDoAssemble)assembleAtomForce(ia);
                //printf( "UFF::run() fapos[%i] (%g,%g,%g)\n", ia, fapos[ia].x, fapos[ia].y, fapos[ia].z );
                if(bNonBonded){
                    if(bNonBondNeighs){
                        if(bExclusion2 && sr_model!=0){ Eb += evalPNNonBond_ex2_atom(ia); } // PN loops PBC images internally — must precede the bPBC legacy branch
                        else if(bPBC){ Eb+=evalLJQs_ng4_PBC_atom_omp( ia ); }
                        else    {
                            // #55: PN when sr_model!=0 (legacy LJ otherwise) — same gate as MolWorld_sp3::eval
                            if(bExclusion2){ Eb += evalLJQs_ex2_atom(ia); }
                            else           { Eb+=evalLJQs_ng4_atom_omp( ia ); }
                        }
                    }else{
                        if(bPBC){ Eb+=evalLJQs_PBC_atom_omp( ia, Fmax2 ); }
                        else    { Eb+=evalLJQs_atom_omp    ( ia, Fmax2 ); }
                    }
                }
                if( atomForceFunc ) atomForceFunc( ia, apos[ia], fapos[ia] );
            }
            // ------ move
            cvf = Vec3dZero;
            for(int i=0; i<natoms; i++){
                //F2 += move_atom_GD( i, dt, Flim );
                //bErr|=ckeckNaN( 1,3, (double*)(fapos+i), [&]{ printf("move[%i]",i); } );
                if( bExploring ){
                    move_atom_Langevin( i, dt, 10000.0, go->gamma_damp, go->T_target );
                }else{
                    // Match GPU debug print format for atom 0 when DBG_UFF is high
                    if( (idebug > 3) && (i==iDBG_bond) ){
                        const Vec3d p = apos[i];
                        const Vec3d v = vapos[i];
                        Vec3d f = fapos[i];
                        double ff_norm2 = f.norm2();
                        if(ff_norm2>(Flim*Flim)){ f.mul(Flim/sqrt(ff_norm2)); }
                        double f2_ = f.norm2();
                        double v2_ = v.norm2();
                        double vf_ = f.dot(v);
                        printf( "CPU::UFF::run() isys=%i iG=%i pos(%10.4e,%10.4e,%10.4e) vel(%10.4e,%10.4e,%10.4e) fe(%10.4e,%10.4e,%10.4e) cvf(%10.4e,%10.4e,%10.4e) \n", 0, i, p.x,p.y,p.z, v.x,v.y,v.z, f.x,f.y,f.z, f2_,v2_,vf_ );
                    }
                    cvf.add( move_atom_MD( i, dt, Flim, cdamp ) );

                }
                //move_atom_MD( i, 0.05, 1000.0, 0.9 );
                //F2 += move_atom_kvaziFIRE( i, dt, Flim );
            }
            if(  (!bExploring) && (cvf.z<F2conv)  ){  break; }
            //if(cvf.x<0){ cleanVelocity(); }; // DEBUG, this it off to check GPU where we cannot clean velocity every step
            {
                Etot = Eb + Ea + Ed + Ei;
                double VF = cvf.x,V2 = cvf.y, F2 = cvf.z;
                printf( "UFF::run() itr %i / %i Etot %+12.2e Fmax %+12.6e ( Fconv %+6.2e Flim %+6.2e ) dt=%6.4f cdamp=%6.4f \n", itr, niter, Etot, sqrt(F2), Fconv, Flim, dt, cdamp );
                if(outE )outE [itr]=Etot;
                if(outF )outF [itr]=sqrt(F2);
                if(outV )outV [itr]=sqrt(V2);
                if(outVF)outVF[itr]=VF/sqrt(F2*V2 + 1e-32);
                // std::function<double(const Vec3d cvf, int itr, int natoms, Vec3d* apos, Vec3d* fapos, Vec3d* vapos)> perStepCallback = nullptr; // this is called for every MDstep of run()
                if(perStepCallback){ perStepCallback( cvf, itr, natoms, apos, fapos, vapos ); }
            }
            //itr_DBG++;
        }
        // if( (itr>=(niter-1)) && (verbosity>1) ) [[unlikely]] {
        //     double ticks = (getCPUticks() - T0);
        //     double c_smooth = 0.1;
        //     time_per_iter = time_per_iter*(1-c_smooth) + ( t*1e+6/itr )*c_smooth;
        //     printf( "UFF::run() NOT CONVERGED (bPBC=%i,bNonBonded=%ibNonBondNeighs=%i,|Fmax|=%g,dt=%g,niter=%i) time=%g[ms/%i](%g[us/iter])\n", bPBC,bNonBonded,bNonBondNeighs,sqrt(cvf.z),dt,niter, t*1e+3,itr, time_per_iter );
        // }
        //printf( "UFF::run() itr=%i niter=%i \n", itr, niter );
        return itr;
    }


    template<bool _bExploring, bool _bNonBonded, bool _bNonBondNeighs, bool _bPBC>
    __attribute__((hot))
    int run_t( int niter, double dt, double Fconv, double Flim, double damping=0.1 ){
        //printSizes();
        double F2conv = Fconv*Fconv;
        double E=0,ff=0,vv=0,vf=0;
        //double cdamp = 1-damping; if(cdamp<0)cdamp=0;
        double cdamp = colDamp.update( dt );
        const double Fmax2     = FmaxNonBonded*FmaxNonBonded;
        //printf( "MMFFsp3_loc::run(bCollisionDamping=%i) niter %i dt %g Fconv %g Flim %g damping %g collisionDamping %g \n", bCollisionDamping, niter, dt, Fconv, Flim, damping, collisionDamping );
        //printf( "MMFFsp3_loc::run(niter=%i,bCol(B=%i,A=%i,NB=%i)) dt %g damp(cM=%g,cB=%g,cA=%g,cNB=%g)\n", niter, colDamp.bBond, colDamp.bAng, colDamp.bNonB, dt, 1-cdamp, colDamp.cdampB*dt, colDamp.cdampAng*dt, colDamp.cdampNB*dt );
        //setNonBondStrategy();

        ForceField::setNonBondStrategy( bNonBondNeighs*2-1 );
        //printf( "UFF::run_no_omp() bNonBonded=%i bNonBondNeighs=%i bSubtractBondNonBond=%i bSubtractAngleNonBond=%i bClampNonBonded=%i\n", bNonBonded, bNonBondNeighs, bSubtractBondNonBond, bSubtractAngleNonBond, bClampNonBonded );

        const bool bExploring = go->bExploring;

        int    itr=0;
        //if(itr_DBG==0)print_pipos();
        //bool bErr=0;
        //long T0 = getCPUticks();
        for(itr=0; itr<niter; itr++){
            E=0;
            // ------ eval UFF
            //if(bClean)
            cleanForce();
            Eb = evalBonds();
            Ea = evalAngles();
            Ed = evalDihedrals();
            Ei = evalInversions();
            // ---- assemble (we need to wait when all atoms are evaluated)
            for(int ia=0; ia<natoms; ia++){
                assembleAtomForce(ia);
                //printf( "UFF::run() fapos[%i] (%g,%g,%g)\n", ia, fapos[ia].x, fapos[ia].y, fapos[ia].z );
                if constexpr(_bNonBonded){
                    if(_bNonBondNeighs){
                        if constexpr(_bPBC){ Eb+=evalLJQs_ng4_PBC_atom_omp( ia ); }
                        else               { Eb+=evalLJQs_ng4_atom_omp    ( ia ); }
                    }else{
                        if constexpr(_bPBC){ Eb+=evalLJQs_PBC_atom_omp( ia, Fmax2 ); }
                        else               { Eb+=evalLJQs_atom_omp    ( ia, Fmax2 ); }
                    }
                }
                if( atomForceFunc ) atomForceFunc( ia, apos[ia], fapos[ia] );
            }
            // ------ move
            cvf = Vec3dZero;
            for(int i=0; i<natoms; i++){
                //F2 += move_atom_GD( i, dt, Flim );
                //bErr|=ckeckNaN( 1,3, (double*)(fapos+i), [&]{ printf("move[%i]",i); } );
                if constexpr( _bExploring ){
                    move_atom_Langevin( i, dt, 10000.0, go->gamma_damp, go->T_target );
                }else{
                    cvf.add( move_atom_MD( i, dt, Flim, cdamp ) );
                }
                //move_atom_MD( i, 0.05, 1000.0, 0.9 );
                //F2 += move_atom_kvaziFIRE( i, dt, Flim );
            }
            if constexpr(!_bExploring) if (cvf.z<F2conv){
                break;
            }
            if(cvf.x<0){ cleanVelocity(); };
            //itr_DBG++;
        }
        // if( (itr>=(niter-1)) && (verbosity>1) ) [[unlikely]] {
        //     double ticks = (getCPUticks() - T0);
        //     double c_smooth = 0.1;
        //     time_per_iter = time_per_iter*(1-c_smooth) + ( t*1e+6/itr )*c_smooth;
        //     printf( "UFF::run() NOT CONVERGED (bPBC=%i,bNonBonded=%ibNonBondNeighs=%i,|Fmax|=%g,dt=%g,niter=%i) time=%g[ms/%i](%g[us/iter])\n", bPBC,bNonBonded,bNonBondNeighs,sqrt(cvf.z),dt,niter, t*1e+3,itr, time_per_iter );
        // }
        //printf( "UFF::run() itr=%i niter=%i \n", itr, niter );
        return itr;
    }


    __attribute__((hot))
    int run_omp( int niter, double dt, double Fconv, double Flim, double damping=0.1, double* outE=0, double* outF=0, double* outV=0, double* outVF=0 ){
        double F2conv = Fconv*Fconv;
        double Enb=0,ff=0,vv=0,vf=0;
        //double cdamp = 1-damping; if(cdamp<0)cdamp=0;
        double cdamp = colDamp.update( dt );
        const double R2damp    = Rdamp*Rdamp;
        const double Fmax2     = FmaxNonBonded*FmaxNonBonded;
        const bool bSubNonBond = SubNBTorsionFactor>0;
        ForceField::setNonBondStrategy( bNonBondNeighs*2-1, bExclusion2);
        int    itr=0;
        #pragma omp parallel shared( Enb, Eb, Ea, Ed, Ei, ff,vv,vf ) private(itr)
        {
        #pragma omp single
        {   // disabled interactions never overwrite their fint slots — assembly would add stale/NaN pieces unless zeroed once here
            if(!bDoAngle    ){ for(int i=0; i<nangles*3;     i++){ fang[i]=Vec3dZero; } }
            if(!bDoDihedral ){ for(int i=0; i<ndihedrals*4;  i++){ fdih[i]=Vec3dZero; } }
            if(!bDoInversion){ for(int i=0; i<ninversions*4; i++){ finv[i]=Vec3dZero; } }
        }
        for(itr=0; itr<niter; itr++){
            // This {} should be done just by one of the processors
            #pragma omp single
            { Enb=0; Eb = 0; Ea = 0; Ed = 0; Ei = 0; ff=0;vv=0;vf=0; }
            // ------ eval MMFF
            #pragma omp for reduction(+:Eb,Enb)
            for(int ia=0; ia<natoms; ia++){
                fapos[ia]=Vec3dZero;
                Eb           +=evalAtomBonds        ( ia, R2damp, Fmax2 );
                if(bNonBonded){
                    if(bExclusion2 && sr_model!=0){ Enb += evalPNNonBond_ex2_atom(ia); } // PN loops PBC images internally — must precede the bPBC legacy branch
                    else if(bPBC){ Enb+=evalLJQs_PBC_atom_omp( ia, Fmax2 ); }
                    else    {
                        // #55: PN when sr_model!=0 (legacy LJ otherwise)
                        if(bExclusion2){ Enb += evalLJQs_ex2_atom(ia); }
                        else           { Enb+=evalLJQs_atom_omp( ia, Fmax2 ); }
                    }
                }
                // // if(bPBC){ Enb+=ffl.evalLJQs_ng4_PBC_atom_omp( ia ); }
                // // else    { Enb+=ffl.evalLJQs_ng4_atom_omp    ( ia ); }
            }
            #pragma omp barrier   // all hneigh[] must be computed before computing other interactions
            if(bDoAngle){
            #pragma omp for reduction(+:Ea) nowait  // angles and dihedrals can be computed in parallel (are independent)
            for(int i=0; i<nangles; i++){
                Ea+=evalAngle_Prokop(i, R2damp, Fmax2 );
                //Ea+=evalAngle_Paolo(i, R2damp, Fmax2 );
            }
            }
            if(bDoDihedral){
            #pragma omp for reduction(+:Ed) nowait  // dihedrals and inversions can be computed in parallel (are independent)
            for(int i=0; i<ndihedrals; i++){
                Ed+=evalDihedral_Prokop(i, bSubNonBond, R2damp, Fmax2 );
            }
            }
            if(bDoInversion){
            #pragma omp for reduction(+:Ei)
            for(int i=0; i<ninversions; i++){
                Ei+=evalInversion_Prokop(i);
            }
            }
            #pragma omp barrier  // all force pieves in fint must be computed before assembling
            // ---- assemble and move
            #pragma omp for reduction(+:ff,vv,vf)
            for(int ia=0; ia<natoms; ia++){
                if(bDoAssemble)assembleAtomForce( ia );
                //if(bPBC){ Enb+=evalLJQs_ng4_PBC_atom_omp( ia ); }
                //else    { Enb+=evalLJQs_ng4_atom_omp    ( ia ); }
                if( atomForceFunc ) atomForceFunc( ia, apos[ia], fapos[ia] );
                const Vec3d cvf_ = move_atom_MD( ia, dt, Flim, cdamp ); // returns x=<f|v>, y=|v|^2, z=|f|^2
                vf += cvf_.x; vv += cvf_.y; ff += cvf_.z;
            }
            #pragma omp single
            {
                Etot = Eb + Ea + Ed + Ei + Enb;
                cvf.x=vf; cvf.y=vv; cvf.z=ff;  // serial-consistent ordering: x=<f|v>, y=|v|^2, z=|f|^2 (vf accumulates cvf_.x, ff accumulates cvf_.z)
                if(cvf.x<0){ cleanVelocity(); };
                {
                    double VF = cvf.x,V2 = cvf.y, F2 = cvf.z;
                    if(outE )outE [itr]=Etot;
                    if(outF )outF [itr]=sqrt(F2);
                    if(outV )outV [itr]=sqrt(V2);
                    if(outVF)outVF[itr]=VF/sqrt(F2*V2 + 1e-32);
                }
                if(perStepCallback){ perStepCallback( cvf, itr, natoms, apos, fapos, vapos ); }

                //if(cvf.z<F2conv)break;
                //if(verbosity>2){printf( "step[%i] E %g |F| %g ncpu[%i] \n", itr, Etot, sqrt(ff), omp_get_num_threads() );}
            }
        }
        } // end parallel region
        return itr;
    }

    // find optimal time-step for dy FIRE optimization algorithm
    /*
    double optimalTimeStep(double m=1.0){
        double Kmax = 1.0;
        for(int i=0; i<nnode; i++){
            Kmax=fmax(Kmax, bKs[i].x );
            Kmax=fmax(Kmax, bKs[i].y );
            Kmax=fmax(Kmax, bKs[i].z );
            Kmax=fmax(Kmax, bKs[i].w );
        }
        return M_PI*2.0*sqrt(m/Kmax)/10.0;  // dt=T/10;   T = 2*pi/omega = 2*pi*sqrt(m/k)
    }
    */

    // ================== Print functions

    void printSizes() const {
        printf( "UFF::printSizes(): natoms(%i) nbonds(%i) nangles(%i) ndihedrals(%i) ninversions(%i)\n",
                natoms, nbonds, nangles, ndihedrals, ninversions );
    }

    void printAtomParams(int ia) const {
        printf("atom[%i] type=%i neighs{%3i,%3i,%3i,%3i} REQ(%5.3f,%5.3f,%5.3f)\n",
               ia, atypes[ia], neighs[ia].x, neighs[ia].y, neighs[ia].z, neighs[ia].w,
               REQs[ia].x, REQs[ia].y, REQs[ia].z);
    }

    void printBondParams(int ib) const {
        const Vec2i& atoms  = bonAtoms[ib];
        const Vec2d& params = bonParams[ib];
        printf("bond[%i] {%i-%i} K=%5.3f l0=%5.3f\n", ib, atoms.x, atoms.y, params.x, params.y);
    }

    void printAngleParams(int ia) const {
        const double5& p = angParams[ia];
        // p = {k, c0, c1, c2, c3}
        printf("angle[%i] K=%5.3f c0=%5.3f c1=%5.3f c2=%5.3f c3=%5.3f\n", ia, p.k, p.c0, p.c1, p.c2, p.c3);
    }

    void printDihedralParams(int id) const {
        const Vec3d& p = dihParams[id];
        // p = {V, d, n}
        printf("dihedral[%i] V=%5.3f d=%5.3f n=%5.3f\n", id, p.x, p.y, p.z);
    }

    void printInversionParams(int ii) const {
        const Quat4d& p = invParams[ii];
        // p = {K, c0, c1, c2}
        printf("inversion[%i] K=%5.3f c0=%5.3f c1=%5.3f c2=%5.3f\n", ii, p.x, p.y, p.z, p.w);
    }

    void printAllParams(bool bAtoms=true, bool bBonds=true, bool bAngles=true, bool bDihedrals=true, bool bInversions=true) const {
        if(bAtoms){ printf("\n=== Atoms ===\n"); for(int i=0; i<natoms; i++) printAtomParams(i); }
        if(bBonds && nbonds>0){ printf("\n=== Bonds ===\n"); for(int i=0; i<nbonds; i++) printBondParams(i); }
        if(bAngles && nangles>0){ printf("\n=== Angles ===\n"); for(int i=0; i<nangles; i++) printAngleParams(i); }
        if(bDihedrals && ndihedrals>0){ printf("\n=== Dihedrals ===\n"); for(int i=0; i<ndihedrals; i++) printDihedralParams(i); }
        if(bInversions && ninversions>0){ printf("\n=== Inversions ===\n"); for(int i=0; i<ninversions; i++) printInversionParams(i); }
    }

    void printNeighs(int ia) const { printf("atom[%i] neigh{%3i,%3i,%3i,%3i} neighCell{%3i,%3i,%3i,%3i} \n", ia, neighs[ia].x,neighs[ia].y,neighs[ia].z,neighs[ia].w,   neighCell[ia].x,neighCell[ia].y,neighCell[ia].z,neighCell[ia].w ); }
    void printNeighs(      ) const { printf("UFF::printNeighs()\n"); for(int i=0; i<natoms; i++){ printNeighs(i); } }
    
    /*
    void printAtomParams(int ia){ printf("atom[%i] t%i ngs{%3i,%3i,%3i,%3i} par(%5.3f,%5.3f,%5.3f,%5.3f)  bL(%5.3f,%5.3f,%5.3f,%5.3f) bK(%6.3f,%6.3f,%6.3f,%6.3f)  Ksp(%5.3f,%5.3f,%5.3f,%5.3f) Kpp(%5.3f,%5.3f,%5.3f,%5.3f) \n", ia, atypes[ia], neighs[ia].x,neighs[ia].y,neighs[ia].z,neighs[ia].w,    apars[ia].x,apars[ia].y,apars[ia].z,apars[ia].w,    bLs[ia].x,bLs[ia].y,bLs[ia].z,bLs[ia].w,   bKs[ia].x,bKs[ia].y,bKs[ia].z,bKs[ia].w,     Ksp[ia].x,Ksp[ia].y,Ksp[ia].z,Ksp[ia].w,   Kpp[ia].x,Kpp[ia].y,Kpp[ia].z,Kpp[ia].w  ); };
    void printNeighs    (int ia){ printf("atom[%i] neigh{%3i,%3i,%3i,%3i} neighCell{%3i,%3i,%3i,%3i} \n", ia, neighs[ia].x,neighs[ia].y,neighs[ia].z,neighs[ia].w,   neighCell[ia].x,neighCell[ia].y,neighCell[ia].z,neighCell[ia].w ); }
    void printBKneighs  (int ia){ printf("atom[%i] bkngs{%3i,%3i,%3i,%3i} \n", ia, bkneighs[ia].x,bkneighs[ia].y,bkneighs[ia].z,bkneighs[ia].w ); }
    void printAtomParams(      ){ printf("MMFFsp3_loc::printAtomParams()\n" ); for(int i=0; i<nnode;  i++){ printAtomParams(i); }; }
    void printNeighs    (      ){ printf("MMFFsp3_loc::printNeighs()\n"     ); for(int i=0; i<natoms; i++){ printNeighs    (i);     }; }
    void printBKneighs  (      ){ printf("MMFFsp3_loc::printBKneighs()\n"   ); for(int i=0; i<natoms; i++){ printBKneighs  (i);   }; }
    void print_pipos    (      ){ printf("MMFFsp3_loc::print_pipos()\n"     ); for(int i=0; i<nnode;  i++){ printf( "pipos[%i](%g,%g,%g) r=%g\n", i, pipos[i].x,pipos[i].y,pipos[i].z, pipos[i].norm() ); } }
    void print_apos     (      ){ printf("MMFFsp3_loc::print_apos()\n"      ); for(int i=0; i<natoms; i++){ printf( "apos [%i](%g,%g,%g)\n",      i, apos[i].x ,apos[i].y ,apos[i].z                   ); } }
    void print_pbc_shifts(     ){ printf("MMFFsp3_loc::print_pbc_shifts()\n"); for(int i=0; i<npbc;   i++){ printf( "pbc_shifts[%i](%g,%g,%g)\n", i, shifts[i].x,shifts[i].y,shifts[i].z                   ); } }
    void printAngles(int ia){
        Vec3d* angles_i = angles+(ia*6);
        int* ings       = neighs[ia].array;
        int iang=0;
        for(int i=0; i<3; i++){
            int ing = ings[i];
            if(ing<0) break;
            for(int j=i+1; j<4; j++){
                int jng  = ings[j];
                if(jng<0) break;
                if(bEachAngle){
                    Vec2d cs0_ss = angles_i[iang].xy();
                    double ssK    = angles_i[iang].z;
                    printf( "atom[%i|%i]types{%i,%i,%i} ssK %g cs0(%g,%g) \n", ia,iang,  atypes[ing], atypes[ia], atypes[jng], ssK, cs0_ss.x, cs0_ss.y  );
                    iang++;
                }
            }
        }
    }
    void printAngles(      ){ printf("MMFFsp3_loc::printAngles()\n"); for(int i=0; i<nnode; i++){ printAngles(i); } }
    void printTorsions(      ){ printf("MMFFsp3_loc::printTorsions()\n"); for(int i=0; i<ntors; i++){ printf( "torsion[%i]{%i,%i,%i,%i} {%i,%i,%i,%i}\n", i, tors2atom[i].x,tors2atom[i].y,tors2atom[i].z,tors2atom[i].w,   torsParams[i].x,torsParams[i].y,torsParams[i].z,torsParams[i].w  ); } }
    void printAtomsConstrains( bool bWithOff=false ){ printf("MMFFsp3_loc::printAtomsConstrains()\n"); for(int i=0; i<natoms; i++){ if(bWithOff || (constr[i].w>0.0f) )printf( "consrt[%i](%g,%g,%g|K=%g)\n", i, constr[i].x,constr[i].y,constr[i].z,constr[i].w ); } }
    */

    // check if there are NaNs in the arrays (and exit with error-message if there are)
    /*
    bool checkNans( bool bExit=true, bool bNg=true, bool bPi=true, bool bA=true ){
        bool ret = false;
        if(bA)  ret |= ckeckNaN_d(natoms,  3, (double*) apos,   "apos"  );
        if(bA)  ret |= ckeckNaN_d(natoms,  3, (double*)fapos,  "fapos"  );
        if(bPi) ret |= ckeckNaN_d(nnode,   3, (double*) pipos,  "pipos" );
        if(bPi) ret |= ckeckNaN_d(nnode,   3, (double*)fpipos, "fpipos" );
        if(bNg) ret |= ckeckNaN_d(nnode*4, 3, (double*)fneigh,  "fneigh"   );
        if(bNg) ret |= ckeckNaN_d(nnode*4, 3, (double*)fneighpi,"fneighpi" );
        if(bExit&&ret){ printf("ERROR: NaNs detected in %s in %s => exit(0)\n", __FUNCTION__, __FILE__ );
            printSizes();
            printAtomParams();
            printNeighs();
            print_pbc_shifts();
            printDEBUG(  false, false );
            eval_atoms(true,true);
            printf("ERROR: NaNs detected in %s in %s => exit(0)\n", __FUNCTION__, __FILE__ );
            exit(0);
        }
        return ret;
    }
    */

    // rotate selected atoms including their caps
    /*
    void rotateNodes(int n, int* sel, Vec3d p0, Vec3d ax, double phi ){
        ax.normalize();
        double ca=cos(phi);
        double sa=sin(phi);
        for(int i=0;i<n; i++){
            int ia = sel[i];
            apos [ia].rotate_csa( ca, sa, ax, p0 );
            if(ia>=nnode)continue;
            pipos[ia].rotate_csa( ca, sa, ax     );
            int* ngs=neighs[ia].array;
            for(int j=0;j<4;j++){
                int ja = ngs[j];
                if(ja>=0){ if(ja>nnode) apos[ ja  ].rotate_csa( ca, sa, ax, p0 ); }
            }
        }
    }
   */

    // =========================== Hessian Basis Matrix Computation (for parameter fitting)
    // Following the linear relationship: H_total = sum_p k_p * B_p
    // where B_p is the geometric basis matrix for parameter p
    // At equilibrium: d²E/dx² = k * B_geom, so B_geom is independent of k

    /// @brief Compute bond Hessian basis matrix B_bond for a single bond (rank-1)
    /// At equilibrium: H_ii = 2*k*u_hat*u_hat^T, H_ij = -2*k*u_hat*u_hat^T, H_jj = 2*k*u_hat*u_hat^T
    /// Returns the geometric factor (without k): B = 2 * u_hat * u_hat^T for diagonal blocks
    /// @param ib bond index
    /// @param Bii output 3x3 matrix for atom i (i is first atom in bonAtoms[ib])
    /// @param Bij output 3x3 matrix for cross term
    /// @param Bjj output 3x3 matrix for atom j
    void getBondHessianBasis(int ib, double* Bii, double* Bij, double* Bjj) {
        const Vec2i& aij = bonAtoms[ib];
        const int ia = aij.x;  // atom i
        const int ja = aij.y;  // atom j
        
        // Get bond unit vector from hneigh (computed by evalAtomBonds or directly)
        Vec3d u_hat;
        bool found = false;
        // Try to find in hneigh from ia's perspective
        for(int in=0; in<4; in++){
            if(neighs[ia].array[in] == ja){
                u_hat = hneigh[ia*4+in].f;
                found = true;
                break;
            }
        }
        if(!found){
            // Compute directly from positions
            Vec3d dp; dp.set_sub(apos[ja], apos[ia]);
            if(bPBC && shifts){
                // Find correct PBC image (simplified - assumes makeNeighCells was called)
                for(int in=0; in<4; in++){
                    if(neighs[ia].array[in] == ja){
                        int ipbc = neighCell[ia].array[in];
                        dp.add(shifts[ipbc]);
                        break;
                    }
                }
            }
            u_hat = dp.normalized();
        }
        
        // B = 2 * u_hat * u_hat^T (outer product, symmetric rank-1)
        // Store as 3x3 row-major: B[row*3+col]
        for(int r=0; r<3; r++){
            for(int c=0; c<3; c++){
                double val = 2.0 * u_hat.array[r] * u_hat.array[c];
                if(Bii) Bii[r*3+c] = val;
                if(Bij) Bij[r*3+c] = -val;
                if(Bjj) Bjj[r*3+c] = val;
            }
        }
    }

    /// @brief Compute angle Hessian basis matrix B_angle for a single angle
    /// At equilibrium: H_angle = -1/4 * g * g^T where g = dθ/dx (gradient of angle wrt positions)
    /// This is the geometric factor (without k_a): B_angle = -1/4 * g * g^T
    /// @param ia angle index  
    /// @param g output 9-element vector (3 atoms * 3 coords) = [gi, gj, gk] where gi = dθ/dxi
    /// @param B output 9x9 matrix (row-major) for the 3-atom block, or nullptr to skip
    void getAngleHessianBasis(int ia, double* g_out, double* B_out) {
        const Vec3i& ijk = angAtoms[ia];
        const int i = ijk.x;  // atom 1
        const int j = ijk.y;  // central atom
        const int k = ijk.z;  // atom 3
        
        // Get unit vectors from hneigh (computed by bakeAngleNeighs)
        Vec3d u_ji, u_jk;  // unit vectors from j to i and j to k
        double l_ji, l_jk; // bond lengths
        bool found_i = false, found_k = false;
        
        for(int in=0; in<4; in++){
            int ing = neighs[j].array[in];
            if(ing == i){
                u_ji = hneigh[j*4+in].f;
                l_ji = 1.0 / hneigh[j*4+in].e;
                found_i = true;
            }else if(ing == k){
                u_jk = hneigh[j*4+in].f;
                l_jk = 1.0 / hneigh[j*4+in].e;
                found_k = true;
            }
        }
        
        if(!found_i || !found_k){
            // Fallback: compute directly
            Vec3d r_ji; r_ji.set_sub(apos[i], apos[j]);
            Vec3d r_jk; r_jk.set_sub(apos[k], apos[j]);
            l_ji = r_ji.normalize();
            l_jk = r_jk.normalize();
            u_ji = r_ji;
            u_jk = r_jk;
        }
        
        // Compute angle cosine and sine
        double c = u_ji.dot(u_jk);
        c = clamp(c, -1.0, 1.0);
        double s = sqrt(1.0 - c*c + 1e-14);  // sin(theta)
        
        // Compute angle gradient g = dθ/dx for each atom
        // Using Wilson B-matrix formulas (see Molecular Vibrations, Wilson et al.)
        // dθ/dri = (1/(l_ji * sin(theta))) * (u_jk - c*u_ji)  [perpendicular direction]
        Vec3d e_perp_i; e_perp_i.set_lincomb(-c, u_ji, 1.0, u_jk);
        e_perp_i.mul(1.0/s);
        
        Vec3d e_perp_k; e_perp_k.set_lincomb(1.0, u_ji, -c, u_jk);
        e_perp_k.mul(1.0/s);
        
        Vec3d gi = e_perp_i * (1.0/l_ji);
        Vec3d gk = e_perp_k * (1.0/l_jk);
        Vec3d gj = (gi + gk) * -1.0;  // constraint: gi + gj + gk = 0
        
        // Output gradient g = [gi, gj, gk] as 9-element array
        if(g_out){
            for(int d=0; d<3; d++) g_out[0*3+d] = gi.array[d];
            for(int d=0; d<3; d++) g_out[1*3+d] = gj.array[d];
            for(int d=0; d<3; d++) g_out[2*3+d] = gk.array[d];
        }
        
        // Compute B = -1/4 * g * g^T (outer product, symmetric rank-1)
        if(B_out){
            double g_vec[9];
            for(int d=0; d<3; d++) g_vec[0*3+d] = gi.array[d];
            for(int d=0; d<3; d++) g_vec[1*3+d] = gj.array[d];
            for(int d=0; d<3; d++) g_vec[2*3+d] = gk.array[d];
            
            for(int r=0; r<9; r++){
                for(int c=0; c<9; c++){
                    B_out[r*9+c] = -0.25 * g_vec[r] * g_vec[c];
                }
            }
        }
    }

    /// @brief Get full system dimension (3*natoms)
    int getSystemDim() const { return natoms * 3; }

    /// @brief Compute all bond Hessian basis matrices and write to flat array
    /// Output format: for each bond ib, write 2x2 blocks of 3x3 matrices
    /// [B_ii(3x3), B_ij(3x3); B_ji(3x3), B_jj(3x3)] where B_ji = B_ij^T = Bij (symmetric)
    /// Actually B_ij = B_ji^T = -2*u*u^T, and since u*u^T is symmetric, B_ij = B_ji
    /// Total per bond: 4 * 9 = 36 doubles
    /// Output array size: nbonds * 36
    void getAllBondHessianBases(double* out_bases) {
        for(int ib=0; ib<nbonds; ib++){
            double Bii[9], Bij[9], Bjj[9];
            getBondHessianBasis(ib, Bii, Bij, Bjj);
            
            const Vec2i& aij = bonAtoms[ib];
            int i = aij.x;
            int j = aij.y;
            
            // Write in global 3N x 3N indices: rows (o*3+l), cols (p*3+k)
            // For now, write compact per-bond format that Python will expand
            int off = ib * 36;
            for(int k=0; k<9; k++) out_bases[off + 0*9 + k] = Bii[k];  // B_ii
            for(int k=0; k<9; k++) out_bases[off + 1*9 + k] = Bij[k];  // B_ij
            for(int k=0; k<9; k++) out_bases[off + 2*9 + k] = Bij[k];  // B_ji = Bij (symmetric)
            for(int k=0; k<9; k++) out_bases[off + 3*9 + k] = Bjj[k];  // B_jj
        }
    }

    /// @brief Compute all angle Hessian basis matrices and write to flat array  
    /// Output format: for each angle ia, write 3x3 blocks of 3x3 matrices (9x9 total)
    /// Total per angle: 9 * 9 = 81 doubles
    void getAllAngleHessianBases(double* out_bases){
        bakeAngleNeighs();  // Ensure hneigh is populated
        for(int ia=0; ia<nangles; ia++){
            double g[9], B[81];
            getAngleHessianBasis(ia, g, B);
            for(int i=0; i<81; i++) out_bases[ia*81 + i] = B[i];
        }
    }

    /// @brief Assemble sparse contributions into full 3N x 3N Hessian basis matrix
    /// Adds B_m (for parameter m) to H at correct positions for atoms involved
    void assembleBondHessianBasis(int ib, double k_bond, double* H_full_3Nx3N) {
        double Bii[9], Bij[9], Bjj[9];
        getBondHessianBasis(ib, Bii, Bij, Bjj);
        
        const Vec2i& aij = bonAtoms[ib];
        int i = aij.x;
        int j = aij.y;
        int dim = natoms * 3;
        
        // Scale by k and add to global H
        // H[row*dim + col] where row = atom_i*3 + r, col = atom_j*3 + c
        auto idx = [dim](int atom_row, int r, int atom_col, int c){ 
            return (atom_row*3+r)*dim + (atom_col*3+c); 
        };
        
        for(int r=0; r<3; r++){
            for(int c=0; c<3; c++){
                double val_ii = Bii[r*3+c] * k_bond;
                double val_ij = Bij[r*3+c] * k_bond;
                double val_jj = Bjj[r*3+c] * k_bond;
                
                H_full_3Nx3N[idx(i,r,i,c)] += val_ii;  // H_ii
                H_full_3Nx3N[idx(i,r,j,c)] += val_ij;  // H_ij
                H_full_3Nx3N[idx(j,r,i,c)] += val_ij;  // H_ji = H_ij (symmetric)
                H_full_3Nx3N[idx(j,r,j,c)] += val_jj;  // H_jj
            }
        }
    }

};

#endif
