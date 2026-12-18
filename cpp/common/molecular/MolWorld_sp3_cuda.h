#ifndef MolWorld_sp3_cu_h
#define MolWorld_sp3_cu_h

#include "MMFFf4.h" // Assuming this is common
#include "MolWorld_sp3.h"
#include "CU_MM.h" // Include the CUDA interface class
#include "datatypes_utils.h"

#include "MultiSolverInterface.h"
#include "Confs.h"

#include <omp.h> // For OpenMP pragmas if needed in CPU paths
#include <cstdio>
#include <cstring> // For strrchr
#include <unistd.h> // For getcwd, chdir
#include <sys/stat.h> // For mkdir

// Assume FIRE struct and setup remain the same (host-side logic)
struct FIRE_setup{
    float cvf_min   = -0.1f;  // minimum cosine for velocity damping in  move_FIRE_smooth()
    float cvf_max   = +0.1f;  // maximum cosine for velocity damping in  move_FIRE_smooth()
    float cv_kill   =  0.0f;
    float ff_safety = 1e-32f; // Use f suffix

    int   minLastNeg  = 3;
    float finc         = 1.1f;
    float fdec         = 0.5f;
    float falpha       = 0.8f;

    float dt_max       = 0;
    float dt_min       = 0;
    float damp_max     = 0;

    inline void setup( float dt_, float damp_=0.1f ){ // Use f suffix
        dt_max=dt_; dt_min=dt_*0.1f; damp_max=damp_;
    }

    FIRE_setup()=default;
    FIRE_setup(float dt_, float damp_=0.1f){ setup(dt_,damp_); };
};

struct FIRE{
    constexpr static float ff_safety = 1.e-32f;
    FIRE_setup* par=0;

    int   lastNeg = 0; // Initialize
    float ff = 0.f, vv = 0.f, vf = 0.f; // Initialize
    float cos_vf = 0.f; // Initialize
    float renorm_vf = 0.f; // Initialize
    float cf = 0.f, cv = 0.f; // Initialize
    float dt = 0.f; // Initialize
    float damping = 0.f; // Initialize
    int id = -1; // Initialize

    float damp_func_FIRE( float c, float& out_cv ){ // Original FIRE damping
        double out_cf; // Use double matching original? Or float? Assuming float for consistency.
        if( c < 0.0f ){
            out_cv = par->cv_kill;
            out_cf = 0.0f;
        }else{
            out_cv = 1.0f - damping;
            out_cf = damping;
        }
        return (float)out_cf;
    }

    void update_params(){
        float f_len = sqrtf(ff);
        float v_len = sqrtf(vv);
        cos_vf      = vf / ( f_len*v_len + ff_safety );
        renorm_vf   = v_len / ( f_len + v_len + ff_safety ); // Add safety here too?
        cf  = renorm_vf * damp_func_FIRE( cos_vf, cv );
        if( cos_vf < 0.0f ){
            dt       = fmaxf( dt * par->fdec, par->dt_min );
            lastNeg  = 0;
            damping  = par->damp_max;
        }else{
            if( lastNeg > par->minLastNeg ){
                dt        = fminf( dt * par->finc, par->dt_max );
                damping   = damping  * par->falpha;
            }
            lastNeg++;
        }
        // Clamp damping and dt just in case
        damping = fmaxf(0.0f, damping); // Ensure damping >= 0
        dt      = fmaxf(par->dt_min, fminf(dt, par->dt_max)); // Clamp dt

        //printf( "FIRE[%i].update_params() |f|=%g,|v|=%g,cos_vf=%g,renorm_vf=%g,cf=%g,cv=%g,damping=%g,dt=%g,lastNeg=%i \n", id, f_len,v_len,cos_vf, renorm_vf, cf, cv, damping, dt, lastNeg );
    }

    void print(){ printf( "FIRE[%d]: dt %g damp %g cos_vf %g cv %g cf %g |F| %g |V| %g lastNeg %d\n", id, dt, damping, cos_vf, cv, cf, sqrtf(ff), sqrtf(vv), lastNeg ); }
    void bind_params( FIRE_setup* par_ ){ par=par_; dt=par->dt_max; damping=par->damp_max; lastNeg=0; };

    FIRE()=default;
    FIRE( FIRE_setup* par_ ){ bind_params(par_); }
    FIRE(int id_, FIRE_setup* par_ ){ id=id_; bind_params(par_); } // Added id initializer

};


// ======================================
// class:        MolWorld_sp3_cuda
// ======================================

class MolWorld_sp3_cuda : public MolWorld_sp3, public MultiSolverInterface { public:
    CU_MM     cu; // CUDA interface instance
    FIRE_setup fire_setup{0.1f, 0.1f}; // Use f suffix

    int iParalel_default = 3; // 3 corresponds to pure GPU in original logic
    bool bGPU_MMFF = true; // Assume true if using this class

    // Host-side buffers (mirrors for GPU data)
    float4* atoms      = nullptr; // Combined pos/pi
    float4* aforces    = nullptr;
    float4* avel       = nullptr;
    float4* cvfs       = nullptr; // For FIRE accumulation

    FIRE*   fire       = nullptr;  // FIRE-relaxation state per system
    float4* MDpars     = nullptr;  // MD parameters per system {dt, damp_coeff, fire_cv, fire_cf}
    float4* TDrive     = nullptr;  // Thermal driving parameters per system

    float4* constr     = nullptr; // Atom constraints
    float4* constrK    = nullptr; // Atom constraint stiffnesses
    Mat3*   bboxes     = nullptr; // Bounding boxes per system (host copy)

    // Topology/Parameters (host copies)
    int4*   neighs     = nullptr;
    int4*   neighCell  = nullptr;
    int4*   bkNeighs   = nullptr; // Global indices for fneigh
    int4*   bkNeighs_new = nullptr; // Unclear usage

    float4* REQs       = nullptr;
    float4* MMpars     = nullptr;
    float4* BLs        = nullptr;
    float4* BKs        = nullptr;
    float4* Ksp        = nullptr;
    float4* Kpp        = nullptr;

    // Group data (host copies)
    int2*   granges  = nullptr;
    int*    a2g      = nullptr;
    int*    g2a      = nullptr;
    float4* gforces  = nullptr;
    float4* gtorqs   = nullptr;
    float4* gcenters = nullptr;
    float4* gfws      = nullptr;
    float4* gups      = nullptr;
    float4* gweights  = nullptr;
    float2* gfweights = nullptr;

    // PBC data (host copies)
    Mat3*   lvecs    = nullptr; // Per system
    Mat3*   ilvecs   = nullptr; // Per system
    float4* pbcshifts = nullptr; // Per system

    // --- Task pointers removed ---

    bool bDONE_surf2ocl = false; // Renamed, indicates surf data uploaded

    DynamicOpt*   opts = nullptr; // CPU optimizers per system
    MMFFsp3_loc*  ffls = nullptr; // CPU force fields per system
    GOpt*         gopts = nullptr; // Global optimizers per system

    int nPerVFs = 10; // Steps per FIRE update

    MMFFf4     ff4; // Base MMFFf4 instance (parameters?)

    float4* afm_ps = nullptr; // Host buffer for AFM scan points

    const char* uploadPopName = nullptr;

    bool bMILAN = false;
    bool bSaveToDatabase = false;

    MolecularDatabase* database = nullptr;
    long nStepConvSum = 0;
    long nStepNonConvSum = 0;
    long nStepExplorSum = 0;
    int  nbConverged = 0;
    int  nbNonConverged = 0;
    int  nbEvaluation = 0;
    int  nExploring = 0;

    virtual int getMolWorldVersion() const override { return (int)MolWorldVersion::GPU; };

    // Destructor to free host memory
    ~MolWorld_sp3_cuda(){
        // Note: cu destructor handles GPU memory
        printf("MolWorld_sp3_cuda destructor - freeing host memory\n");
        delete[] atoms; delete[] aforces; delete[] avel; delete[] cvfs;
        delete[] constr; delete[] constrK; delete[] bboxes;
        delete[] neighs; delete[] neighCell; delete[] bkNeighs; delete[] bkNeighs_new;
        delete[] REQs; delete[] MMpars; delete[] BLs; delete[] BKs; delete[] Ksp; delete[] Kpp;
        delete[] lvecs; delete[] ilvecs; delete[] MDpars; delete[] TDrive;
        delete[] pbcshifts;
        delete[] fire;
        delete[] opts; delete[] ffls; delete[] gopts;
        delete[] granges; delete[] a2g; delete[] g2a; delete[] gforces; delete[] gtorqs; delete[] gcenters;
        delete[] gfws; delete[] gups; delete[] gweights; delete[] gfweights;
        delete[] afm_ps;
        printf("MolWorld_sp3_cuda destructor finished.\n");
    }

// ==================================
//         Initialization
// ==================================

void realloc( int nSystems_ ){
    printf("MolWorld_sp3_cuda::realloc() -> Allocating HOST buffers\n");
    nSystems = nSystems_;
    printf( "MolWorld_sp3_cuda::realloc() Systems %i nAtoms %i nnode %i \n", nSystems, ffl.natoms,  ffl.nnode );
    // Initialize GPU side first to get dimensions
    cu.initAtomsForces( nSystems, ffl.natoms,  ffl.nnode, npbc ); // Use npbc from base class

    // Allocate host buffers mirroring GPU buffers
    _realloc ( atoms,     cu.nvecs*nSystems  );
    _realloc0( aforces,   cu.nvecs*nSystems  , float4Zero );
    _realloc0( avel,      cu.nvecs*nSystems  , float4Zero );
    _realloc0( cvfs,      cu.nvecs*nSystems  , float4Zero );
    _realloc0( constr,    cu.nAtoms*nSystems , make_float4(-1.f,-1.f,-1.f,-1.f) );
    _realloc0( constrK,   cu.nAtoms*nSystems , make_float4(-1.f,-1.f,-1.f,-1.f) );

    // Default bbox (host side)
    Mat3 bbox0_cu;
    bbox0_cu.a = make_float4(-1e+8f,-1e+8f,-1e+8f,-1e+8f);
    bbox0_cu.b = make_float4(+1e+8f,+1e+8f,+1e+8f,+1e+8f);
    bbox0_cu.c = make_float4(-1.f, -1.f, -1.f, -1.f);
    _realloc0( bboxes,   nSystems, bbox0_cu );

    // --- params
    _realloc( neighs,    cu.nAtoms*nSystems );
    _realloc( neighCell, cu.nAtoms*nSystems );
    _realloc( bkNeighs,  cu.nvecs*nSystems );
    _realloc( bkNeighs_new, cu.nvecs*nSystems ); // If used
    _realloc( REQs,      cu.nAtoms*nSystems );
    _realloc( MMpars,    cu.nnode*nSystems  ); // Type check: float4 or int4?
    _realloc( BLs,       cu.nnode*nSystems  );
    _realloc( BKs,       cu.nnode*nSystems  );
    _realloc( Ksp,       cu.nnode*nSystems  );
    _realloc( Kpp,       cu.nnode*nSystems  );

    _realloc( lvecs,     nSystems  );
    _realloc( ilvecs,    nSystems  );
    _realloc( MDpars,    nSystems  );
    float4 TDrive0{0.0f, -1.0f, 0.0f, 0.0f}; // Default: Thermal drive off
    _realloc0( TDrive,   nSystems, TDrive0 );

    _realloc( pbcshifts, cu.npbc*nSystems ); // Use npbc from cu

    // Allocate FIRE state array
    _realloc( fire, nSystems ); // Allocate array
    for(int i=0; i<nSystems; ++i) { // Initialize each element
        fire[i] = FIRE(i, &fire_setup);
    }
}


void initMultiCPU(int nSys){
    _realloc( opts, nSys );
    _realloc( ffls, nSys );
    _realloc( gopts, nSys );

    double dtopt = ff.optimalTimeStep();
    for(int isys=0; isys<nSys; isys++){
        ffls[isys].clone( ffl, true, true );
        ffls[isys].makePBCshifts( nPBC, true ); // Use base class nPBC
        ffls[isys].id = isys;

        // Assign unique pointers if needed, otherwise they share base ffl's PLQs
        // ffls[isys].PLQs = ffl.PLQs; // This shares the pointer

        // Bind optimizer
        opts[isys].bindOrAlloc( ffls[isys].nDOFs, ffls[isys].DOFs, 0, ffls[isys].fDOFs, 0 );
        ffls[isys].vapos = (Vec3d*)opts[isys].vel; // Link velocity
        opts[isys].initOpt( dtopt );
        opts[isys].cleanVel();

        // Global optimizer setup
        gopts[isys].copy( go ); // Copy base global opt settings
        gopts[isys].bExploring = false;
        gopts[isys].nExplore = 1000 / nPerVFs;
    }
}


virtual void init() override {
    printf("# ========== MolWorld_sp3_cuda::init() START\n");
    gopt.msolver = this;
    // OCL init steps replaced by CUDA context (usually implicit)

    MolWorld_sp3::init(); // Base class init

    // MMFFf4 setup (CPU side)
    builder.toMMFFf4( ff4, true, bEpairs );
    ff4.flipPis( Vec3fOne );
    ff4.setLvec((Mat3f)builder.lvec);
    ff4.makeNeighCells( nPBC ); // Use base class nPBC

    // Allocate host and device buffers
    realloc( nSystems );

    // Initialize system replicas (host side)
    initMultiCPU(nSystems);

    // Pack initial data and upload to GPU
    pack_systems(true, false, true, true); // Pack params, velocity, lattice vectors
    upload(true, false, true, true); // Upload packed data

    // Initialize CUDA MD parameters buffer
    for(int i=0; i<nSystems; ++i) {
        MDpars[i] = make_float4(fire[i].dt, 1.0f - fire[i].damping, fire[i].cv, fire[i].cf);
    }
    cu.upload(cu.d_MDpars, MDpars, nSystems);
    cu.upload(cu.d_TDrive, TDrive, nSystems); // Upload initial TDrive state

    // Default parallel mode to GPU
    iParalel = iParalel_default; // Typically 3 for pure GPU

    // Database initialization
    if(database == nullptr){ // Check before creating
        database = new MolecularDatabase();
        database->setDescriptors();
    }

    // Upload population from file if specified
    printf( "uploadPopName @ %p\n", (void*)uploadPopName );
    if( uploadPopName ){
        printf( "!!!!!!!!!!!!\n UPLOADING POPULATION FROM FILE (%s)\n", uploadPopName );
        upload_pop( uploadPopName );
    }

    printf("# ========== MolWorld_sp3_cuda::init() DONE\n");
}


int init_groups(){
    printf("MolWorld_sp3_cuda::init_groups()\n" );
    int ngroup = groups.groups.size();
    if(ngroup <= 0) return -1;

    // Allocate host buffers for group data
    int nGroupTot = ngroup * cu.nSystems;
    int nVecsTot  = cu.nvecs * cu.nSystems;
    _realloc0( gforces,  nGroupTot, float4Zero );
    _realloc0( gtorqs,   nGroupTot, float4Zero );
    _realloc0( gcenters, nGroupTot, float4Zero );
    _realloc0( granges,  nGroupTot, Vec2iZero  );
    _realloc0( gfws,     nGroupTot, float4Zero  );
    _realloc0( gups,     nGroupTot, float4Zero  );
    _realloc0( gweights, nVecsTot, float4Zero  );
    _realloc0( gfweights,nVecsTot, Vec2fOnes   );
    _realloc0( a2g, nVecsTot, -1 );
    _realloc0( g2a, nVecsTot, -1 ); // Max size needed

    // Initialize GPU group buffers
    cu.initAtomGroups( ngroup );

    // Prepare host group mapping and upload
    setGroupMapping( &atom2group[0] ); // Uses host arrays, uploads inside

    // Pack initial group forces/poses and upload
    for(int isys=0; isys<nSystems; isys++){
        groups2ocl( isys, true, false, true ); // Use existing packing logic
    }
    cu.upload( cu.d_gweights,  gweights, nVecsTot );
    cu.upload( cu.d_gfweights, gfweights,nVecsTot );
    cu.upload( cu.d_gforces, gforces, nGroupTot );
    cu.upload( cu.d_gtorqs,  gtorqs,  nGroupTot );

    // Upload bboxes (might belong elsewhere, but done here in original)
    for(int isys=0; isys<nSystems; isys++){
        Mat3_to_cu( bbox, bboxes[isys] ); // Pack host bbox to CUDA Mat3 format
    }
    cu.upload( cu.d_bboxes,  bboxes, nSystems );

    return 0; // Success
}


virtual void pre_loop() override {
    printf("MolWorld_sp3_cuda::pre_loop()\n" );
    init_groups(); // Initialize group data and upload

    // Copy base constraints to all replicas (host side)
    for(int isys=0; isys<nSystems; isys++){
        for(int ia=0; ia<ffl.natoms; ia++ ){
            ffls[isys].constr [ia] = ffl.constr [ia];
            ffls[isys].constrK[ia] = ffl.constrK[ia];
        }
    }

    // Update host constraint buffers
    for(int isys=0; isys<nSystems; isys++){
        int i0a = isys * cu.nAtoms;
        for(int ia=0; ia<ffls[isys].natoms; ia++){
            constr [ia+i0a] = vec3d_to_float4(ffls[isys].constr[ia].f); // Use float4 conversion
            constr [ia+i0a].w = ffls[isys].constr[ia].w;
            constrK[ia+i0a] = vec3d_to_float4(ffls[isys].constrK[ia].f);
            constrK[ia+i0a].w = ffls[isys].constrK[ia].w;
        }
    }
    // Upload updated constraints to GPU
    cu.upload( cu.d_constr, constr, cu.nAtoms*nSystems );
    cu.upload( cu.d_constrK, constrK, cu.nAtoms*nSystems );
}

// ==================================
//         GPU <-> CPU I/O
// ==================================

void pack_system( int isys, MMFFsp3_loc& ff, bool bParams=0, bool bForces=false, bool bVel=false, bool blvec=true, float l_rnd=-1 ){
    int i0n   = isys * cu.nnode;
    int i0a   = isys * cu.nAtoms;
    int i0v   = isys * cu.nvecs;

    if(blvec){
        int i0pbc = isys*cu.npbc;
        if(npbc==0){ pbcshifts[isys] = float4Zero; }; // Handle npbc=0 case
        pack( cu.npbc, ff.shifts, pbcshifts + i0pbc ); // Use ff.shifts and cu.npbc
        Mat3_to_cu( ff.lvec,    lvecs[isys] ); // Use CUDA Mat3 struct
        Mat3_to_cu( ff.invLvec, ilvecs[isys] );
    }

    pack( ff.nvecs, ff.apos, atoms+i0v ); // Pack positions

    // Pack constraints
    for(int i=0; i<cu.nAtoms; i++){
        constr [i+i0a] = vec3d_to_float4(ff.constr[i].f); // Convert Vec3d
        constr [i+i0a].w = ff.constr[i].w;
        constrK[i+i0a] = vec3d_to_float4(ff.constrK[i].f); // Convert Vec3d
        constrK[i+i0a].w = ff.constrK[i].w;
    }

    if(bForces){ pack( ff.nvecs, ff.fapos, aforces+i0v ); } // Pack forces if needed
    if(bVel)   { pack( ff.nvecs, ff.vapos, avel+i0v );    } // Pack velocities if needed

    if(bParams){
        // Copy topology (neighs, neighCell)
        copy    ( ff.natoms, ff.neighCell, (int*) (neighCell+i0a) ); // Cast to int* if Quat4i stores int[4]
        copy    ( ff.natoms, ff.neighs,    (int*) (neighs   +i0a) );

        // Copy back-neighbor indices (complex indexing based on OpenCL version)
        // Assuming bkNeighs contains GLOBAL indices into fneigh
        int fneigh_sys_base = isys * cu.nnode * 8;
        // Atoms part (0 to natoms-1)
        copy_add( ff.natoms, ff.bkneighs,   (int*)(bkNeighs + i0v),           fneigh_sys_base );
        // Pi-orbitals part (natoms to nvecs-1)
        copy_add( ff.nnode, ff.bkneighs + ff.natoms, (int*)(bkNeighs + i0v + ff.natoms), fneigh_sys_base + 4*cu.nnode ); // Offset for pi section

        // Pack MM parameters
        pack    ( ff.nnode , ff.apars,      MMpars   +i0n );
        pack    ( ff.nnode , ff.bLs,        BLs      +i0n );
        pack    ( ff.nnode , ff.bKs,        BKs      +i0n );
        pack    ( ff.nnode , ff.Ksp,        Ksp      +i0n );
        pack    ( ff.nnode , ff.Kpp,        Kpp      +i0n );
        // Pack non-bonded parameters (assuming nbmol holds base parameters)
        pack    ( nbmol.natoms, nbmol.REQs, REQs     +i0a );
    }
}


void pack_systems( bool bParams=0, bool bForces=false, bool bVel=false, bool blvec=true, float l_rnd=-1 ){
    for(int isys=0; isys<nSystems; isys++){
        pack_system( isys, ffls[isys], bParams, bForces, bVel, blvec, l_rnd );
    }
}

void unpack_system(  int isys, MMFFsp3_loc& ff, bool bForces=false, bool bVel=false ){
    int i0v = isys * cu.nvecs;
    unpack( ff.nvecs, ff.apos, atoms+i0v );
    if(bForces){ unpack( ff.nvecs, ff.fapos, aforces+i0v ); }
    if(bVel   ){ unpack( ff.nvecs, ff.vapos, avel   +i0v ); }
}

void upload( bool bParams=false, bool bForces=0, bool bVel=true, bool blvec=true ){
    printf("MolWorld_sp3_cuda::upload() -> Uploading HOST to DEVICE\n");
    cu.upload( cu.d_atoms,  atoms, cu.nvecs*nSystems );
    cu.upload( cu.d_constr, constr, cu.nAtoms*nSystems );
    cu.upload( cu.d_constrK, constrK, cu.nAtoms*nSystems );
    cu.upload( cu.d_bboxes,  bboxes, nSystems ); // Assuming bboxes is already Mat3*
    if(bForces){ cu.upload( cu.d_aforces, aforces, cu.nvecs*nSystems ); }
    if(bVel   ){ cu.upload( cu.d_avel,    avel, cu.nvecs*nSystems );    }
    if(blvec){
        cu.upload( cu.d_lvecs,   lvecs, nSystems ); // Assuming lvecs is Mat3*
        cu.upload( cu.d_ilvecs, ilvecs, nSystems ); // Assuming ilvecs is Mat3*
        cu.upload( cu.d_pbcshifts, pbcshifts, cu.npbc*nSystems );
    }
    if(bParams){
        cu.upload( cu.d_neighs,    neighs,    cu.nAtoms*nSystems );
        cu.upload( cu.d_neighCell, neighCell, cu.nAtoms*nSystems );
        cu.upload( cu.d_bkNeighs,  bkNeighs,  cu.nvecs*nSystems );
        cu.upload( cu.d_REQs,      REQs,      cu.nAtoms*nSystems );
        cu.upload( cu.d_MMpars,    MMpars,    cu.nnode*nSystems );
        cu.upload( cu.d_BLs,       BLs,       cu.nnode*nSystems );
        cu.upload( cu.d_BKs,       BKs,       cu.nnode*nSystems );
        cu.upload( cu.d_Ksp,       Ksp,       cu.nnode*nSystems );
        cu.upload( cu.d_Kpp,       Kpp,       cu.nnode*nSystems );
    }
    cu.sync(); // Ensure upload completes
}

void download( bool bForces=false, bool bVel=false ){
    printf("MolWorld_sp3_cuda::download() -> Downloading DEVICE to HOST\n");
    cu.download( cu.d_atoms, atoms, cu.nvecs*nSystems );
    if(bForces){ cu.download( cu.d_aforces, aforces, cu.nvecs*nSystems ); }
    if(bVel   ){ cu.download( cu.d_avel,    avel, cu.nvecs*nSystems );    }
    cu.sync(); // Ensure download completes
}


void printMSystem( int isys, bool blvec=true, bool bilvec=false, bool bNg=true, bool bNgC=true, bool bPos=true, bool bF=false, bool bV=false ){
    int i0a = isys * cu.nAtoms;
    int i0v = isys * cu.nvecs;
    printf( "### System[%i] (CUDA Host Copy) \n", isys );
    if(blvec ){printf("lvec\n");  printMat_cu(lvecs [isys]); } // Use CUDA print
    if(bilvec){printf("ilvec\n"); printMat_cu(ilvecs[isys]); } // Use CUDA print
    for(int i=0; i<cu.nAtoms; i++){ // Print only atoms for topology
        printf("[%i]", i );
        if(bNg )printf(" ng (%3i,%3i,%3i,%3i)",  neighs   [i0a+i].x, neighs   [i0a+i].y, neighs   [i0a+i].z, neighs   [i0a+i].w );
        if(bNgC)printf(" ngC(%2i,%2i,%2i,%2i)",  neighCell[i0a+i].x, neighCell[i0a+i].y, neighCell[i0a+i].z, neighCell[i0a+i].w );
        if(bPos)printf(" pa(%6.3f,%6.3f,%6.3f)", atoms    [i0v+i].x, atoms    [i0v+i].y, atoms    [i0v+i].z );
        if(bF  )printf(" fa(%6.3f,%6.3f,%6.3f)", aforces  [i0v+i].x, aforces  [i0v+i].y, aforces  [i0v+i].z );
        if(bV  )printf(" va(%6.3f,%6.3f,%6.3f)", avel     [i0v+i].x, avel     [i0v+i].y, avel     [i0v+i].z );
        printf("\n" );
    }
    // Optionally print pi-orbitals if needed
}

// Evaluate VF for FIRE (host-side calculation on downloaded data)
void evalVF_new( int nvecs_per_sys, const float4* cvfs_sys, FIRE& fire_sys, float4& MDpar_sys, bool bExploring ){
    Vec3f cvf_sum = Vec3fZero;
    for(int i=0; i<nvecs_per_sys; i++){
        cvf_sum.add( cvfs_sys[i].f );
        // Note: Original code cleared cvfs[i] here. This is wrong if cvfs is GPU data.
        // Clearing should happen on GPU if needed, or a temporary host buffer used.
        // Assuming cvfs_sys is a pointer to the host buffer segment for this system.
    }
    fire_sys.ff = cvf_sum.x; // |F|^2
    fire_sys.vv = cvf_sum.y; // |V|^2
    fire_sys.vf = cvf_sum.z; // <F|V>
    fire_sys.update_params();

    // Update MD parameters based on FIRE state
    MDpar_sys.x = fire_sys.dt;         // dt
    MDpar_sys.y = 1.0f - fire_sys.damping; // damp_coeff (maps to MDpars.z in kernel)
    MDpar_sys.z = fire_sys.cv;         // fire_cv (unused in kernel provided?)
    MDpar_sys.w = fire_sys.cf;         // fire_cf (unused in kernel provided?)
    // Need to reconcile FIRE output (dt, damp, cv, cf) with kernel MDparams input (dt, damp_coeff, Flimit, seed_inc)
    // Kernel updateAtomsMMFFf4 uses MDpars.x=dt, MDpars.z=friction_coeff, MDpars.w=seed_inc?
    // Let's assume MDpars.y needs to be the friction coeff
    MDpar_sys.y = fire_sys.par->damp_max; // Or maybe fixed friction? Let's use FIRE damping coeff
    MDpar_sys.y = 1.0f - fire_sys.damping; // Let's assume friction = 1-damping. Check kernel MDpars usage.
                                           // Kernel uses MDpars.z as friction coeff. Let's update z instead.
    MDpar_sys.z = 1.0f - fire_sys.damping; // friction_coeff
    // We need to store Flimit elsewhere or pass it differently if MDpars.z is friction.
    // Let's keep original MDparams layout: {dt, damp_coeff_FIRE, Flimit, seed_inc}
    // Kernel needs update to use MDpars.y for FIRE damping.
    // Let's assume kernel uses: x=dt, y=damp_coeff_FIRE, z=Flimit, w=seed_inc
    // MDpar_sys.x = fire_sys.dt;
    // MDpar_sys.y = 1.0f - fire_sys.damping; // Or just use fire_sys.damping? check kernel
    // MDpar_sys.z = fire_sys.par-> // Flimit needs to come from somewhere else
    // MDpar_sys.w = // seed increment
    // Let's stick to the original kernel's interpretation: x=dt, z=friction_coeff, y=unused?, w=seed_inc?
    MDpar_sys.x = fire_sys.dt;
    MDpar_sys.z = 1.0f - fire_sys.damping; // Friction coefficient from FIRE
    // MDpar_sys.y, MDpar_sys.w remain untouched or set elsewhere?
    // For now, let's follow the original evalVF_new update pattern for MDpars x,y,z,w:
    MDpar_sys.x = fire_sys.dt;
    MDpar_sys.y = 1.0f - fire_sys.damping;
    MDpar_sys.z = fire_sys.cv;
    MDpar_sys.w = fire_sys.cf;
    // This implies the CUDA kernel needs to be adjusted to use y,z,w for FIRE damping!
    // Or, adjust this function to match the CUDA kernel's MDparams interpretation.
    // Let's match the CUDA kernel interpretation: {dt, ?, friction_coeff, seed_inc/?}
    MDpar_sys.x = fire_sys.dt; // dt
    MDpar_sys.z = 1.0f - fire_sys.damping; // Friction coeff
    // MDpars.y and MDpars.w are not set by FIRE here. Flimit needs separate handling.
}

// Update FIRE state for all systems after downloading cvf buffer
double evalVFs( double Fconv=1e-6 ){
    double F2conv = Fconv*Fconv;
    cu.download( cu.d_cvf, cvfs, cu.nvecs*nSystems ); // Download cvf data
    cu.sync(); // Wait for download

    double F2max = 0;
    iSysFMax = -1;
    bool bAnyConverged = false;

    for(int isys=0; isys<nSystems; isys++){
        nbEvaluation++; // Count evaluations
        int i0v = isys * cu.nvecs;
        evalVF_new( cu.nvecs, cvfs + i0v, fire[isys], MDpars[isys], gopts[isys].bExploring );
        double f2 = fire[isys].ff;
        if(f2 > F2max){ F2max = f2; iSysFMax = isys; }

        // Convergence check and database logic (CPU side)
        if( ( f2 < F2conv ) && (!gopts[isys].bExploring) ){
            bAnyConverged = true; // Mark convergence
            // ... (rest of convergence/database logic from original) ...
            if(bMILAN){
                int i0v_sys = isys * cu.nvecs;
                unpack( ffls[isys].nvecs,  ffls[isys].apos, atoms+i0v_sys); // Unpack converged geometry
                int sameMember = database->addIfNewDescriptor(&ffls[isys]);
                if(sameMember==-1){
                    sprintf(tmpstr,"# %i E %g |F| %g istep=%i isys=%i,", database->getNMembers(), 0.5*fire[isys].vv, sqrt(f2), gopts[isys].istep, isys );
                    nbmol.copyOf( ffls[isys] );
                    Vec3d cog = nbmol.getBBcog();
                    for(int i=0; i<nbmol.natoms; i++){ nbmol.apos[i].sub( cog ); }
                    saveXYZ( "gopt.xyz", tmpstr, false, "a", nPBC_save );
                    database->convergedStructure.push_back(true);
                }
            }
        }
        // Update TDrive based on exploration status (example)
        if( gopts[isys].bExploring ){
            TDrive[isys].x = 1000.0f; // Temperature [K]
            TDrive[isys].y = 0.1f;    // gamma_damp
            TDrive[isys].w = randf(-1.0f, 1.0f); // Seed component
        } else {
            TDrive[isys].y = -1.0f; // Turn off Langevin damping if not exploring
        }
        //fire[isys].print(); // Optional debug print
    }

    // Upload updated MD parameters and TDrive state
    cu.upload( cu.d_MDpars, MDpars, nSystems );
    cu.upload( cu.d_TDrive, TDrive, nSystems );
    // Optionally clear cvf buffer on GPU if needed for next step
    // CUDA_CHECK(cudaMemset(cu.d_cvf, 0, cu.nvecs * nSystems * sizeof(float4)));

    return F2max;
}

// ===============================================
//       Implement    MultiSolverInterface
// ===============================================

virtual double solve_multi ( int nmax, double tol ) override {
    int nitrdione = 0;
    switch(iParalel){
        case -1: // CPU Serial
            printf("solve_multi: Running CPU Serial\n");
            nitrdione = run_multi_serial(nmax, tol);
            break;
        case 0:  // CPU OMP (using base class implementation?)
        case 1:
        case 2:  // CPU OMP + GPU NonBond (original logic)
            printf("solve_multi: Running CPU OMP (+ GPU NonBond if iParalel=2)\n");
            bOcl = (iParalel == 2); // Map bOcl to bGPU_MMFF equivalent
            nitrdione = run_omp_ocl( nmax, tol ); // Name retained from OpenCL
            break;
        case 3:  // Pure GPU
            printf("solve_multi: Running Pure GPU\n");
            bOcl = true; // Ensure GPU flag is set
            nitrdione = run_ocl_opt( nmax, tol ); // Name retained from OpenCL
            break;
        default:
            fprintf(stderr, "Error: Invalid iParalel value: %d\n", iParalel);
            nitrdione = -1;
    }
    return (double)nitrdione; // Return number of iterations done
}

virtual void setSystemReplica (int i) override {
    iSystemCur = i;
    if (iSystemCur < 0 || iSystemCur >= nSystems) {
        fprintf(stderr, "Error: setSystemReplica index %d out of range [0..%d)\n", i, nSystems);
        iSystemCur = 0; // Default to 0
    }
    printf("Switching current system view to replica %d\n", iSystemCur);
    // Download data for the selected system from GPU to host buffer
    int i0v = iSystemCur * cu.nvecs;
    cu.download( cu.d_atoms, atoms + i0v, cu.nvecs);
    cu.download( cu.d_aforces, aforces + i0v, cu.nvecs); // Optional
    cu.download( cu.d_avel, avel + i0v, cu.nvecs);       // Optional
    cu.sync(); // Wait for download

    // Unpack host buffer data into the main ffl object for interaction/visualization
    unpack_system(iSystemCur, ffl, true, true); // Unpack pos, forces, velocities into ffl

    // Update base builder lvec from the current system's lvec (host copy)
    Mat3_from_cu( builder.lvec, lvecs[iSystemCur] ); // Use CUDA conversion
    ffl.setLvec( builder.lvec );
    evalPBCshifts( nPBC, ffl.lvec, pbc_shifts ); // Update base pbc_shifts

    // Optionally update other CPU-side representations if needed
}

virtual void upload_pop( const char* fname ) override {
    printf("MolWorld_sp3_cuda::upload_pop(%s)\n", fname );
    gopt.loadPopXYZ( fname );
    int nmult = gopt.population.size();
    int npara = paralel_size();
    if( nmult != npara ){
        fprintf(stderr, "ERROR in upload_pop: Population size (%i) != number of replicas (%i) => Exit() \n", nmult, npara );
        exit(1);
    }
    gopt.upload_multi(nmult, 0, true, true ); // This should handle packing into host buffers and calling upload()
}

// --- OCL specific kernel execution logic needs replacement ---

int run_ocl_opt( int niter, double Fconv=1e-6 ){
    printf("MolWorld_sp3_cuda::run_ocl_opt() -> Running Pure GPU Optimization\n");
    double F2conv = Fconv*Fconv;
    picked2GPU( ipicked, 1.0f ); // Update constraint if needed

    // --- Ensure Task pointers are replaced by direct launch logic ---
    // setup_MMFFf4_ocl(); // This logic is now implicitly done by checking buffer existence

    nPerVFs = _min(10, niter);
    int nVFs = niter / nPerVFs;
    long T0 = getCPUticks();
    int niterdone = 0;
    double F2 = 0;

    cu.bSubtractVdW = bSubtractVdW; // Set flag in CUDA interface if needed by kernels

    bool bExplore = false; // Check if any system is exploring

    bool bBspline = (gridFF.mode == GridFFmod::BsplineFloat) || (gridFF.mode == GridFFmod::BsplineDouble);

    for(int i=0; i<nVFs; i++){

        if(bGroups){
            // Upload group forces/torques if they change (e.g., during exploration)
            cu.upload( cu.d_gtorqs,  gtorqs, nSystems*cu.nGroup );
            cu.upload( cu.d_gforces, gforces, nSystems*cu.nGroup );
        }

        bExplore = false; // Recheck exploration status each VFs cycle
        for(int isys=0; isys<nSystems; isys++){ if(gopts[isys].bExploring) bExplore = true; }

        if(bAnimManipulation){ animate(); } // Host-side animation logic updates constraints
        if(bMILAN){
            bExplore = updateMultiExploring( Fconv ); // Updates gopts, group forces/torques
        }
        bool bGroupDrive = bGroups && bExplore;

        for(int j=0; j<nPerVFs; j++){
            // --- Kernel Launch Sequence ---
            if( bGroupDrive ) {
                 // cu.run_GroupUpdate(); // Needs implementation
            }

            // Non-bonded + MMFF force calculation
            if(bSubtractVdW) { // Assuming this controls whether non-bonded is run
                if(bSurfAtoms) { // Interaction with surface
                    if(bGridFF) { // GridFF interaction
                        if(bBspline) {
                            // cu.run_NBFF_Grid_Bspline(); // Needs implementation
                        } else {
                            // cu.run_NBFF_Grid(); // Needs implementation
                        }
                    } else { // Direct surface atom interaction
                        // cu.run_NBFF();      // Atom-atom non-bonded
                        // cu.run_SurfAtoms(); // Morse interaction with surface atoms
                    }
                } else { // No surface atoms
                     cu.run_getNonBond(nPBC); // Standard non-bonded
                }
            }
            // MMFF bonded terms
            cu.run_getMMFFf4(); // Calculate bonded forces

            // Apply group forces if needed
            if( bGroupDrive ) {
                 // cu.run_GroupForce(); // Needs implementation
            }

            // Update atoms
            cu.run_updateAtomsMMFFf4(); // Move atoms based on accumulated forces

            niterdone++;
            nloop++;
        } // End inner loop (nPerVFs)

        // Evaluate convergence (requires downloading cvf buffer)
        F2 = evalVFs( Fconv );

        if( F2 < F2conv && !bExplore ){ // Check convergence only if not exploring
            double t = (getCPUticks()-T0)*tick2second;
            if(verbosity>0)
            printf( "run_ocl_opt(nSys=%i|iPara=%i,...) CONVERGED in %i/%i steps, |F|(%g)<%g time %g [ms]( %g [us/step])\n", nSystems, iParalel, niterdone, niter, sqrt(F2), Fconv, t*1000, t*1e+6/niterdone );
            goto run_ocl_opt_exit; // Exit outer loop
        }
    } // End outer loop (nVFs)

run_ocl_opt_exit:
    // Download final positions and forces
    download(true, true); // Download pos, forces, velocities
    cu.sync();

    double t = (getCPUticks()-T0)*tick2second;
    if( niterdone >= niter && verbosity>0)
    printf( "run_ocl_opt(nSys=%i|iPara=%i,...) NOT CONVERGED in %i steps, |F|(%g)>%g time %g [ms]( %g [us/step]) iSysFMax=%i\n", nSystems, iParalel, niter, sqrt(F2), Fconv, t*1000, t*1e+6/niterdone, iSysFMax );

    return niterdone;
}


// --- Other run modes (run_omp_ocl, run_multi_serial) need review ---
// run_omp_ocl mixes CPU and GPU work, which needs careful data synchronization.
// If iParalel=2, it uploads atoms, runs NBFF on GPU, downloads forces, then runs MMFF and dynamics on CPU via OMP.
// This hybrid approach can be complex to manage efficiently.

int run_omp_ocl( int niter_max, double Fconv=1e-3 ){
    printf("MolWorld_sp3_cuda::run_omp_ocl() - Hybrid CPU(OMP)+GPU(NBond)\n");
    double F2conv=Fconv*Fconv;
    double F2max=0;
    int itr=0, niter=niter_max;
    long T00 = getCPUticks();

    #pragma omp parallel shared(niter,itr,F2max,err,gopt_ifound) // Add necessary shared vars
    while(itr<niter){
        if(itr<niter){ // Check condition inside parallel region
            #pragma omp single
            { // --- GPU Part (Non-Bonded) --- executed by one thread
                if(bOcl){ // If GPU is enabled for non-bonded
                    cu.upload( cu.d_atoms, atoms, cu.nvecs * nSystems ); // Upload current positions
                    // --- Launch Non-Bonded Kernel ---
                    // Choose appropriate NB kernel based on flags
                    if(bSurfAtoms) {
                         if(bGridFF){ /* cu.run_NBFF_Grid...() */ }
                         else { /* cu.run_NBFF(); cu.run_SurfAtoms(); */ }
                    } else {
                        cu.run_getNonBond(nPBC);
                    }
                    // --- Download Non-Bonded Forces ---
                    cu.download( cu.d_aforces , aforces, cu.nvecs*nSystems );
                    cu.sync(); // Wait for GPU NB forces
                } else {
                    // If GPU NB is off, clear host forces buffer?
                     _set(aforces, float4Zero, cu.nvecs*nSystems);
                }
            } // End omp single

            // --- CPU Part (Bonded + Dynamics) --- executed in parallel by OMP threads
            #pragma omp for
            for( int isys=0; isys<nSystems; isys++ ){
                // Update exploration state
                if(bGopt) gopts[isys].update();

                // Pack positions from host buffer to CPU FF instance
                unpack_system( isys, ffls[isys], false, false ); // Only positions needed

                // Evaluate bonded terms (CPU)
                ffls[isys].cleanForce(); // Clean CPU forces buffer
                ffls[isys].eval(false);  // Evaluate Bonded terms (angles, bonds, pi-pi etc.)

                // Add Non-Bonded forces (from GPU download or CPU calculation)
                int i0v_sys = isys*cu.nvecs;
                if(bOcl){ // Add forces downloaded from GPU
                    for(int i=0; i<ffls[isys].nvecs; ++i) {
                        ffls[isys].fapos[i].add( aforces[i0v_sys + i].f );
                    }
                } else { // Calculate Non-Bonded on CPU
                    if(bPBC){ ffls[isys].Etot += ffls[isys].evalLJQs_ng4_PBC_simd(); }
                    else    { ffls[isys].Etot += ffls[isys].evalLJQs_ng4_simd    (); }
                    // Add GridFF/Surface forces if applicable (CPU)
                    if(bSurfAtoms){ /* ... */ }
                }

                // Apply constraints, picking forces etc. (CPU)
                if( (ipicked>=0) && (isys==iSystemCur) ){ pullAtom( ipicked, ffls[isys].apos, ffls[isys].fapos ); };
                if(bConstrains){ ffls[isys].Etot += constrs.apply( ffls[isys].apos, ffls[isys].fapos, &ffls[isys].lvec ); }

                // Perform dynamics step (CPU)
                double F2 = 1.0;
                if( gopts[isys].bExploring ){
                    // Apply exploration constraints/forces
                    ffls[isys].Etot += gopts[isys].constrs.apply( ffls[isys].apos, ffls[isys].fapos, &ffls[isys].lvec );
                    // Apply Langevin dynamics
                    ffls[isys].move_Langevin( opts[isys].dt_max, 10000.0f, gopts[isys].gamma_damp, gopts[isys].T_target );
                    if(bToCOG){ Vec3d cog=average( ffls[isys].natoms, ffls[isys].apos ); move( ffls[isys].natoms, ffls[isys].apos, cog*-1.0 ); }
                } else {
                    // Apply FIRE dynamics
                    F2 = opts[isys].move_FIRE();
                }

                // Pack updated positions back to host buffer
                pack_system( isys, ffls[isys], false, false, false, false ); // Pack only positions

            } // End omp for

            #pragma omp barrier // Wait for all threads to finish dynamics

            // --- Convergence Check --- executed by one thread
            #pragma omp single
            {
                F2max = 0; // Reset max force for this iteration
                for(int isys=0; isys<nSystems; isys++){
                    // Need to recalculate F2 if exploring, or use stored value from FIRE
                    double f2_sys = (gopts[isys].bExploring) ? 1e9 : opts[isys].ff; // Use stored FIRE force^2
                    F2max = fmax(F2max, f2_sys);
                }

                nloop++;
                itr++;
                if( !bGopt && F2max < F2conv ){ // Check convergence if not doing global opt
                    niter=0; // Stop iterations
                    double T1 = (getCPUticks()-T00)*tick2second;
                    if(verbosity>0) printf( "run_omp_ocl(...) CONVERGED in %i steps |F|=%g time=%g[ms]\n", itr, sqrt(F2max), T1*1000 );
                    itr--; // Adjust count as this iteration finished early
                }
                // Global optimization convergence/found logic
                if( bGopt ){ /* ... GOpt checks ... */ }

            } // End omp single

        } // End check if(itr<niter)
    } // End while loop

    // Copy final state of current system view back to main ffl
    unpack_system(iSystemCur, ffl, true, true); // Unpack pos, forces, vel

    double T1 = (getCPUticks()-T00)*tick2second;
    if(itr>=niter_max && verbosity>0) printf( "run_omp_ocl(...) NOT CONVERGED in %i steps |F|=%g time=%g[ms]\n", itr, sqrt(F2max), T1*1000 );
    return itr;
}


}; // class MolWorld_sp3_cuda

#endif