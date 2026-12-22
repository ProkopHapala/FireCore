#ifndef  OCL_MM_h
#define  OCL_MM_h

/*
This is a OpenCL interface for Classical Forcefield such as  MMFFf4 (molecular mechanics with 4 neighbor), GridFF, and PP-AFM (probe particle AFM)
It can simulate multiple replica of systems in parallel in order to exploit GPU parallelism and use all cores of the GPU even when simulating small systems (<100-1000 atoms)
Non-covalent interactions are calculated in periodic boundary conditions (PBC) excluding interactions between bonded atoms which is recognized from list of neighbors and its cell indexes
Non-covalent interactions between dynamical atoms consist of Lennard-Jones (LJ) and Coulomb interactions and Hydrogen bond correction (pseudo-charge H)
Non-covalent with rigid substrate (Pauli repulsion, London dispersion, and Coulomb electrostatics) is calculated using GridFF by 3D texture interpolation
*/

//#include "OCL_DFT.h"
#include "OCL.h"
//#include "NBFF.h"

// coversions between OpenCL and C++ types
void v2f4  ( const Vec3d& v, float4& f4 ){ f4.x=(float)v.x; f4.y=(float)v.y; f4.z=(float)v.z; };                      // pack Vec3d to float4
void f4toV3( const cl_float4& f4, Vec3d& v ){ v.x=f4.s[0]; v.y=f4.s[1]; v.z=f4.s[2]; };                               // unpack float4 to Vec3d
void v2i4( const Vec3i& v, int4& f4   ){ f4.x=(float)v.x; f4.y=(float)v.y; f4.z=(float)v.z; };                        // pack Vec3i to int4
//void v2f4( const Vec3d& v, cl_float4& f4 ){ f4.s[0]=(cl_float)v.x; f4.s[1]=(cl_float)v.y; f4.s[2]=(cl_float)v.z; }; // pack Vec3d to float4
cl_float4 cl_f4( const Vec3d& v ){ return (cl_float4){(cl_float)v.x,(cl_float)v.y,(cl_float)v.z,0.f}; };              // pack Vec3d to float4

// see https://stackoverflow.com/questions/33119233/opencl-using-struct-as-kernel-argument
typedef struct __attribute__ ((packed)) cl_Mat3{
    cl_float4 a;
    cl_float4 b;
    cl_float4 c;
}st_foo;


inline void printMat( const cl_Mat3& mat  ){
	printf( " %f %f %f \n", mat.a.s[0], mat.a.s[1], mat.a.s[2] );
	printf( " %f %f %f \n", mat.b.s[0], mat.b.s[1], mat.b.s[2] );
	printf( " %f %f %f \n", mat.c.s[0], mat.c.s[1], mat.c.s[2] );
}

// pack Mat3d to OpenCL cl_Mat3
void Mat3_to_cl( const Mat3d& m, cl_Mat3& clm ){ 
    //v2f4( m.a, clm.a ); v2f4( m.b, clm.b ); v2f4( m.c, clm.c ); 
    clm.a = cl_f4( m.a );
    clm.b = cl_f4( m.b );
    clm.c = cl_f4( m.c );
}

// unpack OpenCL cl_Mat3 to Mat3d
void Mat3_from_cl( Mat3d& m, const cl_Mat3& clm ){ 
    f4toV3( clm.a, m.a );
    f4toV3( clm.b, m.b );
    f4toV3( clm.c, m.c );
}

//=======================================================================
//=======================================================================

class OCL_MM: public OCLsystem { public:
    cl_program program_relax=0;
    cl_program program_nonbond_pn=0;   // composed EpairSR.cl+relax_nonbond_pn.cl (fused + real-only); build opts bind SR3 or SR4
    cl_program program_epair_sr=0;     // composed EpairSR.cl+relax_epair.cl (split addEpairPN_ex2); same SR binding as program_nonbond_pn
    cl_program program_replica=0;      // composed preamble+relax_multi.cl(REPLICA_LOCAL)+EpairSR.cl+relax_nonbond_pn.cl+relax_replica.cl — mdReplica kernel (T4)
    int        replica_sr_model_built=0; // 0=none; SR model bound into program_replica
    int        ibuff_exclMask=-1;      // [idum0] uint2 exclusion bitmasks for mdReplica (built host-side from system-0 excl rows, symmetrized)
    int        iarg_step_mdReplica=-1; // kernel-arg index of step0 in mdReplica — re-set per launch (noise counter base = nloop)
    int        iarg_nsub_mdReplica=-1; // kernel-arg index of nsub in mdReplica — re-set per launch
    int        iarg_bconstr_mdReplica=-1; // kernel-arg index of bConstr in mdReplica
    int        pn_sr_model_built=0;    // 0=none; compile-time SR model already built into the PN programs
    float4 GFFparams_pn{0.0f,1.6f,0.f,0.f}; // PN D5 (Rdamp,alphaMorse,0,0); production defaults Rdamp=0,kMorse=1.6 — rebound from ffl at setup

    // dimensions
    int nAtoms=0, nGroup=0, nGroupTot=0;
    int iarg_step_updateAtoms=-1;   // kernel-arg index of the MD step counter in updateAtomsMMFFf4 (-1 = not bound); re-set per step via clSetKernelArg (Langevin noise counter)
    int nnode=0, nvecs=0, nneigh=0, npi=0, nSystems=0, nbkng=0, ncap=0; // nnode: number of node atoms; nvecs: number of vectors (atoms and pi-orbitals); nneigh: number of neighbors); npi: number of pi orbitals; nSystems: number of system replicas; nbkng: number of back-neighbors; ncap: number of capping atoms
    int nMaxSysNeighs = 64;

    int4   print_mask{1,1,1,1};  // what to print on GPU
    int4   nDOFs    {0,0,0,0};   // number of DOFs (nAtoms,nnode,nSystems,0)
    int4   nPBC     {0,0,0,0};   // number of PBC images in each direction (nx,ny,nz,0)
    int    npbc=0;               // total number of PBC images
    int    bSubtractVdW=1;       // subtract non-bonded interactions for atoms bonnded to common neighbor ?
    bool   bUseTexture=false;
    //float4 md_params{0.05,0.9,100.0,0.0};     // (dt,cdamp,forceLimit)
    float4 md_params{0.05,0.98,100.0,0.0};      // (dt,cdamp,forceLimit)
    //float4 md_params{0.05,0.995,100.0,0.0};   // (dt,cdamp,forceLimit)
    
    int    niter;                    // number of iterations in relax
    float4 GFFparams{1.0,1.5,0.,0.}; // (Rdamp, alphaMorse, 0, 0) for GridFF

    cl_Mat3 cl_lvec;      // lattice vectors         - DEPRECATED: but we do not need them anymore, we use arrays of lattice vectors for each system
    cl_Mat3 cl_invLvec;   // inverse lattice vectors - DEPRECATED: but we do not need them anymore, we use arrays of lattice vectors for each system

    // OpenCL buffers and textures ids
    int ibuff_atoms=-1,ibuff_aforces=-1,ibuff_neighs=-1,ibuff_neighCell=-1,ibuff_excl=-1;
    int ibuff_srParams=-1;   // PN short-range records xyz=(eAmp0,eAmp1,realWeight),w=0, atom-stride float4, resident like REQs
    int ibuff_avel=-1,ibuff_cvf=-1, ibuff_cvfsum=-1, ibuff_brakemask=-1, ibuff_neighForce=-1,  ibuff_bkNeighs=-1, ibuff_bkNeighs_new=-1;
    int ibuff_REQs=-1, ibuff_MMpars=-1, ibuff_BLs=-1,ibuff_BKs=-1,ibuff_Ksp=-1, ibuff_Kpp=-1;   // MMFFf4 params
    int ibuff_lvecs=-1, ibuff_ilvecs=-1,ibuff_MDpars=-1,ibuff_TDrive=-1, ibuff_pbcshifts=-1; 
    int ibuff_constr=-1;
    int ibuff_constrK=-1;
    int ibuff_bboxes=-1;
    int ibuff_sysneighs=-1;
    int ibuff_sysbonds=-1;

    int ibuff_samp_ps=-1;
    int ibuff_samp_fs=-1;
    int ibuff_samp_REQ=-1;
    // OpenCL buffers and textures ids
    int itex_FE_Paul=-1;
    int itex_FE_Lond=-1;
    int itex_FE_Coul=-1;
    int itex_BsplinePLQH=-1;
    int ibuff_BsplinePLQ=-1;

    int ibuff_atoms_surf=-1;
    int ibuff_REQs_surf =-1;
    int ibuff_dipole_ps=-1;
    int ibuff_dipoles  =-1;

    int ibuff_granges   = -1;  // 2 // (i0,i1) range of indexes specifying the group
    int ibuff_g2a       = -1;  // 3 // (i0,i1) atom to group mapping
    int ibuff_a2g       = -1;  // 5 // atom to group maping (index)   
    int ibuff_gforces   = -1;  // 6 // linar forces appliaed to atoms of the group
    int ibuff_gtorqs    = -1;  // 7 // {hx,hy,hz,t} torques applied to atoms of the group
    int ibuff_gcenters  = -1;  // 8 // centers of rotation (for evaluation of the torque
    int ibuff_gfws      = -1;
    int ibuff_gups      = -1; 
    int ibuff_gweights  = -1;
    int ibuff_gfweights = -1; 

    // ------- Grid
    //size_t Ns[4]; // = {N0, N1, N2};
    //size_t Ntot;
    int natom_surf=0;  // number of atoms in surface
    int4    grid_n;    // number of grid points in each direction (nx,ny,nz,0)
    //float4  grid_p0       { 0.f, 0.f, 0.f, 0.f };
    //float4  grid_shift0   { 0.f, 0.f, 0.f, 0.f };
    //float4  grid_shift0_p0{ 0.f, 0.f, 0.f, 0.f };

    //Quat4f  surf_p0       { 0.f, 0.f, 0.f, 0.f }; // surface shift0
    Quat4f  grid_p0       { 0.f, 0.f, 0.f, 0.f }; // grid origin
    Quat4f  grid_shift0   { 0.f, 0.f, 0.f, 0.f }; // grid shift
    Quat4f  grid_shift0_p0{ 0.f, 0.f, 0.f, 0.f }; // grid shift + origin
    Quat4f  grid_step     { 0.f, 0.f, 0.f, 0.f }; // grid cell step ( assuming it is orghogonal )
    Quat4f  grid_invStep  { 0.f, 0.f, 0.f, 0.f }; // inverse grid cell step (assuming it is orghogonal)

    cl_Mat3 cl_dGrid;       // grid cell step (voxel rhombus)
    cl_Mat3 cl_diGrid;      // inverse grid cell step
    cl_Mat3 cl_grid_lvec;   // grid lattice vectors
    cl_Mat3 cl_grid_ilvec;  // inverse grid lattice vectors

    
    // =================== PP_AFM - Probe Particle AFM variables

        int itex_FEAFM      =-1;     // Forcefield texture with Force and Energy for AFM  
        int ibuff_afm_ps    =-1;     // buffer with AFM probe particle positions at which we sample the forcefield
        int ibuff_afm_ws    =-1;     // buffer with AFM probe particle weights (for convolution)
        int ibuff_afm_FEout =-1;     // buffer with AFM probe particle Force and Energy output
        int ibuff_afm_PPpos =-1;     // buffer with AFM probe particle positions after relaxation

        int4     afm_nPBC{0,0,0,0};        // number of PBC images in each direction (nx,ny,nz,0)
        int4     afm_grid_n{0,0,0,0};      // number of grid points in each direction (nx,ny,nz,0)
        Quat4f   afm_grid_p0{0.,0.,0.,0.}; // grid origin
        cl_Mat3  afm_grid_lvec;            // grid lattice vectors
        cl_Mat3  afm_grid_ilvec;           // inverse grid lattice vectors
        //float4 tipRot[3]={{1.,0.,0.,0.},{0.,1.,0.,0.},{0.,0.,1.,0.1}};  // tip rotation
        cl_Mat3  tipRot;                                          // tip rotation
        float4  afm_relax_params{0.5f,0.1f,0.000001f,0.5f};       // (dt,cdamp,forceLimit,forceLimit2)
        //float4  tipParams{  1.661f, 0.0091063f, -0.1f, 0.0f };  // tip stiffness
        float4  tipParams{  1.661f, 0.0091063f, 0.0f, 0.0f };     // 
        float4  tip_stiffness { -0.03f,-0.03f,-0.03f,-1.00 };  // tip stiffness
        float4  tip_dpos0{0.0f,0.0f,-4.0f, 4.0f};    
        //float4  tip_Qs {-0.0f,-0.4f,-0.0f,0.0f};
        //float4  tip_Qs {-0.4f,+0.4f,-0.0f,0.0f};
        float4  tip_Qs {-2.0f,+4.0f,-2.0f,0.0f};        // tip charge
        float4  tip_QZs{-0.1f, 0.0f,+0.1f,0.0f};        // tip charge z-position
        float4  afm_surfFF{0.f,0.f,0.f,0.f};            // surface forcefield parameters
        int     afm_nz,afm_nzout, afm_nMaxItr=128;      // number of z-slices, number of z-slices in output, max number of iterations

    // ====================== Functions


    void makeKrenels_MM( const char*  cl_src_dir ){
        printf( "makeKrenels_MM() \n" );
        char srcpath[1024];
        sprintf( srcpath, "%s/relax_multi.cl", cl_src_dir );     
        buildProgram( srcpath, program_relax );
        newTask( "getNonBond"             ,program_relax, 2);
        newTask( "getNonBond_ex2"         ,program_relax, 2);
        newTask( "getNonBond_GridFF"      ,program_relax, 2);
        newTask( "getNonBond_GridFF_Bspline",program_relax, 2);
        newTask( "getNonBond_GridFF_Bspline_ex2",program_relax, 2);
        newTask( "getNonBond_GridFF_Bspline_tex",program_relax, 2);
        newTask( "getMMFFf4"              ,program_relax, 2);
        newTask( "getMMFFf4PN"            ,program_relax, 2); // PN linear-angle bonded law (same buffers as getMMFFf4, no bSubtractVdW)
        newTask( "cleanForceMMFFf4"       ,program_relax, 2);
        newTask( "updateGroups"           ,program_relax, 1);
        newTask( "groupForce"             ,program_relax, 2);
        newTask( "updateAtomsMMFFf4"      ,program_relax, 2);
        newTask( "reduceClearCVF"         ,program_relax, 2);
        newTask( "applyBrakes"            ,program_relax, 2);
        newTask( "printOnGPU"             ,program_relax, 2);

        newTask( "getSurfMorse"           ,program_relax, 2);
        newTask( "getSurfFlat"            ,program_relax, 2);
        newTask( "make_GridFF"            ,program_relax, 1);
        newTask( "sampleGridFF"           ,program_relax, 1);
        newTask( "addDipoleField"         ,program_relax, 1);
        newTask( "evalMMFFf4_local1"      ,program_relax, 2);
        newTask( "evalMMFFf4_local2"      ,program_relax, 2);
        newTask( "evalMMFFf4_local_test"  ,program_relax, 2);
        newTask( "PPAFM_makeFF"           ,program_relax, 1);
        newTask( "PPAFM_scan"             ,program_relax, 1);
        newTask( "PPAFM_scan_df"          ,program_relax, 1);

        newTask( "getShortRangeBuckets"    ,program_relax, 1); 

        //newTask( "write_toImg"     ,program_relax, 3,{0,0,0,0},{1,1,1,0} );
        printf( "... makeKrenels_MM() DONE \n" );
    }

    // ================= PN (epair/short-range) kernels — Agent_9 host integration
    // Composition follows the A2 recipe byte-exactly: exact bytes of EpairSR.cl concatenated with the kernel source,
    // built with "-cl-std=CL2.0 -DSR_EVAL=getSR4_EF". No include preprocessing. SR_EVAL is a compile-time macro.

    static unsigned long long fnv1a64( const char* data, size_t n, unsigned long long h=14695981039346656037ULL ){
        for(size_t i=0;i<n;i++){ h ^= (unsigned char)data[i]; h *= 1099511628211ULL; }
        return h;
    }

    /// Read whole file into memory (binary-exact). Caller frees.
    static char* readFileBytes( const char* path, size_t& len ){
        FILE* f=fopen(path,"rb");
        if(!f){ printf("ERROR in OCL_MM::readFileBytes(): cannot open %s => Exit()\n", path); exit(0); }
        fseek(f,0,SEEK_END); len=ftell(f); rewind(f);
        char* buf=(char*)malloc(len);
        if(fread(buf,1,len,f)!=(size_t)len){ printf("ERROR in OCL_MM::readFileBytes(): short read %s => Exit()\n", path); exit(0); }
        fclose(f);
        return buf;
    }

    /// Build OpenCL program from byte concatenation of two source files, cached on disk keyed by content+options hash.
    /// The cache file is only a vehicle because clCreateProgramWithSource is fed through the file-based buildProgram path;
    /// the hash keying guarantees rebuild whenever sources or options change. Returns CL error code.
    int buildProgramComposed2( const char* srcA, const char* srcB, const char* build_options, cl_program& prog, const char* tag ){
        size_t lenA,lenB;
        char* bytesA=readFileBytes(srcA,lenA);
        char* bytesB=readFileBytes(srcB,lenB);
        // A2 recipe: byte concatenation; EpairSR.cl already ends with newline, add one only if missing
        int needNL = (lenA>0 && bytesA[lenA-1]!='\n') ? 1 : 0;
        size_t lenTot=lenA+needNL+lenB;
        unsigned long long h=14695981039346656037ULL;
        h=fnv1a64(bytesA,lenA,h);
        h=fnv1a64(bytesB,lenB,h);
        h=fnv1a64(build_options,strlen(build_options),h);
        char cachepath[1024];
        sprintf(cachepath,"/tmp/firecore_pn_cache_%s_%016llx.cl", tag, h );
        FILE*ftest=fopen(cachepath,"rb");
        bool bCacheHit=(ftest!=0);
        if(ftest)fclose(ftest);
        if(!bCacheHit){
            FILE* fo=fopen(cachepath,"wb");
            if(!fo){ printf("ERROR in OCL_MM::buildProgramComposed2(): cannot write cache %s => Exit()\n", cachepath); exit(0); }
            fwrite(bytesA,1,lenA,fo);
            if(needNL)fwrite("\n",1,1,fo);
            fwrite(bytesB,1,lenB,fo);
            fclose(fo);
        }
        printf( "OCL_MM::buildProgramComposed2(%s) bytes=%zu+%zu%s cache=%s hit=%i options(%s)\n", tag, lenA, lenB, needNL?"+1NL":"", cachepath, (int)bCacheHit, build_options );
        int err = buildProgram( cachepath, prog, build_options );
        free(bytesA); free(bytesB);
        if(err!=CL_SUCCESS){ printf("ERROR in OCL_MM::buildProgramComposed2(%s): build failed => Exit()\n", tag); exit(0); }
        return err;
    }

    /// Build the composed PN programs and create kernel tasks. sr_model is compile-time bound (3=SR3+MIX, 4=SR4).
    /// When bPBC==false, compiles with -DPN_NO_PBC (drops ~17-23 live registers for isolated scans).
    bool pn_bPBC_built = true;
    void makeKernels_PN( const char* cl_src_dir, int sr_model=4, bool bPBC=true ){
        printf( "OCL_MM::makeKernels_PN(sr_model=%i,bPBC=%i)\n", sr_model, (int)bPBC );
        if( sr_model!=3 && sr_model!=4 ){ printf("ERROR in OCL_MM::makeKernels_PN(): unsupported sr_model=%i (supported: 3=SR3,4=SR4) => Exit()\n", sr_model); exit(0); }
        if( pn_sr_model_built!=0 && (pn_sr_model_built!=sr_model || pn_bPBC_built!=bPBC) ){
            printf("ERROR in OCL_MM::makeKernels_PN(): programs already built for sr_model=%i bPBC=%i, cannot rebuild as %i/%i in same context => Exit()\n", pn_sr_model_built, (int)pn_bPBC_built, sr_model, (int)bPBC); exit(1);
        }
        char srcEpair[1024], srcNonbond[1024], srcEpSR[1024];
        sprintf( srcEpair,  "%s/EpairSR.cl",          cl_src_dir );
        sprintf( srcNonbond,"%s/relax_nonbond_pn.cl", cl_src_dir );
        sprintf( srcEpSR,   "%s/relax_epair.cl",      cl_src_dir );
        // Mirror pyBall/OCL/MolecularDynamics.py::init_PN build options exactly.
        char build_options[256];
        sprintf( build_options, "%s%s",
            (sr_model==3) ? "-cl-std=CL2.0 -DSR_EVAL=getSR3_EF -DSR_MIX_SR3" : "-cl-std=CL2.0 -DSR_EVAL=getSR4_EF",
            bPBC ? "" : " -DPN_NO_PBC" );
        if( program_nonbond_pn==0 ){
            buildProgramComposed2( srcEpair, srcNonbond, build_options, program_nonbond_pn, "nonbond_pn" );
        }
        if( program_epair_sr==0 ){
            buildProgramComposed2( srcEpair, srcEpSR,    build_options, program_epair_sr,   "epair_sr"   );
        }
        if( pn_sr_model_built==0 ){
            newTask( "getNonBondPN_ex2",   program_nonbond_pn, 2 );
            newTask( "getNonBondReal_ex2", program_nonbond_pn, 2 );
            newTask( "getNonBondRealStripe", program_nonbond_pn, 2 );
            newTask( "addEpairPN_ex2",     program_epair_sr,   2 );
            newTask( "addEpairPNStripe",   program_epair_sr,   2 );
            pn_sr_model_built = sr_model;
            pn_bPBC_built     = bPBC;
        }
        printf( "... OCL_MM::makeKernels_PN() DONE build_options(%s)\n", build_options );
    }

    // ================= mdReplica kernel (T4) — workgroup-per-replica local-memory MD, nsub steps per launch.
    // Composition contract (relax_replica.cl header): preamble(#defines) + relax_multi.cl(REPLICA_LOCAL build) + EpairSR.cl
    // + relax_nonbond_pn.cl(REPLICA_LOCAL-guarded) + relax_replica.cl. Validated against the tiled path at 5.3e-7 eV/A
    // force parity on 4 non-identical replicas (python harness, 2026-12-22). Design/acceptance: doc/Tasks/HbondEpair/replica_kernel_and_thermostat_design_2026-12-22.

    /// Build the composed replica program. Dimensions are compile-time macros (NR/ND/NN/NV/NA) — local memory arrays
    /// and loop bounds must be compile-time constants; rebuild required when the molecule changes (guarded).
    int replica_dims_built[5]={0,0,0,0,0};   // NR,ND,NN,NV,NA of the built program
    void makeKernels_Replica( const char* cl_src_dir, int sr_model, int NR, int ND, int NN, int NV, int NA ){
        printf( "OCL_MM::makeKernels_Replica(sr_model=%i NR,ND,NN,NV,NA=%i,%i,%i,%i,%i)\n", sr_model, NR,ND,NN,NV,NA );
        if( sr_model!=3 && sr_model!=4 ){ printf("ERROR in OCL_MM::makeKernels_Replica(): unsupported sr_model=%i => Exit()\n", sr_model); exit(0); }
        if( NR>32 ){ printf("ERROR in OCL_MM::makeKernels_Replica(): idum0=%i exceeds 32 lanes (exclusion bitmask is uint32) => Exit()\n", NR); exit(0); }
        if( ND>NR ){ printf("ERROR in OCL_MM::makeKernels_Replica(): ndum=%i > idum0=%i (dummy bitmask covers only NR bits) => Exit()\n", ND, NR); exit(0); }
        if( NN>32 ){ printf("ERROR in OCL_MM::makeKernels_Replica(): nnode=%i exceeds 32 lanes (one lane per node) => Exit()\n", NN); exit(0); }
        if( program_replica!=0 ){
            const int* d=replica_dims_built;
            if( replica_sr_model_built!=sr_model || d[0]!=NR || d[1]!=ND || d[2]!=NN || d[3]!=NV || d[4]!=NA ){
                printf("ERROR in OCL_MM::makeKernels_Replica(): program already built for sr=%i dims=%i,%i,%i,%i,%i — cannot rebuild in same context => Exit()\n", replica_sr_model_built, d[0],d[1],d[2],d[3],d[4]); exit(1);
            }
            return;   // already built with identical parameters
        }
        char srcMulti[1024], srcEpair[1024], srcNonbond[1024], srcReplica[1024];
        sprintf( srcMulti,  "%s/relax_multi.cl",      cl_src_dir );
        sprintf( srcEpair,  "%s/EpairSR.cl",          cl_src_dir );
        sprintf( srcNonbond,"%s/relax_nonbond_pn.cl", cl_src_dir );
        sprintf( srcReplica,"%s/relax_replica.cl",    cl_src_dir );
        // preamble — the REPLICA_LOCAL adaptation macros (byte-identical physics in production compile, hooks added in T4 step 1)
        char preamble[2048];
        sprintf( preamble,
            "#define REPLICA_LOCAL\n#define DYN_AS __local\n#define BOND_IG get_local_id(0)\n#define BOND_IS 0\n"
            "#define NR %i\n#define ND %i\n#define NN %i\n#define NV %i\n#define NA %i\n"
            "#define SR_EVAL %s\n%s\n",
            NR,ND,NN,NV,NA, (sr_model==3)?"getSR3_EF":"getSR4_EF", (sr_model==3)?"#define SR_MIX_SR3":"" );
        const char* build_options = "-cl-std=CL2.0";
        // content-hash caching — same recipe as buildProgramComposed2, generalized to preamble+4 files
        size_t lens[4]; char* bytes[4];
        const char* paths[4] = { srcMulti, srcEpair, srcNonbond, srcReplica };
        unsigned long long h=14695981039346656037ULL;
        h=fnv1a64(preamble,strlen(preamble),h);
        size_t lenTot=strlen(preamble);
        for(int i=0;i<4;i++){ bytes[i]=readFileBytes(paths[i],lens[i]); h=fnv1a64(bytes[i],lens[i],h); lenTot+=lens[i]+1; }
        h=fnv1a64(build_options,strlen(build_options),h);
        char cachepath[1024];
        sprintf(cachepath,"/tmp/firecore_replica_cache_%016llx.cl", h );
        FILE*ftest=fopen(cachepath,"rb");
        bool bCacheHit=(ftest!=0);
        if(ftest)fclose(ftest);
        if(!bCacheHit){
            FILE* fo=fopen(cachepath,"wb");
            if(!fo){ printf("ERROR in OCL_MM::makeKernels_Replica(): cannot write cache %s => Exit()\n", cachepath); exit(0); }
            fwrite(preamble,1,strlen(preamble),fo);
            for(int i=0;i<4;i++){ fwrite(bytes[i],1,lens[i],fo); if(bytes[i][lens[i]-1]!='\n') fwrite("\n",1,1,fo); }
            fclose(fo);
        }
        printf( "OCL_MM::makeKernels_Replica() bytes=%zu cache=%s hit=%i\n", lenTot, cachepath, (int)bCacheHit );
        int err = buildProgram( cachepath, program_replica, build_options );
        for(int i=0;i<4;i++) free(bytes[i]);
        if(err!=CL_SUCCESS){ printf("ERROR in OCL_MM::makeKernels_Replica(): build failed => Exit()\n"); exit(0); }
        newTask( "mdReplica", program_replica, 2 );
        replica_sr_model_built=sr_model;
        replica_dims_built[0]=NR; replica_dims_built[1]=ND; replica_dims_built[2]=NN; replica_dims_built[3]=NV; replica_dims_built[4]=NA;
        printf( "... OCL_MM::makeKernels_Replica() DONE\n" );
    }

    /// mdReplica launch setup — arguments in the exact kernel order (relax_replica.cl). Launch geometry fixed:
    /// global=(32,nSystems), local=(32,1) — one warp per replica. step0/nsub/bConstr re-set per launch via clSetKernelArg.
    OCLtask* setup_mdReplica( int na, int nNode, int idum0, float Rdamp, float alpha, float iSRcut2, float sEpairs, OCLtask* task=0 ){
        printf( "setup_mdReplica(na=%i,nnode=%i,idum0=%i,iSRcut2=%g,sEpairs=%g)\n", na, nNode, idum0, iSRcut2, sEpairs );
        if(task==0) task = getTask("mdReplica");
        if(!task){ printf("ERROR in OCL_MM::setup_mdReplica(): task missing (makeKernels_Replica not called?) => Exit()\n"); exit(1); }
        if( ibuff_exclMask<0 ){ ibuff_exclMask = newBuffer( "exclMask", idum0, sizeof(cl_uint2), 0, CL_MEM_READ_ONLY ); }   // filled host-side by MolWorld (symmetrized system-0 masks)
        task->local.x  = 32;
        task->local.y  = 1;
        task->global.x = 32;
        task->global.y = nSystems;
        useKernel( task->ikernel );
        nDOFs.x=na;
        nDOFs.y=nNode;
        int err=0;
        err |= _useArg   ( nDOFs           ); // 1  nDOFs
        err |= useArgBuff( ibuff_atoms     ); // 2  apos
        err |= useArgBuff( ibuff_avel      ); // 3  avel
        err |= useArgBuff( ibuff_aforces   ); // 4  aforce
        err |= useArgBuff( ibuff_cvfsum    ); // 5  cvfsum
        err |= useArgBuff( ibuff_REQs      ); // 6  REQs
        err |= useArgBuff( ibuff_srParams  ); // 7  srP
        err |= useArgBuff( ibuff_exclMask  ); // 8  exclM
        err |= useArgBuff( ibuff_neighs    ); // 9  neighs    (system-0 copy read — BOND_IS=0)
        err |= useArgBuff( ibuff_neighCell ); // 10 neighCell
        err |= useArgBuff( ibuff_MMpars    ); // 11 apars
        err |= useArgBuff( ibuff_BLs       ); // 12 bLs
        err |= useArgBuff( ibuff_BKs       ); // 13 bKs
        err |= useArgBuff( ibuff_Ksp       ); // 14 Ksp
        err |= useArgBuff( ibuff_Kpp       ); // 15 Kpp
        err |= useArgBuff( ibuff_lvecs     ); // 16 lvecs
        err |= useArgBuff( ibuff_pbcshifts ); // 17 shifts   (shifts[0]=0, npbc=1)
        err |= useArgBuff( ibuff_bkNeighs  ); // 18 bk       (system-0 rows are zero-based — correct indices into local FN)
        err |= useArgBuff( ibuff_constr    ); // 19 constr
        err |= useArgBuff( ibuff_constrK   ); // 20 constrK
        err |= useArgBuff( ibuff_bboxes    ); // 21 bboxes
        err |= useArgBuff( ibuff_MDpars    ); // 22 MDparams (dt,Flimit,velocity-damping,cf) — C++ layout
        err |= useArgBuff( ibuff_TDrive    ); // 23 TDrives
        err |= _useArg   ( Rdamp           ); // 24 Rdamp
        err |= _useArg   ( alpha           ); // 25 alpha (kMorse)
        err |= _useArg   ( iSRcut2         ); // 26 iSRcut2
        err |= _useArg   ( sEpairs         ); // 27 sEp
        iarg_step_mdReplica    = argCounter;   err |= useArg( 0 );  // 28 step0  — re-set per launch
        iarg_nsub_mdReplica    = argCounter;   err |= useArg( 0 );  // 29 nsub   — re-set per launch
        iarg_bconstr_mdReplica = argCounter;   err |= useArg( 0 );  // 30 bConstr — re-set per launch
        OCL_checkError(err, "setup_mdReplica");
        return task;
    }

    /// Fused PN kernel setup. Arguments in the exact C5 order; first 8 identical to setup_getNonBond_ex2.
    /// Launch geometry: local (32,1), global x round_up(natoms,32), y=nSystems — validated by Agent_7.
    OCLtask* setup_getNonBondPN_ex2( int na, int nNode, Vec3i nPBC_, int idum0, float iSRcut2, float sEpairs, OCLtask* task=0 ){
        if(!pn_bPBC_built && (nPBC_.x || nPBC_.y || nPBC_.z)){ printf("ERROR setup_getNonBondPN_ex2(): nonzero nPBC on PN_NO_PBC program => Exit()\n"); exit(1); }
        printf("setup_getNonBondPN_ex2(na=%i,nnode=%i,idum0=%i,iSRcut2=%g,sEpairs=%g)\n", na, nNode, idum0, iSRcut2, sEpairs );
        if(task==0) task = getTask("getNonBondPN_ex2");
        const int nloc = 32;
        task->local.x  = nloc;
        task->global.x = na + ((na % nloc) ? (nloc - (na % nloc)) : 0);
        task->global.y = nSystems;
        useKernel( task->ikernel );
        nDOFs.x=na;
        nDOFs.y=nNode;
        v2i4( nPBC_, nPBC );
        int err=0;
        err |= _useArg   ( nDOFs      ); // 1  nDOFs
        err |= useArgBuff( ibuff_atoms   ); // 2  apos
        err |= useArgBuff( ibuff_aforces ); // 3  aforce
        err |= useArgBuff( ibuff_REQs    ); // 4  REQs
        err |= useArgBuff( ibuff_excl    ); // 5  excl
        err |= useArgBuff( ibuff_lvecs   ); // 6  lvecs
        err |= _useArg   ( nPBC          ); // 7  nPBC
        err |= _useArg   ( GFFparams_pn  ); // 8  GFFParams (dedicated D5 value, C2)
        err |= _useArg   ( idum0         ); // 9  idum0
        err |= useArgBuff( ibuff_srParams); // 10 srParams
        err |= _useArg   ( iSRcut2       ); // 11 iSRcut2
        err |= _useArg   ( sEpairs       ); // 12 sEpairs
        OCL_checkError(err, "setup_getNonBondPN_ex2");
        return task;
    }

    /// Real-only pass setup. 9-argument ABI: common 8 + idum0. Launch geometry identical to fused kernel.
    /// Writes (overwrites) aforce of real atoms; must run before addEpairPN_ex2 in split mode.
    OCLtask* setup_getNonBondReal_ex2( int na, int nNode, Vec3i nPBC_, int idum0, OCLtask* task=0 ){
        if(!pn_bPBC_built && (nPBC_.x || nPBC_.y || nPBC_.z)){ printf("ERROR setup_getNonBondReal_ex2(): nonzero nPBC on PN_NO_PBC program => Exit()\n"); exit(1); }
        printf("setup_getNonBondReal_ex2(na=%i,nnode=%i,idum0=%i)\n", na, nNode, idum0 );
        if(task==0) task = getTask("getNonBondReal_ex2");
        const int nloc = 32;
        task->local.x  = nloc;
        // Launch over all natoms so dummy workgroups zero their aforce rows via the workgroup-uniform fast exit (preserves additive addEpairPN_ex2 contract)
        task->global.x = na + ((na % nloc) ? (nloc - (na % nloc)) : 0);
        task->global.y = nSystems;
        useKernel( task->ikernel );
        nDOFs.x=na;
        nDOFs.y=nNode;
        v2i4( nPBC_, nPBC );
        int err=0;
        err |= _useArg   ( nDOFs      ); // 1  nDOFs
        err |= useArgBuff( ibuff_atoms   ); // 2  apos
        err |= useArgBuff( ibuff_aforces ); // 3  aforce
        err |= useArgBuff( ibuff_REQs    ); // 4  REQs
        err |= useArgBuff( ibuff_excl    ); // 5  excl
        err |= useArgBuff( ibuff_lvecs   ); // 6  lvecs
        err |= _useArg   ( nPBC          ); // 7  nPBC
        err |= _useArg   ( GFFparams_pn  ); // 8  GFFParams (dedicated D5 value, C2)
        err |= _useArg   ( idum0         ); // 9  idum0
        OCL_checkError(err, "setup_getNonBondReal_ex2");
        return task;
    }

    /// Striped-layout variant (2026-12-22): identical 9-arg ABI and physics as getNonBondReal_ex2, but one workgroup per
    /// destination atom with sources striped over the 32 lanes — fills the GPU for small systems (6 -> 192 workgroups on ice64,
    /// prototype measured 32x on the real-real pass). Launch geometry: global.x = natoms*32 exactly, local (32,1).
    /// Legacy kernel stays available; selection is runtime via MolWorld_sp3_multi::nbStripeMode.
    OCLtask* setup_getNonBondRealStripe( int na, int nNode, Vec3i nPBC_, int idum0, OCLtask* task=0 ){
        if(!pn_bPBC_built && (nPBC_.x || nPBC_.y || nPBC_.z)){ printf("ERROR setup_getNonBondRealStripe(): nonzero nPBC on PN_NO_PBC program => Exit()\n"); exit(1); }
        printf("setup_getNonBondRealStripe(na=%i,nnode=%i,idum0=%i)\n", na, nNode, idum0 );
        if(task==0) task = getTask("getNonBondRealStripe");
        const int nloc = 32;
        task->local.x  = nloc;
        task->global.x = na*nloc;   // one workgroup per atom (incl. dummy rows — they write zero and fast-exit); no padding needed
        task->global.y = nSystems;
        useKernel( task->ikernel );
        nDOFs.x=na;
        nDOFs.y=nNode;
        v2i4( nPBC_, nPBC );
        int err=0;
        err |= _useArg   ( nDOFs      ); // 1  nDOFs
        err |= useArgBuff( ibuff_atoms   ); // 2  apos
        err |= useArgBuff( ibuff_aforces ); // 3  aforce
        err |= useArgBuff( ibuff_REQs    ); // 4  REQs
        err |= useArgBuff( ibuff_excl    ); // 5  excl
        err |= useArgBuff( ibuff_lvecs   ); // 6  lvecs
        err |= _useArg   ( nPBC          ); // 7  nPBC
        err |= _useArg   ( GFFparams_pn  ); // 8  GFFParams (dedicated D5 value, C2)
        err |= _useArg   ( idum0         ); // 9  idum0
        OCL_checkError(err, "setup_getNonBondRealStripe");
        return task;
    }

    /// Split SR gather kernel setup. 12-argument C5 ABI.
    /// Launch geometry per Agent_8: global x = Rpad+Dpad where Rpad=round_up(idum0,32), Dpad=round_up(natoms-idum0,32);
    /// local (32,1); y=nSystems. Two padded spans: real destinations [0,Rpad), dummy destinations [Rpad,Rpad+Dpad).
    OCLtask* setup_addEpairPN_ex2( int na, int nNode, Vec3i nPBC_, int idum0, float iSRcut2, float sEpairs, OCLtask* task=0 ){
        if(!pn_bPBC_built && (nPBC_.x || nPBC_.y || nPBC_.z)){ printf("ERROR setup_addEpairPN_ex2(): nonzero nPBC on PN_NO_PBC program => Exit()\n"); exit(1); }
        const int nloc = 32;
        int ndum = na - idum0;
        int Rpad = idum0 + ((idum0 % nloc) ? (nloc - (idum0 % nloc)) : 0);
        int Dpad = ndum   + ((ndum   % nloc) ? (nloc - (ndum   % nloc)) : 0);
        printf("setup_addEpairPN_ex2(na=%i,nnode=%i,idum0=%i,ndum=%i,Rpad=%i,Dpad=%i)\n", na, nNode, idum0, ndum, Rpad, Dpad );
        if(task==0) task = getTask("addEpairPN_ex2");
        task->local.x  = nloc;
        task->global.x = Rpad + Dpad;
        task->global.y = nSystems;
        useKernel( task->ikernel );
        nDOFs.x=na;
        nDOFs.y=nNode;
        v2i4( nPBC_, nPBC );
        int err=0;
        err |= _useArg   ( nDOFs      ); // 1  nDOFs
        err |= useArgBuff( ibuff_atoms   ); // 2  apos
        err |= useArgBuff( ibuff_aforces ); // 3  aforce  — ADDITIVE (+=), real-only pass must run first (in-order queue)
        err |= useArgBuff( ibuff_REQs    ); // 4  REQs
        err |= useArgBuff( ibuff_excl    ); // 5  excl
        err |= useArgBuff( ibuff_lvecs   ); // 6  lvecs
        err |= _useArg   ( nPBC          ); // 7  nPBC
        err |= _useArg   ( GFFparams_pn  ); // 8  GFFParams (dedicated D5 value, C2)
        err |= _useArg   ( idum0         ); // 9  idum0
        err |= useArgBuff( ibuff_srParams); // 10 srParams
        err |= _useArg   ( iSRcut2       ); // 11 iSRcut2
        err |= _useArg   ( sEpairs       ); // 12 sEpairs
        OCL_checkError(err, "setup_addEpairPN_ex2");
        return task;
    }

    /// Striped SR variant (2026-12-22): identical 12-arg ABI and physics as addEpairPN_ex2, one workgroup per
    /// destination atom — see the design rationale above addEpairPNStripe in relax_epair.cl.
    /// Same launch width trick as the real-real striped kernel: x = natoms*nloc (no rpad/dpad mapping needed).
    OCLtask* setup_addEpairPNStripe( int na, int nNode, Vec3i nPBC_, int idum0, float iSRcut2, float sEpairs, OCLtask* task=0 ){
        if(!pn_bPBC_built && (nPBC_.x || nPBC_.y || nPBC_.z)){ printf("ERROR setup_addEpairPNStripe(): nonzero nPBC on PN_NO_PBC program => Exit()\n"); exit(1); }
        const int nloc = 32;
        printf("setup_addEpairPNStripe(na=%i,nnode=%i,idum0=%i)\n", na, nNode, idum0 );
        if(task==0) task = getTask("addEpairPNStripe");
        task->local.x  = nloc;
        task->global.x = na*nloc;
        task->global.y = nSystems;
        useKernel( task->ikernel );
        nDOFs.x=na;
        nDOFs.y=nNode;
        v2i4( nPBC_, nPBC );
        int err=0;
        err |= _useArg   ( nDOFs      );
        err |= useArgBuff( ibuff_atoms   );
        err |= useArgBuff( ibuff_aforces );
        err |= useArgBuff( ibuff_REQs    );
        err |= useArgBuff( ibuff_excl    );
        err |= useArgBuff( ibuff_lvecs   );
        err |= _useArg   ( nPBC          );
        err |= _useArg   ( GFFparams_pn  );
        err |= _useArg   ( idum0         );
        err |= useArgBuff( ibuff_srParams);
        err |= _useArg   ( iSRcut2       );
        err |= _useArg   ( sEpairs       );
        OCL_checkError(err, "setup_addEpairPNStripe");
        return task;
    }

    int initAtomsForces( int nSystems_, int nAtoms_, int nnode_, int npbc_ ){
        nSystems=nSystems_;
        nnode  = nnode_;
        nAtoms = nAtoms_;
        npi    = nnode_;
        nvecs  = nAtoms+npi;   // number of vectors (atoms and pi-orbitals)
        nbkng  = nnode*4*2;    // number of back-neighbors (4 neighbors per node, position and pi-orbital)
        ncap   = nAtoms-nnode; // number of capping atoms
        if(npbc_==0){ npbc=1; }; 
        npbc   = npbc_;
        printf( "initAtomsForces() nSystems %i nvecs %i natoms %i nnode %i nbkng %i \n", nSystems, nvecs, nAtoms, nnode, nbkng );
        printf( "initAtomsForces() nS*nvecs %i nS*natoms %i nS*nnode %i nS*nbkng %i \n", nSystems*nvecs,  nSystems*nAtoms, nSystems*nnode, nSystems*nbkng );
        if( (nSystems<=0)||(nAtoms<=0) ){ printf("ERROR in OCL_MM::initAtomsForces() invalid size nSystems=%i nAtoms=%i => Exit() \n", nSystems, nAtoms); exit(0); }
        ibuff_atoms      = newBuffer( "atoms",      nSystems*nvecs , sizeof(float4), 0, CL_MEM_READ_WRITE ); // atoms positions and velocities (x,y,z,m)
        ibuff_aforces    = newBuffer( "aforces",    nSystems*nvecs , sizeof(float4), 0, CL_MEM_READ_WRITE ); // atoms forces
        ibuff_REQs       = newBuffer( "REQs",       nSystems*nAtoms, sizeof(float4), 0, CL_MEM_READ_ONLY  ); // atoms parameters {R0,E0,Q}
        ibuff_srParams   = newBuffer( "srParams",   nSystems*nAtoms, sizeof(float4), 0, CL_MEM_READ_ONLY  ); // PN SR records {eAmp0,eAmp1,realWeight,0}
        ibuff_neighs     = newBuffer( "neighs",     nSystems*nAtoms, sizeof(int4  ), 0, CL_MEM_READ_ONLY  );
        ibuff_neighCell  = newBuffer( "neighCell" , nSystems*nAtoms, sizeof(int4  ), 0, CL_MEM_READ_ONLY  );
        ibuff_excl       = newBuffer( "excl",       nSystems*nAtoms*EXCL_MAX, sizeof(int   ), 0, CL_MEM_READ_ONLY  );

        ibuff_constr     = newBuffer( "constr",     nSystems*nAtoms , sizeof(float4), 0, CL_MEM_READ_WRITE );
        ibuff_constrK    = newBuffer( "constrK",    nSystems*nAtoms , sizeof(float4), 0, CL_MEM_READ_WRITE );
        //ibuff_constr0    = newBuffer( "constr0",   nSystems*nAtoms , sizeof(float4), 0, CL_MEM_READ_WRITE );
        //ibuff_constrK    = newBuffer( "constrK",   nSystems*nAtoms , sizeof(float4), 0, CL_MEM_READ_WRITE );
        ibuff_bboxes     = newBuffer( "bboxes",      nSystems,        sizeof(cl_Mat3), 0, CL_MEM_READ_ONLY  );

        ibuff_bkNeighs     = newBuffer( "bkNeighs", nSystems*nvecs,     sizeof(int4  ), 0, CL_MEM_READ_ONLY  );     // back neighbors
        ibuff_bkNeighs_new = newBuffer( "bkNeighs_new", nSystems*nvecs, sizeof(int4  ), 0, CL_MEM_READ_ONLY  );   
        ibuff_avel       = newBuffer( "avel",       nSystems*nvecs,     sizeof(float4), 0, CL_MEM_READ_WRITE );     // atoms velocities (x,y,z,m)
        ibuff_cvf        = newBuffer( "cvf",        nSystems*nvecs ,    sizeof(float4), 0, CL_MEM_READ_WRITE );
        ibuff_cvfsum     = newBuffer( "cvfsum",     2*nSystems,         sizeof(float4), 0, CL_MEM_READ_WRITE );
        ibuff_brakemask  = newBuffer( "brakemask",  nSystems,           sizeof(int   ), 0, CL_MEM_READ_ONLY  );
        ibuff_neighForce = newBuffer( "neighForce", nSystems*nbkng,     sizeof(float4), 0, CL_MEM_READ_WRITE );

        ibuff_MMpars     = newBuffer( "MMpars",     nSystems*nnode,  sizeof(int4),   0, CL_MEM_READ_ONLY  );
        ibuff_BLs        = newBuffer( "BLs",        nSystems*nnode,  sizeof(float4), 0, CL_MEM_READ_ONLY  );
        ibuff_BKs        = newBuffer( "BKs",        nSystems*nnode,  sizeof(float4), 0, CL_MEM_READ_ONLY  );
        ibuff_Ksp        = newBuffer( "Ksp",        nSystems*nnode,  sizeof(float4), 0, CL_MEM_READ_ONLY  );
        ibuff_Kpp        = newBuffer( "Kpp",        nSystems*nnode,  sizeof(float4), 0, CL_MEM_READ_ONLY  );

        ibuff_MDpars     = newBuffer( "MDpars",     nSystems,        sizeof(float4),  0, CL_MEM_READ_ONLY  );
        ibuff_TDrive     = newBuffer( "TDrive",     nSystems,        sizeof(float4),  0, CL_MEM_READ_ONLY  );
        ibuff_lvecs      = newBuffer( "lvecs",      nSystems,        sizeof(cl_Mat3), 0, CL_MEM_READ_ONLY  );
        ibuff_ilvecs     = newBuffer( "ilvecs",     nSystems,        sizeof(cl_Mat3), 0, CL_MEM_READ_ONLY  );

        ibuff_pbcshifts  = newBuffer( "pbcshifts",  nSystems*npbc,   sizeof(float4), 0, CL_MEM_READ_ONLY  );

        ibuff_sysneighs  = newBuffer( "sysneighs",  nSystems*nMaxSysNeighs,  sizeof(int),    0, CL_MEM_READ_ONLY  );   // for each system contains array int[nMaxSysNeighs] of nearby other systems
        ibuff_sysbonds   = newBuffer( "sysbonds",   nSystems*nMaxSysNeighs,  sizeof(float4), 0, CL_MEM_READ_ONLY  );   // contains parameters of bonds (constrains) with neighbor systems   {Lmin,Lmax,Kpres,Ktens}

        // int nsamp_max = 1000; DEBUG
        // ibuff_samp_fs   = newBuffer( "samp_fs",   nsamp_max, sizeof(float4), 0, CL_MEM_READ_WRITE );   DEBUG
        // ibuff_samp_ps   = newBuffer( "samp_ps",   nsamp_max, sizeof(float4), 0, CL_MEM_READ_ONLY  );    DEBUG
        // ibuff_samp_REQ  = newBuffer( "samp_REQ",  nsamp_max, sizeof(float4), 0, CL_MEM_READ_ONLY  );    DEBUG

        return ibuff_atoms;
    }

    int initAtomGroups( int nGroup_ ){
        printf( "OCL_MM::initAtomGroups() nAtoms=%i nGroup=%i nSystems=%i \n", nAtoms, nGroup_, nSystems );
        nGroup=nGroup_;
        nGroupTot = nGroup*nSystems;
        ibuff_granges  = newBuffer( "granges"  , nSystems*nGroup, sizeof(int2  ), 0, CL_MEM_READ_ONLY  );    
        ibuff_a2g      = newBuffer( "a2g"      , nSystems*nvecs, sizeof(int   ), 0, CL_MEM_READ_ONLY  );    
        ibuff_g2a      = newBuffer( "g2a"      , nSystems*nvecs, sizeof(int   ), 0, CL_MEM_READ_ONLY  );         
        ibuff_gforces  = newBuffer( "gforces"  , nSystems*nGroup, sizeof(float4), 0, CL_MEM_READ_ONLY  );      
        ibuff_gtorqs   = newBuffer( "gtorqs"   , nSystems*nGroup, sizeof(float4), 0, CL_MEM_READ_ONLY  );
        ibuff_gweights  = newBuffer( "gweights" ,  nSystems*nvecs, sizeof(float4), 0, CL_MEM_READ_ONLY  );
        ibuff_gfweights = newBuffer( "gfweights" , nSystems*nvecs, sizeof(float2), 0, CL_MEM_READ_ONLY  );

        ibuff_gcenters = newBuffer( "gcenters" , nSystems*nGroup, sizeof(float4), 0, CL_MEM_READ_ONLY  );
        ibuff_gfws     = newBuffer( "gfws"     , nSystems*nGroup, sizeof(float4), 0, CL_MEM_READ_ONLY  );
        ibuff_gups     = newBuffer( "gups"     , nSystems*nGroup, sizeof(float4), 0, CL_MEM_READ_ONLY  );

        // __global int2*    granges,  // (i0,i1) range of indexes specifying the group
        // __global int*     g2a,      // (i0,i1) atom to group mapping
        // __global int*     a2g,      // atom to group maping (index)   
        // __global float4*  gforces,  // linar forces appliaed to atoms of the group
        // __global float4*  gtorqs,   // {hx,hy,hz,t} torques applied to atoms of the group
        // __global float4*  gcenters  // centers of rotation (for evaluation of the torque
        return ibuff_atoms;
    }

    void setGroupMapping( int* a2g_){
        printf( "OCL_MM::setGroupMapping() nAtoms=%i nGroup=%i nGroupTot=%i nSystems=%i nvecs=%i\n", nAtoms, nGroup, nGroupTot, nSystems, nvecs );
        int nAtomTot  = nvecs*nSystems;
        int*  a2g     = new int [nAtomTot];
        int*  g2a     = new int [nAtomTot];
        int2* granges = new int2[nGroupTot];

        //for(int i=0; i<nAtoms; i++){ printf( "atom[%i] -> group # %i \n", i, a2g_[i] ); }
        //exit(0);

        //DEBUG
        // --- map groups to all system replicas
        for(int i=0; i<nAtomTot;  i++){ a2g[i]=-1; };
        for(int isys=0;isys<nSystems;isys++){   // broadcast a2g mapping to all system replicas
            int* a2g_s = a2g + isys*nvecs;
            int goff   = isys*nGroup; 
            for(int ia=0;ia<nAtoms;ia++){
                int ig = a2g_[ia];
                if(ig>=0){ 
                    ig += goff; 
                    a2g_s[ia] = ig;
                    int iaa = ia + isys*nvecs;
                    //printf( "[isys=%i,ia=%i] ig=%i   a2g[%i]==%i \n", isys, ia, ig, iaa, a2g[iaa] );
                }; // -1 is not-defined group (make sure it is preserved)
            }
        }
        // --- map from a2g to g2a
        // -- count number of atoms in each group
        for(int i=0; i<nGroupTot; i++){ granges[i]=(int2){0,0}; }  
        for(int i=0; i<nAtomTot;  i++){ // count number of atoms in each group
            int ig = a2g[i];
            if(ig>=0){
                //printf( "ia(%i) -> ig(%i) \n", i, ig );
                granges[ig].y++;
            } 
        } 
        int nsum=0;
        for(int i=0; i<nGroupTot; i++){ int ni=granges[i].y; granges[i].x=nsum; nsum+=ni; } // accumulate group2atom index offsets
        //for(int i=0; i<nGroupTot; i++){ printf( "granges[%i] i0,n(%i,%i)\n", i, granges[i].x, granges[i].y  ); } 
        for(int i=0; i<nGroupTot; i++){ granges[i].y=0; }  // clean atoms in group count
        // -- back mapping
        for(int i=0; i<nAtomTot; i++){
            //printf( "[%i] ", i );
            int  ig =  a2g[i];
            if(ig<0) continue;
            int2& g = granges[ig];
            int j   = g.x + g.y;
            //printf( " i=%i ig=%i j=%i  | nAtomTot %i \n", i, ig, j, nAtomTot );
            g2a[j] = i;
            g.y++;
        }
        //for(int i=0; i<nGroupTot; i++){ granges[i].y=granges[i].y+granges[i].x; }
        // --- print Group->Atom mapping
        for(int ig=0; ig<nGroupTot; ig++){ 
            int2 ni  = granges[ig];
            int isys = ig/nGroup;
            //printf( "--- group[%i] grange i0=%i n=%i \n", ig, ni.x, ni.y );
            for(int i=0; i<ni.y; i++){
                int ia = g2a[i + ni.x];
                //printf( "group[%i][%i] iaG=%i iaL=%i \n", ig, i, ia, ia - isys*nvecs  );
            }
        }
        //for(int i=0; i<nAtoms; i++){    printf( "atom[%i] -> group # %i \n", i, a2g_[i] );}
        upload( ibuff_granges, granges );
        upload( ibuff_a2g,     a2g     );
        upload( ibuff_g2a,     g2a     );
        delete [] a2g;
        delete [] granges;
        delete [] g2a;
        //exit(0);
    }

    OCLtask* setup_getNonBond( int na, int nNode, Vec3i nPBC_, OCLtask* task=0){
        printf("setup_getNonBond(na=%i,nnode=%i) \n", na, nNode);
        if(task==0) task = getTask("getNonBond");
        //int nloc = 1;
        //int nloc = 2;
        //int nloc = 4;
        //int nloc = 8;
        //int nloc = 16;
        int nloc = 32;
        //int nloc = 64;
        task->local.x  = nloc;
        task->global.x = na + nloc-(na%nloc); // round up to multiple of nloc
        task->global.y = nSystems;

        useKernel( task->ikernel );
        nDOFs.x=na; 
        nDOFs.y=nNode;
        //nDOFs.x=bPBC; 
        v2i4( nPBC_, nPBC );
        // ------- Maybe We do-not need to do this every frame ?
        int err=0;
        err |= _useArg   ( nDOFs );               // 1 
        // Dynamical
        err |= useArgBuff( ibuff_atoms      ); // 2  
        err |= useArgBuff( ibuff_aforces    ); // 3
        // parameters
        err |= useArgBuff( ibuff_REQs      );  // 4
        err |= useArgBuff( ibuff_neighs    );  // 5
        err |= useArgBuff( ibuff_neighCell );  // 6
        err |= useArgBuff( ibuff_lvecs     );  // 7
        //err |= _useArg( cl_lvec          );  // 7
        err |= _useArg( nPBC               );  // 8
        err |= _useArg( GFFparams          );  // 9
        OCL_checkError(err, "setup_getNonBond");
        return task;
        // const int4 ns,                  // 1
        // // Dynamical
        // __global float4*  atoms,        // 2
        // __global float4*  forces,       // 3
        // // Parameters
        // __global float4*  REQKs,        // 4
        // __global int4*    neighs,       // 5
        // __global int4*    neighCell,    // 6
        // const int4 nPBC,                // 7
        // const cl_Mat3 lvec,             // 8
        // float R2damp                    // 9
    }

    OCLtask* setup_getNonBond_ex2( int na, int nNode, Vec3i nPBC_, OCLtask* task=0){
        printf("setup_getNonBond_ex2(na=%i,nnode=%i) \n", na, nNode);
        if(task==0) task = getTask("getNonBond_ex2");
        const int nloc = 32;
        task->local.x  = nloc;
        task->global.x = na + ((na % nloc) ? (nloc - (na % nloc)) : 0);
        task->global.y = nSystems;

        useKernel( task->ikernel );
        nDOFs.x=na;
        nDOFs.y=nNode;
        v2i4( nPBC_, nPBC );

        int err=0;
        err |= _useArg   ( nDOFs      ); // 1
        err |= useArgBuff( ibuff_atoms   ); // 2
        err |= useArgBuff( ibuff_aforces ); // 3
        err |= useArgBuff( ibuff_REQs    ); // 4
        err |= useArgBuff( ibuff_excl    ); // 5
        err |= useArgBuff( ibuff_lvecs   ); // 6
        err |= _useArg   ( nPBC          ); // 7
        err |= _useArg   ( GFFparams     ); // 8
        OCL_checkError(err, "setup_getNonBond_ex2");
        return task;
    }

    OCLtask* setup_getNonBond_GridFF( int na, int nNode, Vec3i nPBC_, OCLtask* task=0){
        printf("setup_getNonBond_GridFF(na=%i,nnode=%i) itex_FE_Paul=%i itex_FE_Lond=%i itex_FE_Coul=%i\n", na, nNode,  itex_FE_Paul,itex_FE_Lond,itex_FE_Coul );
        if((itex_FE_Paul<0)||(itex_FE_Paul<=0)||(itex_FE_Paul<=0)){ printf( "ERROR in setup_getNonBond_GridFF() GridFF textures not initialized(itex_FE_Paul=%i itex_FE_Lond=%i itex_FE_Coul=%i) => Exit() \n", itex_FE_Paul,itex_FE_Lond,itex_FE_Coul ); exit(0); }
        if(task==0) task = getTask("getNonBond_GridFF");        
        //int nloc = 1;
        //int nloc = 4;
        //int nloc = 8;
        int nloc = 32;
        //int nloc = 64;
        task->local.x  = nloc;
        task->global.x = na + nloc-(na%nloc);
        task->global.y = nSystems;
        grid_shift0_p0 = grid_p0 + grid_shift0;

        useKernel( task->ikernel );
        nDOFs.x=na; 
        nDOFs.y=nNode; 

        v2i4( nPBC_, nPBC );
        // ------- Maybe We do-not need to do this every frame ?
        int err=0;
        err |= _useArg   ( nDOFs );           // 1
        // Dynamical
        err |= useArgBuff( ibuff_atoms     ); // 2
        err |= useArgBuff( ibuff_aforces   ); // 3
        // parameters
        err |= useArgBuff( ibuff_REQs      );  // 4
        err |= useArgBuff( ibuff_neighs    );  // 5
        err |= useArgBuff( ibuff_neighCell );  // 6
        err |= useArgBuff( ibuff_lvecs     );  // 7
        err |= _useArg( nPBC               );  // 8
        err |= _useArg( GFFparams          );  // 9
        err |= useArgBuff( itex_FE_Paul    );  // 10
        err |= useArgBuff( itex_FE_Lond    );  // 11
        err |= useArgBuff( itex_FE_Coul    );  // 12   
        //err |= _useArg( cl_diGrid          );  // 13
        err |= _useArg( cl_grid_ilvec      );  // 13
        err |= _useArg( grid_shift0_p0     );  // 14
        OCL_checkError(err, "setup_getNonBond_GridFF");
        return task;
        // const int4 ns,                  // 1
        // // Dynamical
        // __global float4*  atoms,        // 2
        // __global float4*  forces,       // 3
        // // Parameters
        // __global float4*  REQKs,        // 4
        // __global int4*    neighs,       // 5
        // __global int4*    neighCell,    // 6
        // __global cl_Mat3* lvecs,        // 7
        // const int4 nPBC,                // 8
        // const float4 GFFparams,         // 9
        // // GridFF
        // __read_only image3d_t  FE_Paul, // 10
        // __read_only image3d_t  FE_Lond, // 11
        // __read_only image3d_t  FE_Coul, // 12
        // const cl_Mat3  grid_invd,       // 13
        // const float4   grid_p0          // 14
    }

    OCLtask* setup_getNonBond_GridFF_Bspline( int na, int nNode, Vec3i nPBC_, OCLtask* task=0){
        printf("setup_getNonBond_GridFF_Bspline(na=%i,nnode=%i) itex_FE_Paul=%i itex_FE_Lond=%i itex_FE_Coul=%i\n", na, nNode,  itex_FE_Paul,itex_FE_Lond,itex_FE_Coul );
        if(ibuff_BsplinePLQ<0){ printf( "ERROR in setup_getNonBond_GridFF_Bspline() GridFF buffer not initialized( ibuff_BsplinePLQ=%i ) => Exit() \n", ibuff_BsplinePLQ ); exit(0); }
        if(task==0) task = getTask("getNonBond_GridFF_Bspline");        
        //int nloc = 1;
        //int nloc = 4;
        //int nloc = 8;
        int nloc = 32;
        //int nloc = 64;
        task->local.x  = nloc;
        task->global.x = na + nloc-(na%nloc);
        task->global.y = nSystems;
        grid_shift0_p0 = grid_p0;

        useKernel( task->ikernel );
        nDOFs.x=na; 
        nDOFs.y=nNode; 

        v2i4( nPBC_, nPBC );
        // ------- Maybe We do-not need to do this every frame ?
        int err=0;
        err |= _useArg   ( nDOFs );           // 1
        // Dynamical
        err |= useArgBuff( ibuff_atoms     ); // 2
        err |= useArgBuff( ibuff_aforces   ); // 3
        // parameters
        err |= useArgBuff( ibuff_REQs      );  // 4
        err |= useArgBuff( ibuff_neighs    );  // 5
        err |= useArgBuff( ibuff_neighCell );  // 6
        err |= useArgBuff( ibuff_lvecs     );  // 7
        err |= _useArg( nPBC               );  // 8
        err |= _useArg( GFFparams          );  // 9
        err |= useArgBuff( ibuff_BsplinePLQ);  // 10
        err |= _useArg( grid_n             );  // 11
        err |= _useArg( grid_invStep       );  // 12
        err |= _useArg( grid_shift0_p0     );  // 13
        OCL_checkError(err, "setup_getNonBond_GridFF_Bspline");
        return task;
        // const int4 ns,                  // 1 // dimensions of the system (natoms,nnode,nvec)
        // // Dynamical
        // __global float4*  atoms,        // 2 // positions of atoms
        // __global float4*  forces,       // 3 // forces on atoms
        // // Parameters
        // __global float4*  REQKs,        // 4 // parameters of Lenard-Jones potential, Coulomb and Hydrogen Bond (RvdW,EvdW,Q,H)
        // __global int4*    neighs,       // 5 // indexes neighbors of atoms
        // __global int4*    neighCell,    // 6 // indexes of cells of neighbor atoms
        // __global cl_Mat3* lvecs,        // 7 // lattice vectors of the system
        // const int4 nPBC,                // 8 // number of PBC images in each direction
        // const float4  GFFParams,        // 9 // parameters of Grid-Force-Field (GFF) (RvdW,EvdW,Q,H)
        // // GridFF
        // __global float4*  BsplinePLQ,   // 10 // Grid-Force-Field (GFF) for Pauli repulsion
        // const int4     grid_ns,         // 11 // origin of the grid
        // const float4   grid_d,          // 12 // origin of the grid
        // const float4   grid_p0          // 13 // origin of the grid
    }


    OCLtask* setup_getNonBond_GridFF_Bspline_ex2( int na, int nNode, Vec3i nPBC_, OCLtask* task=0){
        printf("setup_getNonBond_GridFF_Bspline_ex2(na=%i,nnode=%i) ibuff_BsplinePLQ=%i\n", na, nNode, ibuff_BsplinePLQ );
        if(ibuff_BsplinePLQ<0){ printf( "ERROR in setup_getNonBond_GridFF_Bspline_ex2() GridFF buffer not initialized( ibuff_BsplinePLQ=%i ) => Exit() \n", ibuff_BsplinePLQ ); exit(0); }
        if(task==0) task = getTask("getNonBond_GridFF_Bspline_ex2");        
        const int nloc = 32;
        task->local.x  = nloc;
        task->global.x = na + ((na % nloc) ? (nloc - (na % nloc)) : 0);
        task->global.y = nSystems;
        useKernel( task->ikernel );
        nDOFs.x=na;
        nDOFs.y=nNode;
        v2i4( nPBC_, nPBC );
        int err=0;
        err |= _useArg   ( nDOFs      ); // 1
        err |= useArgBuff( ibuff_atoms   ); // 2
        err |= useArgBuff( ibuff_aforces ); // 3
        err |= useArgBuff( ibuff_REQs    ); // 4
        err |= useArgBuff( ibuff_excl    ); // 5
        err |= useArgBuff( ibuff_lvecs   ); // 6
        err |= _useArg   ( nPBC          ); // 7
        err |= _useArg   ( GFFparams     ); // 8
        err |= useArgBuff( ibuff_BsplinePLQ ); // 10
        err |= _useArg   ( grid_n        ); // 11
        err |= _useArg   ( grid_invStep  ); // 12
        err |= _useArg   ( grid_shift0_p0 ); // 13
        OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_ex2");
        return task;
    }

    OCLtask* setup_getNonBond_GridFF_Bspline_tex( int na, int nNode, Vec3i nPBC_, OCLtask* task=0){
        printf("setup_getNonBond_GridFF_Bspline_tex(na=%i,nnode=%i) itex_BsplinePLQH=%i\n", na, nNode, itex_BsplinePLQH );
        if(itex_BsplinePLQH<0){ printf( "ERROR in setup_getNonBond_GridFF_Bspline_tex() GridFF texture not initialized( itex_BsplinePLQH=%i ) => Exit() \n", itex_BsplinePLQH ); exit(0); }
        if(task==0) task = getTask("getNonBond_GridFF_Bspline_tex");        
        //int nloc = 1;
        //int nloc = 4;
        //int nloc = 8;
        int nloc = 32;
        //int nloc = 64;
        task->local.x  = nloc;
        task->global.x = na + nloc-(na%nloc);
        task->global.y = nSystems;
        grid_shift0_p0 = grid_p0;

        useKernel( task->ikernel );
        nDOFs.x=na; 
        nDOFs.y=nNode; 

        v2i4( nPBC_, nPBC );
        // ------- Maybe We do-not need to do this every frame ?
        int err=0;
        err |= _useArg   ( nDOFs );           OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 1");  // 1
        // Dynamical
        err |= useArgBuff( ibuff_atoms     ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 2"); // 2
        err |= useArgBuff( ibuff_aforces   ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 3"); // 3
        // parameters
        err |= useArgBuff( ibuff_REQs      ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 4"); // 4
        err |= useArgBuff( ibuff_neighs    ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 5"); // 5
        err |= useArgBuff( ibuff_neighCell ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 6"); // 6
        err |= useArgBuff( ibuff_lvecs     ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 7"); // 7
        err |= _useArg( nPBC               ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 8"); // 8
        err |= _useArg( GFFparams          ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 9"); // 9
        err |= useArgBuff( itex_BsplinePLQH ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 10"); // 10
        err |= _useArg( grid_n             ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 11"); // 11
        err |= _useArg( grid_invStep       ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 12"); // 12
        err |= _useArg( grid_shift0_p0     ); OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex.arg 13"); // 13
        OCL_checkError(err, "setup_getNonBond_GridFF_Bspline_tex");
        return task;
        // __kernel void getNonBond_GridFF_Bspline_tex( // Renamed kernel to distinguish from buffer version
        //     const int4 ns,                  // 1 // dimensions of the system (natoms,nnode,nvec)
        //     // Dynamical
        //     __global float4*  atoms,        // 2 // positions of atoms
        //     __global float4*  forces,       // 3 // forces on atoms
        //     // Parameters
        //     __global float4*  REQKs,        // 4 // parameters of Lenard-Jones potential, Coulomb and Hydrogen Bond (RvdW,EvdW,Q,H)
        //     __global int4*    neighs,       // 5 // indexes neighbors of atoms
        //     __global int4*    neighCell,    // 6 // indexes of cells of neighbor atoms
        //     __global cl_Mat3* lvecs,        // 7 // lattice vectors of the system
        //     const int4 nPBC,                // 8 // number of PBC images in each direction
        //     const float4  GFFParams,        // 9 // parameters of Grid-Force-Field (GFF) (RvdW_cutoff_factor_for_LJ, alphaMorse, Q_atom, H_bond_params_unused)
        //     // GridFF - Using Texture
        //     __read_only image3d_t BsplinePLQH_tex, // 10 // Grid-Force-Field (GFF) data (Pauli,London,Coulomb,HBond) in a 3D texture (Renamed texture)
        //     const int4     grid_ns,         // 11 // dimensions of the grid (matches buffer code name)
        //     const float4   grid_invStep,    // 12 // inverse of grid cell dimensions
        //     const float4   grid_p0          // 13 // origin of the grid
        // ){
    }

    OCLtask* setup_getMMFFf4( int na, int nNode, bool bPBC=false, OCLtask* task=0){
        printf("setup_getMMFFf4(na=%i,nnode=%i) \n", na, nNode);
        if(task==0) task = getTask("getMMFFf4");
        int nloc = 32;
        task->local.x  = nloc;
        task->global.x = nNode + nloc-(nNode%nloc); // round up to multiple of nloc
        //task->global.x = nNode;
        task->global.y = nSystems;
        useKernel( task->ikernel );
        nDOFs.x=na; 
        nDOFs.y=nNode; 
        nDOFs.w=bPBC; 
        // ------- Maybe We do-not need to do this every frame ?
        int err=0;
        err |= _useArg   ( nDOFs );            // 1
        // Dynamical
        err |= useArgBuff( ibuff_atoms  );     // 2
        err |= useArgBuff( ibuff_aforces);     // 3
        err |= useArgBuff( ibuff_neighForce ); // 4
        // parameters
        err |= useArgBuff( ibuff_neighs    );  // 5
        err |= useArgBuff( ibuff_neighCell );  // 5
        err |= useArgBuff( ibuff_REQs   );     // 6
        err |= useArgBuff( ibuff_MMpars );     // 7
        err |= useArgBuff( ibuff_BLs    );     // 8
        err |= useArgBuff( ibuff_BKs    );     // 9
        err |= useArgBuff( ibuff_Ksp    );     // 10
        err |= useArgBuff( ibuff_Kpp    );     // 11
        err |= useArgBuff( ibuff_lvecs  );     // 12
        err |= useArgBuff( ibuff_ilvecs );     // 13
        err |= useArgBuff( ibuff_pbcshifts );  // 13
        err |= _useArg   ( npbc         );     // 14
        err |= _useArg   ( bSubtractVdW );     // 15
        

        //err |= _useArg( cl_lvec    );        // 12
        //err |= _useArg( cl_invLvec );        // 13
        OCL_checkError(err, "setup_getMMFFf4");
        return task;
        // const int4 nDOFs,              // 1   (nAtoms,nnode)
        // // Dynamical
        // __global float4*  apos,        // 2    [natoms]
        // __global float4*  fapos,       // 3    [natoms]     
        // __global float4*  fneigh,      // 4    [nnode*4]
        // // parameters
        // __global int4*    neighs,       // 5  [nnode]  neighboring atoms
        // __global float4*  REQKs,        // 6  [natoms] non-boding parametes {R0,E0,Q} 
        // __global float4*  apars,        // 7 [nnode]  per atom forcefield parametrs {c0ss,Kss,c0sp}
        // __global float4*  bLs,          // 8 [nnode]  bond lengths  for each neighbor
        // __global float4*  bKs,          // 9 [nnode]  bond stiffness for each neighbor
        // __global float4*  Ksp,          // 10 [nnode]  stiffness of pi-alignment for each neighbor
        // __global float4*  Kpp,          // 11 [nnode]  stiffness of pi-planarization for each neighbor
        // const cl_Mat3 lvec,             // 12
        // const cl_Mat3 invLvec           // 13
    }

    /// PN bonded kernel: same dynamic/param buffers as getMMFFf4, but no bSubtractVdW arg (kernel hardcodes 0 + pn=true).
    OCLtask* setup_getMMFFf4PN( int na, int nNode, bool bPBC=false, OCLtask* task=0){
        printf("setup_getMMFFf4PN(na=%i,nnode=%i) \n", na, nNode);
        if(task==0) task = getTask("getMMFFf4PN");
        int nloc = 32;
        task->local.x  = nloc;
        task->global.x = nNode + nloc-(nNode%nloc); // round up to multiple of nloc
        task->global.y = nSystems;
        useKernel( task->ikernel );
        nDOFs.x=na;
        nDOFs.y=nNode;
        nDOFs.w=bPBC;
        int err=0;
        err |= _useArg   ( nDOFs );            // 1
        err |= useArgBuff( ibuff_atoms  );     // 2
        err |= useArgBuff( ibuff_aforces);     // 3
        err |= useArgBuff( ibuff_neighForce ); // 4
        err |= useArgBuff( ibuff_neighs    );  // 5
        err |= useArgBuff( ibuff_neighCell );  // 6
        err |= useArgBuff( ibuff_REQs   );     // 7
        err |= useArgBuff( ibuff_MMpars );     // 8
        err |= useArgBuff( ibuff_BLs    );     // 9
        err |= useArgBuff( ibuff_BKs    );     // 10
        err |= useArgBuff( ibuff_Ksp    );     // 11
        err |= useArgBuff( ibuff_Kpp    );     // 12
        err |= useArgBuff( ibuff_lvecs  );     // 13
        err |= useArgBuff( ibuff_ilvecs );     // 14
        err |= useArgBuff( ibuff_pbcshifts );  // 15
        err |= _useArg   ( npbc         );     // 16
        OCL_checkError(err, "setup_getMMFFf4PN");
        return task;
    }

    OCLtask* setup_updateAtomsMMFFf4( int na, int nNode,  OCLtask* task=0 ){
        printf( "setup_updateAtomsMMFFf4() \n" );
        if(task==0) task = getTask("updateAtomsMMFFf4");
        int nvec = na+nNode;
        //task->local .x = 1;
        int nloc=32;
        task->local.x   = nloc;
        task->global.x  = ((nvec + nloc - 1)/nloc)*nloc; // round up to multiple of nloc (exact when divisible)
        //task->global.x = nvec;
        task->global.y = nSystems;
        printf( "setup_updateAtomsMMFFf4() global.x=%i local.x=%i glob/loc=%g \n",  task->local.x, task->global.x, (task->global.x)/((float)task->local.x)  );
        //task->roundSizes();
        //if(n >=0  ) 
        nDOFs.x=na; 
        nDOFs.y=nNode; 
        //nDOFs.w=nMaxSysNeighs;
        nDOFs.w=0;
        int err=0;
        useKernel( task->ikernel  );
        err |= _useArg( nDOFs     );           // 1
        err |= useArgBuff( ibuff_atoms      ); // 2
        err |= useArgBuff( ibuff_avel       ); // 3
        err |= useArgBuff( ibuff_aforces    ); // 4
        err |= useArgBuff( ibuff_cvf        ); // 5
        err |= useArgBuff( ibuff_neighForce ); // 6
        err |= useArgBuff( ibuff_bkNeighs   ); // 7
        err |= useArgBuff( ibuff_constr     ); // 8
        err |= useArgBuff( ibuff_constrK    ); // 9
        err |= useArgBuff( ibuff_MDpars     ); // 10
        err |= useArgBuff( ibuff_TDrive     ); // 11
        err |= useArgBuff( ibuff_bboxes     ); // 12
        err |= useArgBuff( ibuff_sysneighs  ); // 13
        err |= useArgBuff( ibuff_sysbonds   ); // 14
        iarg_step_updateAtoms = argCounter;  // 15 — live value re-set each step via clSetKernelArg in the integration loop (Langevin noise counter)
        err |= useArg( 0 );
        OCL_checkError(err, "setup_updateAtomsMMFFf4");
        return task;
        // const int4        n,            // 1 // (natoms,nnode) dimensions of the system
        // __global float4*  apos,         // 2 // positions of atoms  (including node atoms [0:nnode] and capping atoms [nnode:natoms] and pi-orbitals [natoms:natoms+nnode] )
        // __global float4*  avel,         // 3 // velocities of atoms 
        // __global float4*  aforce,       // 4 // forces on atoms
        // __global float4*  cvf,          // 5 // damping coefficients for velocity and force
        // __global float4*  fneigh,       // 6 // recoil forces on neighbors (and pi-orbitals)
        // __global int4*    bkNeighs,     // 7 // back neighbors indices (for recoil forces)
        // __global float4*  constr,       // 8 // constraints (x,y,z,K) for each atom
        // __global float4*  constrKs,     // 9 // constraints stiffness (kx,ky,kz,?) for each atom
        // __global float4*  MDparams,     // 10 // MD parameters (dt,damp,Flimit)
        // __global float4*  TDrives,       // 11 // Thermal driving (T,gamma_damp,seed,?)
        // __global cl_Mat3* bboxes        // 12 // bounding box (xmin,ymin,zmin)(xmax,ymax,zmax)(kx,ky,kz)
    }

    OCLtask* setup_reduceClearCVF( int na, int nNode, OCLtask* task=0 ){
        if(task==0) task = getTask("reduceClearCVF");
        if(!task){ printf("ERROR in OCL_MM::setup_reduceClearCVF(): task missing => Exit()\n"); exit(1); }
        int nvec = na+nNode;
        const int wg = (nvec <= 64) ? 32 : 128; // OPT-10: 1 warp for small molecules (zero idle warps)
        task->local.x  = wg;
        task->global.x = wg;
        task->global.y = nSystems;
        useKernel( task->ikernel );
        int err=0;
        err |= _useArg   ( nvec          );
        err |= useArgBuff( ibuff_cvf     );
        err |= useArgBuff( ibuff_cvfsum  );
        OCL_checkError(err, "setup_reduceClearCVF");
        return task;
    }

    OCLtask* setup_applyBrakes( int na, int nNode, OCLtask* task=0 ){
        if(task==0) task = getTask("applyBrakes");
        if(!task){ printf("ERROR in OCL_MM::setup_applyBrakes(): task missing => Exit()\n"); exit(1); }
        int nvec = na+nNode;
        const int nloc=32;
        task->local.x  = nloc;
        task->global.x = ((nvec+nloc-1)/nloc)*nloc;
        task->global.y = nSystems;
        useKernel( task->ikernel );
        int err=0;
        err |= _useArg   ( nvec            );
        err |= useArgBuff( ibuff_avel      );
        err |= useArgBuff( ibuff_brakemask );
        OCL_checkError(err, "setup_applyBrakes");
        return task;
    }

    void printOnGPU( int isys, int4 mask=int4{1,1,1,1}, OCLtask* task=0 ){
        printf( "printOnGPU() \n" );
        if(task==0) task = getTask("printOnGPU");
        printf(  "task %li \n", task  );
        //task->global.x = na+nNode;
        //task->global.y = nSystems;
        task->global.x = 1;
        task->global.y = 1;                 
        nDOFs.x=nAtoms; 
        nDOFs.y=nnode;
        nDOFs.z=isys;                      
        print_mask=mask;
        int err=0;
        useKernel( task->ikernel  );       
        err |= _useArg( nDOFs     );       
        err |= _useArg( mask      );       
        OCL_checkError(err, "printOnGPU().setup");    
        err |= task->enque_raw();                      
        OCL_checkError(err, "printOnGPU().enque"  );  
        err |= finishRaw();                           
        OCL_checkError(err, "printOnGPU().finish" );  
    }


    OCLtask* setup_printOnGPU( int na, int nNode,  OCLtask* task=0 ){
        printf( "setup_printOnGPU() \n" );
        if(task==0) task = getTask("printOnGPU");
        //task->global.x = na+nNode;
        //task->global.y = nSystems;
        task->global.x = 1;
        task->global.y = 1;
        nDOFs.x=na; 
        nDOFs.y=nNode; 
        nDOFs.z=0; 
        print_mask=int4{1,1,1,1};
        int err=0;
        useKernel( task->ikernel  );
        err |= _useArg( nDOFs          );      // 1
        err |= _useArg( print_mask     );      // 2
        err |= useArgBuff( ibuff_atoms      ); // 3
        err |= useArgBuff( ibuff_avel       ); // 4
        err |= useArgBuff( ibuff_aforces    ); // 5
        err |= useArgBuff( ibuff_neighForce ); // 6
        err |= useArgBuff( ibuff_bkNeighs   ); // 7
        err |= useArgBuff( ibuff_constr     ); // 8
        OCL_checkError(err, "setup_printOnGPU");
        return task;
        // const int4        n,            // 1
        // __global float4*  apos,         // 2
        // __global float4*  avel,         // 3
        // __global float4*  aforce,       // 4
        // __global float4*  fneigh,       // 5
        // __global int4*    bkNeighs      // 6
    }

    OCLtask* setup_getSurfFlat( int na, int nNode, OCLtask* task=0 ){
        printf("setup_getSurfFlat(na=%i,nnode=%i) \n", na, nNode);
        if(task==0) task = getTask("getSurfFlat");
        int nloc = 32;
        task->local.x  = nloc;
        task->global.x = na + nloc-(na%nloc);
        task->global.y = nSystems;
        
        useKernel( task->ikernel );
        nDOFs.x=na; 
        nDOFs.y=nNode; 
        
        int err=0;
        err |= _useArg   ( nDOFs );            // 1
        err |= useArgBuff( ibuff_atoms  );     // 2
        err |= useArgBuff( ibuff_aforces);     // 3
        err |= useArgBuff( ibuff_REQs   );     // 4
        // Surface parameters will be set by updateArgs or setArg in run loop usually, 
        // but here we just define the task structure. 
        // arguments 5,6,7,8 are float4 constants. 
        // For C++ usage, we might want to bind them to member variables or buffers if they change.
        // For PyOpenCL, this setup function might not be used directly, but good to have for completeness.
        
        OCL_checkError(err, "setup_getSurfFlat");
        return task;
    }

    OCLtask* setup_cleanForceMMFFf4( int na, int nNode,  OCLtask* task=0 ){
        printf( "setup_cleanForceMMFFf4() \n" );
        if(task==0) task = getTask("cleanForceMMFFf4");
        int nvec = nAtoms + nNode;        
        int nloc = 32;
        task->local.x  = nloc;
        task->global.x = ((nvec + nloc - 1)/nloc)*nloc;  // round up to multiple of nloc (exact when divisible)
        //task->global.x = nvec;
        task->global.y = nSystems;
        nDOFs.x=na; 
        nDOFs.y=nNode;
        int err=0; 
        useKernel( task->ikernel );
        err |= _useArg( nDOFs     );           // 1
        err |= useArgBuff( ibuff_aforces    ); // 2
        err |= useArgBuff( ibuff_neighForce ); // 3
        OCL_checkError(err, "setup_cleanForceMMFFf4");
        return task;
        // const int4        n,           // 2
        // __global float4*  aforce,      // 5
        // __global float4*  fneigh       // 6
    }

    OCLtask* setup_updateGroups( OCLtask* task=0 ){
        printf( "setup_updateGroups() nGroupTot=%i \n", nGroupTot );
        if(task==0) task = getTask("updateGroups");
        int nloc = 32;
        task->local.x  = nloc;
        task->global.x = nGroupTot + nloc-(nGroupTot%nloc); // round up to multiple of nloc
        //task->global.x = nGroupTot;
        // ToDo: make workgroup by 32-threads
        int err=0; 
        useKernel( task->ikernel );
        err |= _useArg   ( nGroupTot      ); OCL_checkError(err, "setup_updateGroups.1"); // 1
        err |= useArgBuff( ibuff_granges  ); OCL_checkError(err, "setup_updateGroups.2"); // 2
        err |= useArgBuff( ibuff_g2a      ); OCL_checkError(err, "setup_updateGroups.3"); // 3
        err |= useArgBuff( ibuff_atoms    ); OCL_checkError(err, "setup_updateGroups.4"); // 4
        err |= useArgBuff( ibuff_gcenters ); OCL_checkError(err, "setup_updateGroups.5"); // 5
        err |= useArgBuff( ibuff_gfws     ); OCL_checkError(err, "setup_updateGroups.6"); // 6
        err |= useArgBuff( ibuff_gups     ); OCL_checkError(err, "setup_updateGroups.7"); // 7
        err |= useArgBuff( ibuff_gweights ); OCL_checkError(err, "setup_updateGroups.8"); // 8   
        OCL_checkError(err, "setup_updateGroups");
        //exit(0);
        return task;
        // int               ngroup,      // 1 // (i0,i1) range of indexes specifying the group
        // __global int2*    granges,     // 2 // (i0,i1) range of indexes specifying the group
        // __global int*     g2a,         // 3 // (i0,i1) atom to group mapping
        // __global float4*  apos,        // 4 // positions of atoms  (including node atoms [0:nnode] and capping atoms [nnode:natoms] and pi-orbitals [natoms:natoms+nnode] ) 
        // __global float4*  gcenters     // 5 // centers of rotation (for evaluation of the torque
        // __global float4*  gfws,        // 6 // forwad  orietantian vector for each group
        // __global float4*  gups,        // 7 // up      orietantian vector for each group
        // __global float4*  gweights     // 8 // up      orietantian vector for each group
    }

    OCLtask* setup_groupForce( OCLtask* task=0 ){
        printf( "setup_groupForce() nAtoms=%i nGroupTot=%i \n", nAtoms, nGroup );
        if(task==0) task = getTask("groupForce");
        // ToDo: make workgroup by 32-threads
        int nloc = 32;
        task->local.x  = nloc;
        task->global.x = nAtoms + nloc-(nAtoms%nloc); // round up to multiple of nloc
        //task->global.x = nAtoms;
        task->global.y = nSystems;
        nDOFs.x=nAtoms; 
        nDOFs.y=nnode; 
        nDOFs.w=nGroup; 
        int err=0; 
        useKernel( task->ikernel );
        err |= _useArg( nDOFs             ); // 1
        err |= useArgBuff( ibuff_atoms    ); // 2
        err |= useArgBuff( ibuff_aforces  ); // 3
        err |= useArgBuff( ibuff_a2g      ); // 4
        err |= useArgBuff( ibuff_gforces  ); // 5
        err |= useArgBuff( ibuff_gtorqs   ); // 6
        err |= useArgBuff( ibuff_gcenters ); // 7
        err |= useArgBuff( ibuff_gfws     ); // 8
        err |= useArgBuff( ibuff_gups     ); // 9
        err |= useArgBuff( ibuff_gfweights ); // 10
        OCL_checkError(err, "setup_groupForce");
        return task;
        // const int4        n,            // 1 // (natoms,nnode) dimensions of the system
        // __global float4*  apos,         // 2 // positions of atoms  (including node atoms [0:nnode] and capping atoms [nnode:natoms] and pi-orbitals [natoms:natoms+nnode] )
        // __global float4*  aforce,       // 3 // forces on atoms
        // __global int*     a2g,          // 4 // atom to group maping (index)   
        // __global float4*  gforces,      // 5 // linar forces appliaed to atoms of the group
        // __global float4*  gtorqs,       // 6 // {hx,hy,hz,t} torques applied to atoms of the group
        // __global float4*  gcenters      // 7 // centers of rotation (for evaluation of the torque
        // __global float4*  gfws,         // 8 // forward vector of group orientation
        // __global float4*  gups,         // 9 // up      vector of group orientation
        // __global float2*  gfweights     // 10 // weights for application of forces on atoms
    }


    OCLtask* sampleGridFF( int n, Quat4f* fs=0, Quat4f* ps=0, Quat4f* REQs=0, bool bRun=true, OCLtask* task=0){
        //printf("OCL_MM::sampleGridFF() n=%i bRun=%i fs=%li ps=%li REQs=%li\n", n, bRun, fs,ps,REQs );
        int err=0;
        if((itex_FE_Paul<0)||(itex_FE_Lond<0 )||(itex_FE_Coul<0)){ printf("ERROR in OCL_MM::sampleGridFF() textures not initialized itex_FE_Paul=%i itex_FE_Lond=%i itex_FE_Coul=%i => Exit()\n",  itex_FE_Paul, itex_FE_Lond,  itex_FE_Coul ); }
        if(( ibuff_atoms<0)||(ibuff_aforces<0)||(ibuff_REQs<0  )){ printf("ERROR in OCL_MM::sampleGridFF() buffers  not initialized ibuff_atoms=%i ibuff_aforces=%i ibuff_REQs=%i => Exit()\n",    ibuff_atoms,  ibuff_aforces, ibuff_REQs   ); }
        // DEBUG
        // //if(ibuff_samp_fs <=0)ibuff_samp_fs   = newBuffer( "samp_fs",   n, sizeof(float4), 0, CL_MEM_WRITE_ONLY  );   DEBUG
        
        int nalloc = _max(n,1000);
        if(ibuff_samp_fs <0)ibuff_samp_fs   = newBuffer( "samp_fs",   nalloc, sizeof(float4), 0, CL_MEM_WRITE_ONLY );
        if(ibuff_samp_ps <0)ibuff_samp_ps   = newBuffer( "samp_ps",   nalloc, sizeof(float4), 0, CL_MEM_READ_ONLY  );
        if(ibuff_samp_REQ<0)ibuff_samp_REQ  = newBuffer( "samp_REQ",  nalloc, sizeof(float4), 0, CL_MEM_READ_ONLY  );
        if( buffers[ibuff_samp_ps].n < n ){ printf("ERROR in OCL_MM::sampleGridFF() buffer samp_ps.n(%i)<n(%i) => Exit() \n", buffers[ibuff_samp_ps].n, n ); exit(0); }
        //if(ibuff_atoms_surf<=0) ibuff_atoms_surf = newBuffer( "atoms_surf", na, sizeof(float4), 0, CL_MEM_READ_ONLY );
        //if(ibuff_REQs_surf <=0) ibuff_REQs_surf  = newBuffer( "REQs_surf",  na, sizeof(float4), 0, CL_MEM_READ_ONLY );
        if(ps   )upload( ibuff_samp_ps , ps,   n );
        if(REQs )upload( ibuff_samp_REQ, REQs, n );
        //if(ps   )upload( ibuff_atoms, ps,   n );   
        //if(REQs )upload( ibuff_REQs,  REQs, n );

        OCL_checkError(err, "sampleGridFF().upload" );
        if(task==0) task = getTask("sampleGridFF");
        task->local.x  = 1;
        task->global.x = n;
        useKernel( task->ikernel );
        grid_shift0_p0 = grid_p0 + grid_shift0;  
        nDOFs.x=n; 
        // ------- Maybe We do-not need to do this every frame ?
        err |= _useArg   ( nDOFs );            // 1
        err |= useArgBuff( ibuff_samp_ps   );  // 2
        err |= useArgBuff( ibuff_samp_fs   );  // 3
        err |= useArgBuff( ibuff_samp_REQ  );  // 4
        err |= _useArg   ( GFFparams       );  // 5
        err |= useArgBuff( itex_FE_Paul    );  // 6
        err |= useArgBuff( itex_FE_Lond    );  // 7
        err |= useArgBuff( itex_FE_Coul    );  // 8   
        //err |= _useArg( cl_diGrid        );  // 9    With un-Normalized Coordienates for texture sampler
        err |= _useArg( cl_grid_ilvec      );  // 9      With Normalized Coordienates for texture sampler
        err |= _useArg( grid_shift0_p0     );  // 10
        OCL_checkError(err, "sampleGridFF.setup");
        if(bRun){
            err |= task->enque_raw();                 OCL_checkError(err, "sampleGridFF().enque"    );
            err |= download( ibuff_samp_fs, fs, n );  OCL_checkError(err, "sampleGridFF().downalod" );
            err |= finishRaw();                       OCL_checkError(err, "sampleGridFF().finish"   );
        }
        //exit(0);
        return task;
        // const int4 ns,                  // 1
        // __global float4*  atoms,        // 2
        // __global float4*  forces,       // 3
        // __global float4*  REQKs,        // 4
        // const float4  GFFParams,        // 5
        // __read_only image3d_t  FE_Paul, // 6
        // __read_only image3d_t  FE_Lond, // 7
        // __read_only image3d_t  FE_Coul, // 8
        // const cl_Mat3  diGrid,          // 9
        // const float4   grid_p0          // 10
        
    }

    //void setGridShape( const Mat3d& dCell ){
    void setGridShape( const GridShape& grid ){
        v2i4      ( grid.n      , grid_n       );
        //v2f4      ( grid.pos0   , grid_p0      );
        grid_p0.f = (Vec3f)grid.pos0;
        Mat3_to_cl( grid.dCell  , cl_dGrid     );
        Mat3_to_cl( grid.diCell , cl_diGrid    );
        Mat3_to_cl( grid.cell   , cl_grid_lvec );
        Mat3_to_cl( grid.iCell  , cl_grid_ilvec );
    }

    OCLtask* getSurfMorse(  Vec3i nPBC_, int na=0, float4* atoms=0, float4* REQs=0, int na_s=0, float4* atoms_s=0, float4* REQs_s=0,  bool bRun=true, OCLtask* task=0 ){
        v2i4( nPBC_, nPBC );
        //if(ibuff_atoms_surf<0) ibuff_atoms_surf = newBuffer( "atoms_surf", na, sizeof(float4), 0, CL_MEM_READ_ONLY );
        //if(ibuff_REQs_surf <0) ibuff_REQs_surf  = newBuffer( "REQs_surf",  na, sizeof(float4), 0, CL_MEM_READ_ONLY );
        //printf( "!!!!!!!!!! OCL_MM::getSurfMorse() ibuffs: atoms_surf(%i) REQs_surf(%i) atoms(%i) REQs(%i) aforces(%i) \n", ibuff_atoms_surf, ibuff_REQs_surf, ibuff_atoms, ibuff_REQs, ibuff_aforces );
        int err=0;
        err |= finishRaw();       OCL_checkError(err, "getSurfMorse().imgAlloc" );
        //OCLtask* task = tasks[ task_dict["getSurfMorse"] ];
        nDOFs.x = nAtoms;
        nDOFs.y = nnode;
        nDOFs.z = natom_surf; 
        if(task==0) task = getTask("getSurfMorse");
        //int nloc = 1;
        //int nloc = 4;
        //int nloc = 8;
        int nloc  = 32;
        //int nloc = 64;
        task->local.x = nloc;
        task->global.x = nAtoms + nloc-(nAtoms%nloc);
        //task->local.x = 1;
        task->local.y = 1;
        //task->global.x = nAtoms;
        task->global.y = nSystems;
        //if(atoms){ err |= upload( ibuff_atoms_surf, atoms, na ); OCL_checkError(err, "getSurfMorse().upload(atoms)" ); natom_surf = na; }
        //if(REQs ){ err |= upload( ibuff_REQs_surf , REQs , na ); OCL_checkError(err, "getSurfMorse().upload(REQs )" ); }
        useKernel( task->ikernel );

        err |= _useArg   ( nDOFs );            // 1
        err |= useArgBuff( ibuff_atoms      ); // 2
        err |= useArgBuff( ibuff_REQs       ); // 3
        err |= useArgBuff( ibuff_aforces    ); // 4
        //   Still good - no segfault
        err |= useArgBuff( ibuff_atoms_surf ); // 5
        err |= useArgBuff( ibuff_REQs_surf  ); // 6
        err |= _useArg( nPBC            );     // 7       
        err |= _useArg( cl_grid_lvec    );     // 8
        //err |= _useArg( grid_p0         );     // 9
        err |= _useArg( grid_shift0     );     // 9
        err |= _useArg( GFFparams       );     // 10

        // err |= _useArg   ( nDOFs );            OCL_checkError(err, "arg[1]: " );  // 1
        // err |= useArgBuff( ibuff_atoms      ); OCL_checkError(err, "arg[2]: " );// 2
        // err |= useArgBuff( ibuff_REQs       ); OCL_checkError(err, "arg[3]: " );// 3
        // err |= useArgBuff( ibuff_aforces    ); OCL_checkError(err, "arg[4]: " );// 4
        // err |= useArgBuff( ibuff_atoms_surf ); OCL_checkError(err, "arg[5]: " );// 5
        // err |= useArgBuff( ibuff_REQs_surf  ); OCL_checkError(err, "arg[6]: " );// 6
        // err |= _useArg( nPBC            );     OCL_checkError(err, "arg[7]: " );// 7       
        // err |= _useArg( cl_grid_lvec    );     OCL_checkError(err, "arg[8]: " );// 8
        // err |= _useArg( grid_p0         );     OCL_checkError(err, "arg[9]: " );// 9
        // err |= _useArg( GFFparams       );     OCL_checkError(err, "arg[10]: " );// 10
        OCL_checkError(err, "getSurfMorse().setup");
        if(bRun){
            err |= task->enque_raw(); OCL_checkError(err, "getSurfMorse().enque"  );
            err |= finishRaw();       OCL_checkError(err, "getSurfMorse().finish" );
        }
        return task;
        // const int4 ns,                // 1
        // __global float4*  atoms,      // 2
        // __global float4*  REQs,       // 3
        // __global float4*  forces,     // 4
        // __global float4*  atoms_s,    // 5
        // __global float4*  REQ_s,      // 6
        // const int4        nPBC,       // 7
        // const cl_Mat3     lvec,       // 8
        // const float4      pos0,       // 9
        // const float4      GFFParams   // 10
        exit(0);
    }

    void surf2ocl( const GridShape& grid, Vec3i nPBC_, int na=0, float4* atoms=0, float4* REQs=0 ){
        int err=0;
        setGridShape( grid );
        v2i4( nPBC_, nPBC );
        if(ibuff_atoms_surf<0) ibuff_atoms_surf = newBuffer( "atoms_surf", na, sizeof(float4), 0, CL_MEM_READ_ONLY );
        if(ibuff_REQs_surf <0) ibuff_REQs_surf  = newBuffer( "REQs_surf",  na, sizeof(float4), 0, CL_MEM_READ_ONLY );
        if(atoms){ err |= upload( ibuff_atoms_surf, atoms, na ); OCL_checkError(err, "makeGridFF().upload(atoms)" ); natom_surf = na; }
        if(REQs ){ err |= upload( ibuff_REQs_surf , REQs , na ); OCL_checkError(err, "makeGridFF().upload(REQs )" ); }
        OCL_checkError(err, "surf2ocl()" );
    }

    OCLtask* makeGridFF( bool bRun=true, OCLtask* task=0 ){
        printf( "OCL_MM::makeGridFF() grid_n(%i,%i,%i)\n", grid_n.x,grid_n.y,grid_n.z );
        if(itex_FE_Paul<=0) itex_FE_Paul         = newBufferImage3D( "FEPaul", grid_n.x, grid_n.y, grid_n.z, sizeof(float)*4, 0, CL_MEM_READ_WRITE, {CL_RGBA, CL_FLOAT} );
        if(itex_FE_Lond<=0) itex_FE_Lond         = newBufferImage3D( "FFLond", grid_n.x, grid_n.y, grid_n.z, sizeof(float)*4, 0, CL_MEM_READ_WRITE, {CL_RGBA, CL_FLOAT} );
        if(itex_FE_Coul<=0) itex_FE_Coul         = newBufferImage3D( "FFCoul", grid_n.x, grid_n.y, grid_n.z, sizeof(float)*4, 0, CL_MEM_READ_WRITE, {CL_RGBA, CL_FLOAT} );
        int err=0;
        err |= finishRaw();       OCL_checkError(err, "makeGridFF().imgAlloc" );
        //OCLtask* task = tasks[ task_dict["make_GridFF"] ];
        if(task==0) task = getTask("make_GridFF");

        //int nloc = 1;
        //int nloc = 4;
        //int nloc = 8;
        int nloc  = 32;
        //int nloc = 64;
        int ngrid = grid_n.x*grid_n.y*grid_n.z;
        task->local.x  = nloc;
        task->global.x = ngrid + nloc-(ngrid%nloc);

        //printf( "makeGridFF() na=%i nG=%i(%i,%i,%i) nPBC(%i,%i,%i) \n", na, task->global.x, grid_n.x,grid_n.y,grid_n.z,  nPBC.x,nPBC.y,nPBC.z );
        //printf("ibuff_atoms_surf %li, ibuff_REQs_surf %li \n", ibuff_atoms_surf, ibuff_REQs_surf );

        useKernel( task->ikernel );
        err |= useArg    ( natom_surf       ); // 1
        err |= useArgBuff( ibuff_atoms_surf ); // 2
        err |= useArgBuff( ibuff_REQs_surf  ); // 3
        err |= useArgBuff( itex_FE_Paul );     // 4
        err |= useArgBuff( itex_FE_Lond );     // 5
        err |= useArgBuff( itex_FE_Coul );     // 6
        err |= _useArg( nPBC            );     // 7     
        err |= _useArg( grid_n          );     // 8      
        err |= _useArg( cl_grid_lvec    );     // 9
        err |= _useArg( grid_p0         );     // 10
        err |= _useArg( GFFparams       );     // 11
        OCL_checkError(err, "makeGridFF().setup");
        if(bRun){
            err |= task->enque_raw(); OCL_checkError(err, "makeGridFF().enque"  );
            err |= finishRaw();       OCL_checkError(err, "makeGridFF().finish" );
        }
        return task;
        // const int nAtoms,                // 1
        // __global float4*  atoms,         // 2
        // __global float4*  REQKs,         // 3
        // __write_only image3d_t  FE_Paul, // 4
        // __write_only image3d_t  FE_Lond, // 5
        // __write_only image3d_t  FE_Coul, // 6
        // const int4     nPBC,             // 7
        // const int4     nGrid,            // 8
        // const cl_Mat3  lvec,             // 9
        // const float4   grid_p0           // 10

    }

    OCLtask* addDipoleField( const GridShape& grid, Vec3i nPBC_, int n=0, float4* dipole_ps=0, float4* dipoles=0, bool bRun=true, OCLtask* task=0 ){
        setGridShape( grid );
        v2i4( nPBC_, nPBC );
        if(ibuff_dipole_ps<0) ibuff_dipole_ps = newBuffer( "dipole_ps", n, sizeof(float4), 0, CL_MEM_READ_ONLY );
        if(ibuff_dipoles  <0) ibuff_dipoles   = newBuffer( "dipoles",   n, sizeof(float4), 0, CL_MEM_READ_ONLY );        
        //OCLtask* task = tasks[ task_dict["make_GridFF"] ];
        if(task==0) task = getTask("addDipoleField");
        task->global.x = grid_n.x*grid_n.y*grid_n.z;
        if(dipole_ps)upload( ibuff_dipole_ps, dipole_ps, n );
        if(dipoles  )upload( ibuff_dipoles  , dipoles  , n );
        useKernel( task->ikernel );
        int4 ngrid{ grid_n.x, grid_n.y, grid_n.z,0 };
        int err=0;
        err |= useArg    ( n               ); // 1
        err |= useArgBuff( ibuff_dipole_ps ); // 2
        err |= useArgBuff( ibuff_dipoles   ); // 3
        err |= useArgBuff( itex_FE_Coul    ); // 6   
        err |= _useArg( ngrid        );        // 8      
        err |= _useArg( grid_p0      );        // 9
        err |= _useArg( cl_dGrid     );        // 10
        OCL_checkError(err, "addDipoleField().setup");
        if(bRun){
            err |= task->enque_raw(); OCL_checkError(err, "addDipoleField().enque"  );
            err |= finishRaw();       OCL_checkError(err, "addDipoleField().finish" );
        }
        return task;
        // const int n,                     // 1
        // __global float4*  ps,            // 2
        // __global float4*  dipols,        // 3
        // __write_only image3d_t  FE_Coul, // 4
        // const int4     nGrid,            // 5
        // const cl_Mat3  dGrid,            // 6
        // const float4   grid_p0           // 7
    }


    OCLtask* PPAFM_makeFF( int isys, const GridShape& grid, Vec3i nPBC_, bool bRun=true, OCLtask* task=0 ){
        setGridShape( grid );
        v2i4      ( nPBC_      , afm_nPBC      );
        v2i4      ( grid.n     , afm_grid_n    );
        Mat3_to_cl( grid.cell  , afm_grid_lvec );
        Mat3_to_cl( grid.iCell , afm_grid_ilvec );
        afm_grid_p0.f = (Vec3f)grid.pos0;
        printf( "OCL_MM::PPAFM_makeFF() grid_n(%i,%i,%i)\n",       afm_grid_n.x, afm_grid_n.y, afm_grid_n.z );
        if(itex_FEAFM<=0) itex_FEAFM  = newBufferImage3D( "FEAFM", afm_grid_n.x, afm_grid_n.y, afm_grid_n.z, sizeof(float)*4, 0, CL_MEM_READ_WRITE, {CL_RGBA, CL_FLOAT} );
        printf( "OCL_MM::PPAFM_makeFF() ibuff_atoms=%li ibuff_REQs=%li itex_FEAFM=%li \n", ibuff_atoms, ibuff_REQs, itex_FEAFM );
        int err=0;
        err |= finishRaw();       OCL_checkError(err, "PPAFM_makeFF().alloc(FEAFM)" );
        //OCLtask* task = tasks[ task_dict["make_GridFF"] ];
        if(task==0) task = getTask("PPAFM_makeFF");

        //int nloc = 1;
        //int nloc = 4;
        //int nloc = 8;
        int nloc  = 32;
        //int nloc = 64;
        int ngrid      = afm_grid_n.x*afm_grid_n.y*afm_grid_n.z;
        task->local.x  = nloc;
        task->global.x = ngrid + nloc-(ngrid%nloc);

        //printf( "makeGridFF() na=%i nG=%i(%i,%i,%i) nPBC(%i,%i,%i) \n", na, task->global.x, grid_n.x,grid_n.y,grid_n.z,  nPBC.x,nPBC.y,nPBC.z );
        //printf("ibuff_atoms_surf %li, ibuff_REQs_surf %li \n", ibuff_atoms_surf, ibuff_REQs_surf );
        //if(atoms){ err |= upload( ibuff_atoms_surf, atoms, na ); OCL_checkError(err, "PPAFM_makeFF().upload(atoms)" ); natom_surf = na; }
        //if(REQs ){ err |= upload( ibuff_REQs_surf , REQs , na ); OCL_checkError(err, "PPAFM_makeFF().upload(REQs )" ); }
   
        // int4      afm_grid_n;
        // float4    afm_grid_p0;         
        // cl_Mat3   afm_grid_lvec;
        // //float4  tipRot[3]={{1.,0.,0.,0.},{0.,1.,0.,0.},{0.,0.,1.,0.1}};  // tip rotation
        // cl_Mat3   tipRot;          
        // float4  afm_relax_params{0.5f,0.1f,0.02f,0.5f};
        // float4  tipParams{  1.661f, 0.0091063f, -0.1f, 0.0f };
        // float4  tip_stiffness { -0.03f,-0.03f,-0.03f,-1.00 };  // tip stiffness
        // float4  tip_dpos0{0.0f,0.0f,-4.0f, 4.0f};    
        // float4  tip_Qs {0.f,-0.05f,0.f,0.0f};
        // float4  tip_QZs{0.1f, 0.0f,-0.1f,0.0f};
        // float4  afm_surfFF{0.f,0.f,0.f,0.f};
        // int     afm_nz,afm_nzout; 



        useKernel( task->ikernel );
        err |= _useArg   ( nDOFs        );   // 1
        err |= useArgBuff( ibuff_atoms  );   // 2
        err |= useArgBuff( ibuff_REQs   );   // 3
        err |= useArgBuff( itex_FEAFM   );   // 4
        err |= _useArg( afm_nPBC        );   // 5     
        err |= _useArg( afm_grid_n      );   // 6      
        err |= _useArg( afm_grid_lvec   );   // 7
        err |= _useArg( afm_grid_p0     );   // 8
        err |= _useArg( tipParams       );   // 9
        err |= _useArg( tip_Qs          );   // 10
        err |= _useArg( tip_QZs         );   // 11
        OCL_checkError(err, "PPAFM_makeFF().setup");
        if(bRun){
            err |= task->enque_raw(); OCL_checkError(err, "PPAFM_makeFF().enque"  );
            err |= finishRaw();       OCL_checkError(err, "PPAFM_makeFF().finish" );
        }
        return task;
        // __kernel void PPAFM_makeFF(
        // const int nAtoms,                // 1
        // __global float4*  atoms,         // 2
        // __global float4*  REQs,          // 3
        // __write_only image3d_t  imgOut,  // 4
        // const int4     nPBC,             // 5
        // const int4     nGrid,            // 6
        // const cl_Mat3  dlvec,            // 7
        // const float4   grid_p0,          // 8
        // const float4 tipParams,          // 9
        // const float4 Qs,                 // 10
        // const float4 QZs                 // 11
    }

    OCLtask* PPAFM_scan( int np, int nz, Quat4f* ps, Quat4f* FEout, Quat4f* PPpos, float dTip=0.1, Mat3d tipRot_=Mat3dIdentity, int nMaxItr=128, bool bRun=true, OCLtask* task=0 ){
        //if(ibuff_atoms_surf<=0) ibuff_atoms_surf = newBuffer( "atoms_surf", na, sizeof(float4), 0, CL_MEM_READ_ONLY );
        //if(ibuff_REQs_surf <=0) ibuff_REQs_surf  = newBuffer( "REQs_surf",  na, sizeof(float4), 0, CL_MEM_READ_ONLY );
        printf( "OCL_MM::PPAFM_scan() np=%i nz=%i nw=%i \n", np, nz );
        if(ibuff_afm_ps   <=0) ibuff_afm_ps    = newBuffer( "afm_ps",    np, sizeof(float4),    0, CL_MEM_READ_ONLY  );
        if(ibuff_afm_FEout<=0) ibuff_afm_FEout = newBuffer( "afm_FEout", np*nz, sizeof(float4), 0, CL_MEM_WRITE_ONLY );
        if(ibuff_afm_PPpos<=0) ibuff_afm_PPpos = newBuffer( "afm_PPpos", np*nz, sizeof(float4), 0, CL_MEM_WRITE_ONLY );
        int err=0;
        err |= finishRaw();       OCL_checkError(err, "PPAFM_makeFF().imgAlloc" );;
        if(task==0) task = getTask("PPAFM_scan");
        task->global.x = np;
        if(ps){ err |= upload( ibuff_afm_ps, ps, np ); OCL_checkError(err, "PPAFM_scan().upload(ps)" ); }
        afm_nz = nz;

        Mat3_to_cl( tipRot_, tipRot );
        tipRot.c.s[3]=-dTip;
        afm_nMaxItr=nMaxItr;

        printf( "OCL_MM::PPAFM_scan() tipRot{{%g,%g,%g,%g},{%g,%g,%g,%g},{%g,%g,%g,%g}}\n", tipRot.a.s[0],tipRot.a.s[1],tipRot.a.s[2],tipRot.a.s[3],   tipRot.b.s[0],tipRot.b.s[1],tipRot.b.s[2],tipRot.b.s[3],   tipRot.c.s[0],tipRot.c.s[1],tipRot.c.s[2],tipRot.c.s[3] );

        // int4      afm_grid_n;
        // float4    afm_grid_p0;         
        // cl_Mat3   afm_grid_lvec;
        // //float4  tipRot[3]={{1.,0.,0.,0.},{0.,1.,0.,0.},{0.,0.,1.,0.1}};  // tip rotation
        // cl_Mat3   tipRot;          
        // float4  afm_relax_params{0.5f,0.1f,0.02f,0.5f};
        // float4  tipParams{  1.661f, 0.0091063f, -0.1f, 0.0f };
        // float4  tip_stiffness { -0.03f,-0.03f,-0.03f,-1.00 };  // tip stiffness
        // float4  tip_dpos0{0.0f,0.0f,-4.0f, 4.0f};    
        // float4  tip_Qs {0.f,-0.05f,0.f,0.0f};
        // float4  tip_QZs{0.1f, 0.0f,-0.1f,0.0f};
        // float4  afm_surfFF{0.f,0.f,0.f,0.f};
        // int     afm_nz,afm_nzout; 

        useKernel( task->ikernel );
        err |= useArgBuff( itex_FEAFM      ); // 1
        err |= useArgBuff( ibuff_afm_ps    ); // 2
        err |= useArgBuff( ibuff_afm_FEout ); // 3
        err |= useArgBuff( ibuff_afm_PPpos ); // 4      
        err |= _useArg( afm_grid_ilvec     ); // 5
        err |= _useArg( tipRot             ); // 6
        err |= _useArg( tip_stiffness      ); // 7
        err |= _useArg( tip_dpos0          ); // 8
        err |= _useArg( afm_relax_params   ); // 9
        err |= _useArg( afm_nz             ); // 10
        err |= _useArg( afm_nMaxItr        ); // 11
        OCL_checkError(err, "PPAFM_scan().setup");
        if(bRun){
            err |= task->enque_raw();                            OCL_checkError(err, "PPAFM_scan().enque"    );
            if(FEout)err |= download( ibuff_afm_FEout, FEout );  OCL_checkError(err, "PPAFM_scan().download(FEout)" );
            if(PPpos)err |= download( ibuff_afm_PPpos, PPpos );  OCL_checkError(err, "PPAFM_scan().download(PPpos)" );
            err |= finishRaw();                                  OCL_checkError(err, "PPAFM_scan().finish"   );
            //if(FEout){ err |= upload( ibuff_afm_ws, ws, na ); OCL_checkError(err, "PPAFM_scan().upload(ws)" ); }
        }
        return task;
        // __read_only image3d_t  imgIn,   // 1 
        // __global  float4*      points,  // 2
        // __global  float4*      FEs,     // 3
        // __global  float4*      PPpos,   // 4
        // const cl_Mat3  diGrid,          // 5
        // const cl_Mat3  tipRot,          // 6
        // float4 stiffness,               // 7
        // float4 dpos0,                   // 8
        // float4 relax_params,            // 9
        // const int nz,                   // 10
        // const int nMaxItr               // 11
    }


    OCLtask* PPAFM_scan_df( int np, int nz, int nw, Quat4f* ps, float* ws, Quat4f* FEout, bool bRun=true, OCLtask* task=0 ){
        //if(ibuff_atoms_surf<=0) ibuff_atoms_surf = newBuffer( "atoms_surf", na, sizeof(float4), 0, CL_MEM_READ_ONLY );
        //if(ibuff_REQs_surf <=0) ibuff_REQs_surf  = newBuffer( "REQs_surf",  na, sizeof(float4), 0, CL_MEM_READ_ONLY );
        printf( "OCL_MM::PPAFM_scan_df() np=%i nz=%i nw=%i \n", np, nz, nw );
        if(ibuff_afm_ps   <=0) ibuff_afm_ps    = newBuffer( "afm_ps",    np, sizeof(float4),    0, CL_MEM_READ_ONLY  );
        if(ibuff_afm_ws   <=0) ibuff_afm_ws    = newBuffer( "afm_ws",    nw, sizeof(float4),    0, CL_MEM_READ_ONLY  );
        if(ibuff_afm_FEout<=0) ibuff_afm_FEout = newBuffer( "afm_FEout", np*nz, sizeof(float4), 0, CL_MEM_WRITE_ONLY );
        int err=0;
        err |= finishRaw();       OCL_checkError(err, "PPAFM_scan_df().imgAlloc" );
        //OCLtask* task = tasks[ task_dict["make_GridFF"] ];
        if(task==0) task = getTask("PPAFM_scan_df");
        task->global.x = np;
        //printf( "makeGridFF() na=%i nG=%i(%i,%i,%i) nPBC(%i,%i,%i) \n", na, task->global.x, grid_n.x,grid_n.y,grid_n.z,  nPBC.x,nPBC.y,nPBC.z );
        //printf("ibuff_atoms_surf %li, ibuff_REQs_surf %li \n", ibuff_atoms_surf, ibuff_REQs_surf );
        if(ps){ err |= upload( ibuff_afm_ps, ps, np ); OCL_checkError(err, "PPAFM_scan().upload(ps)" ); }
        if(ws){ err |= upload( ibuff_afm_ws, ws, nw ); OCL_checkError(err, "PPAFM_scan().upload(ws)" ); }
        afm_nz = nz;
        useKernel( task->ikernel );
        err |= useArg ( itex_FEAFM      ); // 1
        err |= useArg ( ibuff_afm_ps    ); // 2
        err |= useArg ( ibuff_afm_ws    ); // 3
        err |= useArg ( ibuff_afm_FEout ); // 4
        err |= _useArg( nPBC            ); // 7       
        err |= _useArg( afm_grid_lvec   ); // 9
        err |= _useArg( tipRot          ); // 10
        err |= _useArg( tip_stiffness   ); // 11
        err |= _useArg( tip_dpos0       ); // 11
        err |= _useArg( afm_surfFF      ); // 11
        err |= _useArg( afm_nz              ); // 11
        err |= _useArg( afm_nzout           ); // 11
        OCL_checkError(err, "PPAFM_scan().setup");
        if(bRun){
            err |= task->enque_raw();                   OCL_checkError(err, "PPAFM_scan_df().enque"    );
            err |= download( ibuff_afm_FEout, FEout );  OCL_checkError(err, "PPAFM_scan_df().download" );
            err |= finishRaw();                         OCL_checkError(err, "PPAFM_scan_df().finish"   );
            //if(FEout){ err |= upload( ibuff_afm_ws, ws, na ); OCL_checkError(err, "PPAFM_scan().upload(ws)" ); }
        }
        return task;
        // __kernel void PPAFM_scan(
        //     __read_only image3d_t  imgIn,   // 1 
        //     __global    float4*    points,  // 2
        //     __constant  float*     weighs,  // 3
        //     __global    float4*    FEs,     // 4
        //     const cl_Mat3  diGrid,          // 5
        //     const cl_Mat3  tipRot,          // 6
        //     float4 stiffness,               // 7
        //     float4 dpos0,                   // 8
        //     float4 relax_params,            // 9
        //     float4 surfFF,                  // 11
        //     const int nz,                   // 12
        //     const int nzout                 // 13
    }




    OCLtask* setup_evalMMFFf4_local1( int niter_, OCLtask* task=0 ){
        printf("OCL_MM::setup_evalMMFFf4_local1()\n");
        if(task==0) task = getTask("evalMMFFf4_local1");
        
        //md_params.y = 0.9;
        //int nloc = 1;
        //int nloc = 4;
        //int nloc = 8;
        //int nloc  = 32;
        //int nloc = 64;
        int nloc  = nAtoms;
        task->local.x  = nloc;
        task->global.x = nnode + nloc-(nnode%nloc);
        task->global.y = nSystems;
        useKernel( task->ikernel );
        niter   = niter_;
        nDOFs.x = nAtoms; 
        nDOFs.y = nnode; 
        // ------- Maybe We do-not need to do this every frame ?
        int err=0;
        err |= _useArg   ( nDOFs           );    OCL_checkError(err, "setup_evalMMFFf4_local.1");   DEBUG
        err |= useArgBuff( ibuff_atoms     );    OCL_checkError(err, "setup_evalMMFFf4_local.2");   DEBUG
        err |= useArgBuff( ibuff_avel      );    OCL_checkError(err, "setup_evalMMFFf4_local.3");   DEBUG
        err |= useArgBuff( ibuff_constr    );    OCL_checkError(err, "setup_evalMMFFf4_local.4");   DEBUG
        err |= useArgBuff( ibuff_neighs    );    OCL_checkError(err, "setup_evalMMFFf4_local.5");   DEBUG
        err |= useArgBuff( ibuff_neighCell );    OCL_checkError(err, "setup_evalMMFFf4_local.6");   DEBUG
        //err |= useArgBuff( ibuff_bkNeighs  );    OCL_checkError(err, "setup_evalMMFFf4_local.7");   DEBUG
        err |= useArgBuff( ibuff_bkNeighs_new  );    OCL_checkError(err, "setup_evalMMFFf4_local.7");   DEBUG
        err |= useArgBuff( ibuff_REQs      );    OCL_checkError(err, "setup_evalMMFFf4_local.8");   DEBUG
        err |= useArgBuff( ibuff_MMpars    );    OCL_checkError(err, "setup_evalMMFFf4_local.9");   DEBUG
        err |= useArgBuff( ibuff_BLs       );    OCL_checkError(err, "setup_evalMMFFf4_local.10");  DEBUG
        err |= useArgBuff( ibuff_BKs       );    OCL_checkError(err, "setup_evalMMFFf4_local.11");  DEBUG
        err |= useArgBuff( ibuff_Ksp       );    OCL_checkError(err, "setup_evalMMFFf4_local.12");  DEBUG
        err |= useArgBuff( ibuff_Kpp       );    OCL_checkError(err, "setup_evalMMFFf4_local.13");  DEBUG
        err |= useArgBuff( ibuff_lvecs     );    OCL_checkError(err, "setup_evalMMFFf4_local.14");  DEBUG
        err |= useArgBuff( ibuff_ilvecs    );    OCL_checkError(err, "setup_evalMMFFf4_local.15");  DEBUG
        err |= _useArg   ( nPBC            );    OCL_checkError(err, "setup_evalMMFFf4_local.16");  DEBUG
        err |= _useArg   ( GFFparams       );    OCL_checkError(err, "setup_evalMMFFf4_local.17");  DEBUG
        err |= _useArg   ( md_params       );    OCL_checkError(err, "setup_evalMMFFf4_local.18");  DEBUG
        err |= _useArg   ( niter           );    OCL_checkError(err, "setup_evalMMFFf4_local.19");  DEBUG
        OCL_checkError(err, "setup_evalMMFFf4_local1"); DEBUG;
        return task;
        // const int4 nDOFs,               // 1  (nAtoms,nnode)
        // __global float4*  apos,         // 2  [natoms]
        // __global float4*  avel,         // 3
        // __global float4*  constr,       // 4
        // __global int4*    neighs,       // 5  [nnode]  neighboring atoms
        // __global int4*    neighCell,    // 6
        // __global int4*    bkneighs,     // 7
        // __global float4*  REQs,         // 8  [natoms] non-boding parametes {R0,E0,Q} 
        // __global float4*  apars,        // 9  [nnode]  per atom forcefield parametrs {c0ss,Kss,c0sp}
        // __global float4*  bLs,          // 10 [nnode]  bond lengths  for each neighbor
        // __global float4*  bKs,          // 11 [nnode]  bond stiffness for each neighbor
        // __global float4*  Ksp,          // 12 [nnode]  stiffness of pi-alignment for each neighbor
        // __global float4*  Kpp,          // 13 [nnode]  stiffness of pi-planarization for each neighbor
        // __global cl_Mat3* lvecs,        // 14
        // __global cl_Mat3* ilvecs,       // 15
        // const int4        nPBC,         // 16
        // const float4      GFFparams,    // 17
        // const float4      MDpars,       // 18
        // const int         niter         // 19
    }

    OCLtask* setup_evalMMFFf4_local2( int niter_, OCLtask* task=0 ){
        printf("OCL_MM::setup_evalMMFFf4_local2()\n");
        if(task==0) task = getTask("evalMMFFf4_local2");
        
        //md_params.y = 0.9;
        //int nloc = 1;
        //int nloc = 4;
        //int nloc = 8;
        //int nloc  = 32;
        //int nloc = 64;
        int nloc  = _max( nnode, ncap );
        task->local.x  = nloc;
        task->global.x = nnode + nloc-(nnode%nloc);
        task->global.y = nSystems;
        useKernel( task->ikernel );
        niter   = niter_;
        nDOFs.x = nAtoms; 
        nDOFs.y = nnode; 
        // ------- Maybe We do-not need to do this every frame ?
        int err=0;
        err |= _useArg   ( nDOFs           );    OCL_checkError(err, "setup_evalMMFFf4_local.1");   DEBUG
        err |= useArgBuff( ibuff_atoms     );    OCL_checkError(err, "setup_evalMMFFf4_local.2");   DEBUG
        err |= useArgBuff( ibuff_avel      );    OCL_checkError(err, "setup_evalMMFFf4_local.3");   DEBUG
        err |= useArgBuff( ibuff_constr    );    OCL_checkError(err, "setup_evalMMFFf4_local.4");   DEBUG
        err |= useArgBuff( ibuff_neighs    );    OCL_checkError(err, "setup_evalMMFFf4_local.5");   DEBUG
        err |= useArgBuff( ibuff_neighCell );    OCL_checkError(err, "setup_evalMMFFf4_local.6");   DEBUG
        //err |= useArgBuff( ibuff_bkNeighs  );    OCL_checkError(err, "setup_evalMMFFf4_local.7");   DEBUG
        err |= useArgBuff( ibuff_bkNeighs_new  );    OCL_checkError(err, "setup_evalMMFFf4_local.7");   DEBUG
        err |= useArgBuff( ibuff_REQs      );    OCL_checkError(err, "setup_evalMMFFf4_local.8");   DEBUG
        err |= useArgBuff( ibuff_MMpars    );    OCL_checkError(err, "setup_evalMMFFf4_local.9");   DEBUG
        err |= useArgBuff( ibuff_BLs       );    OCL_checkError(err, "setup_evalMMFFf4_local.10");  DEBUG
        err |= useArgBuff( ibuff_BKs       );    OCL_checkError(err, "setup_evalMMFFf4_local.11");  DEBUG
        err |= useArgBuff( ibuff_Ksp       );    OCL_checkError(err, "setup_evalMMFFf4_local.12");  DEBUG
        err |= useArgBuff( ibuff_Kpp       );    OCL_checkError(err, "setup_evalMMFFf4_local.13");  DEBUG
        err |= useArgBuff( ibuff_lvecs     );    OCL_checkError(err, "setup_evalMMFFf4_local.14");  DEBUG
        err |= useArgBuff( ibuff_ilvecs    );    OCL_checkError(err, "setup_evalMMFFf4_local.15");  DEBUG
        err |= _useArg   ( nPBC            );    OCL_checkError(err, "setup_evalMMFFf4_local.16");  DEBUG
        err |= _useArg   ( GFFparams       );    OCL_checkError(err, "setup_evalMMFFf4_local.17");  DEBUG
        err |= _useArg   ( md_params       );    OCL_checkError(err, "setup_evalMMFFf4_local.18");  DEBUG
        err |= _useArg   ( niter           );    OCL_checkError(err, "setup_evalMMFFf4_local.19");  DEBUG
        OCL_checkError(err, "setup_evalMMFFf4_local2"); DEBUG;
        return task;
        // const int4 nDOFs,               // 1  (nAtoms,nnode)
        // __global float4*  apos,         // 2  [natoms]
        // __global float4*  avel,         // 3
        // __global float4*  constr,       // 4
        // __global int4*    neighs,       // 5  [nnode]  neighboring atoms
        // __global int4*    neighCell,    // 6
        // __global int4*    bkneighs,     // 7
        // __global float4*  REQs,         // 8  [natoms] non-boding parametes {R0,E0,Q} 
        // __global float4*  apars,        // 9  [nnode]  per atom forcefield parametrs {c0ss,Kss,c0sp}
        // __global float4*  bLs,          // 10 [nnode]  bond lengths  for each neighbor
        // __global float4*  bKs,          // 11 [nnode]  bond stiffness for each neighbor
        // __global float4*  Ksp,          // 12 [nnode]  stiffness of pi-alignment for each neighbor
        // __global float4*  Kpp,          // 13 [nnode]  stiffness of pi-planarization for each neighbor
        // __global cl_Mat3* lvecs,        // 14
        // __global cl_Mat3* ilvecs,       // 15
        // const int4        nPBC,         // 16
        // const float4      GFFparams,    // 17
        // const float4      MDpars,       // 18
        // const int         niter         // 19
    }

   OCLtask* setup_evalMMFFf4_local_test( int niter_, OCLtask* task=0 ){
        
        if(task==0) task = getTask("evalMMFFf4_local_test");
        //md_params.y = 0.9;
        //int nloc = 1;
        //int nloc = 4;
        //int nloc = 8;
        //int nloc  = 32;
        //int nloc = 64;
        int nloc  = _max( nnode, ncap );
        task->local.x  = nloc;
        task->global.x = nnode + nloc-(nnode%nloc);
        task->global.y = nSystems;
        useKernel( task->ikernel );
        niter   = niter_;
        nDOFs.x = nAtoms; 
        nDOFs.y = nnode;  
        printf("OCL_MM::evalMMFFf4_local_test(niter_=%i) nAtoms=%i nnode=%i nglob(%i,%i) nloc(%i,%i) \n", niter_,    nAtoms,nnode,     task->global.x,task->global.y,   task->local.x,task->local.y );
        DEBUG
        // ------- Maybe We do-not need to do this every frame ?
        int err=0;
        err |= _useArg   ( nDOFs           );    OCL_checkError(err, "setup_evalMMFFf4_local_test.1");   DEBUG
        err |= useArgBuff( ibuff_atoms     );    OCL_checkError(err, "setup_evalMMFFf4_local_test.2");   DEBUG
        err |= useArgBuff( ibuff_avel      );    OCL_checkError(err, "setup_evalMMFFf4_local_test.3");   DEBUG
        err |= useArgBuff( ibuff_constr    );    OCL_checkError(err, "setup_evalMMFFf4_local_test.4");   DEBUG
        err |= useArgBuff( ibuff_neighs    );    OCL_checkError(err, "setup_evalMMFFf4_local_test.5");   DEBUG
        err |= useArgBuff( ibuff_neighCell );    OCL_checkError(err, "setup_evalMMFFf4_local_test.6");   DEBUG
        //err |= useArgBuff( ibuff_bkNeighs  );    OCL_checkError(err, "setup_evalMMFFf4_local_test.7");   DEBUG
        err |= useArgBuff( ibuff_bkNeighs_new  );    OCL_checkError(err, "setup_evalMMFFf4_local_test.7");   DEBUG
        err |= useArgBuff( ibuff_REQs      );    OCL_checkError(err, "setup_evalMMFFf4_local_test.8");   DEBUG
        err |= useArgBuff( ibuff_MMpars    );    OCL_checkError(err, "setup_evalMMFFf4_local_test.9");   DEBUG
        err |= useArgBuff( ibuff_BLs       );    OCL_checkError(err, "setup_evalMMFFf4_local_test.10");  DEBUG
        err |= useArgBuff( ibuff_BKs       );    OCL_checkError(err, "setup_evalMMFFf4_local_test.11");  DEBUG
        err |= useArgBuff( ibuff_Ksp       );    OCL_checkError(err, "setup_evalMMFFf4_local_test.12");  DEBUG
        err |= useArgBuff( ibuff_Kpp       );    OCL_checkError(err, "setup_evalMMFFf4_local_test.13");  DEBUG
        err |= useArgBuff( ibuff_lvecs     );    OCL_checkError(err, "setup_evalMMFFf4_local_test.14");  DEBUG
        err |= useArgBuff( ibuff_ilvecs    );    OCL_checkError(err, "setup_evalMMFFf4_local_test.15");  DEBUG
        err |= _useArg   ( nPBC            );    OCL_checkError(err, "setup_evalMMFFf4_local_test.16");  DEBUG
        err |= _useArg   ( GFFparams       );    OCL_checkError(err, "setup_evalMMFFf4_local_test.17");  DEBUG
        err |= _useArg   ( md_params       );    OCL_checkError(err, "setup_evalMMFFf4_local_test.18");  DEBUG
        err |= _useArg   ( niter           );    OCL_checkError(err, "setup_evalMMFFf4_local_test.19");  DEBUG
        OCL_checkError(err, "setup_evalMMFFf4_local_test"); DEBUG;
        return task;
        // const int4 nDOFs,               // 1  (nAtoms,nnode)
        // __global float4*  apos,         // 2  [natoms]
        // __global float4*  avel,         // 3
        // __global float4*  constr,       // 4
        // __global int4*    neighs,       // 5  [nnode]  neighboring atoms
        // __global int4*    neighCell,    // 6
        // __global int4*    bkneighs,     // 7
        // __global float4*  REQs,         // 8  [natoms] non-boding parametes {R0,E0,Q} 
        // __global float4*  apars,        // 9  [nnode]  per atom forcefield parametrs {c0ss,Kss,c0sp}
        // __global float4*  bLs,          // 10 [nnode]  bond lengths  for each neighbor
        // __global float4*  bKs,          // 11 [nnode]  bond stiffness for each neighbor
        // __global float4*  Ksp,          // 12 [nnode]  stiffness of pi-alignment for each neighbor
        // __global float4*  Kpp,          // 13 [nnode]  stiffness of pi-planarization for each neighbor
        // __global cl_Mat3* lvecs,        // 14
        // __global cl_Mat3* ilvecs,       // 15
        // const int4        nPBC,         // 16
        // const float4      GFFparams,    // 17
        // const float4      MDpars,       // 18
        // const int         niter         // 19
    }

};

#endif
