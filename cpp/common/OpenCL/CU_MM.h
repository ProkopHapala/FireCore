#ifndef CU_MM_H
#define CU_MM_H

#include <cuda_runtime.h>
#include <device_launch_parameters.h>
#include <vector_types.h> // For float4, int4 etc.
#include <cstdio>
#include <cstdlib> // For exit()
#include <vector>
#include <map>
#include <string>
#include <stdexcept> // For exceptions
#include "../molecular/cuda_types.cuh" 

// --- CUDA Error Checking Macro ---
static void HandleError(cudaError_t err, const char *file, int line) {
    if (err != cudaSuccess) {
        fprintf(stderr, "%s in %s at line %d\n", cudaGetErrorString(err), file, line);
        exit(EXIT_FAILURE);
    }
}
#define CUDA_CHECK(err) (HandleError(err, __FILE__, __LINE__))

// --- Assuming these types exist ---
// struct Vec3d { double x, y, z; };
// struct Mat3d { Vec3d a, b, c; };
// struct Vec3i { int x, y, z; };
// struct Quat4f { float x, y, z, w; Vec3f f; float s; }; // Assuming compatible with float4
// struct GridShape { Vec3i n; Vec3d pos0; Mat3d dCell, diCell, cell, iCell; };
// struct int2 {int x, y; }; // Assuming compatible with int2

// Helper functions (CUDA versions)
#ifdef __CUDACC__
// CUDA compilation only
#else
#if 0
inline void v2f4(const Vec3d& v, float4& f4) { f4.x = (float)v.x; f4.y = (float)v.y; f4.z = (float)v.z; f4.w = 0.0f; }
inline void f4toV3(const float4& f4, Vec3d& v) { v.x = f4.x; v.y = f4.y; v.z = f4.z; }
inline void v2i4(const Vec3i& v, int4& i4) { i4.x = v.x; i4.y = v.y; i4.z = v.z; i4.w = 0; }
inline float4 vec3d_to_float4(const Vec3d& v) { return make_float4((float)v.x, (float)v.y, (float)v.z, 0.f); }
inline void Mat3_to_cu(const Mat3d& m, Mat3& cum) { cum.a = vec3d_to_float4(m.a); cum.b = vec3d_to_float4(m.b); cum.c = vec3d_to_float4(m.c); }
#endif
#endif

inline void printMat_cu(const Mat3& mat) {
    printf(" %f %f %f %f\n", mat.a.x, mat.a.y, mat.a.z, mat.a.w);
    printf(" %f %f %f %f\n", mat.b.x, mat.b.y, mat.b.z, mat.b.w);
    printf(" %f %f %f %f\n", mat.c.x, mat.c.y, mat.c.z, mat.c.w);
}

inline void Mat3_from_cu(Mat3d& m, const Mat3& cum) {
    f4toV3(cum.a, m.a);
    f4toV3(cum.b, m.b);
    f4toV3(cum.c, m.c);
}

// Forward declarations of CUDA kernels (assuming they are in mmff_kernels.cu/.cuh)
__global__ void getNonBond(int4 ns, float4* atoms, float4* forces, float4* REQKs, int4* neighs, int4* neighCell, Mat3* lvecs, const int4 nPBC, const float4 GFFParams);
__global__ void getMMFFf4(int4 nDOFs, float4* apos, float4* fapos, float4* fneigh, int4* neighs, int4* neighCell, float4* REQKs, float4* apars, float4* bLs, float4* bKs, float4* Ksp, float4* Kpp, Mat3* lvecs, Mat3* ilvecs, float4* pbc_shifts, const int npbc, const int bSubtractVdW);
__global__ void cleanForceMMFFf4(int4 n, float4* aforce, float4* fneigh);
__global__ void updateAtomsMMFFf4(int4 n, float4* apos, float4* avel, float4* aforce, float4* cvf, float4* fneigh, int4* bkNeighs, float4* constr, float4* constrK, float4* MDparams, float4* TDrive, Mat3* bboxes, int* sysneighs, float4* sysbonds);
__global__ void printOnGPU(int4 n, int4 mask, float4* apos, float4* avel, float4* aforce, float4* fneigh, int4* bkNeighs, float4* constr);
// Add declarations for other kernels like GridFF, PPAFM etc. if needed

//=======================================================================
//=======================================================================

class CU_MM {
public:
    // dimensions
    int nAtoms = 0, nGroup = 0, nGroupTot = 0;
    int nnode = 0, nvecs = 0, nneigh = 0, npi = 0, nSystems = 0, nbkng = 0, ncap = 0;
    int nMaxSysNeighs = 64;

    int4   print_mask{1, 1, 1, 1};
    int4   nDOFs{0, 0, 0, 0};
    int4   nPBC{0, 0, 0, 0};
    int    npbc = 0;
    int    bSubtractVdW = 1;
    float4 md_params{0.05f, 0.98f, 100.0f, 0.0f}; // (dt, cdamp, forceLimit, seed_increment_per_step)
    int    niter = 0; // number of iterations in relax
    float4 GFFparams{1.0f, 1.5f, 0.0f, 0.0f}; // (Rdamp, alphaMorse?, 0, 0)

    // CUDA Device Pointers for Buffers
    float4* d_atoms = nullptr;
    float4* d_aforces = nullptr;
    float4* d_avel = nullptr;
    float4* d_cvf = nullptr;
    float4* d_neighForce = nullptr;
    int4*   d_bkNeighs = nullptr;
    int4*   d_bkNeighs_new = nullptr; // Usage unclear, maybe alternative mapping?

    float4* d_REQs = nullptr;
    int4*   d_neighs = nullptr;
    int4*   d_neighCell = nullptr;

    float4* d_MMpars = nullptr; // Original OpenCL used int4, CUDA kernel uses float4. Check kernel. Assuming float4 based on kernel code.
    float4* d_BLs = nullptr;
    float4* d_BKs = nullptr;
    float4* d_Ksp = nullptr;
    float4* d_Kpp = nullptr;

    Mat3*   d_lvecs = nullptr;
    Mat3*   d_ilvecs = nullptr;
    float4* d_pbcshifts = nullptr;
    float4* d_MDpars = nullptr;
    float4* d_TDrive = nullptr;

    float4* d_constr = nullptr;
    float4* d_constrK = nullptr;
    Mat3*   d_bboxes = nullptr;

    int*    d_sysneighs = nullptr;
    float4* d_sysbonds = nullptr;

    // Group related buffers
    int2*   d_granges = nullptr;
    int*    d_g2a = nullptr;
    int*    d_a2g = nullptr;
    float4* d_gforces = nullptr;
    float4* d_gtorqs = nullptr;
    float4* d_gcenters = nullptr;
    float4* d_gfws = nullptr;
    float4* d_gups = nullptr;
    float4* d_gweights = nullptr;
    float2* d_gfweights = nullptr;

    // GridFF related - Textures/Surfaces require more setup
    // For simplicity, treat image buffers as raw float4 buffers first.
    // Proper texture/surface usage needs cudaArray, cudaTextureObject_t etc.
    // Example for raw buffer approach (less efficient for interpolation):
    float4* d_FE_Paul = nullptr; // Placeholder if using raw buffer
    float4* d_FE_Lond = nullptr; // Placeholder
    float4* d_FE_Coul = nullptr; // Placeholder
    // Proper approach:
    cudaArray*           arr_FE_Paul = nullptr;
    cudaArray*           arr_FE_Lond = nullptr;
    cudaArray*           arr_FE_Coul = nullptr;
    cudaTextureObject_t  tex_FE_Paul = 0; // Read-only textures
    cudaTextureObject_t  tex_FE_Lond = 0;
    cudaTextureObject_t  tex_FE_Coul = 0;
    cudaSurfaceObject_t  surf_FE_Paul = 0; // Write-only surfaces (if needed by makeGridFF)
    cudaSurfaceObject_t  surf_FE_Lond = 0;
    cudaSurfaceObject_t  surf_FE_Coul = 0;

    float4* d_BsplinePLQ = nullptr; // Buffer for B-spline data

    // Surface atoms (if different from main atoms)
    float4* d_atoms_surf = nullptr;
    float4* d_REQs_surf = nullptr;
    int     natom_surf = 0;

    // Dipole Field
    float4* d_dipole_ps = nullptr;
    float4* d_dipoles = nullptr;

    // Grid Parameters (Host-side, copied to device structs if needed)
    int4    grid_n;
    float4  grid_p0_host;       // Keep host copy for setup
    float4  grid_shift0_host;
    float4  grid_shift0_p0_host;
    float4  grid_step_host;
    float4  grid_invStep_host;
    Mat3    cu_dGrid;         // Grid cell vectors on host (copied if needed)
    Mat3    cu_diGrid;        // Inverse grid cell vectors on host
    Mat3    cu_grid_lvec;     // Grid lattice vectors on host
    Mat3    cu_grid_ilvec;    // Inverse grid lattice vectors on host

    // PPAFM related
    cudaArray*           arr_FEAFM = nullptr;
    cudaTextureObject_t  tex_FEAFM = 0; // Read-only
    cudaSurfaceObject_t  surf_FEAFM = 0; // Write-only

    float4* d_afm_ps = nullptr;
    float*  d_afm_ws = nullptr; // Note: OpenCL had float4, but kernel uses float*? Check. Assuming float*
    float4* d_afm_FEout = nullptr;
    float4* d_afm_PPpos = nullptr;

    int4     afm_nPBC{0, 0, 0, 0};
    int4     afm_grid_n{0, 0, 0, 0};
    float4   afm_grid_p0_host;
    Mat3     afm_grid_lvec_host;
    Mat3     afm_grid_ilvec_host;
    Mat3     tipRot_host;
    float4   afm_relax_params{0.5f, 0.1f, 0.000001f, 0.5f};
    float4   tipParams{1.661f, 0.0091063f, 0.0f, 0.0f};
    float4   tip_stiffness{-0.03f, -0.03f, -0.03f, -1.00f};
    float4   tip_dpos0{0.0f, 0.0f, -4.0f, 4.0f};
    float4   tip_Qs{-2.0f, +4.0f, -2.0f, 0.0f};
    float4   tip_QZs{-0.1f, 0.0f, +0.1f, 0.0f};
    float4   afm_surfFF{0.f, 0.f, 0.f, 0.f};
    int      afm_nz = 0, afm_nzout = 0, afm_nMaxItr = 128;

    // Map for storing tasks (optional, can call kernels directly)
    // std::map<std::string, std::function<void()>> tasks; // Example

    CU_MM() {
        // Initialize CUDA? Usually done globally.
        printf("CU_MM constructor\n");
    }

    ~CU_MM() {
        printf("CU_MM destructor - freeing memory\n");
        // Free all allocated CUDA memory
        cudaFree(d_atoms); cudaFree(d_aforces); cudaFree(d_avel); cudaFree(d_cvf);
        cudaFree(d_neighForce); cudaFree(d_bkNeighs); cudaFree(d_bkNeighs_new);
        cudaFree(d_REQs); cudaFree(d_neighs); cudaFree(d_neighCell);
        cudaFree(d_MMpars); cudaFree(d_BLs); cudaFree(d_BKs); cudaFree(d_Ksp); cudaFree(d_Kpp);
        cudaFree(d_lvecs); cudaFree(d_ilvecs); cudaFree(d_pbcshifts);
        cudaFree(d_MDpars); cudaFree(d_TDrive);
        cudaFree(d_constr); cudaFree(d_constrK); cudaFree(d_bboxes);
        cudaFree(d_sysneighs); cudaFree(d_sysbonds);

        // Free group buffers
        cudaFree(d_granges); cudaFree(d_g2a); cudaFree(d_a2g); cudaFree(d_gforces);
        cudaFree(d_gtorqs); cudaFree(d_gcenters); cudaFree(d_gfws); cudaFree(d_gups);
        cudaFree(d_gweights); cudaFree(d_gfweights);

        // Free GridFF / PPAFM resources (including textures/surfaces)
        cudaDestroyTextureObject(tex_FE_Paul); cudaFreeArray(arr_FE_Paul);
        cudaDestroyTextureObject(tex_FE_Lond); cudaFreeArray(arr_FE_Lond);
        cudaDestroyTextureObject(tex_FE_Coul); cudaFreeArray(arr_FE_Coul);
        cudaDestroySurfaceObject(surf_FE_Paul); // Also need destruction if created
        cudaDestroySurfaceObject(surf_FE_Lond);
        cudaDestroySurfaceObject(surf_FE_Coul);
        cudaFree(d_BsplinePLQ);

        cudaFree(d_atoms_surf); cudaFree(d_REQs_surf);
        cudaFree(d_dipole_ps); cudaFree(d_dipoles);

        cudaDestroyTextureObject(tex_FEAFM); cudaFreeArray(arr_FEAFM);
        cudaDestroySurfaceObject(surf_FEAFM); // Also need destruction if created
        cudaFree(d_afm_ps); cudaFree(d_afm_ws); cudaFree(d_afm_FEout); cudaFree(d_afm_PPpos);

        printf("CU_MM destructor finished.\n");
    }


    // Generic buffer allocation helper
    template<typename T>
    void allocateBuffer(T*& d_ptr, size_t count, const std::string& name) {
        if (d_ptr == nullptr && count > 0) {
            printf("Allocating CUDA buffer '%s' with count %zu\n", name.c_str(), count);
            CUDA_CHECK(cudaMalloc((void**)&d_ptr, count * sizeof(T)));
        } else if (count == 0) {
             printf("Warning: Trying to allocate buffer '%s' with count 0.\n", name.c_str());
        } else {
             printf("Buffer '%s' already allocated or count is zero.\n", name.c_str());
        }
    }

    // Generic upload/download
    template<typename T_dev, typename T_host>
    void upload(T_dev* d_ptr, const T_host* h_ptr, size_t count) {
        if (d_ptr && h_ptr && count > 0) {
            CUDA_CHECK(cudaMemcpy(d_ptr, h_ptr, count * sizeof(T_dev), cudaMemcpyHostToDevice));
        }
    }

     template<typename T_dev, typename T_host>
    void uploadScalar(T_dev* d_ptr, const T_host& h_val) {
        if (d_ptr) {
            CUDA_CHECK(cudaMemcpy(d_ptr, &h_val, sizeof(T_dev), cudaMemcpyHostToDevice));
        }
    }

    template<typename T_dev, typename T_host>
    void download(const T_dev* d_ptr, T_host* h_ptr, size_t count) {
        if (d_ptr && h_ptr && count > 0) {
            CUDA_CHECK(cudaMemcpy(h_ptr, d_ptr, count * sizeof(T_dev), cudaMemcpyDeviceToHost));
        }
    }

    int initAtomsForces(int nSystems_, int nAtoms_, int nnode_, int npbc_) {
        nSystems = nSystems_;
        nnode = nnode_;
        nAtoms = nAtoms_;
        npi = nnode_;
        nvecs = nAtoms + npi;
        nbkng = nnode * 4 * 2; // Size for fneigh buffer seems to be nnode*8 per system
        ncap = nAtoms - nnode;
        npbc = (npbc_ == 0) ? 1 : npbc_; // Total number of unique PBC shift vectors

        printf("initAtomsForces() nSystems %i nvecs %i natoms %i nnode %i fneigh_size_per_sys %i\n", nSystems, nvecs, nAtoms, nnode, nnode * 8);
        printf("initAtomsForces() Total counts: vectors=%i atoms=%i nodes=%i fneigh=%i\n", nSystems * nvecs, nSystems * nAtoms, nSystems * nnode, nSystems * nnode * 8);

        if (nSystems <= 0 || nAtoms <= 0) {
            fprintf(stderr, "ERROR in CU_MM::initAtomsForces() invalid size nSystems=%i nAtoms=%i => Exit() \n", nSystems, nAtoms);
            exit(1);
        }

        allocateBuffer(d_atoms,      nSystems * nvecs, "atoms");
        allocateBuffer(d_aforces,    nSystems * nvecs, "aforces");
        allocateBuffer(d_avel,       nSystems * nvecs, "avel");
        allocateBuffer(d_cvf,        nSystems * nvecs, "cvf");
        allocateBuffer(d_bkNeighs,   nSystems * nvecs, "bkNeighs");
        allocateBuffer(d_bkNeighs_new, nSystems * nvecs, "bkNeighs_new"); // If used

        // Note: Size of fneigh seems to be nnode * 8 * nSystems based on kernel analysis
        allocateBuffer(d_neighForce, nSystems * nnode * 8, "neighForce");

        allocateBuffer(d_REQs,       nSystems * nAtoms, "REQs");
        allocateBuffer(d_neighs,     nSystems * nAtoms, "neighs");
        allocateBuffer(d_neighCell,  nSystems * nAtoms, "neighCell");
        allocateBuffer(d_constr,     nSystems * nAtoms, "constr");
        allocateBuffer(d_constrK,    nSystems * nAtoms, "constrK");

        allocateBuffer(d_MMpars,     nSystems * nnode, "MMpars"); // Assuming float4 based on kernel usage
        allocateBuffer(d_BLs,        nSystems * nnode, "BLs");
        allocateBuffer(d_BKs,        nSystems * nnode, "BKs");
        allocateBuffer(d_Ksp,        nSystems * nnode, "Ksp");
        allocateBuffer(d_Kpp,        nSystems * nnode, "Kpp");

        allocateBuffer(d_MDpars,     nSystems, "MDpars");
        allocateBuffer(d_TDrive,     nSystems, "TDrive");
        allocateBuffer(d_lvecs,      nSystems, "lvecs");
        allocateBuffer(d_ilvecs,     nSystems, "ilvecs");
        allocateBuffer(d_bboxes,     nSystems, "bboxes");

        allocateBuffer(d_pbcshifts,  nSystems * npbc, "pbcshifts");

        allocateBuffer(d_sysneighs,  nSystems * nMaxSysNeighs, "sysneighs");
        allocateBuffer(d_sysbonds,   nSystems * nMaxSysNeighs, "sysbonds");

        // Initialize non-essential buffers to nullptr explicitly
        d_BsplinePLQ = nullptr;
        d_atoms_surf = nullptr;
        d_REQs_surf = nullptr;
        d_dipole_ps = nullptr;
        d_dipoles = nullptr;
        arr_FE_Paul = nullptr; tex_FE_Paul = 0; surf_FE_Paul = 0;
        arr_FE_Lond = nullptr; tex_FE_Lond = 0; surf_FE_Lond = 0;
        arr_FE_Coul = nullptr; tex_FE_Coul = 0; surf_FE_Coul = 0;
        arr_FEAFM = nullptr;   tex_FEAFM = 0;   surf_FEAFM = 0;
        d_afm_ps = nullptr; d_afm_ws = nullptr; d_afm_FEout = nullptr; d_afm_PPpos = nullptr;
        d_granges = nullptr; d_g2a = nullptr; d_a2g = nullptr; d_gforces = nullptr;
        d_gtorqs = nullptr; d_gcenters = nullptr; d_gfws = nullptr; d_gups = nullptr;
        d_gweights = nullptr; d_gfweights = nullptr;


        return 1; // Indicate success (or return a handle if needed)
    }

    // --- Kernel Launch Wrappers ---

    void run_getNonBond(Vec3i nPBC_) {
        if (!d_atoms || !d_aforces || !d_REQs || !d_neighs || !d_neighCell || !d_lvecs) {
             fprintf(stderr, "Error: Buffers not initialized for getNonBond.\n"); return;
        }
        dim3 blockDim(32, 1); // Match OpenCL local size preference
        dim3 gridDim((nAtoms + blockDim.x - 1) / blockDim.x, nSystems);

        v2i4      ( nPBC_, nPBC ); // Convert Vec3i to int4
        nDOFs.x = nAtoms;
        nDOFs.y = nnode;
        nDOFs.z = 0; // Unused?
        nDOFs.w = blockDim.x; // Pass block size info if kernel needs it for shared mem indexing

        size_t shared_mem_size = blockDim.x * (sizeof(float4) + sizeof(float4)); // For LATOMS and LCLJS

        getNonBond<<<gridDim, blockDim, shared_mem_size>>>(
            nDOFs, d_atoms, d_aforces, d_REQs, d_neighs, d_neighCell, d_lvecs, nPBC, GFFparams
        );
        CUDA_CHECK(cudaGetLastError());
    }

     void run_getMMFFf4(bool usePBC = false) { // Assuming usePBC maps to bSubtractVdW conceptually? Clarify.
                                              // Let's assume bSubtractVdW is controlled by the member variable.
         if (!d_atoms || !d_aforces || !d_neighForce || !d_neighs || !d_neighCell ||
             !d_REQs || !d_MMpars || !d_BLs || !d_BKs || !d_Ksp || !d_Kpp ||
             !d_lvecs || !d_ilvecs || !d_pbcshifts) {
             fprintf(stderr, "Error: Buffers not initialized for getMMFFf4.\n"); return;
         }

        dim3 blockDim(32, 1); // Preferred local size
        // Kernel iterates over nodes
        dim3 gridDim((nnode + blockDim.x - 1) / blockDim.x, nSystems);

        nDOFs.x = nAtoms;
        nDOFs.y = nnode;
        nDOFs.z = 0; // Unused?
        nDOFs.w = usePBC; // Pass PBC flag if needed by kernel (original OpenCL had it in nDOFs.w)

        getMMFFf4<<<gridDim, blockDim>>>(
            nDOFs, d_atoms, d_aforces, d_neighForce,
            d_neighs, d_neighCell, d_REQs, d_MMpars, d_BLs, d_BKs, d_Ksp, d_Kpp,
            d_lvecs, d_ilvecs, d_pbcshifts, npbc, bSubtractVdW
        );
        CUDA_CHECK(cudaGetLastError());
    }

    int run_cleanForceMMFFf4() {
        if (!d_aforces || !d_neighForce) {
            fprintf(stderr, "Error: Buffers not initialized for cleanForceMMFFf4.\n"); return;
        }
        dim3 blockDim(32, 1);
        // Kernel iterates over vectors (atoms + pi) for aforce
        // and over nodes for fneigh
        dim3 gridDim((nvecs + blockDim.x - 1) / blockDim.x, nSystems);

        nDOFs.x = nAtoms;
        nDOFs.y = nnode;

        cleanForceMMFFf4<<<gridDim, blockDim>>>(
            nDOFs, d_aforces, d_neighForce
        );
        CUDA_CHECK(cudaGetLastError());
        return 0;
    }

    int run_updateAtomsMMFFf4() {
         if (!d_atoms || !d_avel || !d_aforces || !d_cvf || !d_neighForce ||
             !d_bkNeighs || !d_constr || !d_constrK || !d_MDpars || !d_TDrive ||
             !d_bboxes /*|| !d_sysneighs || !d_sysbonds*/) { // Intersystem optional
             fprintf(stderr, "Error: Buffers not initialized for updateAtomsMMFFf4.\n"); return;
         }
        dim3 blockDim(32, 1);
        // Kernel iterates over vectors (atoms + pi)
        dim3 gridDim((nvecs + blockDim.x - 1) / blockDim.x, nSystems);

        nDOFs.x = nAtoms;
        nDOFs.y = nnode;
        nDOFs.z = nSystems; // Pass total systems if needed? Kernel uses blockIdx.y
        nDOFs.w = (d_sysneighs && d_sysbonds) ? nMaxSysNeighs : 0; // Enable inter-system if buffers exist

        updateAtomsMMFFf4<<<gridDim, blockDim>>>(
            nDOFs, d_atoms, d_avel, d_aforces, d_cvf, d_neighForce,
            d_bkNeighs, d_constr, d_constrK, d_MDpars, d_TDrive,
            d_bboxes, d_sysneighs, d_sysbonds
        );
        CUDA_CHECK(cudaGetLastError());
        return 0;
    }

    // Synchronize device after operations
    int sync() {
        CUDA_CHECK(cudaDeviceSynchronize());
        return 0;
    }

    // Print on GPU (requires device sync)
    int printOnGPU(int isys, int4 mask = int4{1, 1, 1, 1}) {
        printf("CU_MM::printOnGPU(%i)\n", isys);
         if (!d_atoms || !d_avel || !d_aforces || !d_neighForce || !d_bkNeighs || !d_constr) {
             fprintf(stderr, "Error: Buffers not initialized for printOnGPU.\n"); return;
         }
        dim3 blockDim(1, 1);
        dim3 gridDim(1, 1); // Launch only one thread to control printing

        nDOFs.x = nAtoms;
        nDOFs.y = nnode;
        nDOFs.z = isys; // System to print
        nDOFs.w = nSystems; // Pass total systems if needed by kernel indexing logic

        printOnGPU<<<gridDim, blockDim>>>(
            nDOFs, mask,
            d_atoms, d_avel, d_aforces, d_neighForce, d_bkNeighs, d_constr
        );
        CUDA_CHECK(cudaGetLastError());
        sync(); // Ensure printf output is flushed
        return 0;
    }

    // --- Other methods like GridFF setup/run, PPAFM setup/run need similar conversion ---
    // --- Requires careful handling of texture/surface objects ---

    // int setGridShape( const GridShape& grid ){
    //     v2i4      ( grid.n      , grid_n            ); // grid_n used in kernels
    //     grid_p0_host.x = (float)grid.pos0.x;          // Host copy
    //     grid_p0_host.y = (float)grid.pos0.y;
    //     grid_p0_host.z = (float)grid.pos0.z;
    //     grid_p0_host.w = 0.f;
    //     Mat3_to_cu( grid.dCell  , cu_dGrid     );     // Host copy
    //     Mat3_to_cu( grid.diCell , cu_diGrid    );     // Host copy
    //     Mat3_to_cu( grid.cell   , cu_grid_lvec );     // Host copy
    //     Mat3_to_cu( grid.iCell  , cu_grid_ilvec );    // Host copy

    //     // Calculate invStep from dCell assuming orthogonal for now
    //     grid_invStep_host.x = 1.0f / (float)grid.dCell.a.x;
    //     grid_invStep_host.y = 1.0f / (float)grid.dCell.b.y;
    //     grid_invStep_host.z = 1.0f / (float)grid.dCell.c.z;
    //     grid_invStep_host.w = 0.f;
    //     return 0;
    // }

    // // Placeholder for GridFF - requires texture/surface setup
    // int run_getNonBond_GridFF( Vec3i nPBC_) {
    //      fprintf(stderr, "run_getNonBond_GridFF not fully implemented (Texture setup needed).\n");
    //      // Needs:
    //      // 1. Check if textures (tex_FE_Paul etc.) are created.
    //      // 2. Update kernel signature to accept cudaTextureObject_t.
    //      // 3. Launch kernel passing texture objects.
    //      return 0;
    // }

    // // Placeholder for PPAFM - requires texture/surface setup
    // int run_PPAFM_makeFF(int isys, const GridShape& grid, Vec3i nPBC_) {
    //      fprintf(stderr, "run_PPAFM_makeFF not fully implemented (Surface setup needed).\n");
    //      // Needs:
    //      // 1. Check if surface (surf_FEAFM) is created.
    //      // 2. Update kernel signature to accept cudaSurfaceObject_t.
    //      // 3. Launch kernel passing surface object.
    //      return 0;
    // }

    // int run_PPAFM_scan(int np, int nz, Mat3d tipRot_, float dTip = 0.1, int nMaxItr = 128) {
    //     fprintf(stderr, "run_PPAFM_scan not fully implemented (Texture setup needed).\n");
    //     // Needs:
    //     // 1. Check if texture (tex_FEAFM) is created.
    //     // 2. Update kernel signature to accept cudaTextureObject_t.
    //     // 3. Upload parameters (tipRot, etc.)
    //     // 4. Launch kernel.
    //     // 5. Download results.
    //     return 0;
    // }

}; // End class CU_MM

#endif // CU_MM_H