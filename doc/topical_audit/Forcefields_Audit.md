# Forcefields Audit

## Overview

This document provides a comprehensive audit of force field implementations across the FireCore codebase, covering intramolecular force fields, non-bonding interactions, and molecule-surface interactions. The audit maps implementations across C++, Python, OpenCL, and JavaScript, identifying test coverage, performance considerations, and key features.

---

# Intramolecular Forcefields

## UFF (Universal Force Field)

### Physics & Purpose
- Universal force field for all elements in periodic table
- General-purpose molecular mechanics with bonded terms: bonds, angles, dihedrals, inversions
- Designed for broad applicability across chemistry

### Implementation Files
- **C++ Header**: `cpp/common/molecular/UFF.h` - Main UFF class with data structures for bonds, angles, dihedrals, inversions; force assembly scheme; neighbor lists; PBC; energy evaluation
- **C++ OpenCL**: `cpp/common_resources/cl/relax_multi.cl` - Multi-system GPU kernel with UFF evaluation functions (evalBond, evalAngCos, evalAngleCosHalf, evalPiAling)
- **Python**: `pyBall/OCL/UFF.py`, `pyBall/OCL/UFFbuilder.py` - PyOpenCL wrappers and builders
- **Python Multi**: `pyBall/MMFF_multi.py` (contains UFF multi-system interface)

### Performance Considerations
- Inherits from NBFF (non-bonded force field) base class
- Force assembly scheme to avoid atomic writes - accumulates forces then assembles
- Multi-system GPU support via 2D NDRange (global.y = nSystems) with per-system buffer offsets
- Neighbor lists for efficient pair evaluation
- PBC support with periodic boundary conditions

### Test Coverage
- **Test Directory**: `tests/tUFF/`
- **Test Scripts**: 
  - `test_UFF_multi.py` - Multi-system CPU vs GPU parity testing
  - `test_UFF_ocl.py` - OpenCL UFF testing
  - `test_UFF_cppocl_vs_pyocl_parity.py` - C++ vs PyOpenCL parity
  - `run_parity_uff.sh` - Shell script for parity tests
- **Data Files**: `tests/tUFF/data_UFF/` - AtomTypes.dat, BondTypes.dat, AngleTypes.dat, DihedralTypes.dat, ElementTypes.dat, params.txt, xyz files

### Key Features
- Bond stretching (harmonic)
- Angle bending (cos-based and cos-half formulations)
- Dihedral torsion
- Inversion (umbrella) terms
- Non-bonded interactions can be subtracted from bonded terms
- Supports both single-system and multi-system evaluation

---

## MMFFsp3_loc (Molecular Mechanics Force Field sp3 Localized)

### Physics & Purpose
- Molecular mechanics force field optimized for sp3 hybridized carbon systems
- Localized on "node" atoms for parallel evaluation
- Handles bonds and angles directly; dihedrals and improper dihedrals simulated by pi-orbital alignment terms
- Designed for efficient GPU parallelization

### Implementation Files
- **C++ Header**: `cpp/common/molecular/MMFFsp3_loc.h` - Main class with localized data structures; pi-orbital orientation (k_pp for pi-pi, k_sp for pi-sigma); recoil force assembly; collision damping
- **C++ OpenCL**: `cpp/common_resources/cl/relax_multi.cl` - Multi-system GPU kernel with MMFF evaluation
- **Python**: `pyBall/MMFF.py` - CPython ctypes interface to C++ MMFF library
- **Python OpenCL**: `pyBall/OCL/MMFF.py` - PyOpenCL implementation

### Performance Considerations
- Inherits from NBFF base class
- Localized data layout for parallel evaluation on node atoms
- Recoil force assembly scheme to avoid atomic writes
- Collision damping for stability
- Multi-system GPU support

### Test Coverage
- **Test Directory**: `tests/tMMFF/`
- **Test Scripts**:
  - `test_diamond_phonon_bands.py` - Phonon band structure calculation for diamond
  - `test_MMFF_ocl_parity.py` - CPU vs GPU parity
  - `test_MMFFsp3_pyOCL.py` - PyOpenCL MMFF testing
  - `test_MMFF_multi_parity.py` - Multi-system parity
  - `run_parity_mmff.sh` - Shell script for parity tests
- **Specialized Tests**: Diamond phonon bands with various term toggles (--bondsOnly, --no-angles, --no-pisigma, --no-pipii, --uff)

### Key Features
- Direct bond and angle evaluation
- Pi-orbital alignment terms (k_pp, k_sp) to simulate dihedrals and impropers
- Localized operations on node atoms for GPU efficiency
- Collision damping for numerical stability
- Supports both standalone and multi-system evaluation

---

## ProjectiveDynamics

### Physics & Purpose
- Fast and robust solver for dynamics of deformable objects (mass-points connected by stiff springs)
- Position-based solver with implicit integration to avoid numerical instability from large timesteps
- Alternative to explicit force-based integration for stiff systems
- Based on constraint projection methods

### Implementation Files
- **C++ Header**: `cpp/common/math/ProjectiveDynamics_d.h` - Main class with system matrix construction; linear solvers (CG, Cholesky, Jacobi, Gauss-Seidel); iterative momentum methods
- **OpenCL Kernel**: `pyBall/pyTruss/truss.cl` - Jacobi and Gauss-Seidel iteration kernels; sparse matrix operations; vertex block descent (VBD) framework
- **Python**: `doc/py/ProjectiveDynamics/projective_dynamics.py` - Reference Python implementation with neighbor list building, PD matrix construction, RHS building
- **Python Solver**: `pyBall/pyTruss/truss_solver_ocl.py` - OpenCL-based truss solver

### Performance Considerations
- Implicit integration allows larger timesteps than explicit methods
- Multiple linear solver options: CG, Cholesky, Jacobi, Gauss-Seidel, momentum variants
- Sparse matrix support for large systems
- GPU acceleration via OpenCL kernels
- Local memory optimization in OpenCL kernels

### Test Coverage
- **Documentation**: `doc/py/ProjectiveDynamics/` - Example scripts (example_pd.py, projective_dynamics.py, truss.py)
- **Web Implementation**: `web/molgui_web/js/ProjectiveDynamics.js` - JavaScript version for web

### Key Features
- System matrix A = K + D + I (stiffness + damping + inertia)
- RHS construction from predicted positions and spring forces
- Multiple solver methods for different use cases
- External linear solver binding support
- Invariant tracking (mass, center of gravity, angular momentum, torque)

---

## Rigid-atom based FF (XPBD_2D, XPDB_AVBD)

### Physics & Purpose
- eXtended Position-Based Dynamics (XPBD) for rigid-atom systems
- Position-based constraint solver with angular velocity integration
- 2D and 3D variants for different dimensionalities
- Designed for stable simulation of constrained systems

### Implementation Files
- **2D Implementation**: 
  - `pyBall/XPBD_2D/XPBD_2D.py` - 2D XPBD simulator with complex number rotation
  - `pyBall/XPBD_2D/XPBD_2D.cl` - OpenCL kernel for 2D XPBD
- **3D Implementation (AVBD)**:
  - `pyBall/XPDB_AVBD/XPDB.py` - 3D XPBD with Angular-Velocity-Based Dynamics
  - `pyBall/XPDB_AVBD/XPDB.cl` - OpenCL kernel for 3D XPBD
  - `pyBall/XPDB_AVBD/RRsp3.py` - Rigid-atom sp3 solver
  - `pyBall/XPDB_AVBD/RRsp3.cl` - OpenCL kernel for rigid-atom sp3
- **Documentation**: 
  - `pyBall/XPBD_2D/XPBD_2D.md`, `XPBD_2D_progress.md`
  - `pyBall/XPDB_AVBD/XPDB_AVBD.md`, `RRsp3_XPBD_discussion.md`, `Analytic_Procrustes_Problem.md`

### Performance Considerations
- Position-based constraints avoid force singularities
- Angular velocity integration for rotational dynamics
- Cluster collision detection with bounding boxes
- Local memory optimization in OpenCL kernels
- Heavy-ball momentum acceleration for convergence

### Test Coverage
- **Documentation Files**: Extensive discussion documents in both directories covering implementation details and progress

### Key Features
- 2D: Complex number rotation representation
- 3D: Quaternion rotation with angular velocity
- Port-based constraints for node topology
- Collision detection with clustering
- Bond residual diagnostics
- Velocity and angular velocity computation from position updates

---

## Rigid Body FF

### Physics & Purpose
- Rigid body dynamics for molecules treated as rigid entities
- Manages poses (position, rotation quaternion, angular velocity)
- Projects atomic coordinates from rigid body transformations
- Computes torques and updates quaternions

### Implementation Files
- **C++ Header**: `cpp/common/molecular/RigidBodyFF.h` - Rigid body FF class managing poses, rotations, atomic coordinate projection
- **C++ OpenCL**: `cpp/common_resources/cl/Rigid.cl` - Rigid body dynamics kernel with quaternion operations, GridFF integration
- **Python**: `pyBall/OCL/RigidBodyDynamics.py` - PyOpenCL wrapper with REQ to PLQ conversion, mass property computation, GridFF initialization
- **Assembly**: `pyBall/OCL/Assembly.py` - Assembly evaluation with packing transforms, super-fibonacci rotations
- **Assembly Kernel**: `pyBall/OCL/cl/Assembly.cl` - OpenCL kernel for rigid body assembly and collision evaluation

### Performance Considerations
- Each rigid body simulated within single workgroup
- Quaternion operations with Taylor series expansion for small angles
- GridFF integration for surface interactions
- REQ to PLQ coefficient conversion for mixed interactions
- Mass property computation (total mass, inertia tensor)
- Symmetric recoil forces with cached lever arms

### Test Coverage
- **Documentation**: `doc/Topics/RigidBodyAssembly/RigidBodyAssemblyDiscussion.md` - Comprehensive discussion of rigid body assembly
- **Assembly Tests**: `tests/tMMFF/test_assembly.py` - Assembly testing

### Key Features
- Pose management (position, quaternion, angular velocity)
- Atomic coordinate projection from rigid body transforms
- Torque evaluation and quaternion updates
- GridFF integration for molecule-surface interactions
- REQ to PLQ conversion (sqrt(E) convention for proper mixing)
- Anchor constraints for fixed atoms
- Damping control and perturbation helpers

---

## Integration Class: MolWorld_sp3

### Physics & Purpose
- Central orchestrator class integrating multiple force fields
- Manages simulation state, geometry, lattice, constraints
- Provides unified interface for different FF components

### Implementation Files
- **C++ Header**: `cpp/common/molecular/MolWorld_sp3.h` - Integrates MMFFsp3, MMFFsp3_loc, UFF, ProjectiveDynamics_d, RigidBodyFF, NBFF, GridFF; molecule builder; optimization routines; PBC; constraints; surface interactions

### Key Features
- Multi-forcefield integration
- Periodic boundary conditions
- Constraint handling
- Surface interaction support
- Solver interface for optimization

---

# Non-Bonding Forcefields

## NBFF (Non-Bonded Force Field)

### Physics & Purpose
- Base class for non-covalent interactions between particles
- Implements n-body interactions using Lennard-Jones, Morse, and Coulomb potentials
- Handles periodic boundary conditions (PBC) with shift vectors
- Supports exclusion schemes for bonded neighbors (1-2, 1-3)
- Short-range repulsion with bounding box (AABB) acceleration

### Implementation Files
- **C++ Header**: `cpp/common/molecular/NBFF.h` - Main NBFF class with REQ parameters (R, E, Q, H), neighbor lists, exclusion lists, PBC shifts, PLQ factorized parameters for grid evaluation
- **C++ OpenCL**: `cpp/common_resources/cl/relax_multi.cl` - Multi-system GPU kernel with non-bonded evaluation functions (getLJQH, getMorseQH, getMorsePLQH)
- **Variants**: `cpp/common/molecular/NBFF_SR.h` (short-range), `cpp/common/molecular/NBFF_old.h` (legacy)

### Performance Considerations
- OpenMP parallelization for CPU evaluation
- AABB (axis-aligned bounding boxes) for short-range interaction acceleration
- PLQ factorized parameters (P: Pauli strength, L: London strength, Q: Charge) for faster evaluation
- REQ to PLQ conversion for grid-based evaluation
- Periodic boundary conditions with precomputed shift vectors
- SIMD support (AVX) for vectorized operations
- Exclusion lists for bonded neighbors (EXCL_MAX=16)

### Key Features
- Lennard-Jones potential (12-6)
- Morse potential option
- Coulomb electrostatics with damping (Rdamp)
- Hydrogen bond correction (pseudo-charges H)
- Short-range repulsion (ampSR, drSR)
- Periodic boundary conditions
- AABB collision detection
- REQ to PLQ conversion for grid evaluation

---

## FMM (Fast Multipole Method)

### Physics & Purpose
- Fast multipole method for long-range electrostatic interactions
- Tile-based approach optimized for GPU (single layer, not hierarchical tree)
- Multipole expansion (monopole, dipole, quadrupole) for cluster-cluster interactions
- Smooth energy blending between exact and approximate regimes
- Designed for molecular dynamics with smooth force transitions

### Implementation Files
- **OpenCL Kernel**: `cpp/common_resources/cl/FMM.cl` - GPU kernel with multipole force calculations (MM, MD, DM, DD, MQ, QM, DQ interactions); atomic float operations; packed moment storage
- **Math Utilities**: `cpp/common/math/Multipoles.h` - Multipole expansion math; center of mass calculation; moment projection; energy and force evaluation
- **Documentation**: `doc/FMM/FMM.md` - Detailed mathematical framework for energy blending, switching functions, force distribution

### Performance Considerations
- Tile-based approach fits GPU workgroup structure
- Single-layer hierarchy for cache locality
- Atomic float operations for force accumulation
- Packed moment storage (float16 for monopole+dipole+quadrupole)
- Smooth switching function (smootherstep: 6x^5 - 15x^4 + 10x^3)
- Energy blending avoids non-conservative forces

### Key Features
- Monopole-monopole (MM) interactions (1/R)
- Monopole-dipole (MD) and dipole-monopole (DM) (1/R^2)
- Dipole-dipole (DD) interactions (1/R^3)
- Monopole-quadrupole (MQ) and quadrupole-monopole (QM) (1/R^3)
- Dipole-quadrupole (DQ) interactions (1/R^4)
- Smooth energy blending between exact and approximate
- Force distribution to atoms by mass and charge
- Switching function with R_min and R_max radii

---

## PME (Particle Mesh Ewald)

### Physics & Purpose
- Particle Mesh Ewald for long-range electrostatics in periodic systems
- FFT-based approach for efficient long-range Coulomb summation
- Used in Hubbard model and electronic structure calculations
- Supports multipole expansion with mirror image corrections

### Implementation Files
- **OpenCL Kernel**: `pyBall/OCL/cl/PME.cl` - PME kernel with multipole evaluation; tip interaction calculation; Pauli master equation solver
- **Python**: `pyBall/OCL/HubbardSolver.py` - Hubbard model solver using PME
- **Tests**: `pyBall/OCL/test_pme_parity_*.py` - Parity tests for PME implementation

### Performance Considerations
- Single precision (float) for speed
- Local memory (LDS) for matrix operations (16x16 states)
- Parallel Gauss-Jordan elimination
- Multipole expansion with rotation matrices
- Mirror image corrections for surface interactions

### Key Features
- Multipole expansion (monopole, dipole, quadrupole)
- Tip interaction calculation with electrostatics
- Pauli master equation solver for many-body states
- Fermi function for occupation probabilities
- Mirror image corrections
- Rotation matrices for site-specific frames

---

# Molecule-Surface Interactions

## GridFF (Grid-based Force Field)

### Physics & Purpose
- Grid-based representation of molecule-surface interactions
- Precomputed 3D grids for Pauli repulsion, London dispersion, and Coulomb electrostatics
- Efficient evaluation via B-spline interpolation (cubic B-splines)
- Supports periodic boundary conditions in x-y directions
- Used for rigid body dynamics on surfaces

### Implementation Files
- **C++ Header**: `cpp/common/molecular/GridFF.h` - Main GridFF class with grid shape, force field arrays (FFPaul, FFLond, FFelec), B-spline fitting, interpolation methods (linear, Hermite, B-spline), dipole approximation, Ewald grid integration
- **C++ OpenCL**: `cpp/common_resources/cl/GridFF.cl` - GPU kernel for 3D sampling with PBC, B-spline basis functions, tricubic interpolation
- **C++ Library**: `cpp/libs_OCL/OCL_GridFF.cpp` - OpenCL wrapper for GridFF
- **Python**: `pyBall/OCL/GridFF.py` - PyOpenCL implementation with grid sampling, fitting routines
- **Python Variants**: `pyBall/OCL/GridFF_new.py`, `pyBall/OCL/GridFFRelaxedScan.py`

### Performance Considerations
- B-spline interpolation (cubic) for smooth force evaluation
- Grid-based evaluation O(1) per atom vs O(N) for direct evaluation
- GPU acceleration via OpenCL for sampling
- Periodic boundary conditions in x-y with clamping in z
- PLQ factorized parameters for efficient grid evaluation
- Dipole approximation for far-field interactions
- Multiple interpolation modes: Linear, Hermite, B-spline (float/double)

### Test Coverage
- **Test Directory**: `tests/tMMFF/`
- **Test Scripts**:
  - `run_test_GridFF.py` - Basic GridFF testing
  - `run_test_GridFF_CaF2.py` - CaF2 surface testing
  - `run_test_GridFF_gauss_smear.py` - Gaussian smearing tests
  - `run_test_GridFF_ocl.py` - OpenCL GridFF testing
  - `run_test_GridFF_ocl_new.py` - New OpenCL implementation
  - `test_GridFF_methods.py` - Method testing
- **Documentation**: `tests/tMMFF/GridFF_CaF2_doc_tutorial.md`

### Key Features
- Separate grids for Pauli repulsion, London dispersion, Coulomb electrostatics
- B-spline fitting from reference data
- Tricubic interpolation with PBC
- Dipole approximation for charge distribution
- REQ to PLQ conversion for grid evaluation
- Ewald grid integration for long-range electrostatics
- Auto PBC calculation based on cell dimensions
- Symmetrization options

---

## FoldedAtomicFunctions (FAF)

### Physics & Purpose
- Plane-wave basis expansion for 2D periodic substrate potentials
- Efficient representation of molecule-surface interactions
- Combines Coulomb and Morse potentials with periodic replication
- Fits raw potentials to cos(kx)*exp(-a*z) basis functions
- Designed for on-surface assembly simulations

### Implementation Files
- **Python**: `doc/py/FoldedAtomicFunctions/potentials.py` - Morse potential generation, 2D potential cutting with FAF
- **Python**: `doc/py/FoldedAtomicFunctions/faf_func.py` - Functional re-implementation with minimal classes, basis fitting, error analysis
- **Documentation**: 
  - `doc/py/FoldedAtomicFunctions/tutorial_folded_basis_pareto.md` - Tutorial on folded basis
  - `doc/py/FoldedAtomicFunctions/optimize_z_basis.md` - Z-basis optimization
  - `doc/Topics/OnSurfaceAssembly/FoldedSubstratePotential_OpenCL.md` - OpenCL implementation discussion

### Performance Considerations
- Plane-wave basis reduces evaluation cost from O(N) to O(M) where M << N
- Periodic replication handled analytically via basis functions
- Least-squares fitting for coefficient determination
- Singular value analysis for basis selection
- Pareto optimization for basis size vs accuracy tradeoff

### Key Features
- Morse potential generation with customizable parameters
- 2D periodic potential evaluation with image summation
- cos(kx)*exp(-a*z) basis functions
- Least-squares fitting to reference potentials
- Error analysis (max, avg) in relevant regions
- Basis parameter scanning (a0, nbx, nbz)
- Charge-dependent potential fitting

---

# Notes on Special Forcefields (Footnotes)
- **RARFF/EFF**: Specialized forcefields not analyzed in detail in this audit - listed as footnotes only per user request

---

## See Also

- [Topical Audit Index](topical_audit.md) — priority ranking, dependency graph, missing topics
- [Forcefields Overview](forcefields_overview.md) — high-level taxonomy (replaces this legacy audit)
- [Intramolecular Forcefields](intramolecular_forcefields.md) — detailed per-FF analysis
- [Non-Bonding Forcefields](nonbonding_forcefields.md) — NBFF, exclusion schemes, FMM, PME
- [Surface Interactions](surface_interactions.md) — GridFF, FoldedAtomicFunctions, Ewald2D
- [Web Force Fields](forcefields_web_implementation.md) — WebGL/WebGPU shader implementations
- [Molecular Topology](molecular_topology.md) — topology and graph representations underlying FF evaluation
- [Molecular Topology Editors](molecular_topology_editors.md) — GUIs for molecular editing and FF parameter assignment
