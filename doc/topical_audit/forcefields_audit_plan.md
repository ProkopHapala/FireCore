# Classical Forcefields Audit Plan

## Overview
Comprehensive audit of all classical forcefield implementations across FireCore repository, organized by purpose (intramolecular, non-bonding, surface interactions) and implementation method (CPU C++, OpenCL, PyOpenCL, WebGPU/WebGL).

## Document Structure

### Final Documents (in `/doc/topical_audit/`)
- `forcefields_overview.md` - High-level taxonomy and cross-reference map
- `intramolecular_forcefields.md` - Detailed intramolecular FF audit (UFF/MMFF, ProjectiveDynamics, Rigid-atom, Rigid body)
- `nonbonding_forcefields.md` - Detailed non-bonding FF audit (NBFF, exclusion schemes, FMM)
- `surface_interactions.md` - Detailed surface interaction audit (GridFF, FoldedAtomicFunctions)
- `forcefields_web_implementation.md` - Web-based implementations (WebGL/WebGPU shaders)

### Scratchpad Files (temporary, for raw data collection)
- `scratch_intramolecular_raw.md` - Raw file listings and function names for intramolecular
- `scratch_nonbonding_raw.md` - Raw file listings and function names for non-bonding
- `scratch_surface_raw.md` - Raw file listings and function names for surface
- `scratch_web_raw.md` - Raw file listings and shader names for web

### Integration
- Update `topical_audit.md` hierarchy to reference new forcefield documents
- Update `file_descriptions.md` with new document entries

## Phased Approach

### Phase 1: Planning & Structure (CURRENT)
- [x] Read existing topical_audit files
- [x] Create audit plan document
- [ ] Propose document structure
- [ ] Create scratchpad templates
- [ ] Get user approval on approach

### Phase 2: Intramolecular Forcefields Audit
**Scope:** UFF, MMFFsp3, ProjectiveDynamics, Rigid-atom (ports), Rigid body

**Information Gathering:**
- Read C++ headers: `UFF.h`, `MMFFsp3_loc.h`, `MolWorld_sp3.h`, `RigidBodyFF.h`
- Read OpenCL kernels: `relax.cl`, `relax_multi.cl`, `Assembly.cl`, `Rigid.cl`
- Read Python implementations: `MMFF.py`, `Assembly.py`, `RigidBodyDynamics.py`
- Read test scripts: `tests/tUFF/*`, `tests/tMMFF/*`
- Identify key functions/kernels for each implementation
- Map relationships between CPU/GPU/Python versions

**Output:** `scratch_intramolecular_raw.md` + draft `intramolecular_forcefields.md`

### Phase 3: Non-Bonding Forcefields Audit
**Scope:** NBFF, exclusion schemes, FMM

**Information Gathering:**
- Read C++ headers: `NBFF.h`, `NBFF_SR.h`
- Read OpenCL kernels: `getNonBond`, `getNonBond_ex2` in `relax*.cl`
- Read FMM: `FMM.cl`, `doc/FMM/FMM.py`
- Document exclusion list implementation
- Map AABB/collision detection schemes

**Output:** `scratch_nonbonding_raw.md` + draft `nonbonding_forcefields.md`

### Phase 4: Surface Interactions Audit
**Scope:** GridFF, FoldedAtomicFunctions, SurfaceEwald

**Information Gathering:**
- Read C++ headers: `GridFF.h`
- Read OpenCL kernels: `GridFF.cl`, `Surface.cl`
- Read Python: `SurfaceEwald.py`
- Read existing docs: `doc/py/FoldedAtomicFunctions/FoldedAtomicFunction.md`
- Identify interpolation methods (B-spline, tricubic)
- Document channel structure (Pauli, London, Coulomb, H-bond)

**Output:** `scratch_surface_raw.md` + draft `surface_interactions.md`

### Phase 5: Web Implementation Audit
**Scope:** WebGL/WebGPU shader implementations

**Information Gathering:**
- Scan `web/molgui_web/js/` for forcefield implementations
- Scan `web/molgui_webgpu/` for compute shaders
- Scan `web/common_resources/shaders/` for GPU kernels
- Map to CPU/GPU reference implementations
- Identify performance-critical paths

**Output:** `scratch_web_raw.md` + draft `forcefields_web_implementation.md`

### Phase 6: Integration & Finalization
- Consolidate scratchpads into final documents
- Update `topical_audit.md` hierarchy
- Update `file_descriptions.md`
- Cross-reference between documents
- Add CODEMAP links if available
- Review for completeness

## Information Gathering Strategy

For each forcefield category:
1. **File Inventory:** List all relevant files by language/framework
2. **Function/Kernel Mapping:** Identify key functions and kernel names
3. **Status Assessment:** Mark as active, experimental, deprecated
4. **Relationship Mapping:** Document how implementations relate (e.g., Python wrapper calling C++)
5. **Test Coverage:** List test scripts and their purpose
6. **Cross-References:** Link to existing documentation in `/doc/`

## Template for Scratchpad Files

```markdown
# [Category] Forcefields - Raw Data Collection

## File Inventory

### C++ Headers
- `path/to/header.h` - brief description

### C++ Implementation
- `path/to/impl.cpp` - brief description

### OpenCL Kernels
- `path/to/kernel.cl` - kernel_name() - brief description

### Python
- `path/to/module.py` - class/function - brief description

### Web Shaders
- `path/to/shader.wgsl` or `.glsl` - brief description

## Key Functions/Kernels

### [Implementation Name]
- `function_name()` - purpose
- `kernel_name()` - purpose, parameters

## Test Scripts
- `tests/path/to/test.py` - what it tests

## Status Notes
- Implementation status
- Known issues
- Parity status (CPU/GPU/Python)
```

## Questions for User

1. **Document granularity:** Should each forcefield type (UFF, MMFF, ProjectiveDynamics, etc.) have its own subsection in the detailed documents, or separate files?

2. **Special forcefields:** Should RARFF/EFF be documented in detail or just as a footnote as suggested?

3. **Kernel-level detail:** How deep should we go into kernel implementation details? Function signatures? Parameter descriptions?

4. **Test scripts:** Should we inventory all test scripts or just the main parity/validation ones?

5. **Existing docs:** Should we consolidate existing `doc/Topics/ForceFields/*.md` files into the new structure or keep them separate?
