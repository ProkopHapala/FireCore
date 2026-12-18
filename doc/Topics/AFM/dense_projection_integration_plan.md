# Dense Density Matrix Projection Integration Plan

## Overview

Integrate dense density matrix projection methods into AFM pipeline to support d-orbitals (e.g., bromine in 3ob basis set). The new method uses DFTBcore library directly instead of file parsing, avoiding slow dense→sparse conversion.

## Key Differences: Sparse vs Dense

| Aspect | Sparse Method | Dense Method |
|--------|--------------|--------------|
| **Data Source** | detailed.xml + eigenvec.bin files | DFTBcore.get_dm_dense() |
| **Matrix Format** | Sparse density matrix | Dense (norb_total × norb_total) |
| **Orbital Support** | s, p only (mio-1-1) | s, p, d (3ob-3-1) |
| **Projection Function** | `project_dftb_density()` | `project_density_dense()` |
| **Orbital Mapping** | Kernel coeffs from eigenvectors | Direct via `norb_per_atom`, `orb_offsets` |
| **Basis Loading** | `load_basis_sto()` (max_shells=2) | `load_basis_sto()` (max_shells=3) |
| **Performance** | File I/O overhead + sparse conversion | Direct library access, no conversion |

## Dense Projection API (Grid_dftb.py)

### Primary Methods

1. **`project_density_dense(dm_dense, norb_per_atom, orb_offsets, atoms_dict, grid_spec, nMaxAtom=64)`**
   - Projects dense density matrix onto 3D grid
   - Args:
     - `dm_dense`: (norb_total, norb_total) dense density matrix (C row-major)
     - `norb_per_atom`: (natoms,) number of orbitals per atom
     - `orb_offsets`: (natoms+1,) cumulative orbital offsets
     - `atoms_dict`: dict with 'pos', 'Rcut', 'type'
     - `grid_spec`: dict with 'origin', 'dA', 'dB', 'dC', 'ngrid'
   - Returns: `rho` (nx, ny, nz) float32

2. **`project_orbital_dense(coeffs_dense, norb_per_atom, orb_offsets, atoms_dict, grid_spec, nMaxAtom=64)`**
   - Projects single molecular orbital onto 3D grid
   - Args: `coeffs_dense` (norb_total,) MO coefficient vector
   - Returns: `psi` (nx, ny, nz) float32

3. **`_build_atom_data_dense(atoms_dict, norb_per_atom, orb_offsets)`**
   - Helper to build AtomData with correct i0orb and norb
   - Sets `i0orb = orb_offsets[ia]` (orbital offset in dense matrix)
   - Sets `norb = norb_per_atom[ia]` (number of orbitals for this atom)

### Orbital Ordering Convention

Dense methods use Fortran convention per atom:
```
s, py, pz, px, dxy, dyz, dz2, dxz, dx2-y2
```

## DFTBcore API for Dense Matrix Export

```python
from pyBall.DFTB.DFTBcore import DFTBcore

dftb = DFTBcore()
dftb.init('dftb_in.hsd')
dftb.enable_matrix_collection(dm=True, h=False, s=False)  # Enable dense DM collection
energy = dftb.run_scf()

dm = dftb.get_dm_dense()          # (norb_total, norb_total) dense density matrix
eigvecs = dftb.get_eigvecs_dense()  # (nstates, norb_total) eigenvectors
basis_size = dftb.get_basis_size()

dftb.finalize()
```

**Critical**: DFTBcore uses global Fortran state. Multiple `init()` calls in same process fail. Must use multiprocessing for multiple SCF runs (sample + CO tip).

## Integration Strategy

### 1. Add New Function: `get_density_from_dftb_dense()`

**Location**: `pyBall/OCL/AFM_utils.py`

**Purpose**: Density provider using DFTBcore + dense projection

**Signature**:
```python
def get_density_from_dftb_dense(atomPos, atomTypes, basis, work_dir,
                                grid_spec=None, step=0.1, margin=4.0, z_extra=6.0,
                                verbosity=0, max_shells=3):
    """
    Get density grids using DFTBcore dense matrix projection.
    
    Supports d-orbitals (max_shells=3) for elements like Br, I.
    Uses direct library access (no file parsing).
    
    Args:
        atomPos: (natoms, 3) positions in Angstrom
        atomTypes: (natoms,) atomic numbers
        basis: basis list from parse_basis_hsd_ang (required)
        work_dir: DFTB+ scratch directory
        grid_spec: dict with origin, dA, dB, dC, ngrid (optional)
        step/margin/z_extra: grid parameters
        verbosity: logging level
        max_shells: int (2 for sp, 3 for spd)
    
    Returns:
        dict with 'rho_scf', 'rho_na', 'rho_diff', 'V_ES', 'origin', 'ngrid', 'grid_spec'
    """
```

**Implementation Steps**:

1. Load basis with `parse_wfc_hsd()` and convert to species list
2. Build orbital layout (`norb_per_atom`, `orb_offsets`, `max_l`)
3. Set `max_shells = 3 if max_l >= 2 else 2`
4. Setup projector with `setup_gridprojector_from_dftb(..., max_shells=max_shells)`
5. Run DFTBcore SCF in subprocess (to avoid Fortran state conflicts)
   - Write DFTB+ input file
   - Run DFTBcore in separate process
   - Collect dm_dense from shared memory or file
6. Project SCF density using `project_density_dense(dm_dense, norb_per_atom, orb_offsets, ...)`
7. Build neutral atom density (need to implement dense version)
8. Compute rho_diff = rho_scf - rho_na
9. Compute V_ES via FFT Poisson

### 2. Modify `run_afm_from_xyz()` to Support Both Methods

**Add parameter**:
```python
def run_afm_from_xyz(..., use_dense_projection=False, max_shells=3):
    """
    ...
    Args:
        use_dense_projection: bool, use dense matrix projection (supports d-orbitals)
        max_shells: int (2 for sp, 3 for spd), only used if use_dense_projection=True
    """
```

**Modify density provider selection**:
```python
if use_dense_projection:
    d = get_density_from_dftb_dense(atomPos, atomTypes, basis, work_dir,
                                     grid_spec=grid_spec, step=step, margin=margin,
                                     z_extra=z_extra, verbosity=verbosity,
                                     max_shells=max_shells)
else:
    d = get_density_from_dftb_plus(atomPos, atomTypes, basis, slako_prefix, work_dir,
                                    grid_spec=grid_spec, step=step, margin=margin,
                                    z_extra=z_extra, verbosity=verbosity)
```

### 3. Implement Neutral Atom Density for Dense Method

**Challenge**: Current `project_neutral_density()` uses sparse kernel coeffs.

**Solution**: Build neutral atom density matrix directly:
```python
def build_na_density_matrix_dense(norb_per_atom, orb_offsets, occupations):
    """
    Build neutral atom density matrix in dense format.
    
    For each atom, diagonal blocks are filled with orbital occupations.
    
    Args:
        norb_per_atom: (natoms,) number of orbitals per atom
        orb_offsets: (natoms+1,) cumulative orbital offsets
        occupations: (natoms,) or list of (norb_per_atom[ia]) occupations per atom
    
    Returns:
        dm_na: (norb_total, norb_total) dense matrix
    """
    norb_total = orb_offsets[-1]
    dm_na = np.zeros((norb_total, norb_total), dtype=np.float32)
    
    for ia in range(len(norb_per_atom)):
        i0 = orb_offsets[ia]
        i1 = orb_offsets[ia+1]
        norb = norb_per_atom[ia]
        
        if isinstance(occupations, (list, np.ndarray)):
            occ = occupations[ia]
        else:
            occ = occupations  # scalar for all orbitals
        
        # Fill diagonal block for this atom
        for i in range(norb):
            dm_na[i0+i, i0+i] = occ[i] if isinstance(occ, (list, np.ndarray)) else occ
    
    return dm_na
```

### 4. Update CLI in test_full_pipeline.py

**Add flags**:
```python
parser.add_argument('--use_dense_projection', action='store_true', default=False,
                    help='Use dense matrix projection (supports d-orbitals)')
parser.add_argument('--max_shells', type=int, default=3,
                    help='Max angular momentum shells (2=sp, 3=spd)')
```

**Pass to run_afm_from_xyz**:
```python
results = afm_utils.run_afm_from_xyz(
    xyz_file,
    output_dir,
    basis,
    slako_prefix=slako_prefix,
    work_dir=work_dir,
    step=args.step, margin=args.margin, z_extra=args.z_extra,
    scan_range=args.scan_range, scan_step=args.scan_step,
    height_range=args.height_range, height_step=args.height_step,
    pauli_params=pauli_params,
    vdw_params={'C6_CO': args.vdw_C6},
    relax_params={'K_LAT': args.relax_K},
    plot_steps=args.plot_steps,
    use_dense_projection=args.use_dense_projection,
    max_shells=args.max_shells
)
```

## Implementation Details

### Orbital Layout Building

```python
def build_orbital_layout(basis_data, enames):
    """
    Build norb_per_atom and orb_offsets from basis data.
    
    Args:
        basis_data: dict from parse_wfc_hsd (keys are element names)
        enames: list of element names for each atom
    
    Returns:
        norb_per_atom: (natoms,) number of orbitals per atom
        orb_offsets: (natoms+1,) cumulative orbital offsets
        max_l: maximum angular momentum in system
    """
    norb_per_atom = []
    orb_offsets = [0]
    max_l = 0
    
    for name in enames:
        sp = basis_data[name]
        norb = sum(2 * orb['AngularMomentum'] + 1 for orb in sp['orbitals'])
        for orb in sp['orbitals']:
            max_l = max(max_l, orb['AngularMomentum'])
        norb_per_atom.append(norb)
        orb_offsets.append(orb_offsets[-1] + norb)
    
    return np.array(norb_per_atom, dtype=np.int32), \
           np.array(orb_offsets, dtype=np.int32), \
           max_l
```

### Basis Loading for Dense Projection

```python
from pyBall.DFTB.DFTBplusParser import parse_wfc_hsd, convert_wfc_to_species_list_ang

# Load basis file
basis_path = REPO_ROOT / 'pyBall/DFTB/data' / f'wfc.{basis}.hsd'
basis_data = parse_wfc_hsd(str(basis_path))
basis_ang = convert_wfc_to_species_list_ang(basis_data, resolution_bohr=0.04)

# Determine max_shells from system
norb_per_atom, orb_offsets, max_l = build_orbital_layout(basis_data, enames)
max_shells = 3 if max_l >= 2 else 2

# Setup projector
projector, atoms_dict = setup_gridprojector_from_dftb(dftb_data, basis_ang, max_shells=max_shells)
```

### DFTBcore Subprocess Wrapper

To avoid Fortran state conflicts, wrap DFTBcore in multiprocessing:

```python
def run_dftbcore_scf_subprocess(work_dir, enames, coords_ang, basis_data):
    """
    Run DFTBcore SCF in subprocess to avoid Fortran state conflicts.
    
    Returns:
        dm_dense: (norb_total, norb_total) dense density matrix
        eigvecs: (nstates, norb_total) eigenvectors
        basis_size: int
    """
    import multiprocessing as mp
    from pyBall.DFTB.DFTBcore import DFTBcore
    
    def scf_worker(queue):
        os.chdir(work_dir)
        dftb = DFTBcore()
        dftb.init('dftb_in.hsd')
        dftb.enable_matrix_collection(dm=True, h=False, s=False)
        energy = dftb.run_scf()
        dm = dftb.get_dm_dense()
        eigvecs = dftb.get_eigvecs_dense()
        basis_size = dftb.get_basis_size()
        dftb.finalize()
        queue.put((dm, eigvecs, basis_size))
    
    queue = mp.Queue()
    p = mp.Process(target=scf_worker, args=(queue,))
    p.start()
    p.join()
    
    return queue.get()
```

## Testing Plan

### Test Case: TBTAP_3mols_c3h.xyz with 3ob-3-1 basis

**Molecule**: Contains bromine atoms with d-orbitals (Br has d orbitals in 3ob-3-1)

**Command**:
```bash
cd tests/tAFM/pyocl_fdbm
python3 test_full_pipeline.py TBTAP_3mols_c3h.xyz \
    --basis 3ob-3-1 \
    --use_dense_projection \
    --max_shells 3 \
    --output_dir test_output_dense \
    --step 0.15 --margin 3.0 --z_extra 4.0 \
    --scan_range 2.0 --scan_step 0.2 \
    --height_range 3.0 4.0 --height_step 0.2
```

**Expected Results**:
- SCF completes successfully with d-orbitals
- Density projection works without errors
- AFM images show bromine features
- Compare with sparse method (should fail or be inaccurate for d-orbitals)

### Validation Checks

1. **Electron count**: Integrate projected density, should match valence electrons
2. **Density range**: Reasonable values (0-10 e/Å³)
3. **AFM contrast**: Should show sub-molecular features
4. **Performance**: Dense method should be faster (no file parsing)

## Advantages of Dense Method

1. **Supports d-orbitals**: Essential for Br, I, transition metals
2. **Faster**: No file I/O, no dense→sparse conversion
3. **Simpler**: Direct library access, no parsing code
4. **More accurate**: No approximation from sparse conversion

## Challenges and Solutions

### Challenge 1: Neutral Atom Density

**Problem**: Current `project_neutral_density()` uses sparse kernel coeffs

**Solution**: Build neutral atom density matrix directly (see above)

### Challenge 2: Fortran State Conflicts

**Problem**: DFTBcore cannot be initialized multiple times in same process

**Solution**: Wrap in multiprocessing.Process (already used for CO tip)

### Challenge 3: Orbital Layout

**Problem**: Need to map dense matrix indices to atoms

**Solution**: Build `norb_per_atom` and `orb_offsets` from basis data

### Challenge 4: Basis File Path

**Problem**: Need correct basis file for 3ob-3-1

**Solution**: Use `parse_wfc_hsd('wfc.3ob-3-1.hsd')`

## Files to Modify

1. **`pyBall/OCL/AFM_utils.py`**
   - Add `get_density_from_dftb_dense()` function
   - Add `build_orbital_layout()` helper
   - Add `build_na_density_matrix_dense()` helper
   - Modify `run_afm_from_xyz()` to accept `use_dense_projection` flag

2. **`tests/tAFM/pyocl_fdbm/test_full_pipeline.py`**
   - Add `--use_dense_projection` CLI flag
   - Add `--max_shells` CLI flag
   - Pass flags to `run_afm_from_xyz()`

## Backward Compatibility

- Default: `use_dense_projection=False` (sparse method)
- Existing code unchanged
- New flag enables dense method when needed
- Both methods can coexist

## Timeline

1. **Phase 1**: Implement `get_density_from_dftb_dense()` skeleton
2. **Phase 2**: Add orbital layout building
3. **Phase 3**: Implement neutral atom density for dense
4. **Phase 4**: Add multiprocessing wrapper for DFTBcore
5. **Phase 5**: Modify `run_afm_from_xyz()` with flag
6. **Phase 6**: Update CLI in test script
7. **Phase 7**: Test on TBTAP with 3ob-3-1 basis
