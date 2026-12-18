import numpy as np
import matplotlib.pyplot as plt
from pyscf import gto, scf
from scipy.fftpack import fftn, ifftn, fftfreq
import os
import argparse


'''

Here’s how the Pauli quantities are computed (per grid point), matching the code in [PauliFlowDenmat.py](cci:7://file:///home/prokop/git/FireCore/doc/py/ExtendedElectronModelWernerHoff/PauliFlowDenmat.py:0:0-0:0):

1) Electron density  
- ρ(r) = Σ_{u,v} P_uv χ_u(r) χ_v(r)  
- Implementation: `rho_temp = ao_vals @ dm` then `rho = Σ (rho_temp * ao_vals)` (elementwise) @PauliFlowDenmat.py#25-43

2) Density gradient  
- ∇ρ(r) = 2 Σ_{u,v} P_uv χ_u(r) ∇χ_v(r)  
- Code: loop over xyz: `grad_rho[i] = 2 * Σ (rho_temp * ao_grads[i])` @PauliFlowDenmat.py#45-52

3) Total kinetic stress tensor  
- T_total_ab(r) = 0.5 Σ_{u,v} P_uv (∂_a χ_u)(∂_b χ_v)  
- Code: `dm_grad = tensordot(ao_grads, dm, axes=([2],[1]))`, then `T_total[a,b] = 0.5 * Σ (ao_grads[a] * dm_grad[b])` @PauliFlowDenmat.py#54-66

4) Von Weizsäcker (bosonic) stress  
- T_vw_ab(r) = (1 / (8 ρ)) (∂_a ρ)(∂_b ρ)  
- Code: clamp ρ, then `T_vw[a,b] = 0.125 * (1/ρ) * grad_rho[a] * grad_rho[b]` @PauliFlowDenmat.py#67-76

5) Pauli stress tensor  
- T_Pauli = T_total – T_vw @PauliFlowDenmat.py#79-83

6) Pauli kinetic energy (scalar)  
- τ_Pauli(r) = Tr[T_Pauli] = T_Pauli_xx + T_Pauli_yy + T_Pauli_zz, clamped ≥ 0 @PauliFlowDenmat.py#82-84

7) Pauli flow direction  
- For each grid point, diagonalize the 3×3 T_Pauli(r); take the eigenvector of the largest eigenvalue as the flow direction. Code: `eig_vals, eig_vecs = eigh(T_tensor.transpose(2,0,1))`; flow_vec = eig_vecs[..., -1] @PauliFlowDenmat.py#278-290

Visualization (per plane):
- ρ and τ reshaped to N×N; flow components (Vx,Vy) from the principal eigenvector projected onto the slice; streamlines or quiver plotted over the plane.
- Vector potential A is obtained by solving ∇²A = –curl(τ ẑ) via FFT on the 2D grid @PauliFlowDenmat.py#99-132.

Inputs needed:
- DM P_uv from SCF; AO values χ and AO gradients ∇χ evaluated on the chosen plane grid.

If you want smoother visuals, we can add back an optional Gaussian smoothing step on T and ρ before the eigen-decomposition.

---

OK, I need to know when we go from denmat expressed in LCAO basis to real space, we need somehow the basis functions in real space, resp the gradient of the basis in real space, right? how we do that?

---

Yes. We need AO basis functions and their spatial derivatives on the grid. Here’s how it’s done in the script:

- Build a grid of Cartesian points (the plane slice): `coords` shaped (N_pts, 3).
- Ask PySCF to evaluate the contracted Gaussian AOs on that grid:
  - Values: `ao_vals = mol.eval_gto("GTOval", coords)` → shape (N_pts, nAO)
  - Gradients: `ao_grads = mol.eval_gto("GTOval_ip", coords)` → shape (3, N_pts, nAO), components are ∂/∂x, ∂/∂y, ∂/∂z of each AO at each grid point.
- These AO arrays are then contracted with the density matrix P:
  - Density: ρ(r) = Σ_uv P_uv χ_u(r) χ_v(r)  (code: `rho_temp = ao_vals @ dm`; then elementwise times `ao_vals` and sum)
  - ∇ρ(r): uses `ao_grads` in the same fashion: ∇ρ = 2 Σ_uv P_uv χ_u ∇χ_v (code: `grad_rho[i] = 2 * Σ(rho_temp * ao_grads[i])`)
  - Stress terms: also built from `ao_grads` (products of AO gradients contracted with P).

So the move from LCAO to real space is exactly those `eval_gto` calls: PySCF evaluates the basis and its gradient at arbitrary points; we then form ρ, ∇ρ, and the stress tensor via tensor contractions with P.

'''



# ==========================================================
# PART 1: THE GENERAL SOLVER (No Orbitals, Just Density Matrix)
# ==========================================================

def calculate_hydrodynamics_from_dm(dm, ao_vals, ao_grads):
    """
    Calculates Pauli Stress and Flow purely from Density Matrix.
    
    Parameters:
    -----------
    dm : 2D array (N_basis, N_basis) - Density Matrix P_uv
    ao_vals : 2D array (N_grid, N_basis) - Basis functions on grid
    ao_grads : 3D array (3, N_grid, N_basis) - Gradient of basis functions (dx, dy, dz)
    
    Returns:
    --------
    rho : 1D array - Electron Density
    tau_pauli : 1D array - Pauli Kinetic Energy Scalar
    flow_vectors : 2D array (3, N_grid) - Principal Axis of Pauli Flow
    stress_tensor : 3D array (3, 3, N_grid) - Full Pauli Stress Tensor
    """
    print("   [Hydro] Computing properties from Density Matrix...")

    ao_grads = np.asarray(ao_grads)
    if ao_grads.ndim != 3:
        raise ValueError(f"ao_grads must be 3D, got shape {ao_grads.shape}")
    if ao_grads.shape[0] != 3 and ao_grads.shape[-1] == 3:
        ao_grads = ao_grads.transpose(2, 0, 1)  # (N_pts, N_basis, 3) -> (3, N_pts, N_basis)
    if ao_grads.shape[0] != 3:
        raise ValueError(f"ao_grads must have 3 components (dx,dy,dz) on axis 0, got shape {ao_grads.shape}")
    
    # 1. Calculate Density (Rho)
    # rho(r) = Sum_uv P_uv * chi_u(r) * chi_v(r)
    # Opt: First contract P with chi_v -> temp[r, u]
    rho_temp = np.dot(ao_vals, dm) # (Grid, Basis)
    rho = np.sum(rho_temp * ao_vals, axis=1) # Element-wise multiply & sum
    
    # 2. Calculate Gradient of Density (Grad Rho)
    # Grad Rho = 2 * Sum_uv P_uv * chi_u * Grad(chi_v)
    grad_rho = np.zeros((3, len(rho)))
    for i in range(3):
        # We can reuse rho_temp (which is Sum P * chi)
        # Grad = 2 * rho_temp * grad_chi
        grad_rho[i] = 2.0 * np.sum(rho_temp * ao_grads[i], axis=1)
        
    # 3. Calculate Total Kinetic Stress Tensor (T_total)
    # T_ab = 0.5 * Sum_uv P_uv * (Grad_a chi_u) * (Grad_b chi_v)
    
    # Pre-contract DM with Gradients for speed
    # dm_grad[a, r, u] = Sum_v P_uv * Grad_a(chi_v)
    dm_grad = np.tensordot(ao_grads, dm, axes=([2],[1])) # Shape: (3, Grid, Basis)
    
    # Contract with remaining gradient
    # T_ab[r] = 0.5 * Sum_u Grad_a(chi_u)[r] * dm_grad[b, r, u]
    T_total = np.zeros((3, 3, len(rho)))
    for a in range(3):
        for b in range(3):
            T_total[a,b] = 0.5 * np.sum(ao_grads[a] * dm_grad[b], axis=1)
            
    # 4. Calculate Von Weizsacker (Bosonic) Stress
    # T_vw_ab = (1/8*rho) * (Grad_a Rho) * (Grad_b Rho)
    safe_rho = np.maximum(rho, 1e-12)
    inv_rho = 1.0 / safe_rho
    T_vw = np.zeros((3, 3, len(rho)))
    
    factor = 0.125 * inv_rho
    for a in range(3):
        for b in range(3):
            T_vw[a,b] = factor * grad_rho[a] * grad_rho[b]
            
    # 5. Calculate Pauli Stress Tensor (The Hidden Flow)
    T_pauli = T_total - T_vw
    
    # 6. Extract Scalar Energy and Principal Flow Vector
    # Pauli Energy = Trace(T_pauli)
    tau_pauli_scalar = T_pauli[0,0] + T_pauli[1,1] + T_pauli[2,2]
    tau_pauli_scalar = np.maximum(tau_pauli_scalar, 0) # Clamp noise
    
    # Extract Principal Eigenvector (Direction of max flow)
    # This is done point-by-point. 
    # For visualization speed, we can approximate or do it fully.
    # Let's do a fast vectorized approximation for the 2D slice later, 
    # but here is the logic:
    # flow_vec[r] = EigenVector_of_Max_EigenValue(T_pauli[r])
    
    return rho, tau_pauli_scalar, T_pauli

# ==========================================================
# PART 2: VECTOR POTENTIAL SOLVER (FFT Poisson)
# ==========================================================

def solve_vector_potential(tau_pauli_grid, L_box):
    """
    Solves for Vector Potential A assuming the 'Current' is 
    driven by the curl of the Pauli Energy (Topological Flow).
    
    Equation: Del^2 A = - Curl(Tau_P * z_hat)  (Effective 2D Current)
    """
    print("   [Field] Solving Poisson Equation for Vector Potential...")
    
    N = tau_pauli_grid.shape[0]
    
    # 1. Define Source Current J (Topological)
    # J = Curl(Tau * z) -> Jx = dTau/dy, Jy = -dTau/dx
    gy, gx = np.gradient(tau_pauli_grid)
    Jx = gy  
    Jy = -gx
    Jz = np.zeros_like(gx)
    
    # 2. FFT Setup
    k = (2 * np.pi / L_box) * fftfreq(N, d=1/N)
    KX, KY = np.meshgrid(k, k, indexing='xy')
    K2 = KX**2 + KY**2 + 1e-12 # Avoid singularity
    
    # 3. Solve Poisson: A_k = J_k / K^2
    def solve_component(real_field):
        fk = fftn(real_field)
        ak = fk / K2
        ak[0,0] = 0 # Remove DC offset
        return np.real(ifftn(ak))
    
    Ax = solve_component(Jx)
    Ay = solve_component(Jy)
    
    return Ax, Ay


def _select_orbitals(spec, mo_occ):
    if spec is None or spec.strip() == "":
        return []
    tokens = [s.strip() for s in spec.split(',') if s.strip()]
    nmo = len(mo_occ)
    homo = max([i for i, o in enumerate(mo_occ) if o > 0.0], default=None)
    lum = homo + 1 if homo is not None and homo + 1 < nmo else None
    out = []
    for t in tokens:
        if t.upper() == 'HOMO':
            if homo is None:
                raise ValueError("Cannot resolve HOMO: no occupied orbitals")
            out.append(homo)
            continue
        if t.upper() == 'LUMO':
            if lum is None:
                raise ValueError("Cannot resolve LUMO: no virtual after HOMO")
            out.append(lum)
            continue
        idx = int(t)
        if idx < 0 or idx >= nmo:
            raise ValueError(f"Orbital index {idx} out of range [0,{nmo-1}]")
        out.append(idx)
    # unique preserve order
    seen = set()
    uniq = []
    for i in out:
        if i not in seen:
            uniq.append(i)
            seen.add(i)
    return uniq

# ==========================================================
# PART 3: MAIN EXECUTION (PySCF Bridge)
# ==========================================================

def _load_xyz(path):
    with open(path, 'r', encoding='utf-8') as f:
        lines = [l.strip() for l in f.readlines() if l.strip()]
    if len(lines) < 3:
        raise ValueError(f"XYZ file too short: {path}")
    try:
        n = int(lines[0].split()[0])
    except Exception as e:
        raise ValueError(f"Cannot parse XYZ atom count in '{path}': {lines[0]}") from e
    if len(lines) < 2 + n:
        raise ValueError(f"XYZ file '{path}' declares {n} atoms but has only {len(lines)-2} coordinate lines")
    ats = []
    for i in range(n):
        ws = lines[2 + i].split()
        if len(ws) < 4:
            raise ValueError(f"Bad XYZ atom line {i+1} in '{path}': {lines[2+i]}")
        sym = ws[0]
        x, y, z = (float(ws[1]), float(ws[2]), float(ws[3]))
        ats.append((sym, x, y, z))
    return ats

def _load_mol_v2000(path):
    with open(path, 'r', encoding='utf-8', errors='replace') as f:
        lines = [l.rstrip('\n') for l in f.readlines()]
    if len(lines) < 4:
        raise ValueError(f"MOL file too short: {path}")
    counts = lines[3]
    if len(counts) < 6:
        raise ValueError(f"Cannot parse MOL counts line in '{path}': {counts}")
    try:
        na = int(counts[0:3])
        nb = int(counts[3:6])
    except Exception as e:
        raise ValueError(f"Cannot parse MOL counts line in '{path}': {counts}") from e
    i0 = 4
    if len(lines) < i0 + na:
        raise ValueError(f"MOL file '{path}' declares {na} atoms but has only {len(lines)-i0} atom lines")
    ats = []
    for i in range(na):
        l = lines[i0 + i]
        if len(l) < 34:
            ws = l.split()
            if len(ws) < 4:
                raise ValueError(f"Bad MOL atom line {i+1} in '{path}': {l}")
            x, y, z = (float(ws[0]), float(ws[1]), float(ws[2]))
            sym = ws[3]
        else:
            x = float(l[0:10])
            y = float(l[10:20])
            z = float(l[20:30])
            sym = l[31:34].strip()
        ats.append((sym, x, y, z))
    return ats

def load_geometry(path):
    ext = os.path.splitext(path)[1].lower()
    if ext == '.xyz':
        return _load_xyz(path)
    if ext == '.mol':
        return _load_mol_v2000(path)
    raise ValueError(f"Unknown input format '{ext}' for '{path}' (supported: .xyz, .mol)")

def atoms_to_pyscf_string(atoms):
    return "\n".join([f"{sym} {x} {y} {z}" for (sym, x, y, z) in atoms])

def _project_atoms(atoms, plane):
    if len(atoms) == 0:
        return None
    arr = []
    for _, x, y, z in atoms:
        if plane == 'z':
            arr.append((x, y))
        elif plane == 'y':
            arr.append((x, z))
        elif plane == 'x':
            arr.append((y, z))
    return np.array(arr, dtype=float) if arr else None

def _build_grid(plane, N, L, offset):
    x = np.linspace(-L, L, N)
    y = np.linspace(-L, L, N)
    X, Y = np.meshgrid(x, y)
    coords = np.zeros((N*N, 3))
    if plane == 'z':
        coords[:, 0] = X.ravel(); coords[:, 1] = Y.ravel(); coords[:, 2] = offset
    elif plane == 'y':
        coords[:, 0] = X.ravel(); coords[:, 2] = Y.ravel(); coords[:, 1] = offset
    elif plane == 'x':
        coords[:, 1] = X.ravel(); coords[:, 2] = Y.ravel(); coords[:, 0] = offset
    else:
        raise ValueError(f"Unsupported plane '{plane}' (use x,y,z)")
    return X, Y, coords

def _plot_flow(ax, X, Y, Vx, Vy, background=None, extent=None, title="Pauli Flow"):
    mag = np.sqrt(Vx**2 + Vy**2)
    if background is not None:
        ax.imshow(background, extent=extent, origin='lower', cmap='Greys', alpha=0.3)
    lw = 0.5 + 1.5 * (mag / max(mag.max(), 1e-12))
    strm = ax.streamplot(X, Y, Vx, Vy, color=mag, linewidth=lw, cmap='viridis', density=1.2, arrowsize=0.7)
    cb = plt.colorbar(strm.lines, ax=ax)
    cb.set_label('|flow|')
    if extent is not None:
        ax.set_xlim(extent[0], extent[1]); ax.set_ylim(extent[2], extent[3])
    ax.set_title(title)

def analyze_molecule_hydrodynamics(atoms, basis='sto-3g', charge=0, spin=0, symmetry=True, N=100, L=5.0, z=0.1, orb_spec="HOMO,LUMO", plane='z', do_plot=False, save_fig=None, dm_override=None):
    mol = gto.M(atom=atoms_to_pyscf_string(atoms), basis=basis, verbose=0, symmetry=symmetry, charge=int(charge), spin=int(spin))
    if mol.spin != 0:
        mf = scf.UHF(mol)
    else:
        mf = scf.RHF(mol)
    mf.kernel()
    
    # GET DENSITY MATRIX (The only input needed for the logic!)
    dm = dm_override if dm_override is not None else mf.make_rdm1()
    mo_coeff = mf.mo_coeff[0] if isinstance(mf.mo_coeff, (list, tuple)) else mf.mo_coeff
    mo_occ   = mf.mo_occ[0]   if isinstance(mf.mo_occ,   (list, tuple)) else mf.mo_occ
    if mo_coeff is None or mo_occ is None:
        raise RuntimeError("Missing MO coefficients/occupations from SCF")
    orb_indices = _select_orbitals(orb_spec, mo_occ)
    
    X, Y, coords = _build_grid(plane, N, L, float(z))
    
    # 3. Get Basis Info (AO values and Gradients)
    print("   [PySCF] Evaluating Basis Functions...")
    ao_vals  = mol.eval_gto("GTOval", coords)     # (N_pts, N_basis)
    ao_grads = mol.eval_gto("GTOval_ip", coords) # (3, N_pts, N_basis)
    if ao_vals.ndim != 2:
        raise ValueError(f"ao_vals must be 2D (N_pts,N_basis), got shape {ao_vals.shape}")
    if ao_grads.ndim != 3:
        raise ValueError(f"ao_grads must be 3D, got shape {ao_grads.shape}")
    if ao_grads.shape[0] != 3:
        raise ValueError(f"ao_grads must have 3 components (dx,dy,dz) on axis 0, got shape {ao_grads.shape}")
    
    # ---------------------------------------------------------
    # HERE IS THE MAGIC: No MOs needed for Pauli, but we evaluate them for plotting
    # ---------------------------------------------------------
    rho, tau_scalar, T_tensor = calculate_hydrodynamics_from_dm(dm, ao_vals, ao_grads)
    orb_maps = {}
    if orb_indices:
        # (Npts, nao) dot (nao, nmo_sel) -> (Npts, nmo_sel)
        coeff_sel = mo_coeff[:, orb_indices]
        orb_vals = ao_vals @ coeff_sel
        for k, idx in enumerate(orb_indices):
            orb_maps[idx] = (orb_vals[:, k].reshape((N, N)))
    
    # Reshape for plotting
    rho_img = rho.reshape((N, N))
    tau_img = tau_scalar.reshape((N, N))
    
    # Extract Principal Eigenvectors of Stress Tensor (The Flow Lines)
    # T_tensor shape (3, 3, N*N). We want eigenvector for largest eigenvalue.
    # Simplified for 2D vis: Just take the in-plane components
    print("   [Hydro] Diagonalizing Stress Tensor...")
    
    # Vectorized diagonalization is hard, loop for clarity or use eigh
    # Let's approximate flow direction by the diagonal anisotropy for speed
    # Or rigorously:
    T_flat = T_tensor.transpose(2,0,1) # (Points, 3, 3)
    eig_vals, eig_vecs = np.linalg.eigh(T_flat)
    # Principal vector (largest eigenvalue)
    flow_vecs = eig_vecs[:, :, -1] # Last one is largest
    
    Vx = flow_vecs[:, 0].reshape((N, N))
    Vy = flow_vecs[:, 1].reshape((N, N))
    
    # ---------------------------------------------------------
    # VECTOR POTENTIAL CALCULATION
    # ---------------------------------------------------------
    Ax, Ay = solve_vector_potential(tau_img, L*2)
    
    if not do_plot:
        return {
            'rho': rho_img,
            'tau': tau_img,
            'Vx': Vx,
            'Vy': Vy,
            'Ax': Ax,
            'Ay': Ay,
            'orbs': orb_maps,
            'plane': plane,
            'X': X,
            'Y': Y,
            'extent': (-L, L, -L, L),
            'mo_coeff': mo_coeff,
            'mo_occ': mo_occ,
        }

    n_orb = len(orb_maps)
    ncols = 3 + n_orb
    fig, axes = plt.subplots(1, ncols, figsize=(6*ncols, 6), facecolor='white')
    axes = np.atleast_1d(axes)
    
    # 1. Pauli Energy (The Filament Skeleton)
    axes[0].set_title(f"1. Pauli Kinetic Energy (Stress)\nPlane {plane}", fontsize=10)
    im0 = axes[0].imshow(np.log1p(tau_img), extent=[-L,L,-L,L], origin='lower', cmap='magma')
    plt.colorbar(im0, ax=axes[0])
    
    # 2. Pauli Flow (streamlines with magnitude coloring)
    _plot_flow(axes[1], X, Y, Vx, Vy, background=rho_img, extent=(-L, L, -L, L), title="2. Pauli Flow |v|")
    
    # 3. Vector Potential (The Global Circulation)
    axes[2].set_title(f"3. Pauli Vector Potential $\\mathbf{{A}}$\nPlane {plane}", fontsize=10)
    speed_A = np.sqrt(Ax**2 + Ay**2)
    strm = axes[2].streamplot(X, Y, Ax, Ay, color=speed_A, cmap='viridis', density=1.5)
    
    # 4+. Orbitals |psi|^2
    if n_orb:
        base = 3
        for j, idx in enumerate(orb_maps.keys()):
            axj = axes[base + j]
            dens = np.abs(orb_maps[idx])**2
            axj.set_title(f"Orbital {idx} |psi|^2", fontsize=10)
            imj = axj.imshow(dens, extent=[-L,L,-L,L], origin='lower', cmap='plasma')
            plt.colorbar(imj, ax=axj)

    # Atom overlays on all panels
    atoms_arr = _project_atoms(atoms, plane)
    if atoms_arr is not None and atoms_arr.shape[1] == 2:
        for axp in axes:
            axp.scatter(atoms_arr[:,0], atoms_arr[:,1], c='cyan', edgecolors='k', s=60, zorder=5)
    
    for a in axes:
        a.set_xlim(-3, 3)
        a.set_ylim(-3, 3)

    plt.tight_layout()
    if save_fig is not None:
        fig.savefig(save_fig, dpi=200)
    else:
        plt.show()

    return {
        'rho': rho_img,
        'tau': tau_img,
        'Vx': Vx,
        'Vy': Vy,
        'Ax': Ax,
        'Ay': Ay,
        'orbs': orb_maps,
        'plane': plane,
        'X': X,
        'Y': Y,
        'extent': (-L, L, -L, L),
        'mo_coeff': mo_coeff,
        'mo_occ': mo_occ,
    }

def _make_pauli_grid_figure(results, atoms=None, save_fig=None):
    planes = [r['plane'] for r in results]
    nrows = len(results)
    fig, axes = plt.subplots(nrows, 3, figsize=(6*3, 5*nrows), facecolor='white')
    if nrows == 1:
        axes = np.vstack([axes])
    for i, res in enumerate(results):
        extent = res['extent']
        axes[i,0].set_title(f"Pauli Energy (log) plane {res['plane']}")
        im0 = axes[i,0].imshow(np.log1p(res['tau']), extent=extent, origin='lower', cmap='magma')
        plt.colorbar(im0, ax=axes[i,0])

        X = res['X']; Y = res['Y']; Vx = res['Vx']; Vy = res['Vy']
        _plot_flow(axes[i,1], X, Y, Vx, Vy, background=res['rho'], extent=extent, title=f"Pauli Flow plane {res['plane']}")

        axes[i,2].set_title(f"Vector Potential $\\mathbf{{A}}$ plane {res['plane']}")
        speed_A = np.sqrt(res['Ax']**2 + res['Ay']**2)
        axes[i,2].streamplot(X, Y, res['Ax'], res['Ay'], color=speed_A, cmap='viridis', density=1.5)

        if atoms:
            atoms_arr = _project_atoms(atoms, res['plane'])
            if atoms_arr is not None and atoms_arr.shape[1] == 2:
                for axp in (axes[i,0], axes[i,1], axes[i,2]):
                    axp.scatter(atoms_arr[:,0], atoms_arr[:,1], c='cyan', edgecolors='k', s=60, zorder=5)

        axes[i,0].set_xlim(extent[0], extent[1]); axes[i,0].set_ylim(extent[2], extent[3])
        axes[i,1].set_xlim(extent[0], extent[1]); axes[i,1].set_ylim(extent[2], extent[3])
        axes[i,2].set_xlim(extent[0], extent[1]); axes[i,2].set_ylim(extent[2], extent[3])

    plt.tight_layout()
    if save_fig:
        fig.savefig(save_fig, dpi=200)
    else:
        plt.show()
    return fig

def _build_dm_from_orbs(mo_coeff, pair_idx):
    dm = np.zeros((mo_coeff.shape[0], mo_coeff.shape[0]))
    for i in pair_idx:
        c = mo_coeff[:, i]
        dm += np.outer(c, c)  # occupancy assumed 1 for visualization
    return dm

def _make_orbital_pair_figure(res, pair, atoms=None, save_fig=None):
    if res is None:
        return None
    orb_maps = res.get('orbs', {})
    if len(pair) != 2:
        return None
    missing = [i for i in pair if i not in orb_maps]
    if missing:
        print(f"[orb figure] missing orbitals in maps: {missing}")
        return None
    extent = res['extent']
    fig, axes = plt.subplots(1, 3, figsize=(18,6), facecolor='white')
    names = [f"Orbital {pair[0]} |psi|^2", f"Orbital {pair[1]} |psi|^2", f"Pauli Flow plane {res['plane']}"]
    imgs = [np.abs(orb_maps[pair[0]])**2, np.abs(orb_maps[pair[1]])**2, res['rho']]
    cmaps = ['plasma','plasma','Greys']
    for i in range(2):
        im = axes[i].imshow(imgs[i], extent=extent, origin='lower', cmap=cmaps[i])
        axes[i].set_title(names[i])
        plt.colorbar(im, ax=axes[i])
    # Flow on third
    X=res['X']; Y=res['Y']; Vx=res['Vx']; Vy=res['Vy']
    _plot_flow(axes[2], X, Y, Vx, Vy, background=res['rho'], extent=extent, title=names[2])
    if atoms:
        atoms_arr = _project_atoms(atoms, res['plane'])
        if atoms_arr is not None and atoms_arr.shape[1]==2:
            for ax in axes:
                ax.scatter(atoms_arr[:,0], atoms_arr[:,1], c='cyan', edgecolors='k', s=60, zorder=5)
    for ax in axes:
        ax.set_xlim(extent[0], extent[1]); ax.set_ylim(extent[2], extent[3])
    plt.tight_layout()
    if save_fig:
        fig.savefig(save_fig, dpi=200)
    else:
        plt.show()
    return fig

def _parse_args(argv=None):
    p = argparse.ArgumentParser()
    p.add_argument('--in',      dest='inp', default=None)
    p.add_argument('--basis',   default='sto-3g')
    p.add_argument('--charge',  type=int,    default=0)
    p.add_argument('--spin',    type=int,   default=0)
    p.add_argument('--noSym',   type=int,   default=0, help='1 disables symmetry, 0 keeps symmetry (default)')
    p.add_argument('--N',       type=int,   default=100)
    p.add_argument('--L',       type=float, default=5.0)
    p.add_argument('--z',       type=float, default=0.1)
    p.add_argument('--planes',  default='x,y,z', help='Comma list of planes to plot (subset of x,y,z). Default x,y,z')
    p.add_argument('--noPlot',  type=int,   default=0, help='1 disables plotting, 0 shows plot (default)')
    p.add_argument('--orbs',    default='HOMO,LUMO', help='Comma list of orbitals to plot (indices or HOMO,LUMO); empty disables')
    p.add_argument('--pair',    default='HOMO,LUMO', help='Two orbitals to form a separate pair-flow figure (e.g., HOMO,LUMO or 3,5)')
    p.add_argument('--saveFig', default=None)
    return p.parse_args(argv)

def main(argv=None):
    args = _parse_args(argv)
    if args.inp is None:
        # Default: water (bent, near 104.5 deg, ~0.958 Å bonds)
        atoms = [
            ('O',  0.0000,  0.0000, 0.0000),
            ('H',  0.7586,  0.0000, 0.5043),
            ('H', -0.7586,  0.0000, 0.5043),
        ]
    else:
        atoms = load_geometry(args.inp)
    use_sym = (args.noSym == 0)
    do_plot = (args.noPlot == 0)
    plane_list = [p.strip().lower() for p in args.planes.split(',') if p.strip()]
    if len(plane_list) == 0:
        plane_list = ['z']
    results = []
    for pl in plane_list:
        res = analyze_molecule_hydrodynamics(atoms, basis=args.basis, charge=args.charge, spin=args.spin, symmetry=use_sym, N=args.N, L=args.L, z=args.z, orb_spec=args.orbs, plane=pl, do_plot=False, save_fig=None)
        results.append(res)
        tau = res['tau']; rho = res['rho']
        if not do_plot:
            print(f"[{pl}] rho: min={rho.min():.6e} max={rho.max():.6e} mean={rho.mean():.6e}")
            print(f"[{pl}] tau: min={tau.min():.6e} max={tau.max():.6e} mean={tau.mean():.6e}")

    if do_plot:
        sf = args.saveFig
        _make_pauli_grid_figure(results, atoms=atoms, save_fig=sf)

        # Orbital pair figure on first plane
        pair_idx = _select_orbitals(args.pair, results[0]['mo_occ']) if len(results)>0 else []
        if len(pair_idx) == 2 and len(results)>0:
            dm_pair = _build_dm_from_orbs(results[0]['mo_coeff'], pair_idx)
            res_pair = analyze_molecule_hydrodynamics(atoms, basis=args.basis, charge=args.charge, spin=args.spin, symmetry=use_sym, N=args.N, L=args.L, z=args.z, orb_spec=args.pair, plane=results[0]['plane'], do_plot=False, save_fig=None, dm_override=dm_pair)
            _make_orbital_pair_figure(res_pair, pair_idx, atoms=atoms, save_fig=None if sf is None else os.path.splitext(sf)[0] + "_pair.png")

if __name__ == "__main__":
    main()