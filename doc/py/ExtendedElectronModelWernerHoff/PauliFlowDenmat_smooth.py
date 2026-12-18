import os
import numpy as np
import argparse
import matplotlib.pyplot as plt
from scipy.interpolate import make_interp_spline
from scipy import linalg

# Try to import PySCF, but keep it optional for the structure
try:
    from pyscf import gto, scf
    HAS_PYSCF = True
except ImportError:
    HAS_PYSCF = False

# ==========================================
# 1. Radial Basis & Spline Management
# ==========================================

class RadialSplineBasis:
    """
    Handles radial part R(r) and its derivative dR/dr using B-splines.
    Even for GTOs, we sample them to a grid and spline them to demonstrate 
    the general LCAO approach (Fireball style).
    """
    def __init__(self, r_grid, y_vals):
        r_grid = np.asarray(r_grid, dtype=float)
        y_vals = np.asarray(y_vals, dtype=float)
        if r_grid.ndim != 1 or y_vals.ndim != 1:
            raise ValueError(f"r_grid and y_vals must be 1D, got {r_grid.shape} {y_vals.shape}")
        if r_grid.size != y_vals.size:
            raise ValueError(f"r_grid and y_vals must have same length, got {r_grid.size} {y_vals.size}")
        if r_grid.size < 4:
            raise ValueError(f"Need >=4 points for cubic spline, got {r_grid.size}")
        self.r_grid = r_grid
        self.y_vals = y_vals
        self.r_max = float(r_grid[-1])

        # Endpoint handling: pad one extra knot on both sides to reduce edge oscillations.
        # Left padding at r=-h keeps y constant; right padding at r=r_max+h enforces y=0.
        h = float(r_grid[1] - r_grid[0])
        r_pad = np.concatenate(([r_grid[0] - h], r_grid, [r_grid[-1] + h]))
        y_pad = np.concatenate(([y_vals[0]], y_vals, [0.0]))
        self.r_pad = r_pad
        self.y_pad = y_pad

        # Cubic spline (k=3). Derivative is analytic piecewise quadratic.
        self.spline = make_interp_spline(r_pad, y_pad, k=3)
        self.dspline = self.spline.derivative()

    def eval(self, r):
        # Clip r to r_max to avoid extrapolation artifacts
        r_clipped = np.clip(r, 0, self.r_max)
        R = self.spline(r_clipped)
        dR = self.dspline(r_clipped)
        # Handle r=0 for dR/dr * r_hat terms
        mask = (r < 1e-12)
        return R, dR, mask

# ==========================================
# 2. AO Evaluator with Analytic Gradients
# ==========================================

def eval_ao_and_grad(pos, atom_pos, spline_basis, l_type):
    """
    Computes AO value and Cartesian gradient ∇χ accurately.
    l_type: 's', 'px', 'py', 'pz'
    """
    rel_pos = np.asarray(pos, dtype=float) - np.asarray(atom_pos, dtype=float)
    rel_pos = np.asarray(rel_pos, dtype=float).reshape(3,)
    r = float(np.linalg.norm(rel_pos))
    R, dR, is_zero = spline_basis.eval(r)
    
    # Unit vector r_hat = r_vec / r
    r_hat = rel_pos / (r + 1e-16)
    
    if l_type == 's':
        val = R
        grad = dR * r_hat
    else:
        # For p-orbitals: chi = (axis/r) * R(r)
        # Let G(r) = R(r)/r. Then chi = axis * G(r)
        # grad(chi) = e_axis * G(r) + axis * G'(r) * r_hat
        axis_idx = {'px': 0, 'py': 1, 'pz': 2}[l_type]
        axis_val = rel_pos[axis_idx]
        
        G = R / (r + 1e-16)
        Gp = (dR * r - R) / (r**2 + 1e-16)
        
        val = axis_val * G
        grad = np.zeros(3, dtype=float)
        grad[axis_idx] = G
        grad += axis_val * Gp * r_hat
        
    return val, grad

# ==========================================
# 3. Pauli Flow Logic
# ==========================================

def compute_pauli_at_grid(grid_pts, atoms, basis_map, dm):
    """
    Main loop over grid to compute Rho, Tau_Pauli and Flow Vectors.
    """
    n_pts = grid_pts.shape[0]
    rho = np.zeros(n_pts)
    grad_rho = np.zeros((n_pts, 3))
    tau_total = np.zeros(n_pts)
    stress_total = np.zeros((n_pts, 3, 3))
    
    # 1. Precompute AO values and gradients at all grid points
    # This is memory intensive but faster.
    n_ao = len(basis_map)
    ao_vals = np.zeros((n_pts, n_ao))
    ao_grads = np.zeros((n_pts, n_ao, 3))
    
    for i, (atom_idx, l_type, spline) in enumerate(basis_map):
        atom_pos = atoms[atom_idx][1:]
        for p in range(n_pts):
            v, g = eval_ao_and_grad(grid_pts[p], atom_pos, spline, l_type)
            ao_vals[p, i] = v
            ao_grads[p, i, :] = g

    # 2. Contract with Density Matrix
    # Rho = sum_uv P_uv chi_u chi_v
    # T_ab = 0.5 * sum_uv P_uv (grad_a chi_u * grad_b chi_v)
    for p in range(n_pts):
        P = dm
        chi = ao_vals[p]
        g_chi = ao_grads[p] # (n_ao, 3)
        
        rho[p] = chi @ P @ chi
        
        # grad_rho = 2 * sum P_uv chi_u grad chi_v
        grad_rho[p, :] = 2.0 * (chi @ P @ g_chi)
        
        # Kinetic Stress Tensor T_ab
        # T = 0.5 * (grad_chi.T @ P @ grad_chi)
        stress_total[p] = 0.5 * (g_chi.T @ P @ g_chi)

    # 3. Compute Pauli Stress and Flow
    # T_Pauli = T_total - T_vw
    # T_vw = (1/8rho) * (grad_rho_a * grad_rho_b)
    tau_pauli = np.zeros(n_pts)
    flow_vecs = np.zeros((n_pts, 3))
    
    for p in range(n_pts):
        r = max(rho[p], 1e-12)
        gr = grad_rho[p]
        T_vw = 0.125 * np.outer(gr, gr) / r
        T_p = stress_total[p] - T_vw
        
        tau_pauli[p] = np.trace(T_p)
        
        # Flow direction = principal eigenvector of T_p
        evals, evecs = linalg.eigh(T_p)
        flow_vecs[p] = evecs[:, -1] # Direction of highest kinetic energy flow
        
    return rho, tau_pauli, flow_vecs

# Hybrid: scalar τ from Pauli tensor; direction from curl of τ (stable), magnitude = τ
def compute_hybrid_flow(grid_pts, atoms, basis_map, dm, Nx, Ny, dx, dy):
    n_pts = grid_pts.shape[0]
    n_ao = len(basis_map)
    chi = np.zeros((n_pts, n_ao))
    gchi = np.zeros((n_pts, n_ao, 3))
    rho = np.zeros(n_pts)
    grad_rho = np.zeros((n_pts, 3))
    tau_total = np.zeros(n_pts)

    for i, (atom_idx, l_type, spline) in enumerate(basis_map):
        atom_pos = atoms[atom_idx][1:]
        for p in range(n_pts):
            chi[p, i], gchi[p, i, :] = eval_ao_and_grad(grid_pts[p], atom_pos, spline, l_type)

    for p in range(n_pts):
        c = chi[p]
        gc = gchi[p]
        rho[p] = c @ dm @ c
        grad_rho[p] = 2.0 * (c @ dm @ gc)
        tau_total[p] = 0.5 * np.trace(gc.T @ dm @ gc)

    tau_vw = np.sum(grad_rho**2, axis=1) / (8.0 * rho + 1e-12)
    tau_pauli = np.maximum(tau_total - tau_vw, 0.0)

    tau_grid = tau_pauli.reshape((Ny, Nx))
    # gradient of tau on grid spacing
    gy, gx = np.gradient(tau_grid, dy, dx)
    vx_raw, vy_raw = -gy, gx
    mag = np.sqrt(vx_raw**2 + vy_raw**2) + 1e-16
    vx = (vx_raw / mag) * tau_grid
    vy = (vy_raw / mag) * tau_grid
    return rho.reshape((Ny, Nx)), tau_grid, vx, vy

def compute_curl_flow(grid_pts, atoms, basis_map, dm, Nx, Ny, dx, dy):
    rho_flat, tau_flat, _ = compute_pauli_at_grid(grid_pts, atoms, basis_map, dm)
    tau_grid = tau_flat.reshape((Ny, Nx))
    gy, gx = np.gradient(tau_grid, dy, dx)
    vx = -gy
    vy =  gx
    return rho_flat.reshape((Ny, Nx)), tau_grid, vx, vy

def compute_stabilized_eigen_flow(grid_pts, atoms, basis_map, dm, Nx, Ny, dx, dy, plane):
    rho_flat, tau_flat, flow_vecs = compute_pauli_at_grid(grid_pts, atoms, basis_map, dm)
    tau_grid = tau_flat.reshape((Ny, Nx))
    fv = flow_vecs.reshape((Ny, Nx, 3))
    if plane == 'z':
        vx, vy = fv[:, :, 0].copy(), fv[:, :, 1].copy()
    elif plane == 'y':
        vx, vy = fv[:, :, 0].copy(), fv[:, :, 2].copy()
    else:  # x-plane
        vx, vy = fv[:, :, 1].copy(), fv[:, :, 2].copy()

    gy, gx = np.gradient(tau_grid, dy, dx)
    refx, refy = -gy, gx
    dot = vx * refx + vy * refy
    flip = dot < 0
    vx[flip] *= -1
    vy[flip] *= -1

    mag = tau_grid
    norm = np.sqrt(vx**2 + vy**2) + 1e-12
    vx = (vx / norm) * mag
    vy = (vy / norm) * mag
    return rho_flat.reshape((Ny, Nx)), tau_grid, vx, vy

# ==========================================
# 4. Utilities & SCF
# ==========================================

def _load_xyz(name):
    """Load atoms from an XYZ file. Accepts absolute path or basename (with/without .xyz)."""
    here = os.path.dirname(__file__)
    xyz_dir = os.path.abspath(os.path.join(here, '..', '..', '..', 'cpp', 'common_resources', 'xyz'))

    candidates = []
    if os.path.isabs(name):
        candidates.append(name)
    else:
        base = name
        if base.lower().endswith('.xyz'):
            candidates.append(os.path.join(xyz_dir, base))
            candidates.append(base)
        else:
            candidates.append(os.path.join(xyz_dir, base + '.xyz'))
            candidates.append(os.path.join(xyz_dir, base + '.XYZ'))
            candidates.append(base + '.xyz')
            candidates.append(base)

    for path in candidates:
        if path and os.path.exists(path):
            with open(path, 'r') as f:
                lines = [ln.strip() for ln in f.readlines() if ln.strip()]
            if len(lines) < 3:
                raise ValueError(f"XYZ file {path} too short (need natoms + comment + coords)")
            try:
                nat = int(lines[0].split()[0])
                start = 2
            except Exception:
                nat = None
                start = 0
            atoms = []
            for ln in lines[start:]:
                parts = ln.split()
                if len(parts) < 4:
                    raise ValueError(f"Malformed XYZ line in {path}: '{ln}'")
                sym = parts[0]
                try:
                    coords = tuple(float(x) for x in parts[1:4])
                except Exception as e:
                    raise ValueError(f"Failed to parse coordinates in {path}: '{ln}' ({e})")
                atoms.append((sym, coords))
            if (nat is not None) and (len(atoms) != nat):
                raise ValueError(f"Atom count mismatch in {path}: header {nat}, parsed {len(atoms)}")
            return atoms
    # Case-insensitive fallback inside xyz_dir
    base_no_ext = os.path.splitext(os.path.basename(name))[0].lower()
    for fname in os.listdir(xyz_dir):
        if os.path.splitext(fname)[0].lower() == base_no_ext:
            path = os.path.join(xyz_dir, fname)
            if os.path.exists(path):
                return _load_xyz(path)  # recurse with found path
    raise FileNotFoundError(f"Could not locate XYZ for '{name}'. Tried: {candidates}")


def get_molecule(name):
    builtins = {
        'H2O': [('O', (0.,0.,0.)), ('H', (0.757, 0.586, 0.)), ('H', (-0.757, 0.586, 0.))],
        'C2H4': [('C', (0.,0.,0.665)), ('C', (0.,0.,-0.665)),
                 ('H', (0.,0.92, 1.23)), ('H', (0.,-0.92, 1.23)),
                 ('H', (0.,0.92, -1.23)), ('H', (0.,-0.92, -1.23))],
        'C2H2': [('C', (0.,0.,0.6)), ('C', (0.,0.,-0.6)), ('H', (0.,0.,1.6)), ('H', (0.,0.,-1.6))],
    }
    name_std = name.strip()
    if name_std in builtins:
        return builtins[name_std]
    return _load_xyz(name_std)

def run_pyscf(atoms, basis_name):
    if not HAS_PYSCF:
        raise ImportError("PySCF is not available (cannot import pyscf.gto/scf). Activate the environment with PySCF installed.")
    mol = gto.M(atom=atoms, basis=basis_name)
    mf = scf.RHF(mol).run()
    dm = mf.make_rdm1()
    
    # Construct basis map: list of (atom_idx, l_type, spline_obj)
    basis_map = []
    r_sample = np.linspace(0, 10.0, 500)
    
    ao_idx = 0
    for a_idx in range(mol.natm):
        symb = mol.atom_symbol(a_idx)
        # This part maps PySCF GTO shells to our spline basis
        # Simplified for STO-3G (s, px, py, pz)
        shells = mol._basis[symb]
        for shell in shells:
            l = shell[0]
            exps = np.array(shell[1:])[:,0]
            coeffs = np.array(shell[1:])[:,1:]
            
            # Create a radial evaluator for this shell
            def radial_func(r, l=l, exps=exps, coeffs=coeffs):
                # GTO: r^l * sum(c * exp(-a r^2))
                r = np.atleast_1d(r)
                res = np.zeros_like(r)
                for i in range(coeffs.shape[1]):
                    c = coeffs[:, i]
                    term = np.zeros_like(r)
                    for ei, ci in zip(exps, c):
                        term += ci * np.exp(-ei * r**2)
                    res += (r**l) * term
                return res

            y_sample = radial_func(r_sample)
            spline = RadialSplineBasis(r_sample, y_sample)
            
            if l == 0:
                basis_map.append((a_idx, 's', spline))
            elif l == 1:
                basis_map.append((a_idx, 'px', spline))
                basis_map.append((a_idx, 'py', spline))
                basis_map.append((a_idx, 'pz', spline))
                
    return dm, basis_map
# ==========================================
# 5. CLI & Plotting
# ==========================================

def _parse_args():
    p = argparse.ArgumentParser()
    p.add_argument('--mol',     default='pyrrol.xyz', help='Built-in: H2O,C2H4,C2H2 or any XYZ name/path (e.g., CH2O, benzene.xyz)')
    p.add_argument('--basis',   default='sto-3g')
    p.add_argument('--N',       type=int,   default=140)
    p.add_argument('--L',       type=float, default=4.0)
    p.add_argument('--planes',  default='x,y,z')
    p.add_argument('--mode',    default='stable', choices=['tensor','curl','hybrid','stable'], help='tensor=eigvec of stress; curl=rotated grad(tau); hybrid=scalar tau + curl dir; stable=eigvec aligned to curl')
    p.add_argument('--stream_density', type=float, default=2.0)
    p.add_argument('--contours', type=int, default=24)
    p.add_argument('--plotRadials', type=int, default=1)
    p.add_argument('--margin',  type=float, default=2.0, help='Bounding-box margin (Angstrom) around atoms')
    p.add_argument('--use_bbox', type=int, default=1, help='1: use atom bbox+margin for grid extent; 0: use [-L,L]')
    p.add_argument('--saveFig', default=None)
    return p.parse_args()

def plot_plane(ax, plane, grid_res, extent, rho, tau, vx, vy, atoms=None, stream_density=2.0, contours=24):
    N = grid_res
    xmin, xmax, ymin, ymax = extent
    # Build mesh matching field shapes
    lx = np.linspace(xmin, xmax, N)
    ly = np.linspace(ymin, ymax, N)
    X, Y = np.meshgrid(lx, ly)

    u = vx
    v = vy
    tp = tau
    
    # Background: Log scale density or Pauli Energy
    im = ax.imshow(tp, extent=extent, origin='lower', cmap='inferno', interpolation='bicubic')
    try:
        levels = int(contours)
        if levels > 0:
            tp_max = float(tp.max()) if tp.size else 0.0
            if tp_max > 1e-14:
                ax.contour(X, Y, np.log1p(tp / tp_max), levels=levels, colors='k', linewidths=0.4, alpha=0.2)
    except Exception:
        pass
    
    # Streamlines
    mag = np.sqrt(u**2 + v**2) + 1e-10
    ax.streamplot(X, Y, u/mag, v/mag, color='white', linewidth=0.8, density=float(stream_density), arrowsize=1.0)

    # Overlay nuclei projected onto this plane
    if atoms:
        proj = {'z': lambda a: (a[1][0], a[1][1]),
                'y': lambda a: (a[1][0], a[1][2]),
                'x': lambda a: (a[1][1], a[1][2])}[plane]
        xs, ys = [], []
        for a in atoms:
            px, py = proj(a)
            xs.append(px); ys.append(py)
        ax.scatter(xs, ys, c='cyan', edgecolors='k', s=60, zorder=5)
    
    ax.set_title(f"Plane {plane.upper()} (Pauli Kinetic Energy)")
    plt.colorbar(im, ax=ax, label='$\\tau_{Pauli}$')

def main():
    args = _parse_args()
    if not HAS_PYSCF:
        raise ImportError("PySCF is not available (cannot import pyscf.gto/scf). Activate the environment with PySCF installed.")
    
    mol_geometry = get_molecule(args.mol)
    print(f"--- Running SCF for {args.mol} ---")
    dm, basis_map = run_pyscf(mol_geometry, args.basis)

    if int(args.plotRadials) != 0:
        # Debug: show R(r) and dR/dr for all radial splines
        figR, axesR = plt.subplots(2, 1, figsize=(10, 7), facecolor='white')
        r_plot = np.linspace(0.0, 10.0, 2000)
        for i, (a_idx, l_type, spl) in enumerate(basis_map):
            R = spl.spline(r_plot)
            dR = spl.dspline(r_plot)
            axesR[0].plot(r_plot, R, lw=1.0, label=f"{i}:{mol_geometry[a_idx][0]} {l_type}")
            axesR[1].plot(r_plot, dR, lw=1.0, label=f"{i}:{mol_geometry[a_idx][0]} {l_type}")
        axesR[0].set_title("Radial splines R(r)")
        axesR[1].set_title("Radial spline derivatives dR/dr")
        for ax in axesR:
            ax.set_xlim(0.0, 10.0)
            ax.grid(True, alpha=0.2)
        axesR[0].legend(fontsize=8, ncol=2)
        plt.tight_layout()

    planes_to_plot = args.planes.split(',')
    fig, axes = plt.subplots(1, len(planes_to_plot), figsize=(6*len(planes_to_plot), 5))
    if len(planes_to_plot) == 1: axes = [axes]

    atom_arr = np.array([a[1] for a in mol_geometry])
    xyz_min = atom_arr.min(axis=0) - args.margin
    xyz_max = atom_arr.max(axis=0) + args.margin

    for i, plane in enumerate(planes_to_plot):
        print(f"Computing plane {plane}...")
        if args.use_bbox:
            if plane == 'z':
                lx = np.linspace(xyz_min[0], xyz_max[0], args.N)
                ly = np.linspace(xyz_min[1], xyz_max[1], args.N)
                extent = [xyz_min[0], xyz_max[0], xyz_min[1], xyz_max[1]]
            elif plane == 'y':
                lx = np.linspace(xyz_min[0], xyz_max[0], args.N)
                ly = np.linspace(xyz_min[2], xyz_max[2], args.N)
                extent = [xyz_min[0], xyz_max[0], xyz_min[2], xyz_max[2]]
            else: # x-plane
                lx = np.linspace(xyz_min[1], xyz_max[1], args.N)
                ly = np.linspace(xyz_min[2], xyz_max[2], args.N)
                extent = [xyz_min[1], xyz_max[1], xyz_min[2], xyz_max[2]]
        else:
            lx = ly = np.linspace(-args.L, args.L, args.N)
            extent = [-args.L, args.L, -args.L, args.L]

        Xg, Yg = np.meshgrid(lx, ly)
        grid_pts = np.zeros((args.N*args.N, 3))
        if plane == 'z':
            grid_pts[:,0], grid_pts[:,1], grid_pts[:,2] = Xg.ravel(), Yg.ravel(), 0.0
        elif plane == 'y':
            grid_pts[:,0], grid_pts[:,2], grid_pts[:,1] = Xg.ravel(), Yg.ravel(), 0.0
        else: # x
            grid_pts[:,1], grid_pts[:,2], grid_pts[:,0] = Xg.ravel(), Yg.ravel(), 0.0

        dx = float(lx[1]-lx[0]) if len(lx)>1 else 1.0
        dy = float(ly[1]-ly[0]) if len(ly)>1 else 1.0

        mode = args.mode
        if mode == 'hybrid':
            rho_grid, tau_grid, vx, vy = compute_hybrid_flow(grid_pts, mol_geometry, basis_map, dm, args.N, args.N, dx, dy)
        elif mode == 'curl':
            rho_grid, tau_grid, vx, vy = compute_curl_flow(grid_pts, mol_geometry, basis_map, dm, args.N, args.N, dx, dy)
        elif mode == 'stable':
            rho_grid, tau_grid, vx, vy = compute_stabilized_eigen_flow(grid_pts, mol_geometry, basis_map, dm, args.N, args.N, dx, dy, plane)
        else:  # tensor (principal eigenvector, projected)
            rho_flat, tau_flat, flow_vecs = compute_pauli_at_grid(grid_pts, mol_geometry, basis_map, dm)
            rho_grid = rho_flat.reshape((args.N, args.N))
            tau_grid = tau_flat.reshape((args.N, args.N))
            fv = flow_vecs.reshape((args.N, args.N, 3))
            if plane == 'z':
                vx, vy = fv[:, :, 0], fv[:, :, 1]
            elif plane == 'y':
                vx, vy = fv[:, :, 0], fv[:, :, 2]
            else:
                vx, vy = fv[:, :, 1], fv[:, :, 2]

        plot_plane(axes[i], plane, args.N, extent, rho_grid, tau_grid, vx, vy, atoms=mol_geometry, stream_density=args.stream_density, contours=args.contours)

    plt.tight_layout()
    if args.saveFig:
        plt.savefig(args.saveFig)
        print(f"Saved to {args.saveFig}")
    else:
        plt.show()

if __name__ == "__main__":
    main()