import numpy as np
import argparse
import matplotlib.pyplot as plt
from scipy.interpolate import make_interp_spline
from scipy import linalg

try:
    from pyscf import gto, scf
except ImportError:
    print("PySCF not found. This script requires PySCF for the SCF backend.")
    exit()

# ==============================================================================
# 1. RADIAL BASIS MANAGEMENT (B-SPLINES)
# ==============================================================================

class RadialSplineBasis:
    """
    Solves for B-spline coefficients to represent a radial function R(r).
    This ensures C2 continuity (smooth 2nd derivatives) and accurate analytic gradients.
    """
    def __init__(self, r_grid, y_vals):
        self.r_max = r_grid[-1]
        # Cubic B-spline: internally solves the tridiagonal [1/6, 2/3, 1/6] system
        self.spline = make_interp_spline(r_grid, y_vals, k=3)
        self.dspline = self.spline.derivative()

    def eval(self, r):
        # Clip to avoid extrapolation noise outside the basis cutoff
        r_c = np.clip(r, 0, self.r_max)
        return self.spline(r_c), self.dspline(r_c)

# ==============================================================================
# 2. ANALYTIIC CARTESIAN GRADIENTS
# ==============================================================================

def eval_ao_and_grad(pos, atom_pos, spline, l_type):
    """
    Computes AO value and Cartesian gradient ∇χ exactly.
    Uses product rule on (x_i/r)*R(r) to avoid polar singularities.
    """
    rel_pos = pos - atom_pos
    r2 = np.dot(rel_pos, rel_pos)
    r = np.sqrt(r2) + 1e-16
    R, dR = spline.eval(r)
    r_hat = rel_pos / r
    
    if l_type == 's':
        return R, dR * r_hat
    else:
        # For p-orbitals: chi = (axis/r) * R(r). 
        # Define G = R/r. grad(chi) = e_axis*G + axis * G' * r_hat
        ax_idx = {'px':0, 'py':1, 'pz':2}[l_type]
        axis_val = rel_pos[ax_idx]
        
        G = R / r
        Gp = (dR * r - R) / (r**2 + 1e-16) # Derivative of R(r)/r
        
        val = axis_val * G
        grad = np.zeros(3)
        grad[ax_idx] = G
        grad += axis_val * Gp * r_hat
        return val, grad

# ==============================================================================
# 3. PAULI FIELD COMPUTATION (THE "BEST OF BOTH WORLDS" LOGIC)
# ==============================================================================

def compute_hybrid_flow(grid_pts, atoms, basis_map, dm, dx_grid):
    """
    Calculates the smooth scalar Pauli energy and the stable topological flow.
    """
    n_pts = len(grid_pts)
    rho = np.zeros(n_pts)
    tau_total = np.zeros(n_pts)
    grad_rho = np.zeros((n_pts, 3))
    
    # 1. Contract AOs and Density Matrix to get scalar fields
    for p in range(n_pts):
        pt = grid_pts[p]
        chi = np.zeros(len(basis_map))
        g_chi = np.zeros((len(basis_map), 3))
        
        for i, (a_idx, l_type, spline) in enumerate(basis_map):
            chi[i], g_chi[i] = eval_ao_and_grad(pt, atoms[a_idx][1], spline, l_type)
        
        # Density rho = P_uv * chi_u * chi_v
        rho[p] = chi @ dm @ chi
        # grad_rho = 2 * chi_u * P_uv * grad_chi_v
        grad_rho[p] = 2.0 * (chi @ dm @ g_chi)
        # Tau_total = 0.5 * P_uv * (grad_chi_u . grad_chi_v)
        tau_total[p] = 0.5 * np.trace(g_chi.T @ dm @ g_chi)

    # 2. Pauli Kinetic Energy (Trace - Bosonic Part)
    # This magnitude is numerically accurate and smooth.
    tau_vw = np.sum(grad_rho**2, axis=1) / (8.0 * rho + 1e-12)
    tau_pauli = np.maximum(tau_total - tau_vw, 0)
    
    # 3. Topological Direction (The "Curl Trick")
    # We find the direction by rotating the gradient of the Pauli energy.
    N = int(np.sqrt(n_pts))
    tau_grid = tau_pauli.reshape(N, N)
    
    # Numerical gradient of the ALREADY smooth scalar field
    gy, gx = np.gradient(tau_grid, dx_grid)
    
    # Rotate 90 degrees to get the direction of the flow lines
    vx_raw, vy_raw = -gy, gx
    
    # 4. Final Combination:
    # Magnitude = Exact Pauli Trace (Scalar)
    # Direction = Unit Vector from the Curl
    mag_dir = np.sqrt(vx_raw**2 + vy_raw**2) + 1e-16
    vx_final = (vx_raw / mag_dir) * tau_grid
    vy_final = (vy_raw / mag_dir) * tau_grid
    
    return rho.reshape(N, N), tau_grid, vx_final, vy_final

# ==============================================================================
# 4. SCF BACKEND (PYSCF)
# ==============================================================================

def run_pyscf_setup(name, basis_name):
    mol_dict = {
        'H2O': "O 0 0 0; H 0.757 0.586 0; H -0.757 0.586 0",
        'C2H4': "C 0 0 0.67; C 0 0 -0.67; H 0.92 0 1.23; H -0.92 0 1.23; H 0.92 0 -1.23; H -0.92 0 -1.23",
        'C2H2': "C 0 0 0.6; C 0 0 -0.6; H 0 0 1.6; H 0 0 -1.6"
    }
    mol = gto.M(atom=mol_dict[name], basis=basis_name)
    mf = scf.RHF(mol).run()
    dm = mf.make_rdm1()
    
    # Convert PySCF AOs to our B-Spline Basis Map
    basis_map = []
    r_samp = np.linspace(0, 10.0, 1000)
    for a_idx in range(mol.natm):
        symb = mol.atom_symbol(a_idx)
        for shell in mol._basis[symb]:
            l, exps, coeffs = shell[0], np.array(shell[1:])[:,0], np.array(shell[1:])[:,1:]
            for i in range(coeffs.shape[1]): # Per contracted Gaussian
                def r_func(r, l=l, e=exps, c=coeffs[:,i]):
                    return (r**l) * np.sum([ci * np.exp(-ei * r**2) for ei, ci in zip(e, c)], axis=0)
                spline = RadialSplineBasis(r_samp, r_func(r_samp))
                types = ['s'] if l==0 else ['px','py','pz']
                for t in types: basis_map.append((a_idx, t, spline))
                
    atoms = [(mol.atom_symbol(i), mol.atom_coord(i)) for i in range(mol.natm)]
    return dm, basis_map, atoms

# ==============================================================================
# 5. EXECUTION & VISUALIZATION
# ==============================================================================

def main():
    parser = argparse.ArgumentParser(description="Accurate Pauli Flow from Density Matrix")
    parser.add_argument('--mol',     default='C2H4', choices=['H2O', 'C2H4', 'C2H2'])
    parser.add_argument('--basis',   default='6-31g')
    parser.add_argument('--N',       type=int,   default=80, help="Grid resolution")
    parser.add_argument('--L',       type=float, default=4.0, help="Box size")
    parser.add_argument('--plane',   default='z', choices=['x','y','z'])
    args = parser.parse_args()

    # 1. Get SCF data
    dm, b_map, atoms = run_pyscf_setup(args.mol, args.basis)
    
    # 2. Setup Grid
    lin = np.linspace(-args.L, args.L, args.N)
    dx = lin[1] - lin[0]
    X, Y = np.meshgrid(lin, lin)
    coords = np.zeros((args.N**2, 3))
    
    # Define plane (z=0.15 to see Pi-system in Ethylene)
    z_off = 0.15 if args.mol == 'C2H4' and args.plane == 'z' else 0.0
    if args.plane == 'z': coords[:,0], coords[:,1], coords[:,2] = X.ravel(), Y.ravel(), z_off
    elif args.plane == 'y': coords[:,0], coords[:,2], coords[:,1] = X.ravel(), Y.ravel(), 0.0
    elif args.plane == 'x': coords[:,1], coords[:,2], coords[:,0] = X.ravel(), Y.ravel(), 0.0

    # 3. Compute Fields
    print(f"Computing Accurate Pauli Flow for {args.mol}...")
    rho, tau_p, vx, vy = compute_hybrid_flow(coords, atoms, b_map, dm, dx)

    # 4. Plot
    fig, ax = plt.subplots(figsize=(10, 8), facecolor='black')
    ax.set_facecolor('black')
    
    # Background: Pauli Kinetic Energy Density (Log scale for dynamic range)
    # This represents the "Trace" magnitude you wanted.
    im = ax.imshow(np.log1p(tau_p), extent=[-args.L, args.L, -args.L, args.L], 
                   origin='lower', cmap='magma', alpha=0.9, interpolation='bicubic')
    
    # Streamlines: Normalized for direction, but color/linewidth reflects magnitude
    # Direction is topological (stable), Magnitude is exact Trace.
    speed = np.sqrt(vx**2 + vy**2)
    lw = 0.5 + 3.0 * speed / (speed.max() + 1e-12)
    ax.streamplot(X, Y, vx, vy, color='cyan', linewidth=lw, density=1.8, arrowsize=1.5)

    # Atoms Overlay
    at_coords = np.array([a[1] for a in atoms])
    idx_map = {'z':(0,1), 'y':(0,2), 'x':(1,2)}
    ix, iy = idx_map[args.plane]
    ax.scatter(at_coords[:,ix], at_coords[:,iy], color='white', s=150, edgecolors='black', zorder=10)
    for i, a in enumerate(atoms):
        ax.text(at_coords[i,ix]+0.1, at_coords[i,iy]+0.1, a[0], color='white', fontweight='bold')

    ax.set_title(f"Physically Meaningful Pauli Flow: {args.mol} ({args.plane}-plane)\nMagnitude = Tr(T_Pauli), Direction = Curl(Tau_P)", color='white')
    plt.colorbar(im, ax=ax, label='log(1 + $\\tau_{Pauli}$)')
    plt.tight_layout()
    plt.show()

if __name__ == "__main__":
    main()