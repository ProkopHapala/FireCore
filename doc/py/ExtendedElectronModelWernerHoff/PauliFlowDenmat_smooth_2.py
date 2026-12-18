import numpy as np
import argparse
import matplotlib.pyplot as plt
from scipy.interpolate import make_interp_spline
from scipy import linalg

try:
    from pyscf import gto, scf
    HAS_PYSCF = True
except ImportError:
    HAS_PYSCF = False

# ==========================================
# 1. High-Accuracy Radial Splines
# ==========================================

class RadialSplineBasis:
    def __init__(self, r_grid, y_vals):
        self.r_max = r_grid[-1]
        # Cubic spline ensures C2 continuity (smooth 2nd derivatives)
        self.spline = make_interp_spline(r_grid, y_vals, k=3)
        self.dspline = self.spline.derivative()

    def eval(self, r):
        r_c = np.clip(r, 0, self.r_max)
        return self.spline(r_c), self.dspline(r_c)

# ==========================================
# 2. AO & Scalar Field Computation
# ==========================================

def eval_ao_and_grad(pos, atom_pos, spline, l_type):
    rel_pos = pos - atom_pos
    r2 = np.dot(rel_pos, rel_pos)
    r = np.sqrt(r2) + 1e-16
    R, dR = spline.eval(r)
    r_hat = rel_pos / r
    
    if l_type == 's':
        return R, dR * r_hat
    else:
        # p-orbitals: chi = (axis/r) * R. grad = e_axis*(R/r) + axis*(dR/r - R/r2)*r_hat
        ax_idx = {'px':0, 'py':1, 'pz':2}[l_type]
        ax_val = rel_pos[ax_idx]
        val = ax_val * (R / r)
        grad = np.zeros(3)
        grad[ax_idx] = R / r
        grad += ax_val * (dR/r - R/r2) * r_hat
        return val, grad

def compute_scalars(grid_pts, atoms, basis_map, dm):
    """
    Computes smooth Rho and Tau_Pauli fields using analytic basis gradients.
    """
    n_pts = len(grid_pts)
    rho = np.zeros(n_pts)
    tau_total = np.zeros(n_pts)
    grad_rho = np.zeros((n_pts, 3))
    
    # Pre-evaluate AOs for efficiency
    n_ao = len(basis_map)
    chi = np.zeros((n_pts, n_ao))
    g_chi = np.zeros((n_pts, n_ao, 3))

    for i, (a_idx, l_type, spline) in enumerate(basis_map):
        a_pos = atoms[a_idx][1]
        for p in range(n_pts):
            chi[p, i], g_chi[p, i, :] = eval_ao_and_grad(grid_pts[p], a_pos, spline, l_type)

    # Contract with Density Matrix
    for p in range(n_pts):
        P = dm
        c = chi[p]
        gc = g_chi[p] # (n_ao, 3)
        
        rho[p] = c @ P @ c
        # grad_rho = 2 * P_uv * chi_u * grad_chi_v
        grad_rho[p] = 2.0 * (c @ P @ gc)
        # tau_total = 0.5 * P_uv * (grad_chi_u . grad_chi_v)
        tau_total[p] = 0.5 * np.sum((gc.T @ P) * gc.T)

    # tau_vw = |grad_rho|^2 / (8 * rho)
    tau_vw = np.sum(grad_rho**2, axis=1) / (8.0 * rho + 1e-12)
    tau_p = np.maximum(tau_total - tau_vw, 0)
    
    return rho, tau_p

# ==========================================
# 3. SCF & Molecule Setup
# ==========================================

def get_mol(name):
    if name == 'H2O':
        return [('O', (0.,0.,0.)), ('H', (0.757, 0.586, 0.)), ('H', (-0.757, 0.586, 0.))]
    if name == 'C2H4':
        return [('C', (0,0,0.67)), ('C', (0,0,-0.67)), ('H', (0.92,0,1.23)), ('H', (-0.92,0,1.23)), ('H', (0.92,0,-1.23)), ('H', (-0.92,0,-1.23))]
    if name == 'C2H2':
        return [('C', (0,0,0.6)), ('C', (0,0,-0.6)), ('H', (0,0,1.6)), ('H', (0,0,-1.6))]

def run_scf(atoms, basis):
    mol = gto.M(atom=atoms, basis=basis)
    mf = scf.RHF(mol).run()
    dm = mf.make_rdm1()
    
    basis_map = []
    r_samp = np.linspace(0, 10.0, 1000)
    for a_idx in range(mol.natm):
        symb = mol.atom_symbol(a_idx)
        for shell in mol._basis[symb]:
            l, exps, coeffs = shell[0], np.array(shell[1:])[:,0], np.array(shell[1:])[:,1:]
            for i in range(coeffs.shape[1]): # For each contracted GTO
                def r_func(r, l=l, e=exps, c=coeffs[:,i]):
                    return (r**l) * np.sum([ci * np.exp(-ei * r**2) for ei, ci in zip(e, c)], axis=0)
                spline = RadialSplineBasis(r_samp, r_func(r_samp))
                tags = ['s'] if l==0 else ['px','py','pz']
                for t in tags: basis_map.append((a_idx, t, spline))
    return dm, basis_map

# ==========================================
# 4. Main & Visualization
# ==========================================

def main():
    p = argparse.ArgumentParser()
    p.add_argument('--mol',     default='C2H4', choices=['H2O', 'C2H4', 'C2H2'])
    p.add_argument('--basis',   default='6-31g')
    p.add_argument('--N',       type=int,   default=100)
    p.add_argument('--L',       type=float, default=4.0)
    p.add_argument('--planes',  default='z') # 'x,y,z'
    p.add_argument('--saveFig', default=None)
    args = p.parse_args()

    atoms = get_mol(args.mol)
    dm, b_map = run_scf(atoms, args.basis)
    
    planes = args.planes.split(',')
    fig, axes = plt.subplots(1, len(planes), figsize=(8*len(planes), 7), facecolor='black')
    if len(planes) == 1: axes = [axes]

    for ax, pl in zip(axes, planes):
        lin = np.linspace(-args.L, args.L, args.N)
        X, Y = np.meshgrid(lin, lin)
        
        # Grid setup for specific plane
        coords = np.zeros((args.N**2, 3))
        if pl == 'z': coords[:,0], coords[:,1], coords[:,2] = X.ravel(), Y.ravel(), 0.15 # Slice at Z=0.15
        elif pl == 'y': coords[:,0], coords[:,2], coords[:,1] = X.ravel(), Y.ravel(), 0.0
        elif pl == 'x': coords[:,1], coords[:,2], coords[:,0] = X.ravel(), Y.ravel(), 0.0

        print(f"Calculating {pl} plane...")
        rho, tau_p = compute_scalars(coords, atoms, b_map, dm)
        
        # --- THE TOPOLOGICAL TRICK ---
        # Reshape to grid
        tau_grid = tau_p.reshape(args.N, args.N)
        # Compute gradient of the scalar Pauli energy
        gy, gx = np.gradient(tau_grid, lin, lin)
        # Rotate 90 deg: Flow = (-dtau/dy, dtau/dx)
        Vx, Vy = -gy, gx
        
        # --- Plotting ---
        ax.set_facecolor('black')
        im = ax.imshow(np.log1p(tau_grid), extent=[-args.L,args.L,-args.L,args.L], 
                       origin='lower', cmap='magma', alpha=0.8)
        
        # Streamlines
        mag = np.sqrt(Vx**2 + Vy**2) + 1e-10
        lw = 0.5 + 2.0 * mag / mag.max()
        ax.streamplot(X, Y, Vx, Vy, color='cyan', linewidth=lw, density=1.5, arrowsize=1.2)
        
        # Atoms
        at_coords = np.array([a[1] for a in atoms])
        idx_map = {'z':(0,1), 'y':(0,2), 'x':(1,2)}
        ix, iy = idx_map[pl]
        ax.scatter(at_coords[:,ix], at_coords[:,iy], color='white', s=80, edgecolors='black', zorder=10)
        ax.set_title(f"Topological Pauli Flow: {args.mol} ({pl}-plane)", color='white')

    plt.tight_layout()
    if args.saveFig: plt.savefig(args.saveFig)
    else: plt.show()

if __name__ == "__main__":
    main()