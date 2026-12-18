#!/usr/bin/env python3
"""
Test: 2D Ewald via pyOpenCL folded-basis kernel.

Maps the analytical Ewald2D coefficients into the folded basis format
(cos(2π·kx·u)·cos(2π·ky·v)·exp(-α·(z-z0))) and evaluates using the
GPU getSurfFolded kernel. Compares with Python Ewald2D reference.

NOTE: The getSurfFolded kernel evaluates cos(kx*u)*cos(ky*v) products.
This is EXACT only for crystals with mirror symmetry in both u and v
directions (e.g., NaCl rock-salt). For structures where C(h,k) ≠ C(h,-k)
(like CaF2 fluorite with fractional site offsets), the sin·sin cross-terms
are missing and the representation is approximate. A full cos(G·ρ) kernel
variant would be needed for the general case.

Usage:
  python test_ewald_2d_ocl.py --xyz NaCl_1x1_L2.xyz [--n_harm 3] [--grid 100]
  python test_ewald_2d_ocl.py --xyz CaF2.xyz --method coscos --nu 4 --nv 4 --nz 8
"""

import sys, os, time
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import argparse

sys.path.insert(0, os.path.expanduser("~/git/FireCore"))

from pyBall.AtomicSystem import AtomicSystem
from pyBall.Ewald2D import Ewald2D, generate_G_vectors, compute_C_G, make_reciprocal_2d
from pyBall.OCL.MolecularDynamics import MolecularDynamics, FOLDED_BASIS_MAX, FOLDED_TYPES_MAX

# ============================================================
#  Map Ewald coefficients into folded basis
# ============================================================

def ewald_to_folded_basis(ew, n_harm=None, z_eval=None):
    """
    Convert Ewald2D vacuum-side coefficients into folded basis format.
    
    The vacuum potential above the slab is:
      φ(ρ,z) = Σ_{G≠0} C_G · cos(G·ρ) · exp(-|G|·z)
    
    For an orthogonal lattice a=(a,0), b=(0,b):
      G = (2π·h/a, 2π·k/b), so G·ρ = 2π·h·(x/a) + 2π·k·(y/b) = 2π(h·u + k·v)
    
    The folded basis uses: cos(2π·kx·u)·cos(2π·ky·v)·exp(-α·max(0,z-z0))
    
    For centrosymmetric structures, cos(G·ρ) = cos(2π(h·u + k·v)) which is NOT
    simply cos(2π·h·u)·cos(2π·k·v). However, we can use the identity:
      cos(A+B) = cos(A)·cos(B) - sin(A)·sin(B)
    
    So each G-vector contributes to BOTH a cos·cos and sin·sin term.
    Since the folded kernel only has cos basis, we use the 'orig' kernel with
    the full flat G-vector list: one basis per G, where each evaluates
    cos(2π·prm.x·u + 2π·prm.y·v) — but the kernel evaluates cos(2π·prm.x·u)*cos(2π·prm.y·v).
    
    For ORTHOGONAL lattices with inversion symmetry, we group G-vectors by |h|,|k|
    and the sin·sin terms cancel for pairs (h,k) and (-h,k) or (h,-k).
    The result simplifies to a pure cos·cos expansion.
    
    Returns:
        basis_params: (nbasis, 4) array — (kx, ky, alpha, z0)
        coeffs: (1, nbasis) array — expansion coefficients
    """
    if n_harm is None:
        n_harm = ew.n_harm
    
    z0 = ew.z_max  # reference z plane (topmost ion)
    
    # For orthogonal lattice, collect unique (|h|, |k|) pairs
    # C_G for G = h*b1 + k*b2, and C_G = C_{-G} (real structure factor)
    # cos(2π(h·u + k·v)) + cos(2π(-h·u - k·v)) = 2·cos(2π(h·u + k·v))
    # But cos(2π(h·u + k·v)) = cos(2π·h·u)·cos(2π·k·v) - sin(2π·h·u)·sin(2π·k·v)
    # For inversion-symmetric structures with orthogonal lattice:
    #   Σ over (h,k),(-h,-k),(h,-k),(-h,k) all contribute to cos·cos with coefficient sum
    
    # Strategy: Use the raw G-vector list. Each basis function will have:
    #   prm = (h, k, |G|, z0)  where the kernel evaluates cos(2π·h·u)·cos(2π·k·v)·exp(-|G|·(z-z0))
    # This is NOT the same as cos(G·ρ)·exp(-|G|z) unless h*k terms cancel.
    # 
    # Instead, let's group the (2n_harm+1)^2 - 1 G-vectors into unique positive (h,k) pairs
    # and compute the net coefficient for the cos(2π·h·u)·cos(2π·k·v) basis function.
    
    # Recompute structure factor for the shifted z-reference:
    # φ(u,v,z) = Σ_G C_G · cos(G·ρ) · exp(-|G|·z)
    # With z → z_above = z - z0:
    # φ(u,v,z_above) = Σ_G [C_G · exp(-|G|·z0)] · cos(G·ρ) · exp(-|G|·z_above)
    # Define C_G_shifted = C_G · exp(-|G|·z0) — BUT C_G already has exp(+|G|·z_i) built in
    # So C_G_shifted = (4π/(A|G|)) Σ_i q_i cos(G·ρ_i) exp(|G|(z_i - z0))
    #                = (4π/(A|G|)) Σ_i q_i cos(G·ρ_i) exp(-|G|(z0 - z_i))
    
    # For the folded basis with z0 reference, the kernel evaluates:
    #   cos(2π·kx·u)·cos(2π·ky·v)·exp(-alpha·max(0, z - z0))
    # where alpha = |G| and z0 = ew.z_max
    
    # So we need coefficient for each (kx, ky, alpha=|G|) basis function
    # that matches Σ_G C_G · cos(Gx·x + Gy·y) · exp(-|G|·z)
    
    # Rewrite in fractional: x = u·ax + v·bx, y = u·ay + v·by
    # G·ρ = Gx·(u·ax + v·bx) + Gy·(u·ay + v·by) = u·(Gx·ax + Gy·ay) + v·(Gx·bx + Gy·by)
    #      = u·(h·b1·a + k·b2·a) + v·(h·b1·b + k·b2·b)   [using G = h·b1 + k·b2]
    #      = u·(2π·h) + v·(2π·k)   [by reciprocal lattice property: bi·aj = 2π·δij]
    # So G·ρ = 2π·(h·u + k·v)  ALWAYS (regardless of lattice orthogonality)!
    
    # Now: cos(2π(h·u + k·v)) = cos(2π·h·u)·cos(2π·k·v) - sin(2π·h·u)·sin(2π·k·v)
    # For each G-vector, accumulate its contribution to the cos·cos and sin·sin parts.
    # Group by (|h|, |k|) symmetry:
    #   C(h,k) + C(-h,-k) + C(h,-k) + C(-h,k) → various combinations
    
    # Build lookup: (h,k) → C_G_shifted
    hs, ks, Gx, Gy, Gn = generate_G_vectors(ew.b1, ew.b2, n_harm)
    
    # Compute shifted C_G (with z0 as reference plane)
    # C_G_shifted = (4π/(A|G|)) Σ_i q_i cos(G·ρ_i) exp(-|G|·(z0 - z_i))
    Gdotr = Gx[:,None]*ew.rx[None,:] + Gy[:,None]*ew.ry[None,:]
    prefactor = 4*np.pi / (ew.area * Gn)
    C_shifted = prefactor * np.sum(ew.q[None,:] * np.cos(Gdotr) * np.exp(-Gn[:,None]*(z0 - ew.rz[None,:])), axis=1)
    
    # Build dictionary: (h,k) → index, C_shifted, |G|
    hk_to_idx = {}
    for ig in range(len(hs)):
        hk_to_idx[(int(hs[ig]), int(ks[ig]))] = (ig, C_shifted[ig], Gn[ig])
    
    # Now accumulate into cos·cos basis
    # cos(2π(h·u + k·v)) = cos(2π·h·u)·cos(2π·k·v) - sin(2π·h·u)·sin(2π·k·v)
    # For each unique (|h|, |k|) pair, sum contributions from all 4 sign variants:
    #   (h,k), (-h,-k), (h,-k), (-h,k)
    # C(h,k)·cos(2π(hu+kv)) + C(-h,-k)·cos(2π(-hu-kv)) + C(h,-k)·cos(2π(hu-kv)) + C(-h,k)·cos(2π(-hu+kv))
    # = [C(h,k)+C(-h,-k)]·cos(2πhu)cos(2πkv) - [C(h,k)+C(-h,-k)]·sin(2πhu)sin(2πkv)
    #   + [C(h,-k)+C(-h,k)]·cos(2πhu)cos(2πkv) + [C(h,-k)+C(-h,k)]·sin(2πhu)sin(2πkv)
    # cos·cos coeff = C(h,k)+C(-h,-k)+C(h,-k)+C(-h,k)
    # sin·sin coeff = -C(h,k)-C(-h,-k)+C(h,-k)+C(-h,k)
    
    # For centrosymmetric crystals: C(h,k) = C(-h,-k) (real structure factor with inversion)
    # Then cos·cos coeff = 2C(h,k) + 2C(h,-k)   for h>0, k>0
    #      sin·sin coeff = -2C(h,k) + 2C(h,-k) = 2(C(h,-k) - C(h,k))
    # The sin·sin term is generally NOT zero. The folded kernel can't represent it.
    # HOWEVER, for structures with mirror symmetry along both axes (like NaCl), 
    # C(h,k) = C(h,-k) and the sin·sin term vanishes.
    
    # General approach: just collect unique (h,k) with h≥0 and for each |G|:
    basis_params = []
    coeffs_list = []
    
    visited = set()
    for ig in range(len(hs)):
        h, k = int(hs[ig]), int(ks[ig])
        if (h, k) in visited:
            continue
        # Collect all symmetry-related pairs
        variants = [(h,k), (-h,-k), (h,-k), (-h,k)]
        cc_sum = 0.0  # cos·cos coefficient
        alpha = Gn[ig]
        for (hv, kv) in variants:
            if (hv, kv) in hk_to_idx and (hv, kv) not in visited:
                _, cv, _ = hk_to_idx[(hv, kv)]
                visited.add((hv, kv))
                # cos(2π(hv·u + kv·v)) = cos(2π|hv|·u)cos(2π|kv|·v)·sign_cc - sin·sin·sign_ss
                # Actually we need cos(2π·hv·u + 2π·kv·v) projected onto cos(2π·|h|·u)·cos(2π·|k|·v)
                # Better: just accumulate directly
                # cos(2π(hv·u + kv·v)) contribution to cos(2π·h·u)·cos(2π·k·v):
                # Use the fact that we build basis with kx=|h|, ky=|k|
                # and carefully handle signs
                cc_sum += cv
        
        # The basis function is cos(2π·|h|·u)·cos(2π·|k|·v)·exp(-alpha·(z-z0))
        # But we must be careful: the kernel uses kx,ky as the harmonic indices
        # and evaluates cos(2π·kx·u)·cos(2π·ky·v)
        # This means we need kx = h (can be negative? No, the kernel uses cos which is even)
        # cos(2π·(-h)·u) = cos(2π·h·u), so we can use |h|, |k|
        # But the net coefficient cc_sum already accounts for all variants
        
        if abs(cc_sum) < 1e-30:
            continue
        basis_params.append((abs(h), abs(k), alpha, z0))
        coeffs_list.append(cc_sum)
    
    # Deduplicate: multiple G-vectors can map to the same (|h|,|k|) but different |G|
    # Actually for orthogonal lattice they won't (each |h|,|k| has unique |G|)
    # But for non-orthogonal they might. Keep them separate (different alpha).
    
    basis_params = np.array(basis_params, dtype=np.float32)
    coeffs = np.array(coeffs_list, dtype=np.float32).reshape(1, -1)
    
    print(f"  Mapped {len(hs)} G-vectors to {len(coeffs_list)} folded basis functions")
    return basis_params, coeffs, z0


def ewald_to_folded_basis_direct(ew, n_harm=None):
    """
    Simpler direct mapping: one folded basis function per unique (|h|,|k|,|G|).
    
    For each G-vector pair (h,k) and (-h,-k), compute:
      net_coeff = C_G_shifted(h,k) + C_G_shifted(-h,-k)   [cos(2π(h·u+k·v)) = cos(2π(-h·u-k·v))]
    
    Then evaluate using Ewald2D at sample points and fit via least-squares to the
    cos(2π·kx·u)·cos(2π·ky·v)·exp(-alpha·(z-z0)) basis.
    
    This is the most robust approach — just use the Ewald potential as target
    and fit into the folded basis numerically (like the existing fit_folded_surface_basis).
    """
    if n_harm is None:
        n_harm = ew.n_harm
    
    z0 = ew.z_max
    
    # Build basis params: for each (kx, ky) pair with kx in [0..n_harm], ky in [-n_harm..n_harm]
    # and decay alpha = |G| = |kx*b1 + ky*b2|
    # The z-basis is a single exp(-|G|*(z-z0)) per G, which is the exact Ewald form
    basis_params = []
    hs_list, ks_list = [], []
    
    # Generate unique positive half of G-vectors (h >= 0, and if h==0 then k > 0)
    for h in range(0, n_harm+1):
        for k in range(-n_harm, n_harm+1):
            if h == 0 and k <= 0:
                continue
            G = h*ew.b1 + k*ew.b2
            Gmag = np.linalg.norm(G)
            if Gmag < 1e-12:
                continue
            basis_params.append((float(h), float(k), float(Gmag), float(z0)))
            hs_list.append(h)
            ks_list.append(k)
    
    basis_params = np.array(basis_params, dtype=np.float32)
    nbasis = len(basis_params)
    print(f"  Direct mapping: {nbasis} basis functions from n_harm={n_harm}")
    
    # Now compute coefficients by evaluating Ewald potential at sample points
    # and solving least-squares
    nu_samp = 32
    nz_samp = 16
    z_heights = np.linspace(z0 + 0.3, z0 + 5.0, nz_samp)
    
    us = np.linspace(0.0, 1.0, nu_samp, endpoint=False, dtype=np.float64)
    vs = np.linspace(0.0, 1.0, nu_samp, endpoint=False, dtype=np.float64)
    
    # Sample points in Cartesian
    xyz_list = []
    for z in z_heights:
        for v in vs:
            for u in us:
                x = u*ew.a_vec[0] + v*ew.b_vec[0]
                y = u*ew.a_vec[1] + v*ew.b_vec[1]
                xyz_list.append((x, y, z))
    xyz = np.array(xyz_list, dtype=np.float64)
    npts = len(xyz)
    
    # Evaluate reference potential (vectorized vacuum Ewald)
    # φ = Σ_G C_G cos(Gx·x + Gy·y) exp(-|G|·z)  [valid for z > z_max]
    X_ref = xyz[:, 0]; Y_ref = xyz[:, 1]; Z_ref = xyz[:, 2]
    hs_all, ks_all, Gx_all, Gy_all, Gn_all = generate_G_vectors(ew.b1, ew.b2, n_harm)
    C_all = compute_C_G(Gx_all, Gy_all, Gn_all, ew.rx, ew.ry, ew.rz, ew.q, ew.area)
    phase_ref = Gx_all[:, None]*X_ref[None, :] + Gy_all[:, None]*Y_ref[None, :]
    decay_ref = np.exp(-Gn_all[:, None]*Z_ref[None, :])
    phi_ref = np.sum(C_all[:, None] * np.cos(phase_ref) * decay_ref, axis=0)
    
    # Build basis matrix
    # Basis function i: cos(2π·hi·u + 2π·ki·v) · exp(-|Gi|·(z - z0))
    # where u,v are fractional: x = u·ax + v·bx ...
    # G·ρ = 2π(h·u + k·v) exactly (reciprocal lattice property)
    Phi = np.zeros((npts, nbasis), dtype=np.float64)
    for ib in range(nbasis):
        h = int(hs_list[ib])
        k = int(ks_list[ib])
        alpha = float(basis_params[ib, 2])
        for ip in range(npts):
            u = (xyz[ip,0]*ew.b_vec[1] - xyz[ip,1]*ew.b_vec[0]) / ew.area
            v = (-xyz[ip,0]*ew.a_vec[1] + xyz[ip,1]*ew.a_vec[0]) / ew.area
            phase = 2*np.pi*(h*u + k*v)
            decay = np.exp(-alpha * (xyz[ip,2] - z0))
            Phi[ip, ib] = np.cos(phase) * decay
    
    # Also include (h,k) and (-h,-k) since cos(θ) = cos(-θ), they are the same basis
    # But (h,-k) is a DIFFERENT basis function. We handle the positive-half set only,
    # and the full sum uses pairs: basis(h,k) represents cos(G·ρ) for G and -G combined.
    # Each such pair contributes factor 2 to the coefficient.
    
    # Solve least-squares (no weights needed since Ewald is exact)
    S, residuals, rank, sv = np.linalg.lstsq(Phi, phi_ref, rcond=None)
    
    coeffs = S.astype(np.float32).reshape(1, -1)
    
    # Verify fit quality
    phi_fit = Phi @ S
    err = np.max(np.abs(phi_fit - phi_ref))
    print(f"  Fit quality: max|err| = {err:.2e}, nbasis={nbasis}, npts={npts}")
    
    return basis_params, coeffs, z0


def ewald_to_folded_basis_coscos(ew, nu=4, nv=4, nz=8, z_range=None):
    """
    Fit the Ewald vacuum potential into cos(2π·kx·u)·cos(2π·ky·v)·exp(-α·(z-z0))
    basis — exactly the form used by the GPU getSurfFolded kernel.
    
    Uses the standard folded basis parametrization:
      kx = 0,1,...,nu-1
      ky = 0,1,...,nv-1  
      α  = z_scale * (1, 2, ..., nz)  [geometric decay rates]
    
    Fits via least-squares against the Ewald vacuum potential.
    """
    if z_range is None:
        z_range = (ew.z_max + 0.2, ew.z_max + 6.0)
    z0 = float(z_range[0])
    z_scale = 1.0 / max(1e-6, float(z_range[1] - z_range[0]))
    
    # Build basis params (same layout as MolecularDynamics._build_folded_basis_params)
    alphas = z_scale * (1.0 + np.arange(nz, dtype=np.float32))
    basis_params = []
    for iu in range(nu):
        for iv in range(nv):
            for az in alphas:
                basis_params.append((float(iu), float(iv), float(az), z0))
    basis_params = np.array(basis_params, dtype=np.float32)
    nbasis = len(basis_params)
    print(f"  cos·cos basis: nu={nu} nv={nv} nz={nz} → nbasis={nbasis}")
    
    # Sample grid for fitting
    nu_samp, nv_samp, nz_samp = 24, 24, 20
    us = np.linspace(0.0, 1.0, nu_samp, endpoint=False)
    vs = np.linspace(0.0, 1.0, nv_samp, endpoint=False)
    zs = np.linspace(float(z_range[0]), float(z_range[1]), nz_samp)
    
    # Build sample coords
    xyz_list = []
    for z in zs:
        for v in vs:
            for u in us:
                x = u*ew.a_vec[0] + v*ew.b_vec[0]
                y = u*ew.a_vec[1] + v*ew.b_vec[1]
                xyz_list.append((x, y, z))
    xyz = np.array(xyz_list, dtype=np.float64)
    npts = len(xyz)
    
    # Reference Ewald potential (vectorized vacuum formula)
    X_s, Y_s, Z_s = xyz[:,0], xyz[:,1], xyz[:,2]
    phase_s = ew.Gx[:, None]*X_s[None,:] + ew.Gy[:, None]*Y_s[None,:]  # (N_G, npts)
    decay_s = np.exp(-ew.Gn[:, None]*Z_s[None,:])                       # (N_G, npts)
    phi_ref = np.sum(ew.C_G[:, None] * np.cos(phase_s) * decay_s, axis=0)
    
    # Build basis matrix: Phi[ip, ib] = cos(2π·kx·u) · cos(2π·ky·v) · exp(-α·(z-z0))
    # Convert xyz to fractional
    area = abs(ew.a_vec[0]*ew.b_vec[1] - ew.a_vec[1]*ew.b_vec[0])
    det = ew.a_vec[0]*ew.b_vec[1] - ew.a_vec[1]*ew.b_vec[0]
    inv = np.array([[ew.b_vec[1], -ew.b_vec[0]], [-ew.a_vec[1], ew.a_vec[0]]]) / det
    uv = (inv @ xyz[:,:2].T).T  # (npts, 2)
    u_arr = uv[:,0] - np.floor(uv[:,0])
    v_arr = uv[:,1] - np.floor(uv[:,1])
    z_arr = xyz[:,2]
    
    ku = basis_params[:, 0].astype(np.float64)  # (nbasis,)
    kv = basis_params[:, 1].astype(np.float64)
    az = basis_params[:, 2].astype(np.float64)
    z0s = basis_params[:, 3].astype(np.float64)
    
    bx = np.cos(2*np.pi * ku[None,:] * u_arr[:,None])  # (npts, nbasis)
    by = np.cos(2*np.pi * kv[None,:] * v_arr[:,None])
    bz = np.exp(-az[None,:] * np.maximum(0.0, z_arr[:,None] - z0s[None,:]))
    Phi = bx * by * bz  # (npts, nbasis)
    
    # Least-squares fit
    S, residuals, rank, sv = np.linalg.lstsq(Phi, phi_ref, rcond=None)
    coeffs = S.astype(np.float32).reshape(1, -1)
    
    # Quality check
    phi_fit = Phi @ S
    err = np.max(np.abs(phi_fit - phi_ref))
    rmse = np.sqrt(np.mean((phi_fit - phi_ref)**2))
    print(f"  Fit quality: max|err|={err:.2e}, rmse={rmse:.2e}")
    
    return basis_params, coeffs, z0


def eval_folded_python(basis_params, coeffs, a_vec, b_vec, xyz):
    """Evaluate folded basis potential in Python for reference.
    
    basis_params: (nbasis, 4) — (kx, ky, alpha, z0)
    coeffs: (1, nbasis)
    xyz: (npts, 3) — Cartesian coordinates
    """
    a_vec = np.asarray(a_vec, dtype=np.float64)
    b_vec = np.asarray(b_vec, dtype=np.float64)
    area = abs(a_vec[0]*b_vec[1] - a_vec[1]*b_vec[0])
    
    # Convert to fractional
    det = a_vec[0]*b_vec[1] - a_vec[1]*b_vec[0]
    inv = np.array([[b_vec[1], -b_vec[0]], [-a_vec[1], a_vec[0]]]) / det
    
    nbasis = len(basis_params)
    npts = len(xyz)
    phi = np.zeros(npts, dtype=np.float64)
    
    c = np.asarray(coeffs, dtype=np.float64).ravel()
    
    for ip in range(npts):
        uv = inv @ xyz[ip, :2]
        u = uv[0] - np.floor(uv[0])
        v = uv[1] - np.floor(uv[1])
        z = xyz[ip, 2]
        
        for ib in range(nbasis):
            kx = basis_params[ib, 0]
            ky = basis_params[ib, 1]
            alpha = basis_params[ib, 2]
            z0 = basis_params[ib, 3]
            
            bx = np.cos(2*np.pi*kx*u)
            by = np.cos(2*np.pi*ky*v)
            dz = max(0.0, z - z0)
            bz = np.exp(-alpha * dz)
            phi[ip] += c[ib] * bx * by * bz
    
    return phi


def eval_folded_ocl(md, basis_params, coeffs, a_vec, b_vec, z0, xyz, kernel_kind='harmonics'):
    """Evaluate folded basis using GPU getSurfFolded kernel.
    
    Sets up the MolecularDynamics instance with the given basis and coefficients,
    then evaluates at the given xyz points treated as single-atom rigid molecules.
    """
    # The trick: we use a single "probe atom" at each xyz position.
    # The kernel evaluates the folded potential at the atom position.
    # We batch all points as separate "systems" in the rigid molecule framework.
    
    xyz = np.asarray(xyz, dtype=np.float32)
    npts = len(xyz)
    
    # Upload coefficients and basis
    nbasis = len(basis_params)
    ntypes = 1
    
    # Pack into folded_params format expected by _set_folded_coefficients
    # For 'orig' kernel: basis_params directly, coeffs flat
    # For 'harmonics'/'workgroup': need (nu, nv, nz) tensor factorization
    # Since Ewald basis is NOT a regular tensor product (each G has unique alpha),
    # we MUST use the 'orig' kernel
    
    md.set_folded_kernel_kind('orig')
    
    # Manually set folded_params
    md.folded_params = {
        'basis_params': basis_params,
        'coeffs': coeffs,
        'coeff_sets': {'coulomb': coeffs},
        'atom_type_ids': np.zeros(1, dtype=np.int32),
        'unique_REQs': np.array([[1.7, 0.0, 0.0, 0.0]], dtype=np.float32),
        'basis_lvec2d': np.zeros((3,4), dtype=np.float32),
        'nu': nbasis, 'nv': 1, 'nz': 1,
        'z_range': (float(z0), float(z0) + 10.0),
    }
    
    # Set lattice vectors for the kernel
    a_vec = np.asarray(a_vec, dtype=np.float32)
    b_vec = np.asarray(b_vec, dtype=np.float32)
    md.kernel_params['folded_lvec2d'] = np.array([a_vec[0], b_vec[0], a_vec[1], b_vec[1]], dtype=np.float32)
    
    # Upload basis and coefficients
    md._set_folded_coefficients(coeffs)
    
    # Evaluate at points using rigid transforms
    # Each transform: 3x4 matrix [R | t], with R=identity, t=xyz
    transforms = np.zeros((npts, 3, 4), dtype=np.float32)
    transforms[:, 0, 0] = 1.0
    transforms[:, 1, 1] = 1.0
    transforms[:, 2, 2] = 1.0
    transforms[:, :, 3] = xyz
    
    result = md.eval_rigid_getSurfFolded(transforms.reshape(-1, 12), chunk_size=md.nSystems, component='coulomb')
    return np.asarray(result['total'], dtype=np.float64)


# ============================================================
#  MAIN
# ============================================================

if __name__ == "__main__":
    parser = argparse.ArgumentParser(description="2D Ewald via pyOpenCL folded-basis test")
    parser.add_argument("--xyz",    type=str, required=True, help="Path to .xyz file")
    parser.add_argument("--n_harm", type=int, default=3,     help="G-vector half-width (default: 3)")
    parser.add_argument("--grid",   type=int, default=50,    help="Grid resolution (default: 50)")
    parser.add_argument("--nSystems", type=int, default=4096, help="Max GPU batch size (default: 4096)")
    parser.add_argument("--method", type=str, default='direct', choices=['direct', 'coscos'], help="Basis mapping method: 'direct' (exact G-vectors) or 'coscos' (fitted cos·cos tensor)")
    parser.add_argument("--nu",     type=int, default=4,     help="coscos method: harmonics in u (default: 4)")
    parser.add_argument("--nv",     type=int, default=4,     help="coscos method: harmonics in v (default: 4)")
    parser.add_argument("--nz",     type=int, default=8,     help="coscos method: z-decay terms (default: 8)")
    parser.add_argument("--noPlot", action="store_true",     help="Skip plt.show()")
    args = parser.parse_args()

    # --- Load system ---
    sys_at = AtomicSystem(fname=args.xyz)
    assert sys_at.lvec is not None, f"No lattice vectors found in {args.xyz}"
    assert sys_at.qs   is not None, f"No charges found in {args.xyz}"
    prefix = os.path.splitext(os.path.basename(args.xyz))[0]

    # --- Build Ewald2D reference ---
    ew = Ewald2D.from_AtomicSystem(sys_at, n_harm=args.n_harm)
    ew.print_info()

    # --- Map Ewald to folded basis ---
    print(f"\n--- Fitting Ewald coefficients to folded basis (method={args.method}) ---")
    if args.method == 'direct':
        basis_params, coeffs, z0 = ewald_to_folded_basis_direct(ew, n_harm=args.n_harm)
    else:
        basis_params, coeffs, z0 = ewald_to_folded_basis_coscos(ew, nu=args.nu, nv=args.nv, nz=args.nz)
    print(f"  z0 (reference plane) = {z0:.4f}")
    print(f"  basis_params shape = {basis_params.shape}")
    print(f"  coeffs shape = {coeffs.shape}")
    print(f"  coeffs range = [{coeffs.min():.6f}, {coeffs.max():.6f}]")
    
    nbasis = len(basis_params)
    if nbasis > FOLDED_BASIS_MAX:
        print(f"WARNING: nbasis={nbasis} > FOLDED_BASIS_MAX={FOLDED_BASIS_MAX}, truncating")
        basis_params = basis_params[:FOLDED_BASIS_MAX]
        coeffs = coeffs[:, :FOLDED_BASIS_MAX]
        nbasis = FOLDED_BASIS_MAX

    # --- Generate test points ---
    Ng = args.grid
    z_test = z0 + 1.5  # 1.5 Å above top ion layer
    us = np.linspace(0.0, 1.0, Ng, endpoint=False, dtype=np.float64)
    vs = np.linspace(0.0, 1.0, Ng, endpoint=False, dtype=np.float64)
    U, V = np.meshgrid(us, vs)
    X_test = U*ew.a_vec[0] + V*ew.b_vec[0]
    Y_test = U*ew.a_vec[1] + V*ew.b_vec[1]
    Z_test = np.full_like(X_test, z_test)
    xyz_flat = np.column_stack([X_test.ravel(), Y_test.ravel(), Z_test.ravel()]).astype(np.float32)
    npts = len(xyz_flat)
    print(f"\n--- Evaluating at {npts} grid points (z = {z_test:.2f} Å) ---")

    # --- Python Ewald2D reference (vectorized vacuum formula) ---
    t0 = time.perf_counter()
    # Use fast vacuum evaluation: φ = Σ_G C_G cos(Gx·x + Gy·y) exp(-|G|z)
    # This is valid for z > z_max (we're evaluating above the slab)
    X_flat = xyz_flat[:, 0].astype(np.float64)
    Y_flat = xyz_flat[:, 1].astype(np.float64)
    Z_flat = xyz_flat[:, 2].astype(np.float64)
    phase = ew.Gx[:, None]*X_flat[None, :] + ew.Gy[:, None]*Y_flat[None, :]  # (N_G, npts)
    decay = np.exp(-ew.Gn[:, None] * Z_flat[None, :])                         # (N_G, npts)
    phi_ewald = np.sum(ew.C_G[:, None] * np.cos(phase) * decay, axis=0)       # (npts,)
    t_ewald = time.perf_counter() - t0
    print(f"  Python Ewald2D (vectorized): {t_ewald:.3f} s")

    # --- Python folded-basis reference ---
    t0 = time.perf_counter()
    phi_folded_py = eval_folded_python(basis_params, coeffs, ew.a_vec, ew.b_vec, xyz_flat)
    t_folded_py = time.perf_counter() - t0
    print(f"  Python folded:  {t_folded_py:.3f} s")

    err_py = np.max(np.abs(phi_folded_py - phi_ewald))
    print(f"  max|folded_py - ewald| = {err_py:.2e}")

    # --- GPU OpenCL evaluation ---
    print("\n--- GPU (pyOpenCL) evaluation ---")
    t0 = time.perf_counter()
    
    # Initialize MolecularDynamics with single-atom probe
    md = MolecularDynamics(nloc=32, debug_build_options='-DDBG_UFF=0')
    probe_apos = np.zeros((1, 3), dtype=np.float32)
    probe_REQ = np.array([[1.7, 0.0, 0.0, 0.0]], dtype=np.float32)
    md.init_rigid_molecule_batch(probe_apos, probe_REQ, nSystems=min(npts, args.nSystems))
    
    t_init = time.perf_counter() - t0
    print(f"  GPU init: {t_init:.3f} s")
    
    t0 = time.perf_counter()
    phi_ocl = eval_folded_ocl(md, basis_params, coeffs, ew.a_vec, ew.b_vec, z0, xyz_flat)
    t_ocl = time.perf_counter() - t0
    print(f"  GPU eval: {t_ocl:.3f} s")
    
    err_ocl = np.max(np.abs(phi_ocl - phi_ewald))
    err_ocl_vs_py = np.max(np.abs(phi_ocl - phi_folded_py))
    print(f"  max|GPU - ewald|     = {err_ocl:.2e}")
    print(f"  max|GPU - folded_py| = {err_ocl_vs_py:.2e}")
    print(f"  Speedup GPU vs Python Ewald: {t_ewald/max(t_ocl, 1e-9):.1f}x")

    # --- Z-scan comparison ---
    print("\n--- Z-scan comparison ---")
    z_scan = np.linspace(z0 + 0.3, z0 + 5.0, 60, dtype=np.float32)
    x_scan, y_scan = 0.0, 0.0
    xyz_zscan = np.column_stack([np.full_like(z_scan, x_scan), np.full_like(z_scan, y_scan), z_scan])
    
    # Vectorized vacuum Ewald for z-scan
    phase_z = ew.Gx * x_scan + ew.Gy * y_scan  # (N_G,)
    decay_z = np.exp(-ew.Gn[:, None] * z_scan[None, :].astype(np.float64))  # (N_G, nz)
    phi_ewald_z = np.sum(ew.C_G[:, None] * np.cos(phase_z[:, None]) * decay_z, axis=0)
    phi_folded_z = eval_folded_python(basis_params, coeffs, ew.a_vec, ew.b_vec, xyz_zscan)
    phi_ocl_z = eval_folded_ocl(md, basis_params, coeffs, ew.a_vec, ew.b_vec, z0, xyz_zscan)
    
    print(f"  z-scan max|folded_py - ewald| = {np.max(np.abs(phi_folded_z - phi_ewald_z)):.2e}")
    print(f"  z-scan max|GPU - ewald|       = {np.max(np.abs(phi_ocl_z - phi_ewald_z)):.2e}")
    print(f"  z-scan max|GPU - folded_py|   = {np.max(np.abs(phi_ocl_z - phi_folded_z)):.2e}")

    # --- Plots ---
    phi_ewald_2d = phi_ewald.reshape(Ng, Ng)
    phi_folded_2d = phi_folded_py.reshape(Ng, Ng)
    phi_ocl_2d = phi_ocl.reshape(Ng, Ng)
    extent = [0, ew.Lx, 0, ew.Ly]

    fig, axes = plt.subplots(2, 3, figsize=(15, 10))
    
    vmax = np.max(np.abs(phi_ewald_2d))
    if vmax == 0: vmax = 1.0
    
    im0 = axes[0,0].imshow(phi_ewald_2d, extent=extent, origin='lower', cmap='RdBu_r', vmin=-vmax, vmax=vmax)
    axes[0,0].set_title(f'Ewald2D (Python)\nz={z_test:.2f} Å'); axes[0,0].set_xlabel('x'); axes[0,0].set_ylabel('y')
    plt.colorbar(im0, ax=axes[0,0])
    
    im1 = axes[0,1].imshow(phi_folded_2d, extent=extent, origin='lower', cmap='RdBu_r', vmin=-vmax, vmax=vmax)
    axes[0,1].set_title(f'Folded basis (Python)\n{nbasis} terms'); axes[0,1].set_xlabel('x')
    plt.colorbar(im1, ax=axes[0,1])
    
    im2 = axes[0,2].imshow(phi_ocl_2d, extent=extent, origin='lower', cmap='RdBu_r', vmin=-vmax, vmax=vmax)
    axes[0,2].set_title(f'Folded basis (GPU)\n{nbasis} terms'); axes[0,2].set_xlabel('x')
    plt.colorbar(im2, ax=axes[0,2])
    
    # Error maps
    err_map_py = phi_folded_2d - phi_ewald_2d
    err_map_ocl = phi_ocl_2d - phi_ewald_2d
    emax = max(np.max(np.abs(err_map_py)), np.max(np.abs(err_map_ocl)))
    if emax == 0: emax = 1.0
    
    im3 = axes[1,0].imshow(err_map_py, extent=extent, origin='lower', cmap='RdBu_r', vmin=-emax, vmax=emax)
    axes[1,0].set_title(f'Error: folded_py - ewald\nmax={np.max(np.abs(err_map_py)):.2e}'); axes[1,0].set_xlabel('x'); axes[1,0].set_ylabel('y')
    plt.colorbar(im3, ax=axes[1,0])
    
    im4 = axes[1,1].imshow(err_map_ocl, extent=extent, origin='lower', cmap='RdBu_r', vmin=-emax, vmax=emax)
    axes[1,1].set_title(f'Error: GPU - ewald\nmax={np.max(np.abs(err_map_ocl)):.2e}'); axes[1,1].set_xlabel('x')
    plt.colorbar(im4, ax=axes[1,1])
    
    # Z-scan plot
    axes[1,2].plot(z_scan, phi_ewald_z, 'k-', lw=2, label='Ewald2D')
    axes[1,2].plot(z_scan, phi_folded_z, 'r--', lw=1.5, label='Folded (Python)')
    axes[1,2].plot(z_scan, phi_ocl_z, 'b:', lw=1.5, label='Folded (GPU)')
    axes[1,2].set_xlabel('z (Å)'); axes[1,2].set_ylabel('φ (e/Å)')
    axes[1,2].set_title(f'Z-scan at ({x_scan},{y_scan})'); axes[1,2].legend(); axes[1,2].grid(True, alpha=0.3)
    
    fig.suptitle(f'{prefix}: Ewald2D vs GPU folded basis (n_harm={args.n_harm}, nbasis={nbasis})', fontsize=13)
    fig.tight_layout()
    fig.savefig(f'{prefix}_ewald_ocl_comparison.png', dpi=150)
    print(f"\nSaved {prefix}_ewald_ocl_comparison.png")
    
    if not args.noPlot:
        plt.show()
    
    print("\n=== Summary ===")
    print(f"  n_harm={args.n_harm}, N_G={ew.N_G}, nbasis={nbasis}")
    print(f"  Fit error (folded vs Ewald): {err_py:.2e}")
    print(f"  GPU error (GPU vs Ewald):    {err_ocl:.2e}")
    print(f"  GPU vs Python folded:        {err_ocl_vs_py:.2e}")
    print(f"  Timing: Ewald={t_ewald:.3f}s, Folded_py={t_folded_py:.3f}s, GPU={t_ocl:.3f}s")
    print("Done.")
