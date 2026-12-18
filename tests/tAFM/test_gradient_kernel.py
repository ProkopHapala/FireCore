#!/usr/bin/env python3
"""
Test GPU gradient computation kernel against analytical potentials.
Tests central difference gradient on sin, cos, gaussian, and lorentzian potentials.
"""

import sys
import os
import numpy as np
import matplotlib.pyplot as plt

# Add FireCore to path
_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.realpath(os.path.join(_THIS_DIR, '..', '..'))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from pyBall.OCL.AFM import AFMulator

# ═══════════════════════════════════════════════════════════════════════════════
# Analytical Potentials and Their Gradients
# ═══════════════════════════════════════════════════════════════════════════════

def sin_potential(x, y, z):
    """E = sin(x) + sin(y) + sin(z)"""
    return np.sin(x) + np.sin(y) + np.sin(z)

def sin_gradient(x, y, z):
    """∇E = (cos(x), cos(y), cos(z))"""
    return np.cos(x), np.cos(y), np.cos(z)

def cos_potential(x, y, z):
    """E = cos(x) + cos(y) + cos(z)"""
    return np.cos(x) + np.cos(y) + np.cos(z)

def cos_gradient(x, y, z):
    """∇E = (-sin(x), -sin(y), -sin(z))"""
    return -np.sin(x), -np.sin(y), -np.sin(z)

def gaussian_potential(x, y, z, sigma=1.0):
    """E = exp(-(x²+y²+z²)/(2σ²))"""
    r2 = x*x + y*y + z*z
    return np.exp(-r2 / (2*sigma*sigma))

def gaussian_gradient(x, y, z, sigma=1.0):
    """∇E = -(x,y,z)/σ² * exp(-r²/(2σ²))"""
    r2 = x*x + y*y + z*z
    exp_val = np.exp(-r2 / (2*sigma*sigma))
    factor = -exp_val / (sigma*sigma)
    return factor*x, factor*y, factor*z

def lorentzian_potential(x, y, z, gamma=1.0):
    """E = 1 / (1 + (x²+y²+z²)/γ²)"""
    r2 = x*x + y*y + z*z
    return 1.0 / (1.0 + r2 / (gamma*gamma))

def lorentzian_gradient(x, y, z, gamma=1.0):
    """∇E = -2(x,y,z)/γ² / (1 + r²/γ²)²"""
    r2 = x*x + y*y + z*z
    denom = 1.0 + r2 / (gamma*gamma)
    factor = -2.0 / (gamma*gamma * denom * denom)
    return factor*x, factor*y, factor*z

# ═══════════════════════════════════════════════════════════════════════════════
# Test Infrastructure
# ═══════════════════════════════════════════════════════════════════════════════

def create_grid(nx, ny, nz, step, origin=(0, 0, 0)):
    """Create 3D grid for testing."""
    x = np.arange(nx) * step + origin[0]
    y = np.arange(ny) * step + origin[1]
    z = np.arange(nz) * step + origin[2]
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')
    return X, Y, Z, (x, y, z)

def compute_analytical_field(potential_func, X, Y, Z, **kwargs):
    """Compute potential field using analytical function."""
    return potential_func(X, Y, Z, **kwargs)

def compute_analytical_gradient(grad_func, X, Y, Z, **kwargs):
    """Compute gradient using analytical function."""
    gx, gy, gz = grad_func(X, Y, Z, **kwargs)
    return np.stack([gx, gy, gz], axis=-1)

def compute_numpy_gradient(field, step):
    """Compute gradient using numpy (central differences)."""
    grads = np.stack([np.gradient(field, step, axis=i) for i in range(3)], axis=-1)
    return grads

def test_gradient_kernel(afmulator, potential_func, grad_func, nx, ny, nz, step, 
                          origin=(0, 0, 0), potential_kwargs=None, verbose=True):
    """
    Test GPU gradient kernel against analytical solution.
    
    Returns dict with error metrics.
    """
    if potential_kwargs is None:
        potential_kwargs = {}
    
    # Create grid
    X, Y, Z, axes = create_grid(nx, ny, nz, step, origin)
    
    # Compute analytical field and gradient
    E_field = compute_analytical_field(potential_func, X, Y, Z, **potential_kwargs)
    grads_analytical = compute_analytical_gradient(grad_func, X, Y, Z, **potential_kwargs)
    
    # Compute GPU gradient
    grads_gpu = afmulator.compute_gradient_cl(E_field, step, bAlloc=True)
    # grads_gpu is (nx, ny, nz, 4) with (Fx, Fy, Fz, E)
    # Force = -gradient, so gradients are negative of force
    grads_gpu_f = -grads_gpu[:, :, :, :3]  # Extract force components and negate
    
    # Compute numpy gradient for reference
    grads_numpy = compute_numpy_gradient(E_field, step)
    
    # Compute errors
    def gradient_error_metrics(gpu, ref, name):
        diff = gpu - ref
        abs_error = np.abs(diff)
        rel_error = np.abs(diff / (np.abs(ref) + 1e-10))
        
        metrics = {
            f'{name}_max_abs_error': float(np.max(abs_error)),
            f'{name}_mean_abs_error': float(np.mean(abs_error)),
            f'{name}_max_rel_error': float(np.max(rel_error)),
            f'{name}_mean_rel_error': float(np.mean(rel_error)),
            f'{name}_l2_error': float(np.linalg.norm(diff)),
        }
        return metrics
    
    # Compare GPU vs Analytical
    metrics_vs_analytical = gradient_error_metrics(grads_gpu_f, grads_analytical, 'vs_analytical')
    
    # Compare GPU vs Numpy (should be identical since both use central differences)
    metrics_vs_numpy = gradient_error_metrics(grads_gpu_f, grads_numpy, 'vs_numpy')
    
    # Combine metrics
    all_metrics = {**metrics_vs_analytical, **metrics_vs_numpy}
    
    if verbose:
        print(f"\n{'='*60}")
        print(f"Test: {potential_func.__name__}")
        print(f"Grid: {nx}x{ny}x{nz}, step={step}, origin={origin}")
        print(f"{'='*60}")
        print(f"GPU vs Analytical:")
        print(f"  Max abs error:  {metrics_vs_analytical['vs_analytical_max_abs_error']:.6e}")
        print(f"  Mean abs error: {metrics_vs_analytical['vs_analytical_mean_abs_error']:.6e}")
        print(f"  Max rel error:  {metrics_vs_analytical['vs_analytical_max_rel_error']:.6e}")
        print(f"GPU vs Numpy:")
        print(f"  Max abs error:  {metrics_vs_numpy['vs_numpy_max_abs_error']:.6e}")
        print(f"  Mean abs error: {metrics_vs_numpy['vs_numpy_mean_abs_error']:.6e}")
    
    return all_metrics, grads_gpu_f, grads_analytical, grads_numpy, E_field, axes

def run_all_tests():
    """Run comprehensive test suite."""
    print("="*60)
    print("GPU Gradient Kernel Test Suite")
    print("="*60)
    
    # Initialize AFMulator
    print("\nInitializing AFMulator...")
    afmulator = AFMulator(nloc=8)
    
    # Test configurations: (nx, ny, nz, step, origin)
    test_configs = [
        # Small grids for quick testing
        (32, 32, 32, 0.1, (0, 0, 0)),
        (64, 64, 64, 0.1, (0, 0, 0)),
        # Different step sizes
        (64, 64, 64, 0.05, (0, 0, 0)),
        (64, 64, 64, 0.2, (0, 0, 0)),
        # Non-uniform grids
        (128, 64, 32, 0.1, (0, 0, 0)),
        # FFT-friendly dimensions (2,3,5 only)
        (60, 60, 48, 0.1, (0, 0, 0)),  # 60=2^2*3*5, 48=2^4*3
    ]
    
    results = []
    
    # Test 1: Sine potential
    print("\n" + "="*60)
    print("TEST 1: Sine Potential E = sin(x) + sin(y) + sin(z)")
    print("="*60)
    for nx, ny, nz, step, origin in test_configs[:3]:  # Test first 3 configs
        metrics, gpu, ana, numpy, field, axes = test_gradient_kernel(
            afmulator, sin_potential, sin_gradient, nx, ny, nz, step, origin
        )
        results.append({
            'potential': 'sine',
            'nx': nx, 'ny': ny, 'nz': nz, 'step': step,
            **metrics
        })
    
    # Test 2: Cosine potential
    print("\n" + "="*60)
    print("TEST 2: Cosine Potential E = cos(x) + cos(y) + cos(z)")
    print("="*60)
    for nx, ny, nz, step, origin in test_configs[:3]:
        metrics, gpu, ana, numpy, field, axes = test_gradient_kernel(
            afmulator, cos_potential, cos_gradient, nx, ny, nz, step, origin
        )
        results.append({
            'potential': 'cosine',
            'nx': nx, 'ny': ny, 'nz': nz, 'step': step,
            **metrics
        })
    
    # Test 3: Gaussian potential
    print("\n" + "="*60)
    print("TEST 3: Gaussian Potential E = exp(-r²/(2σ²))")
    print("="*60)
    for nx, ny, nz, step, origin in test_configs[:4]:
        # Center the gaussian at grid center
        origin = (nx*step/2, ny*step/2, nz*step/2)
        metrics, gpu, ana, numpy, field, axes = test_gradient_kernel(
            afmulator, gaussian_potential, gaussian_gradient, 
            nx, ny, nz, step, origin,
            potential_kwargs={'sigma': 1.0}
        )
        results.append({
            'potential': 'gaussian',
            'nx': nx, 'ny': ny, 'nz': nz, 'step': step,
            **metrics
        })
    
    # Test 4: Lorentzian potential
    print("\n" + "="*60)
    print("TEST 4: Lorentzian Potential E = 1/(1 + r²/γ²)")
    print("="*60)
    for nx, ny, nz, step, origin in test_configs[:3]:
        origin = (nx*step/2, ny*step/2, nz*step/2)
        metrics, gpu, ana, numpy, field, axes = test_gradient_kernel(
            afmulator, lorentzian_potential, lorentzian_gradient,
            nx, ny, nz, step, origin,
            potential_kwargs={'gamma': 1.0}
        )
        results.append({
            'potential': 'lorentzian',
            'nx': nx, 'ny': ny, 'nz': nz, 'step': step,
            **metrics
        })
    
    # Test 5: Step size convergence study
    print("\n" + "="*60)
    print("TEST 5: Convergence Study with Gaussian")
    print("="*60)
    steps = [0.4, 0.2, 0.1, 0.05, 0.025]
    convergence_results = []
    for step in steps:
        nx = ny = nz = 64
        origin = (nx*step/2, ny*step/2, nz*step/2)
        metrics, gpu, ana, numpy, field, axes = test_gradient_kernel(
            afmulator, gaussian_potential, gaussian_gradient,
            nx, ny, nz, step, origin,
            potential_kwargs={'sigma': 1.0},
            verbose=False
        )
        convergence_results.append({
            'step': step,
            'mean_abs_error': metrics['vs_analytical_mean_abs_error'],
            'max_abs_error': metrics['vs_analytical_max_abs_error']
        })
        print(f"  step={step:.4f}: mean_abs_error={metrics['vs_analytical_mean_abs_error']:.6e}")
    
    # Check O(h²) convergence
    print("\nConvergence rate check (should be ~2 for O(h²)):")
    for i in range(1, len(convergence_results)):
        ratio = convergence_results[i-1]['step'] / convergence_results[i]['step']
        error_ratio = convergence_results[i-1]['mean_abs_error'] / convergence_results[i]['mean_abs_error']
        order = np.log(error_ratio) / np.log(ratio)
        print(f"  {convergence_results[i-1]['step']:.4f} → {convergence_results[i]['step']:.4f}: "
              f"error ratio={error_ratio:.2f}, order={order:.2f}")
    
    # Summary
    print("\n" + "="*60)
    print("SUMMARY")
    print("="*60)
    
    df = []
    for r in results:
        df.append({
            'Potential': r['potential'],
            'Grid': f"{r['nx']}x{r['ny']}x{r['nz']}",
            'Step': f"{r['step']:.3f}",
            'Max Error (vs Analytical)': f"{r['vs_analytical_max_abs_error']:.6e}",
            'Mean Error (vs Analytical)': f"{r['vs_analytical_mean_abs_error']:.6e}",
        })
    
    import pandas as pd
    if len(df) > 0:
        summary_df = pd.DataFrame(df)
        print(summary_df.to_string(index=False))
    
    print("\n" + "="*60)
    print("All tests completed!")
    print("="*60)
    
    return results, convergence_results

if __name__ == "__main__":
    results, conv_results = run_all_tests()
