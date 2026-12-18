#!/usr/bin/env python3
"""
Simple test of GPU gradient computation kernel.
Tests central difference gradient on sine potential.
"""

import sys
import os
import numpy as np

# Add FireCore to path
_THIS_DIR = os.path.dirname(os.path.abspath(__file__))
_ROOT = os.path.realpath(os.path.join(_THIS_DIR, '..', '..'))
if _ROOT not in sys.path:
    sys.path.insert(0, _ROOT)

from pyBall.OCL.AFM import AFMulator

def sin_potential(x, y, z):
    """E = sin(x) + sin(y) + sin(z)"""
    return np.sin(x) + np.sin(y) + np.sin(z)

def sin_gradient(x, y, z):
    """∇E = (cos(x), cos(y), cos(z))"""
    return np.cos(x), np.cos(y), np.cos(z)

def main():
    print("="*60)
    print("Simple GPU Gradient Kernel Test")
    print("="*60)
    
    # Initialize AFMulator
    print("\nInitializing AFMulator...")
    afmulator = AFMulator(nloc=8)
    
    # Create small test grid
    nx, ny, nz = 32, 32, 32
    step = 0.1
    origin = (0, 0, 0)
    
    print(f"\nTest grid: {nx}x{ny}x{nz}, step={step}")
    
    # Create grid
    x = np.arange(nx) * step + origin[0]
    y = np.arange(ny) * step + origin[1]
    z = np.arange(nz) * step + origin[2]
    X, Y, Z = np.meshgrid(x, y, z, indexing='ij')
    
    # Compute sine potential
    print("Computing sine potential...")
    E_field = sin_potential(X, Y, Z)
    
    # Compute analytical gradient
    print("Computing analytical gradient...")
    gx, gy, gz = sin_gradient(X, Y, Z)
    grads_analytical = np.stack([gx, gy, gz], axis=-1)
    
    # Compute GPU gradient
    print("Computing GPU gradient...")
    grads_gpu = afmulator.compute_gradient_cl(E_field, step, bAlloc=True)
    # grads_gpu is (nx, ny, nz, 4) with (Fx, Fy, Fz, E)
    # Force = -gradient, so gradients are negative of force components
    grads_gpu_f = -grads_gpu[:, :, :, :3]
    
    # Compute numpy gradient for reference
    print("Computing numpy gradient...")
    grads_numpy = np.stack([np.gradient(E_field, step, axis=i) for i in range(3)], axis=-1)
    
    # Compare results
    print("\n" + "="*60)
    print("Results Comparison")
    print("="*60)
    
    # GPU vs Analytical
    diff_gpu_ana = grads_gpu_f - grads_analytical
    print(f"\nGPU vs Analytical:")
    print(f"  Max abs error:  {np.max(np.abs(diff_gpu_ana)):.6e}")
    print(f"  Mean abs error: {np.mean(np.abs(diff_gpu_ana)):.6e}")
    print(f"  RMS error:      {np.sqrt(np.mean(diff_gpu_ana**2)):.6e}")
    
    # GPU vs Numpy
    diff_gpu_numpy = grads_gpu_f - grads_numpy
    print(f"\nGPU vs Numpy (central diff):")
    print(f"  Max abs error:  {np.max(np.abs(diff_gpu_numpy)):.6e}")
    print(f"  Mean abs error: {np.mean(np.abs(diff_gpu_numpy)):.6e}")
    print(f"  RMS error:      {np.sqrt(np.mean(diff_gpu_numpy**2)):.6e}")
    
    # Check some sample points
    cx, cy, cz = nx//2, ny//2, nz//2
    print(f"\nSample point at center ({cx},{cy},{cz}):")
    print(f"  Analytical: {grads_analytical[cx,cy,cz]}")
    print(f"  GPU:        {grads_gpu_f[cx,cy,cz]}")
    print(f"  Numpy:      {grads_numpy[cx,cy,cz]}")
    
    # Test passed if interior errors are small (exclude boundaries)
    # Boundaries have larger error due to CLAMP_TO_EDGE sampler
    interior_slice = slice(2, -2)
    diff_interior = diff_gpu_ana[interior_slice, interior_slice, interior_slice, :]
    max_error_interior = np.max(np.abs(diff_interior))
    mean_error_interior = np.mean(np.abs(diff_interior))
    
    print(f"\nInterior points (excluding 2-voxel boundary):")
    print(f"  Max abs error:  {max_error_interior:.6e}")
    print(f"  Mean abs error: {mean_error_interior:.6e}")
    
    if max_error_interior < 1e-3:
        print(f"\n✓ TEST PASSED: Interior max error {max_error_interior:.6e} < 1e-3")
    else:
        print(f"\n✗ TEST FAILED: Interior max error {max_error_interior:.6e} >= 1e-3")
    
    # Also show boundary error
    boundary_slice_x = (slice(0, 2), slice(None), slice(None), slice(None))
    boundary_error = np.max(np.abs(diff_gpu_ana[boundary_slice_x]))
    print(f"  Boundary error (expected larger): {boundary_error:.6e}")
    
    print("\n" + "="*60)
    print("Test completed!")
    print("="*60)

if __name__ == "__main__":
    main()
