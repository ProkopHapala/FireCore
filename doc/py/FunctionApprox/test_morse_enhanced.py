#!/usr/bin/env python3
"""
Test script for MorseCut_enhanced.py

This script demonstrates how to use the enhanced Morse potential approximations
with integrated plotting capabilities.
"""

import numpy as np
import matplotlib.pyplot as plt
from MorseCut_enhanced import (
    Morse, MorseCut_1, MorseCut_2, MorseCut_3, MorseCut_4,
    demo_all_approximations, demo_single_function
)

def main():
    print("Testing Morse Potential Approximations")
    print("=" * 40)
    
    # Test 1: Run comprehensive comparison
    print("\n1. Running comprehensive comparison...")
    demo_all_approximations()
    
    # Test 2: Test individual functions
    print("\n2. Testing individual approximations...")
    
    # Generate test data
    xs = np.linspace(0.5, 6.0, 100)
    
    # Test each approximation
    approximations = [
        ("Original Morse", Morse),
        ("Linear Approx (Cut-1)", MorseCut_1),
        ("Quadratic Approx (Cut-2)", MorseCut_2),
        ("Multi-scale Approx (Cut-3)", MorseCut_3),
        ("Inverse Approx (Cut-4)", MorseCut_4),
    ]
    
    print("\nApproximation comparison at r = 2.0 Å:")
    print("-" * 40)
    r_test = 2.0
    for name, func in approximations:
        E, F, _ = func(r_test)
        if hasattr(E, '__len__'):
            E_val = E[0] if len(E) > 0 else E
            F_val = F[0] if len(F) > 0 else F
        else:
            E_val = E
            F_val = F
        print(f"{name:25s}: E = {E_val:8.4f} eV, F = {F_val:8.4f} eV/Å")
    
    print("\n3. Demonstrating function list plotting...")
    
    # Create custom comparison with user-defined lists
    xs = np.linspace(0.5, 6.0, 200)
    
    # Define functions, colors, and labels
    functions = [Morse, MorseCut_1, MorseCut_2]
    labels = ["Original Morse", "Linear Cut", "Quadratic Cut"]
    colors = ['black', 'red', 'blue']
    
    # Evaluate all functions
    energies = []
    forces = []
    
    for func in functions:
        E, F, _ = func(xs)
        energies.append(E)
        forces.append(F)
    
    # Create plot
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8))
    
    for E, F, label, color in zip(energies, forces, labels, colors):
        ax1.plot(xs, E, label=label, color=color, linewidth=2)
        ax2.plot(xs, F, label=f'{label} (force)', color=color, linewidth=2)
    
    ax1.set_ylabel('Energy [eV]')
    ax1.set_title('Custom Function Comparison')
    ax1.legend()
    ax1.grid(True, alpha=0.3)
    ax1.set_xlim(0.5, 6.0)
    
    ax2.set_xlabel('Distance [Å]')
    ax2.set_ylabel('Force [eV/Å]')
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    ax2.set_xlim(0.5, 6.0)
    
    plt.tight_layout()
    plt.savefig('custom_comparison.png', dpi=150, bbox_inches='tight')
    plt.show()
    
    print("\nAll tests completed successfully!")
    print("Generated plots: morse_approximations.png and custom_comparison.png")

if __name__ == "__main__":
    main()
