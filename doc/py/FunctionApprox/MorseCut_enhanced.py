"""
Enhanced Morse Potential Approximations with Polynomial Cutoffs

This module provides various polynomial approximations of the Morse potential,
explaining the mathematical logic behind each approach and providing integrated
plotting capabilities for visual comparison.

The approximations use polynomial functions of the form (x_*k)**n to replace
the exponential terms in the Morse potential, enabling efficient computation
while maintaining physical accuracy in the relevant range.
"""

import numpy as np
import matplotlib.pyplot as plt
import sys
import os

# Add current directory to path to import func_utils
sys.path.append(os.path.dirname(os.path.abspath(__file__)))
from func_utils import plot_func, plot1d

def Morse(r, Ei=0.1, Ri=1.4, b=1.6):
    e = np.exp(-b * (r - Ri))
    E =     Ei*(e*e - 2*e)
    F = 2*b*Ei*(e*e -   e)
    return E, F, e

def MorseCut_1(r, Ei=0.1, Ri=1.4, Rc=6.0, n=8):
    """
    Linear polynomial approximation (version 1).
    
    Logic: 
    Uses linear scaling (1-r/Rc) raised to power n to approximate the exponential decay. 
    The scaling factor k ensures the approximation matches the Morse potential at the equilibrium distance Ri.
    
    Mathematical form:
    e ≈ (k*(1-r/Rc))^n     where k = 1/(1-Ri/Rc)
    """
    r  = np.asarray(r)
    x_ = 1 - r/Rc
    k  = 1 / (1-Ri/Rc)
    e  = (x_*k)**n
    mask = r > Rc
    e = np.where(mask, 0, e)
    E =   Ei*(e*e - 2*e)
    F = 2*Ei*(e*e - e  )
    return E, F, e

def MorseCut_2(r, Ei=0.1, Ri=1.4, Rc=6.0, n=8):
    """
    Quadratic polynomial approximation (version 2).
    
    Logic: 
    Improves upon version 1 by using quadratic scaling (1-(r/Rc)^2)
    to better capture the curvature of the exponential function.
    
    Mathematical form:
    e ≈ (k*(1-(r/Rc)^2))^n     where k = 1/(1-(Ri/Rc)^2)
    """
    r = np.asarray(r)
    r2 = r * r
    x_ = 1 - (r2/(Rc*Rc))
    k  = 1 / (1 - (Ri/ Rc) ** 2)
    e = (x_ * k) ** n
    mask = r2 > (Rc * Rc)
    e    = np.where(mask, 0, e)
    E =   Ei*(e*e - 2*e )
    F = 2*Ei*(e*e - e   )
    return E, F, e

def MorseCut_3(r, Ei=0.1, Ri=1.4, Rc=6.0):
    """
    Multi-scale polynomial approximation (version 3).
    
    Logic: 
    Uses multiple length scales (Rc, 0.7*Ri, 2.0*Rc) to create
    a more sophisticated polynomial approximation that captures different
    aspects of the Morse potential shape.
    
    Mathematical form:
    E        = 35*Ei*x2*(x1^2)*(x3^16)
    where x1 = 1-(r^2/Rc^2), x2 = 1-(r^2/(0.7*Ri^2)), x3 = 1-(r^2/(2*Rc^2))
    
    """
    r = np.asarray(r)
    r2 = r * r
    x1 = 1 - (r2 / (Rc * Rc))
    x2 = 1 - (r2 / (0.7 * Ri * Ri))
    x3 = 1 - (r2 / (2.0 * Rc * Rc))
    mask = r2 > (Rc * Rc)
    x1   = np.where(mask, 0, x1)
    E    = 35 * Ei * x2 * (x1 ** 2) * (x3 ** 16)
    F    = np.zeros_like(r)  # Force not computed analytically
    return E, F, None

def MorseCut_4(r, Ei=0.1, Ri=1.4, Rc=6.0):
    """
    Inverse polynomial approximation (version 4).
    
    Logic: Uses inverse polynomial terms (1/r^2, 1/r^4) combined with
    cutoff functions to approximate the Morse potential. Inspired by
    Lennard-Jones potential form but adapted for Morse-like behavior.
    
    Mathematical form:
    E = 1.8*Ei*(x1^2)*x2
    where x1 = 1-(r^2/Rc^2), x2 = (1/r^4)^2 - 2*(1/r^4)
    
    Advantages: Captures long-range behavior well
    Limitations: Different functional form may not match short-range behavior
    """
    r = np.asarray(r)
    r2 = r * r
    x1 = 1 - (r2 / (Rc * Rc))
    ir2 = (Ri * Ri * 1.3) / r2
    ir4 = ((Ri * Ri * 1.05) / r2) ** 2
    x2 = ir4 * ir4 - 2 * ir4
    
    mask = r2 > (Rc * Rc)
    x1 = np.where(mask, 0, x1)
    
    E = 1.8 * Ei * (x1 ** 2) * x2
    F = np.zeros_like(r)  # Force not computed analytically
    return E, F, None

if __name__ == "__main__":
    xs = np.linspace(0.5, 6.0, 1000)
    
    # Define functions to plot
    functions = [
        (Morse,      {}, "Original Morse"),
        (MorseCut_1, {}, "Cut-1 (Linear)"),
        (MorseCut_2, {}, "Cut-2 (Quadratic)"),
        (MorseCut_3, {}, "Cut-3 (Multi-scale)"),
        (MorseCut_4, {}, "Cut-4 (Inverse)"),
    ]
    
    # Evaluate all functions
    ys = []
    dys = []
    labels = []
    colors = ['black', 'red', 'blue', 'green', 'orange', 'purple']
    
    for func, params, label in functions:
        E, F, _ = func(xs, **params)
        ys .append(E)
        dys.append(F)
        labels.append(label)
    
    # Create plot manually since plot1d has issues
    fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(10, 8))
    
    for i, (y, dy, label, color) in enumerate(zip(ys, dys, labels, colors)):
        ax1.plot(xs, y,  label=label, color=color, linewidth=2)
        ax2.plot(xs, dy, label=label, color=color, linewidth=2)
    
    # Customize plot appearance
    ax1.set_ylabel('Energy [eV]')
    ax1.set_title('Morse Potential Approximations Comparison')
    ax1.legend()
    ax1.grid(True, alpha=0.3)
    ax1.set_xlim(0.5, 6.0)
    ax1.set_ylim(-0.1, 0.1)
    
    #ax2.set_xlabel('Distance [Å]')
    ax2.set_ylabel('Force [eV/Å]')
    ax2.legend()
    ax2.grid(True, alpha=0.3)
    ax2.set_xlim(0.5, 6.0)
    ax2.set_ylim(-0.1, 0.1)
    
    plt.tight_layout()
    plt.savefig('morse_approximations.png', dpi=150, bbox_inches='tight')
    plt.show()

    

