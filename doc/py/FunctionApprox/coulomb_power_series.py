import numpy as np
import matplotlib.pyplot as plt

def reference_potential(r):
    """The exact 1/r potential."""
    # To avoid division by zero at r=0, we return a large value
    # for plotting purposes, but we will not plot r=0.
    with np.errstate(divide='ignore', invalid='ignore'):
        return 1/r

def approximate_potential(r, b, order_N):
    """
    Approximates 1/r using a power series of (1 - b*r)^k
    up to a given order N, with a finite cutoff at r = 1/b.
    
    Args:
        r (np.ndarray): Array of distances.
        b (float): The cutoff parameter, where cutoff_radius = 1/b.
        order_N (int): The highest power in the series expansion.
        
    Returns:
        np.ndarray: The approximated potential.
    """
    # The approximation is only valid for r <= 1/b
    cutoff_radius = 1/b
    
    # Create an array of the same shape as r, initialized to zero
    potential = np.zeros_like(r)
    
    # Calculate the sum of the series up to order_N
    # P_N(r) = b * Σ_{k=0 to N} (1 - b*r)^k
    sum_series = sum((1 - b * r)**k for k in range(order_N + 1))
    
    # Apply the approximation only within the cutoff radius
    mask = r <= cutoff_radius
    potential[mask] = b * sum_series[mask]
    
    return potential

# --- Parameters ---
# Define the cutoff radius. The approximation will be zero beyond this point.
r_cutoff = 5.0
# The parameter 'b' is the inverse of the cutoff radius.
b_param = 1 / r_cutoff

# Define the range of r values for plotting.
# Start from a small positive number to avoid division by zero in the 1/r function.
r_values = np.linspace(0.01, 8.0, 800)

# Orders of approximation to plot
orders = [0, 1, 2, 4, 8, 15]

# --- Plotting ---
plt.style.use('seaborn-v0_8-whitegrid')
fig, ax = plt.subplots(figsize=(12, 8))

# Plot the reference 1/r function
ax.plot(r_values, reference_potential(r_values), 'k--', lw=2.5, label='Reference: $1/r$')

# Plot the approximations for different orders
for N in orders:
    ax.plot(r_values, approximate_potential(r_values, b_param, N), lw=2,
            label=f'Approximation (N={N})')

# Add a vertical line to show the cutoff point
ax.axvline(x=r_cutoff, color='red', linestyle=':', lw=2, label=f'Cutoff $r_c = 1/b = {r_cutoff}$')

# --- Formatting the plot ---
ax.set_title('Approximating the $1/r$ Potential with a Finite Cutoff Power Series', fontsize=16)
ax.set_xlabel('Distance (r)', fontsize=12)
ax.set_ylabel('Potential V(r)', fontsize=12)
ax.legend(fontsize=10)
ax.set_ylim(-0.5, 4.0) # Set y-axis limits for better visualization
ax.set_xlim(0, 8.0)  # Set x-axis limits

plt.show()