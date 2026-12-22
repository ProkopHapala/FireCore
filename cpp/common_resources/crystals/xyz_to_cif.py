#!/usr/bin/env python3
"""
Convert XYZ with lattice vectors to CIF format for VESTA visualization.
"""

import sys
import os
import numpy as np

def read_xyz_with_lattice(filepath):
    """Read .xyz file with lattice vectors in comment line."""
    with open(filepath, 'r') as f:
        lines = f.readlines()
    
    n_atoms = int(lines[0].strip())
    
    # Parse lattice vectors from comment line
    comment = lines[1].strip()
    if comment.startswith('lvs'):
        parts = comment.split()
        lattice = np.array([
            [float(parts[1]), float(parts[2]), float(parts[3])],
            [float(parts[4]), float(parts[5]), float(parts[6])],
            [float(parts[7]), float(parts[8]), float(parts[9])]
        ])
    else:
        raise ValueError("No lattice vectors found in comment line (expected 'lvs ...')")
    
    # Read atom positions
    elements = []
    positions = []
    for i in range(2, 2 + n_atoms):
        parts = lines[i].strip().split()
        elem = parts[0]
        pos = np.array([float(parts[1]), float(parts[2]), float(parts[3])])
        elements.append(elem)
        positions.append(pos)
    
    return lattice, elements, np.array(positions)

def compute_cell_parameters(lattice):
    """Compute cell lengths and angles from lattice vectors."""
    a = np.linalg.norm(lattice[0])
    b = np.linalg.norm(lattice[1])
    c = np.linalg.norm(lattice[2])
    
    # Angles in degrees
    alpha = np.arccos(np.dot(lattice[1], lattice[2]) / (b * c)) * 180 / np.pi
    beta = np.arccos(np.dot(lattice[0], lattice[2]) / (a * c)) * 180 / np.pi
    gamma = np.arccos(np.dot(lattice[0], lattice[1]) / (a * b)) * 180 / np.pi
    
    return a, b, c, alpha, beta, gamma

def cartesian_to_fractional(cartesian, lattice):
    """Convert Cartesian to fractional coordinates."""
    inv_lattice = np.linalg.inv(lattice)
    frac = cartesian @ inv_lattice.T
    return frac

def write_cif(filepath, lattice, elements, positions):
    """Write CIF file."""
    a, b, c, alpha, beta, gamma = compute_cell_parameters(lattice)
    
    # Convert to fractional coordinates
    frac = cartesian_to_fractional(positions, lattice)
    frac = frac % 1.0  # Wrap to [0,1)
    
    with open(filepath, 'w') as f:
        f.write("data_generated\n")
        f.write("\n")
        f.write("_symmetry_space_group_name_H-M    'P 1'\n")
        f.write("_cell_length_a    {:.6f}\n".format(a))
        f.write("_cell_length_b    {:.6f}\n".format(b))
        f.write("_cell_length_c    {:.6f}\n".format(c))
        f.write("_cell_angle_alpha    {:.4f}\n".format(alpha))
        f.write("_cell_angle_beta    {:.4f}\n".format(beta))
        f.write("_cell_angle_gamma    {:.4f}\n".format(gamma))
        f.write("\n")
        f.write("loop_\n")
        f.write("  _atom_site_label\n")
        f.write("  _atom_site_type_symbol\n")
        f.write("  _atom_site_fract_x\n")
        f.write("  _atom_site_fract_y\n")
        f.write("  _atom_site_fract_z\n")
        
        elem_counts = {}
        for i, (elem, pos) in enumerate(zip(elements, frac)):
            elem_counts[elem] = elem_counts.get(elem, 0) + 1
            label = f"{elem}{elem_counts[elem]}"
            f.write("  {:8s} {:4s} {:12.8f} {:12.8f} {:12.8f}\n".format(
                label, elem, pos[0], pos[1], pos[2]))

def main():
    if len(sys.argv) < 2:
        print("Usage: python xyz_to_cif.py <input.xyz> [output.cif]")
        sys.exit(1)
    
    input_file = sys.argv[1]
    
    if not os.path.exists(input_file):
        print(f"Error: File not found: {input_file}")
        sys.exit(1)
    
    # Generate output filename
    if len(sys.argv) >= 3:
        output_file = sys.argv[2]
    else:
        base_name = os.path.splitext(input_file)[0]
        output_file = f"{base_name}.cif"
    
    # Read and convert
    lattice, elements, positions = read_xyz_with_lattice(input_file)
    
    a, b, c, alpha, beta, gamma = compute_cell_parameters(lattice)
    
    print(f"Converted {input_file} -> {output_file}")
    print(f"  Atoms: {len(elements)}")
    print(f"  Cell parameters:")
    print(f"    a = {a:.6f} Å")
    print(f"    b = {b:.6f} Å")
    print(f"    c = {c:.6f} Å")
    print(f"    alpha = {alpha:.4f}°")
    print(f"    beta  = {beta:.4f}°")
    print(f"    gamma = {gamma:.4f}°")
    
    write_cif(output_file, lattice, elements, positions)
    print(f"Saved to {output_file}")

if __name__ == "__main__":
    main()
