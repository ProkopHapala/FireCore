#!/usr/bin/env python3
"""
Extract smaller cell from supercell by keeping only atoms within [0,1) fractional range.
Useful for reducing 2x2x2 supercells back to primitive/conventional cells.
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
        raise ValueError("No lattice vectors found in comment line")
    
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

def cartesian_to_fractional(cartesian, lattice):
    """Convert Cartesian to fractional coordinates."""
    inv_lattice = np.linalg.inv(lattice)
    frac = cartesian @ inv_lattice.T
    return frac

def fractional_to_cartesian(frac, lattice):
    """Convert fractional to Cartesian coordinates."""
    return frac @ lattice

def extract_cell(lattice, elements, positions, supercell_size=(2,2,2), keep_repeats=(1,1,1)):
    """
    Extract smaller cell from supercell.
    supercell_size: tuple of supercell dimensions (e.g., (2,2,2) for 2x2x2)
    keep_repeats: tuple of how many repeats to keep in each direction
                  (1,1,1) = primitive/conventional cell
                  (2,1,1) = double cell in x direction, etc.
    """
    # Convert to fractional
    frac = cartesian_to_fractional(positions, lattice)
    
    # Scale fractional coordinates by supercell size to get base cell coordinates
    # If input is 2x2x2 supercell, dividing by 2 gives coordinates in [0,2) range
    frac_base = frac * np.array(supercell_size)
    
    # Wrap to [0, keep_repeats) range
    frac_small = frac_base % np.array(keep_repeats)
    
    # Deduplicate atoms (those that wrapped to same position)
    # Use rounding to handle numerical precision
    frac_small_rounded = np.round(frac_small, decimals=10)
    unique_indices = []
    seen = set()
    for i, f in enumerate(frac_small_rounded):
        key = tuple(f)
        if key not in seen:
            seen.add(key)
            unique_indices.append(i)
    
    elements_small = [elements[i] for i in unique_indices]
    frac_small_unique = frac_small[unique_indices]
    
    # Convert back to Cartesian using scaled lattice
    lattice_small = lattice / np.array(supercell_size) * np.array(keep_repeats)
    # Scale fractional coordinates to [0,1) range for new lattice
    frac_small_scaled = frac_small_unique / np.array(keep_repeats)
    pos_small = fractional_to_cartesian(frac_small_scaled, lattice_small)
    
    return lattice_small, elements_small, pos_small

def write_xyz_with_lattice(filepath, lattice, elements, positions):
    """Write .xyz file with lattice vectors in comment line."""
    n_atoms = len(elements)
    
    with open(filepath, 'w') as f:
        f.write(f"{n_atoms}\n")
        
        ax, ay, az = lattice[0]
        bx, by, bz = lattice[1]
        cx, cy, cz = lattice[2]
        f.write(f"lvs  {ax:10.4f} {ay:10.4f} {az:10.4f}    {bx:10.4f} {by:10.4f} {bz:10.4f}    {cx:10.4f} {cy:10.4f} {cz:10.4f}\n")
        
        for elem, pos in zip(elements, positions):
            f.write(f"{elem:2s} {pos[0]:12.6f} {pos[1]:12.6f} {pos[2]:12.6f}\n")

def main():
    if len(sys.argv) < 2:
        print("Usage: python extract_primitive_cell.py <input.xyz> [supercell_nx supercell_ny supercell_nz] [keep_nx keep_ny keep_nz]")
        print("  supercell_nx,y,z: input supercell dimensions (default: 2 2 2)")
        print("  keep_nx,y,z: number of repeats to keep (default: 1 1 1 for primitive cell)")
        print("Example: python extract_primitive_cell.py diamond_tersoff_2x2x2.xyz 2 2 2 1 1 1")
        sys.exit(1)
    
    input_file = sys.argv[1]
    
    # Parse supercell size (how many repeats the input has)
    if len(sys.argv) >= 5:
        supercell_size = tuple(map(int, sys.argv[2:5]))
    else:
        supercell_size = (2, 2, 2)  # Default: assume 2x2x2 supercell
    
    # Parse keep repeats (how many to keep in output)
    if len(sys.argv) >= 8:
        keep_repeats = tuple(map(int, sys.argv[5:8]))
    else:
        keep_repeats = (1, 1, 1)  # Default: primitive cell
    
    if not os.path.exists(input_file):
        print(f"Error: File not found: {input_file}")
        sys.exit(1)
    
    # Read input
    lattice, elements, positions = read_xyz_with_lattice(input_file)
    
    print(f"Input: {len(elements)} atoms, lattice {lattice[0,0]:.4f} {lattice[1,1]:.4f} {lattice[2,2]:.4f}")
    print(f"Supercell size: {supercell_size}, Keep repeats: {keep_repeats}")
    
    # Extract smaller cell
    lattice_small, elements_small, pos_small = extract_cell(lattice, elements, positions, supercell_size, keep_repeats)
    
    print(f"Output: {len(elements_small)} atoms, lattice {lattice_small[0,0]:.4f} {lattice_small[1,1]:.4f} {lattice_small[2,2]:.4f}")
    
    # Generate output filename
    base_name = os.path.splitext(input_file)[0]
    if keep_repeats == (1, 1, 1):
        output_file = f"{base_name}_primitive.xyz"
    else:
        output_file = f"{base_name}_{keep_repeats[0]}x{keep_repeats[1]}x{keep_repeats[2]}.xyz"
    
    # Write output
    write_xyz_with_lattice(output_file, lattice_small, elements_small, pos_small)
    
    print(f"Saved to: {output_file}")

if __name__ == "__main__":
    main()
