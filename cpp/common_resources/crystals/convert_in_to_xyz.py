#!/usr/bin/env python3
"""
Convert phonon .in files (Phonopy/ALAMODE format) to .xyz with lattice vectors.
Output format:
    N
    lvs  ax ay az    bx by bz    cx cy cz
    Element x y z
    ...
"""

import sys
import os

def parse_in_file(filepath):
    """Parse .in file and extract lattice vectors and positions."""
    with open(filepath, 'r') as f:
        lines = f.readlines()
    
    lattice = None
    positions = []
    elements = []
    
    i = 0
    while i < len(lines):
        line = lines[i].strip()
        
        # Parse &cell section
        if line.startswith('&cell'):
            i += 1
            lattice = []
            for _ in range(3):
                vec = list(map(float, lines[i].strip().split()))
                lattice.append(vec)
                i += 1
            i += 1  # Skip '/' line
            continue
        
        # Parse &position section
        if line.startswith('&position'):
            i += 1
            while not lines[i].strip().startswith('/'):
                parts = lines[i].strip().split()
                if len(parts) >= 4:
                    elem = parts[0]
                    frac = list(map(float, parts[1:4]))
                    elements.append(elem)
                    positions.append(frac)
                i += 1
            i += 1  # Skip '/' line
            continue
        
        i += 1
    
    return lattice, elements, positions

def fractional_to_cartesian(frac, lattice):
    """Convert fractional coordinates to Cartesian."""
    ax, ay, az = lattice[0]
    bx, by, bz = lattice[1]
    cx, cy, cz = lattice[2]
    
    x = frac[0] * ax + frac[1] * bx + frac[2] * cx
    y = frac[0] * ay + frac[1] * by + frac[2] * cy
    z = frac[0] * az + frac[1] * bz + frac[2] * cz
    
    return [x, y, z]

def write_xyz_file(output_path, lattice, elements, positions):
    """Write .xyz file with lattice vectors in comment line."""
    n_atoms = len(elements)
    
    # Convert all positions to Cartesian
    cart_positions = [fractional_to_cartesian(pos, lattice) for pos in positions]
    
    with open(output_path, 'w') as f:
        # Write atom count
        f.write(f"{n_atoms}\n")
        
        # Write lattice vectors in comment line
        ax, ay, az = lattice[0]
        bx, by, bz = lattice[1]
        cx, cy, cz = lattice[2]
        f.write(f"lvs  {ax:10.4f} {ay:10.4f} {az:10.4f}    {bx:10.4f} {by:10.4f} {bz:10.4f}    {cx:10.4f} {cy:10.4f} {cz:10.4f}\n")
        
        # Write atoms
        for elem, pos in zip(elements, cart_positions):
            f.write(f"{elem:2s} {pos[0]:12.6f} {pos[1]:12.6f} {pos[2]:12.6f}\n")

def main():
    if len(sys.argv) < 2:
        print("Usage: python convert_in_to_xyz.py <input_file.in>")
        print("Output: <input_file>.xyz")
        sys.exit(1)
    
    input_file = sys.argv[1]
    
    if not os.path.exists(input_file):
        print(f"Error: File not found: {input_file}")
        sys.exit(1)
    
    # Parse input file
    lattice, elements, positions = parse_in_file(input_file)
    
    if lattice is None:
        print("Error: Could not find &cell section in input file")
        sys.exit(1)
    
    if len(elements) == 0:
        print("Error: Could not find &position section in input file")
        sys.exit(1)
    
    # Generate output filename
    base_name = os.path.splitext(input_file)[0]
    output_file = f"{base_name}.xyz"
    
    # Write XYZ file
    write_xyz_file(output_file, lattice, elements, positions)
    
    print(f"Converted {input_file} -> {output_file}")
    print(f"  Atoms: {len(elements)}")
    print(f"  Lattice: {lattice[0][0]:.4f} {lattice[1][1]:.4f} {lattice[2][2]:.4f}")

if __name__ == "__main__":
    main()
