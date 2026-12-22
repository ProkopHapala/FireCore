#!/usr/bin/env python3
"""
Convert XYZ with lattice vectors to VASP POSCAR format for VESTA visualization.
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

def write_poscar(filepath, lattice, elements, positions, cartesian=True):
    """Write VASP POSCAR file."""
    # Count elements
    elem_counts = {}
    for elem in elements:
        elem_counts[elem] = elem_counts.get(elem, 0) + 1
    
    # Sort elements alphabetically (standard POSCAR convention)
    sorted_elems = sorted(elem_counts.keys())
    
    with open(filepath, 'w') as f:
        # Title line
        f.write("Generated from XYZ\n")
        
        # Scaling factor
        f.write("1.0\n")
        
        # Lattice vectors
        for i in range(3):
            f.write(f"{lattice[i][0]:15.10f} {lattice[i][1]:15.10f} {lattice[i][2]:15.10f}\n")
        
        # Element symbols
        f.write("  ".join(sorted_elems) + "\n")
        
        # Number of atoms per element
        counts = [str(elem_counts[e]) for e in sorted_elems]
        f.write("  ".join(counts) + "\n")
        
        # Coordinate type
        if cartesian:
            f.write("Cartesian\n")
        else:
            f.write("Direct\n")
        
        # Write positions grouped by element
        for elem in sorted_elems:
            for i, (e, pos) in enumerate(zip(elements, positions)):
                if e == elem:
                    f.write(f"{pos[0]:15.10f} {pos[1]:15.10f} {pos[2]:15.10f}\n")

def main():
    if len(sys.argv) < 2:
        print("Usage: python xyz_to_poscar.py <input.xyz> [output.poscar]")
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
        output_file = f"{base_name}.poscar"
    
    # Read and convert
    lattice, elements, positions = read_xyz_with_lattice(input_file)
    write_poscar(output_file, lattice, elements, positions, cartesian=True)
    
    print(f"Converted {input_file} -> {output_file}")
    print(f"  Atoms: {len(elements)}")
    print(f"  Elements: {sorted(set(elements))}")
    print(f"  Lattice:")
    for i in range(3):
        print(f"    a{i+1} = [{lattice[i][0]:8.4f}, {lattice[i][1]:8.4f}, {lattice[i][2]:8.4f}]")

if __name__ == "__main__":
    main()
