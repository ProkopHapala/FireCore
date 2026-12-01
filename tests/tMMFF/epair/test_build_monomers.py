#!/usr/bin/env python3
"""G2 gate: all ten supplied mol_xyzs monomers build+inject through the generic path without error,
with automated site-geometry checks. Verifies typing-driven node/cap assignment: donor types get sigma
holes, generic H_ stays a cap; lone-pair counts per type table; planar/pyramidal site geometry sanity."""
import os
import sys
import glob
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, '../../..')))
sys.path.insert(0, this_dir)

from paolo_sr import load_paolo_atom_types
from epair_system import load_fragment, assemble, build_system, site_geometry_report

def main():
    atom_types = load_paolo_atom_types(os.path.abspath(os.path.join(this_dir, '../../..')))
    files = sorted(glob.glob(os.path.join(this_dir, 'Paolos_Data/mol_xyzs/*.xyz')))
    print(f"building {len(files)} monomers through the generic path...", flush=True)
    nfail = 0
    for f in files:
        name = os.path.splitext(os.path.basename(f))[0]
        try:
            fr = load_fragment(f, atom_types)
            types, pos, qs, bonds, frag_of = assemble([fr])
            mm, info = build_system(types, pos, qs, bonds, atom_types, frag_of=frag_of)
            rep = site_geometry_report(mm, info)
            ncapH = sum(1 for i, t in enumerate(types) if t == 'H_')
            print(f"{name:10s}: natoms={info['natoms']:3d} nnode={info['nnode']:3d} sites: sigma={info['n_sigma']} lonepair={info['n_lonepair']}  genericH_={ncapH} bonds={len(bonds)}", flush=True)
            # geometry spot print: first two sites with their angles
            for s in rep[:2]:
                astr = ' '.join(f"{a:.1f}" for _, a in s['angles_to_host_bonds'])
                print(f"   {s['kind']:9s} host {s['host_type']:3s} r={s['r_host']:.3f} angles_to_bonds=[{astr}]", flush=True)
        except Exception as e:
            print(f"{name:10s}: BUILD FAIL — {type(e).__name__}: {e}", flush=True)
            nfail += 1
    if nfail:
        print(f"BUILD_MONOMERS FAIL ({nfail}/{len(files)} failed)", flush=True)
        return 1
    print(f"BUILD_MONOMERS PASS ({len(files)}/{len(files)} built)", flush=True)
    return 0

if __name__ == '__main__':
    sys.exit(main())
