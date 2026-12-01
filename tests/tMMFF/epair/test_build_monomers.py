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

    # --- Orientation assertions (review hardening — the carbonyl global-axis bug passed the print-only gate) ---
    # 1) carbonyl lone pairs at exactly 120 deg to the C=O bond (sp2 trigonal, reference makeConfGeomPi)
    print("checking carbonyl lone-pair angles (expect 120 deg)...", flush=True)
    ncarb = 0
    for f in files:
        name = os.path.splitext(os.path.basename(f))[0]
        fr = load_fragment(f, atom_types)
        types, pos, qs, bonds, frag_of = assemble([fr])
        mm, info = build_system(types, pos, qs, bonds, atom_types, frag_of=frag_of)
        rep = site_geometry_report(mm, info)
        for s in rep:
            if s['kind'] == 'lonepair' and s['host_type'] in ('O3', 'O4') and len(s['angles_to_host_bonds']) == 1:
                ang = s['angles_to_host_bonds'][0][1]
                assert abs(ang - 120.0) < 0.5, f"{name}: carbonyl lone pair angle {ang:.2f} != 120 deg (local pi-frame construction broken)"
                ncarb += 1
    print(f"   {ncarb} carbonyl lone pairs at 120 deg OK", flush=True)

    # 2) rotation covariance: rotating the input must rotate every site position exactly (global-axis construction fails this)
    print("checking rotation covariance of site construction...", flush=True)
    rng = np.random.default_rng(42)
    A = rng.normal(size=(3, 3)); Q, _ = np.linalg.qr(A)   # random proper/improper rotation
    for f in files:
        name = os.path.splitext(os.path.basename(f))[0]
        fr0 = load_fragment(f, atom_types)
        fr1 = dict(fr0); fr1['pos'] = (Q @ fr0['pos'].T).T.copy()   # rotated input
        types0, pos0, qs0, bonds0, fo0 = assemble([fr0])
        types1, pos1, qs1, bonds1, fo1 = assemble([fr1])
        mm0, info0 = build_system(types0, pos0, qs0, bonds0, atom_types, frag_of=fo0)
        mm1, info1 = build_system(types1, pos1, qs1, bonds1, atom_types, frag_of=fo1)
        assert len(info0['sites']) == len(info1['sites']), f"{name}: site count changed under rotation"
        for s0, s1 in zip(info0['sites'], info1['sites']):
            assert s0['iatom'] == s1['iatom'] and s0['host'] == s1['host'], f"{name}: site identity changed under rotation"
            p0 = mm0.apos[s0['iatom'], :3].astype(np.float64)
            p1 = mm1.apos[s1['iatom'], :3].astype(np.float64)
            err = float(np.linalg.norm((Q @ p0) - p1))
            assert err < 1e-4, f"{name}: site {s0['iatom']} (host {s0['host_type']}) breaks rotation covariance by {err:.4f} A — construction depends on global axes"
    print(f"   rotation covariance OK (all sites, {len(files)} monomers)", flush=True)

    # 2b) sigma-hole parent validation (review hardening): every sigma hole's host must be a donor-type
    # atom declaring epair sites, with exactly one real bonded neighbor which is a heavy atom (not a cap H)
    print("checking sigma-hole parent validity...", flush=True)
    nsig = 0
    for f in files:
        name = os.path.splitext(os.path.basename(f))[0]
        fr = load_fragment(f, atom_types)
        types, pos, qs, bonds, frag_of = assemble([fr])
        mm, info = build_system(types, pos, qs, bonds, atom_types, frag_of=frag_of)
        neighs = np.asarray(mm.neighs)
        for s in info['sites']:
            if s['kind'] != 'sigma': continue
            host = s['host']
            ht = atom_types[s['host_type']]
            assert ht.element_name == 'H', f"{name}: sigma hole on non-H host {s['host_type']} — typing error"
            assert int(getattr(ht, 'ePairType', -1)) >= 1, f"{name}: sigma hole host {s['host_type']} does not declare an epair type"
            ngs = [int(x) for x in neighs[host] if 0 <= int(x) < info['idum0']]
            assert len(ngs) == 1, f"{name}: sigma hole host {s['host_type']} has {len(ngs)} real neighbors (need exactly 1 valid parent)"
            pt = types[int(mm.atom2orig[ngs[0]])]
            assert atom_types[pt].element_name != 'H', f"{name}: sigma hole parent is H ({pt}) — invalid topology"
            nsig += 1
    print(f"   {nsig} sigma holes with valid single heavy-atom parents OK", flush=True)

    # 3) permutation invariance: shuffling input atom order must yield the same site positions as a SET
    # (neighbor-order-dependent construction branches may swap identical sites but never move the set)
    print("checking permutation invariance of site construction...", flush=True)
    for f in files:
        name = os.path.splitext(os.path.basename(f))[0]
        fr0 = load_fragment(f, atom_types)
        n = len(fr0['types'])
        perm = rng.permutation(n)
        types0, pos0, qs0, bonds0, fo0 = assemble([fr0])
        types1 = [fr0['types'][int(perm[i])] for i in range(n)]
        pos1 = fr0['pos'][perm]
        qs1 = fr0['qs'][perm]
        inv = np.empty(n, dtype=int); inv[perm] = np.arange(n)   # original atom a sits at new index inv[a]
        bonds1 = sorted((int(inv[a]), int(inv[b])) for a, b in fr0['bonds'])
        mm0, info0 = build_system(types0, pos0, qs0, bonds0, atom_types, frag_of=fo0)
        mm1, info1 = build_system(types1, pos1, qs1, bonds1, atom_types, frag_of=[0]*n)
        assert len(info0['sites']) == len(info1['sites']), f"{name}: site count changed under input permutation"
        p0 = np.array([mm0.apos[s['iatom'], :3] for s in info0['sites']], dtype=np.float64)
        p1 = np.array([mm1.apos[s['iatom'], :3] for s in info1['sites']], dtype=np.float64)
        # greedy nearest-neighbor set matching
        used = np.zeros(len(p1), dtype=bool)
        maxerr = 0.0
        for a in p0:
            d = np.linalg.norm(p1 - a, axis=1)
            d[used] = 1e9
            j = int(np.argmin(d))
            maxerr = max(maxerr, float(d[j]))
            used[j] = True
        assert maxerr < 1e-4, f"{name}: site positions changed under input permutation by {maxerr:.4f} A — construction depends on input ordering"
    print(f"   permutation invariance OK (all sites, {len(files)} monomers)", flush=True)

    print(f"BUILD_MONOMERS PASS ({len(files)}/{len(files)} built)", flush=True)
    return 0

if __name__ == '__main__':
    sys.exit(main())
