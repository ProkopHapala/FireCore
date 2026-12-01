#!/usr/bin/env python3
"""Generic epair-system driver (G2.4) — thin CLI over epair_system.py.

Usage:
  python3 run_epair_system.py mol1.xyz [mol2.xyz ...] [--place i=x,y,z] [--relax N] [--out prefix]

Loads typed monomer xyz files, assembles (bonds perceived per isolated monomer before placement),
builds the PN production layout with typing-driven node/cap assignment, injects the bundle,
optionally relaxes through the qualified production path (run_step_PN) and reports.
Default placement: input coordinates as-is; use --place for simple translations (fragment index 0-based).
"""
import os
import sys
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, '../../..')))
sys.path.insert(0, this_dir)


def main():
    args = [a for a in sys.argv[1:] if not a.startswith('--')]
    opts = {a.split('=')[0]: a.split('=')[1] for a in sys.argv[1:] if a.startswith('--') and '=' in a}
    if not args:
        print(__doc__)
        return 2
    from paolo_sr import load_paolo_atom_types
    from epair_system import load_fragment, assemble, build_system, site_geometry_report

    atom_types = load_paolo_atom_types(os.path.abspath(os.path.join(this_dir, '../../..')))
    frags = [load_fragment(f, atom_types) for f in args]
    placements = [None] * len(frags)
    for k, v in opts.items():
        if k == '--place':
            for spec in v.split(';'):
                i, xyz = spec.split('=') if '=' in spec else spec.split(':')
                placements[int(i)] = [float(x) for x in xyz.split(',')]
    types, pos, qs, bonds, frag_of = assemble(frags, placements)
    print(f"assembled {len(frags)} fragments, {len(types)} atoms, {len(bonds)} bonds", flush=True)

    mm, info = build_system(types, pos, qs, bonds, atom_types, frag_of=frag_of)
    print(f"built: natoms={info['natoms']} nnode={info['nnode']} nvecs={info['nvecs']} sites: sigma={info['n_sigma']} lonepair={info['n_lonepair']} (idum0={info['idum0']} ndum={info['ndum']})", flush=True)
    rep = site_geometry_report(mm, info)
    for s in rep:
        astr = ' '.join(f"{a:.1f}" for _, a in s['angles_to_host_bonds'])
        print(f"  site {s['iatom']:3d} {s['kind']:9s} host {s['host']:3d}({s['host_type']:3s}) r={s['r_host']:.3f} angles=[{astr}]", flush=True)

    nrelax = int(opts.get('--relax', '0'))
    if nrelax > 0:
        import pyopencl as cl
        from pyBall.OCL.MolecularDynamics import MolecularDynamics
        bc = info['bconfig']
        md = MolecularDynamics(nloc=32, enable_nonbond=True)
        md.realloc(mm, nSystems=1)
        md.setup_kernels()
        md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split', idum0=info['idum0'], ndum=info['ndum'], alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
        md.pack_system(0, mm)
        buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)

        def evaluate():
            md.evaluate_forces_PN()
            cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
            norms = np.linalg.norm(buf[:, :3].astype(np.float64), axis=1)
            return float(buf[:, 3].sum(dtype=np.float64)), float(norms[:info['natoms']].max()), float(norms[info['natoms']:].max(initial=0.0))

        E0, F0, Fp0 = evaluate()
        print(f"initial: E={E0:.6f} Fmax={F0:.4f} Fpi={Fp0:.4f} — relaxing {nrelax} steps...", flush=True)
        for istep in range(nrelax):
            md.run_step_PN()
            if (istep + 1) % max(1, nrelax // 10) == 0 or istep == nrelax - 1:
                md.evaluate_forces_PN()
                cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
                E = float(buf[:, 3].sum(dtype=np.float64)); F = float(np.linalg.norm(buf[:, :3].astype(np.float64), axis=1)[:info['natoms']].max())
                print(f"  step {istep+1:5d}/{nrelax}: E={E:+.6f} Fmax={F:.4f}", flush=True)
        E, F, Fp = evaluate()
        FTOL = 0.01
        verdict = 'CONVERGED' if (F <= FTOL and Fp <= FTOL) else 'NOT CONVERGED'
        print(f"FINAL: E={E:+.6f} eV Fmax={F:.5f} eV/A Fpi={Fp:.5f} eV/rad — {verdict} (gate {FTOL})", flush=True)
        if verdict != 'CONVERGED':
            return 1
    print("RUN_EPAIR_SYSTEM PASS", flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
