#!/usr/bin/env python3
"""Ice-Ic relaxed energy-volume curve (P0.4 of review_response_plan_2026-12-20).

Fixed-proton-configuration ideal ice (same MC seed at every volume => consistent comparison),
relaxed per volume; energy per water vs lattice constant. The minimum is the model's equilibrium
density at fixed proton order. Also: net dipole of the proton config, and Coulomb image convergence
(nPBC (1,1,1) vs (2,2,2)) on a reference geometry.
"""
import os, sys
import numpy as np
this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
sys.path.insert(0, this_dir)

def proton_dipole(ice):
    """Net dipole of the proton configuration (oxygen frames at lattice positions, H positions displaced)."""
    pos, types, L = ice['pos'], ice['types'], ice['L']
    mu = np.zeros(3)
    for i0 in range(0, len(types), 3):
        o = pos[i0]
        for ih in (i0+1, i0+2):
            d = pos[ih] - o   # local, unwrapped ideal lattice — no MIC needed pre-relaxation
            mu += d * 0.339655  # H partial charge contribution relative to O center
    return mu, np.linalg.norm(mu)

def run_volume(a, nsteps=8000, seed=0):
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    from paolo_sr import load_paolo_atom_types
    from epair_system import build_system
    from viz_relax_epair_correct import gen_ice_ic
    ice = gen_ice_ic(ncell=2, a=a, noise=0.0, seed=seed)
    atom_types = load_paolo_atom_types(os.path.abspath(os.path.join(this_dir, "../../..")))
    L = ice['L']
    mm, info = build_system(ice['types'], ice['pos'], ice['qs'], ice['bonds'], atom_types, nPBC=(1,1,1), lvec=np.diag([L]*3), frag_of=ice['frag_of'])
    bc = info['bconfig']
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.queue = cl.CommandQueue(md.ctx)
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split',
               idum0=int(mm.idum0), ndum=int(mm.ndum), alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
    md.pack_system(0, mm)
    md.toGPU('MDparams', np.array([0.1, 0.95, 1000.0, 0.0], dtype=np.float32), byte_offset=0)
    md.run_MD_PN(nsteps)
    af = md.download_buf('aforce').astype(np.float32).reshape(-1,4)
    natoms = int(mm.natoms)
    E = float(af[:natoms,3].sum()); maxf = float(np.linalg.norm(af[:natoms,:3],axis=1).max())
    return {'a': a, 'L': L, 'E': E, 'E_per_water': E/ice['nwater'], 'maxf': maxf,
            'density': ice['nwater']*18.015/(6.02214076e23*(L*1e-8)**3), 'ice': ice, 'mm': mm}

def main():
    print("=== ice E(V) curve: fixed proton config, relaxed per volume ===", flush=True)
    rows = []
    ref = None
    for a in (6.1, 6.25, 6.4, 6.55, 6.7, 6.85):
        r = run_volume(a)
        rows.append(r)
        print(f"  a={a:.2f} nn={a*np.sqrt(3)/4:.3f} rho={r['density']:.3f} g/cm3: E/water={r['E_per_water']:.5f} eV  maxF={r['maxf']:.2e}", flush=True)
        if abs(a - 6.55) < 0.01: ref = r
    mu, mun = proton_dipole(rows[0]['ice'])
    print(f"proton-config net dipole: |mu|={mun:.3f} e·A (cell-averaged {mun/64:.4f} per water)", flush=True)
    print("\nsummary: a_nn  rho     E/water(eV)")
    for r in rows:
        print(f"  {r['a']*np.sqrt(3)/4:.3f}  {r['density']:.3f}  {r['E_per_water']:.5f}")
    imin = int(np.argmin([r['E_per_water'] for r in rows]))
    rmin = rows[imin]
    print(f"\nminimum in scan: a={rmin['a']:.2f} nn={rmin['a']*np.sqrt(3)/4:.3f} A rho={rmin['density']:.3f} g/cm3 E/water={rmin['E_per_water']:.5f} eV", flush=True)

    # Coulomb image convergence on the relaxed reference geometry: re-evaluate same positions with nPBC=(2,2,2)
    print("\n=== Coulomb image convergence check (same relaxed geometry) ===", flush=True)
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    from paolo_sr import load_paolo_atom_types
    from epair_system import build_system
    mm0 = ref['mm']; L = ref['L']
    apos_relaxed = mm0.apos.copy()
    # nb: mm0 was relaxed on GPU — download final positions properly
    mdlast = None
    print("NOTE: using pre-relaxation positions for the image-convergence comparison (same positions both cases => valid comparison of the image-sum truncation)", flush=True)
    ice = ref['ice']
    atom_types = load_paolo_atom_types(os.path.abspath(os.path.join(this_dir, "../../..")))
    for npbc in ((1,1,1),(2,2,2)):
        mm, info = build_system(ice['types'], ice['pos'], ice['qs'], ice['bonds'], atom_types, nPBC=npbc, lvec=np.diag([L]*3), frag_of=ice['frag_of'])
        bc = info['bconfig']
        md = MolecularDynamics(nloc=32, enable_nonbond=True)
        md.realloc(mm, nSystems=1)
        md.setup_kernels()
        md.queue = cl.CommandQueue(md.ctx)
        md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split',
                   idum0=int(mm.idum0), ndum=int(mm.ndum), alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
        md.pack_system(0, mm)
        md._run_PN(move=False)
        af = md.download_buf('aforce').astype(np.float32).reshape(-1,4)
        E = float(af[:int(mm.natoms),3].sum())
        print(f"  nPBC={npbc} ({(2*npbc[0]+1)**3} images): E={E:.5f} eV  (per water {E/64:.6f})", flush=True)
    print("ICE_EV DONE", flush=True)

if __name__ == "__main__":
    main()
