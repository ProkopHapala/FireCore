#!/usr/bin/env python3
"""P1.1 (review round 2): why does ideal ice start with maxF=16.7 eV/A and E=+308 eV at perfect
tetrahedral geometry? Decompose the initial force/energy by selective channel elimination:

  full        — everything (reference)
  noCoulomb   — REQs charges zeroed       → bonded + Morse-vdW + SR + H2
  noSR        — srParams zeroed           → bonded + Morse-vdW + Coulomb
  neither     — both zeroed               → bonded + plain Morse-vdW only
  isolated-H2O— ONE water at the same internal covalent geometry, no PBC, no neighbors
                → intramolecular (covalent+dummy-site) strain control

If isolated-H2O already shows large forces, the initial covalent/dummy geometry is internally
strained vs the forcefield's equilibrium (e.g. O-H 0.9572 ice-builder vs forcefield l0). If not,
the strain is intermolecular (Coulomb/SR/vdW imbalance at the ideal lattice density).

Run from tests/tMMFF/epair:  python3 -u ice_initial_force_decomp.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)


def build_and_eval(types, pos, qs, bonds, atom_types, nPBC, lvec, zero_q=False, zero_sr=False, frag_of=None):
    """Build production system, optionally zero channels, force-only evaluate. Returns (E, maxF, Freal)."""
    import pyopencl as cl
    from epair_system import build_system
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    mm, info = build_system(types, pos, qs, bonds, atom_types, nPBC=nPBC, lvec=lvec, frag_of=frag_of, verbosity=0)
    if zero_q:
        mm.REQs[: int(mm.natoms), 2] = 0.0
    if zero_sr:
        # zero SR/H2 AMPLITUDES only — radii (srParams x lane) must stay positive for the SR3 preflight.
        # Mixing weight z-lane (reals) + amplitude y-lane (dummies) off => SR contribution vanishes.
        mm.srParams[:, 1] = 0.0   # dummy H_SR amplitudes
        mm.srParams[:, 2] = 0.0   # real-atom SR mixing weights
        mm.REQs[: int(mm.natoms), 3] = 0.0   # H2 amplitude channel rides in REQ.w
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.queue = cl.CommandQueue(md.ctx)
    md.nPBC = tuple(int(v) for v in nPBC)
    md.init_PN(sr_model=3, SRcut=4.0, sEpairs=1.0, mode='split', idum0=int(mm.idum0), ndum=int(mm.ndum), Rdamp=0.0, alphaMorse=1.6)
    md.pack_system(0, mm)
    md.toGPU('MDparams', np.array([0.1, 0.95, 1000.0, 0.0], dtype=np.float32), byte_offset=0)
    md._run_PN(move=False)
    af = md.download_buf('aforce').astype(np.float32).reshape(-1, 4)
    natoms = int(mm.natoms)
    E = float(af[:natoms, 3].sum())
    F = np.linalg.norm(af[:natoms, :3].astype(np.float64), axis=1)
    del md
    return E, float(F.max()), F


def main():
    from viz_relax_epair_correct import gen_ice_ic
    from epair_system import load_paolo_atom_types
    atom_types = load_paolo_atom_types(ROOT)

    ice = gen_ice_ic(ncell=2, a=6.35, noise=0.0)
    L = ice['L']
    lvec = np.diag([L, L, L]).astype(np.float32)
    print(f"ideal ice ncell=2: {ice['nwater']} waters L={L:.2f}")

    rows = []
    for tag, zq, zsr in (('full', False, False), ('noCoulomb', True, False), ('noSR', False, True), ('bonded+vdW-only', True, True)):
        E, maxf, F = build_and_eval(ice['types'], ice['pos'], ice['qs'], ice['bonds'], atom_types,
                                    (1, 1, 1), lvec, zero_q=zq, zero_sr=zsr, frag_of=ice['frag_of'])
        rows.append((tag, E, maxf))
        print(f"  {tag:16s} E={E:+10.3f} eV  maxF={maxf:8.3f} eV/A", flush=True)

    # isolated water control — extract molecule 0 verbatim (same internal geometry as in ice)
    i0 = 0
    types1 = ice['types'][i0 * 3:i0 * 3 + 3]
    pos1 = ice['pos'][i0 * 3:i0 * 3 + 3].copy()
    qs1 = ice['qs'][i0 * 3:i0 * 3 + 3]
    bonds1 = [[0, 1], [0, 2]]
    lv1 = np.diag([50.0, 50.0, 50.0]).astype(np.float32)
    E1, maxf1, F1 = build_and_eval(types1, pos1, qs1, bonds1, atom_types, (0, 0, 0), lv1, frag_of=[0, 0, 0])
    print(f"  isolated-H2O     E={E1:+10.3f} eV  maxF={maxf1:8.3f} eV/A  (same internal geometry as ice)", flush=True)

    # covalent geometry reference: measure O-H length and H-O-H angle of the ice builder output
    o, h1, h2 = pos1
    r1 = np.linalg.norm(h1 - o); r2 = np.linalg.norm(h2 - o)
    cosa = np.dot((h1 - o) / r1, (h2 - o) / r2)
    print(f"ice-builder internal geometry: O-H {r1:.4f}/{r2:.4f} A  angle {np.degrees(np.arccos(cosa)):.2f} deg")
    print("(forcefield reference from bond params: O-H l0=0.973 k=24.4; epair bond l0=1.2 k=10)")

    print('--- decomposition summary (E eV / maxF eV/A)')
    for tag, E, maxf in rows:
        print(f"  {tag:16s} E={E:+10.3f}  maxF={maxf:8.3f}")
    print(f"  isolated-H2O     E={E1:+10.3f}  maxF={maxf1:8.3f}")
    print('ICE_FORCE_DECOMP DONE')
    return 0


if __name__ == '__main__':
    sys.exit(main())
