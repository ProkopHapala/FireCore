#!/usr/bin/env python3
"""F.4 / G5 — HCOOH dimer pose ranking: cyclic (A1) vs single H-bond (A2).

Relaxes both poses briefly through the production GPU PN path, reports binding
vs 2× monomer, asserts cyclic binds more strongly. No movie rendering.

Run from tests/tMMFF/epair:
    python3 -u test_g5_hcooh_ranking.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from relax_pair_movie import build_pair, relax_with_trajectory
from intramolecular_probe import build_monomer, MonomerEvaluator
from paolo_sr import load_paolo_atom_types

SCAN_DIR = os.environ.get('WB97M_SCAN_DIR', '/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split')
OUT = os.path.join(HERE, 'out_g5')
os.makedirs(OUT, exist_ok=True)

# Near the rigid-scan well; short dock + relax (runtime budget: seconds)
X0 = 2.5
NSTEPS = 80
EVERY = 10
POSES = [
    ('cyclic', os.path.join(SCAN_DIR, 'HCOOH-A1_HCOOH-D1-z.xyz'), 'z 00'),
    ('single', os.path.join(SCAN_DIR, 'HCOOH-A2_HCOOH-D1-z.xyz'), 'z 00'),
]


def monomer_E():
    at = load_paolo_atom_types(ROOT)
    mm, info = build_monomer('HCOOH.xyz', at)
    ev = MonomerEvaluator(mm, info)
    # MonomerEvaluator packs 4 channels; take 'full' = index 3
    e, _ = ev.evaluate(mm.apos[:, :3].astype(np.float64), nonbonded_only=False)
    return float(e[3]), mm, info


def relax_pose(tag, scanfile, slice_tag):
    assert os.path.exists(scanfile), scanfile
    mm, info, types, atom_types, frag_of, acc, don = build_pair(scanfile, X0, slice_tag=slice_tag)
    traj, energies, fmaxs = relax_with_trajectory(mm, info, NSTEPS, EVERY)
    E0, E1 = float(energies[0]), float(energies[-1])
    print(f'{tag}: start E={E0:.4f} end E={E1:.4f} Fmax={fmaxs[-1]:.4f} natoms={info["natoms"]} ndum={info["ndum"]}', flush=True)
    return {'tag': tag, 'E0': E0, 'E1': E1, 'Fmax': float(fmaxs[-1]), 'natoms': info['natoms'], 'ndum': info['ndum'],
            'traj_end': traj[-1], 'energies': energies}


def main():
    print(f'=== G5 HCOOH ranking x0={X0} nsteps={NSTEPS}')
    Em, _, _ = monomer_E()
    print(f'monomer E_full={Em:.6f} eV  => 2×monomer={2*Em:.6f} eV', flush=True)
    results = []
    for tag, path, sl in POSES:
        results.append(relax_pose(tag, path, sl))
    by = {r['tag']: r for r in results}
    Ec, Es = by['cyclic']['E1'], by['single']['E1']
    bind_c, bind_s = Ec - 2*Em, Es - 2*Em
    print(f'binding cyclic={bind_c:+.4f} eV  single={bind_s:+.4f} eV  Δ(cyclic-single)={bind_c-bind_s:+.4f} eV', flush=True)
    np.savez(os.path.join(OUT, 'hcooh_ranking.npz'),
             Em=Em, cyclic_E=Ec, single_E=Es, bind_cyclic=bind_c, bind_single=bind_s,
             cyclic_trace=by['cyclic']['energies'], single_trace=by['single']['energies'])
    if not np.isfinite([Ec, Es, Em]).all():
        print('FAIL: non-finite energies'); return 1
    if bind_c >= bind_s:
        print(f'FAIL: cyclic should bind more strongly than single ({bind_c} vs {bind_s})'); return 1
    # Soft sanity: cyclic binding should be meaningfully attractive (not near-zero)
    if bind_c > -0.05:
        print(f'FAIL: cyclic binding too weak ({bind_c} eV)'); return 1
    print('G5_HCOOH_RANKING PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
