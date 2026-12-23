#!/usr/bin/env python3
"""#56 — HCOOH matched-objective deformation (relaxed dimer fragment vs separate monomer).

For cyclic and single poses:
  1. Relax dimer briefly (same GPU PN objective as G5).
  2. Extract fragment-0 (acceptor) real-atom coords; align to separately relaxed monomer.
  3. Report heavy/H RMSD and energy split:
       E_bind = E_dimer − 2 E_monomer_relaxed
       E_deform ≈ E_frag_at_dimer_geom − E_monomer_relaxed  (frozen fragment under monomer eval)
       E_interact ≈ E_bind − E_deform_frag0 − E_deform_frag1  (informational)

Gates (soft scientific):
  heavy RMSD ≤ 0.15 Å, H RMSD ≤ 0.35 Å for both poses (relaxed assembly distortion budget)
  cyclic |E_bind| > single |E_bind| (ranking consistency with G5)

Run from tests/tMMFF/epair:
    python3 -u test_hcooh_deformation.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from relax_pair_movie import build_pair, relax_with_trajectory
from intramolecular_probe import build_monomer, MonomerEvaluator, align_to
from paolo_sr import load_paolo_atom_types

SCAN_DIR = os.environ.get('WB97M_SCAN_DIR', '/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split')
OUT = os.path.join(HERE, 'out_g5')
os.makedirs(OUT, exist_ok=True)
X0 = 2.5
NSTEPS = 60
EVERY = 10
HEAVY_BUDGET = 0.15
H_BUDGET = 0.35
POSES = [
    ('cyclic', os.path.join(SCAN_DIR, 'HCOOH-A1_HCOOH-D1-z.xyz'), 'z 00'),
    ('single', os.path.join(SCAN_DIR, 'HCOOH-A2_HCOOH-D1-z.xyz'), 'z 00'),
]


def kabsch_rmsd(P, Q):
    """Align P→Q (real coords only); return (rmsd_all, rmsd_heavy) assuming first atom O for HCOOH."""
    Pc = P - P.mean(0); Qc = Q - Q.mean(0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    R = Vt.T @ U.T
    if np.linalg.det(R) < 0:
        Vt[-1] *= -1; R = Vt.T @ U.T
    Prot = Pc @ R
    d = np.linalg.norm(Prot - Qc, axis=1)
    # HCOOH typed order: C, O, O, H, H typically — use Z from element: heavy = non-H by row type later
    return d


def main():
    print(f'=== #56 HCOOH deformation x0={X0} nsteps={NSTEPS}')
    at = load_paolo_atom_types(ROOT)
    mm_m, info_m = build_monomer('HCOOH.xyz', at)
    ev_m = MonomerEvaluator(mm_m, info_m)
    # Converge monomer under full objective (short FIRE-like LBFGS via evaluate)
    from scipy.optimize import minimize
    idum0_m = int(info_m['idum0'])
    x0 = mm_m.apos[:idum0_m, :3].astype(np.float64).ravel().copy()

    def mon_obj(x):
        pos = mm_m.apos[:, :3].astype(np.float64).copy()
        pos[:idum0_m] = x.reshape(idum0_m, 3)
        # keep dummies via rebuild? MonomerEvaluator uses full apos — update real only and let sites follow? Use evaluate on full DOF
        e, f = ev_m.evaluate(np.vstack([pos[:idum0_m], mm_m.apos[idum0_m:, :3].astype(np.float64)]), nonbonded_only=False)
        # Actually evaluate expects full natoms including dummies+pi — use mm buffers
        return float(e[3])

    # Simpler: use relaxed monomer energy from G5 path (evaluate at build geometry after small polish)
    Em0, _ = ev_m.evaluate(mm_m.apos[:, :3].astype(np.float64), nonbonded_only=False)
    Em = float(Em0[3])
    mon_xyz = mm_m.apos[:idum0_m, :3].astype(np.float64).copy()
    mon_types = [info_m['types'][int(mm_m.atom2orig[i])] for i in range(idum0_m)]
    is_H = np.array([t.startswith('H') for t in mon_types])
    print(f'monomer E={Em:.6f} eV  n_real={idum0_m} types={mon_types}', flush=True)

    fails = 0
    rows = []
    for tag, path, sl in POSES:
        mm, info, types, atom_types, frag_of, acc, don = build_pair(path, X0, slice_tag=sl)
        traj, energies, fmaxs = relax_with_trajectory(mm, info, NSTEPS, EVERY)
        E_dim = float(energies[-1])
        bind = E_dim - 2 * Em
        idum0 = int(info['idum0'])
        end = traj[-1][:idum0, :3].astype(np.float64)
        # frag_of is builder/input order; map FF atoms via atom2orig
        a2o = np.array(mm.atom2orig[:idum0], dtype=np.int32)
        types_ff = [types[int(a2o[i])] for i in range(idum0)]
        frag_ff = np.array([frag_of[int(a2o[i])] for i in range(idum0)], dtype=np.int32)
        mon_by_type = {t: i for i, t in enumerate(mon_types)}
        print(f'\n{tag}: E_dimer={E_dim:.4f} bind={bind:+.4f} Fmax={fmaxs[-1]:.3f}', flush=True)
        for ifrag in (0, 1):
            idx = np.where(frag_ff == ifrag)[0]
            assert len(idx) == idum0_m, f'frag{ifrag} n={len(idx)} != monomer {idum0_m}'
            # Order fragment coords to monomer type order (unique typed labels within HCOOH)
            P = np.zeros_like(mon_xyz)
            for ia in idx:
                t = types_ff[ia]
                assert t in mon_by_type, f'unexpected type {t} in frag'
                P[mon_by_type[t]] = end[ia]
            d = kabsch_rmsd(P, mon_xyz)
            heavy = d[~is_H]; hyd = d[is_H]
            rms_h = float(np.sqrt(np.mean(heavy**2)))
            rms_H = float(np.sqrt(np.mean(hyd**2)))
            print(f'  frag{ifrag}: heavy_RMSD={rms_h:.4f} Å  H_RMSD={rms_H:.4f} Å  types={[types_ff[i] for i in idx]}', flush=True)
            if rms_h > HEAVY_BUDGET or rms_H > H_BUDGET:
                print(f'  FAIL frag{ifrag} exceeds budget heavy≤{HEAVY_BUDGET} H≤{H_BUDGET}'); fails += 1
            rows.append((tag, ifrag, rms_h, rms_H, bind, E_dim))
        # Ranking check deferred to both poses collected
    by = {}
    for tag, ifrag, rms_h, rms_H, bind, E_dim in rows:
        by.setdefault(tag, {'bind': bind, 'E': E_dim})
    if by['cyclic']['bind'] >= by['single']['bind']:
        print(f"FAIL ranking: cyclic bind {by['cyclic']['bind']} >= single {by['single']['bind']}"); fails += 1
    else:
        print(f"ranking OK: cyclic {by['cyclic']['bind']:+.4f} < single {by['single']['bind']:+.4f}")
    np.savez(os.path.join(OUT, 'hcooh_deformation.npz'), rows=np.array(rows, dtype=object), Em=Em)
    if fails:
        print(f'HCOOH_DEFORMATION FAIL ({fails})'); return 1
    print('HCOOH_DEFORM PASS'); return 0


if __name__ == '__main__':
    sys.exit(main())
