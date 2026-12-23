#!/usr/bin/env python3
"""G5 fuller assemblies (#29) — hetero-dimer ranking + water-trimer sanity.

Extends the HCOOH cyclic/single starter with:
  - hetero-dimers H2O–HCONH2, CH2O–H2O, NH3–H2O (binding vs 2× monomers; finite Fmax)
  - water trimer (3×H2O) short relax: no catastrophic overbinding, finite forces

Writes xyz movies under out_g5/movies/. Planar-N policy (#30) still parked.

Run from tests/tMMFF/epair:
    python3 -u test_g5_assemblies.py
"""
import os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from relax_pair_movie import build_pair, relax_with_trajectory, write_xyz_movie
from intramolecular_probe import build_monomer, MonomerEvaluator
from paolo_sr import load_paolo_atom_types
from epair_system import assemble, build_system, load_fragment
from paolo_sr import DATA

SCAN_DIR = os.environ.get('WB97M_SCAN_DIR', '/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split')
OUT = os.path.join(HERE, 'out_g5')
MOV = os.path.join(OUT, 'movies')
os.makedirs(MOV, exist_ok=True)

X0 = 2.8
NSTEPS, EVERY = 60, 10
# Soft gates: binding attractive, no explosion
BIND_SOFT = -0.02   # eV; must be below this (more negative)
FMAX_SOFT = 50.0    # eV/A after short relax — not fully converged, just sane

HETEROS = [
    ('H2O_HCONH2', 'H2O-A1_HCONH2-D1-y.xyz', 'z 00', ('H2O.xyz', 'HCONH2.xyz')),
    ('CH2O_H2O',   'CH2O-A1_H2O-D1-y.xyz',   'z 00', ('CH2O.xyz', 'H2O.xyz')),
    ('NH3_H2O',    'NH3-A1_H2O-D1-y.xyz',    'z 00', ('NH3.xyz', 'H2O.xyz')),
    ('HCONH2_H2O', 'HCONH2-A1_H2O-D1-y.xyz', 'z 00', ('HCONH2.xyz', 'H2O.xyz')),
]


def monomer_E(xyzname, at):
    mm, info = build_monomer(xyzname, at)
    ev = MonomerEvaluator(mm, info)
    e, _ = ev.evaluate(mm.apos[:, :3].astype(np.float64), nonbonded_only=False)
    return float(e[3])


def run_hetero(tag, scanbase, slice_tag, mono_names, at):
    sf = os.path.join(SCAN_DIR, scanbase)
    assert os.path.exists(sf), sf
    Em = sum(monomer_E(m, at) for m in mono_names)
    mm, info, types, atom_types, frag_of, acc, don = build_pair(sf, X0, slice_tag=slice_tag)
    traj, energies, fmaxs = relax_with_trajectory(mm, info, NSTEPS, EVERY)
    E1, F1 = float(energies[-1]), float(fmaxs[-1])
    bind = E1 - Em
    path = os.path.join(MOV, f'hetero_{tag}.xyz')
    write_xyz_movie(traj, energies, mm, info, types, atom_types, path)
    print(f'{tag}: bind={bind:+.4f} eV  Fmax={F1:.3f}  Em_sum={Em:.4f}  -> {path}', flush=True)
    ok = np.isfinite([E1, F1, Em]).all() and bind < BIND_SOFT and F1 < FMAX_SOFT
    if not ok:
        print(f'  FAIL {tag}: bind={bind} Fmax={F1} (gates bind<{BIND_SOFT}, Fmax<{FMAX_SOFT})', flush=True)
    return ok, dict(tag=tag, bind=bind, E1=E1, Fmax=F1, Em=Em)


def run_water_trimer(at):
    """Three waters placed in a loose triangle — sanity only (no catastrophic collapse)."""
    print('=== water trimer sanity', flush=True)
    fr = load_fragment(os.path.join(DATA, 'mol_xyzs', 'H2O.xyz'), at)
    # place at ~2.9 A O–O triangle
    R = 2.9
    placements = [
        np.array([0.0, 0.0, 0.0]),
        np.array([R, 0.0, 0.0]),
        np.array([0.5 * R, 0.5 * np.sqrt(3) * R, 0.0]),
    ]
    types, pos, qs, bonds, fragments = assemble([fr, fr, fr], placements=placements)
    mm, info = build_system(types, pos, qs, bonds, at, frag_of=fragments)
    info['bonds_input'] = bonds
    traj, energies, fmaxs = relax_with_trajectory(mm, info, NSTEPS, EVERY)
    Em1 = monomer_E('H2O.xyz', at)
    bind = float(energies[-1]) - 3 * Em1
    path = os.path.join(MOV, 'trimer_H2O3.xyz')
    write_xyz_movie(traj, energies, mm, info, types, at, path)
    F1 = float(fmaxs[-1])
    print(f'trimer: bind={bind:+.4f} eV (vs 3×mono) Fmax={F1:.3f} -> {path}', flush=True)
    # trimer should not explode or overbind by > 2 eV total
    ok = np.isfinite([bind, F1]).all() and bind > -2.0 and bind < 1.0 and F1 < FMAX_SOFT
    if not ok:
        print(f'  FAIL trimer bind={bind} Fmax={F1}', flush=True)
    return ok, bind, F1


def main():
    t0 = time.time()
    at = load_paolo_atom_types(ROOT)
    nfail = 0
    results = []
    print(f'=== G5 hetero-dimers x0={X0} nsteps={NSTEPS}', flush=True)
    for tag, base, sl, monos in HETEROS:
        ok, r = run_hetero(tag, base, sl, monos, at)
        results.append(r)
        if not ok: nfail += 1
    ok_t, bind_t, f_t = run_water_trimer(at)
    if not ok_t: nfail += 1
    np.savez(os.path.join(OUT, 'g5_assemblies.npz'),
             heteros=results, trimer_bind=bind_t, trimer_fmax=f_t)
    print(f'wall {time.time()-t0:.1f}s', flush=True)
    if nfail:
        print(f'G5_ASSEMBLIES FAIL ({nfail})'); return 1
    print('G5_ASSEMBLIES PASS'); return 0


if __name__ == '__main__':
    sys.exit(main())
