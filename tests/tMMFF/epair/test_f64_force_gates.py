#!/usr/bin/env python3
"""#56 — float64 frozen-force gates: step-size sweep + torque/force balance (real+dummy).

Extends G4.3 (real-only float32-ish FD) with:
  - central FD at h in {1e-4, 3e-4, 1e-3, 3e-3} on ALL atoms (real+dummy)
  - force sum ≈ 0 and torque sum ≈ 0 for an isolated water dimer frame
  - absolute + relative gates vs analytic ChannelEvaluator forces

Run from tests/tMMFF/epair:
    python3 -u test_f64_force_gates.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from epair_scan import SCAN_DIR
from test_g43_channel_forces import build_scan_system
from intramolecular_probe import ChannelEvaluator

H_SWEEP = [1e-4, 3e-4, 1e-3, 3e-3]
REL_TOL = 5e-2
ABS_TOL = 5e-4   # eV/A
F_BAL_TOL = 2e-5  # eV/A sum |ΣF|
T_BAL_TOL = 5e-4  # eV  |Σ r×F|


def fd_forces(ev, xyz, h):
    nat = xyz.shape[0]
    F = np.zeros_like(xyz)
    def E_at(pos):
        return float(ev.evaluate(pos, nonbonded_only=True)[0][3])
    for i in range(nat):
        for d in range(3):
            pp = xyz.copy(); pm = xyz.copy()
            pp[i, d] += h; pm[i, d] -= h
            F[i, d] = -(E_at(pp) - E_at(pm)) / (2 * h)
    return F


def main():
    scan = os.path.join(SCAN_DIR, 'H2O-A1_H2O-D1-y.xyz')
    assert os.path.isfile(scan), scan
    mm, info, types, x0, _ = build_scan_system(scan, 'z 00', 2.0)
    print(f'#56 f64 force gates: H2O dimer x0={x0:.2f} natoms={info["natoms"]} ndum={info["ndum"]}')
    ev = ChannelEvaluator(mm, info)
    xyz = mm.apos[:, :3].astype(np.float64).copy()
    E, Fch = ev.evaluate(xyz, nonbonded_only=True)
    Fana = Fch[3].astype(np.float64)  # full nonbonded
    print(f'  E_full={E[3]:+.8f} eV  Fana max={np.abs(Fana).max():.4e}')

    # Force / torque balance (isolated)
    Fsum = Fana.sum(axis=0)
    cog = xyz.mean(axis=0)
    torque = np.cross(xyz - cog, Fana).sum(axis=0)
    print(f'  ΣF={Fsum}  |ΣF|={np.linalg.norm(Fsum):.3e}  Στ={torque}  |Στ|={np.linalg.norm(torque):.3e}')
    if np.linalg.norm(Fsum) > F_BAL_TOL:
        print(f'FAIL force balance |ΣF|>{F_BAL_TOL}'); return 1
    if np.linalg.norm(torque) > T_BAL_TOL:
        print(f'FAIL torque balance |Στ|>{T_BAL_TOL}'); return 1
    print('  PASS force/torque balance')

    # FD step-size sweep (all atoms)
    best_rel = 1e9; best_h = None
    for h in H_SWEEP:
        Ffd = fd_forces(ev, xyz, h)
        err = np.abs(Ffd - Fana)
        abs_err = float(err.max())
        mag = float(np.abs(Fana).max())
        rel = abs_err / max(mag, 1e-12)
        print(f'  FD h={h:.0e}: max|ΔF|={abs_err:.3e}  rel={rel:.3e}  (real+dummy)')
        if rel < best_rel:
            best_rel, best_h = rel, h
        if abs_err <= ABS_TOL or rel <= REL_TOL:
            print(f'  PASS FD at h={h:.0e}')
            print('F64_FORCE_GATES PASS')
            return 0
    print(f'FAIL FD: no h in {H_SWEEP} met abs≤{ABS_TOL} or rel≤{REL_TOL} (best rel={best_rel:.3e} @ h={best_h})')
    return 1


if __name__ == '__main__':
    sys.exit(main())
