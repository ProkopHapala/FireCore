#!/usr/bin/env python3
"""G4.2 standing oracle test — production GPU vs compiled FitREQH reference on identical scan inputs.

For each pair: (1) production GPU evaluation through the generalized harness (our builder's native
sites), (2) reference evaluator with production SR3 config + injected bundle (reference constructs
its OWN sites). Frame-matched comparison of the two model curves. Because the two constructions are
independent, agreement validates kernels+coefficients AND construction simultaneously; disagreement
localizes to one of them (use the explicit-site prototype path for isolation when this fails).

Predeclared gates (declared BEFORE the first run, do not tune to results):
  shifted-curve (both zeroed at max x0):  RMS <= 0.5 meV, max <= 2.0 meV over x0 < 5 A
  constant-offset consistency: |mean absolute offset| reported informationally — intramolecular
  content/exclusion policy differences (open G3) appear there, not in the shifted gate.

Exit nonzero if any pair fails the gate or cannot be evaluated. Usage:
  python3 test_oracle_scan_parity.py [pair ...]   pair format ACC:DON; default = review starter set
"""
import os
import sys
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, '../../..')))
sys.path.insert(0, this_dir)

from epair_scan import SCAN_DIR
from fitref_oracle import evaluate_reference
from eval_scan_pairs import evaluate_pair
from paolo_sr import load_paolo_atom_types

OUTDIR = os.path.join(this_dir, 'out_scan')
RMS_TOL_meV = 0.5
MAX_TOL_meV = 2.0
STARTER = [
    ('H2O', 'H2O'), ('HCOOH', 'HCOOH'), ('HCONH2', 'H2O'), ('CH2O', 'H2O'),
    ('NH3', 'HCONH2'), ('C4H3NO2', 'C4H5N'),  # shared scan label H_N, distinct fitted types
]


def compare_rows(rows_gpu, rows_ref, pairname):
    """Frame-matched comparison. Both row formats: (x0, E_model, E_wb97m) sorted by x0."""
    xg = [r[0] for r in rows_gpu]; xr = [r[0] for r in rows_ref]
    if len(xg) != len(xr) or max(abs(a - b) for a, b in zip(xg, xr)) > 1e-9:
        raise ValueError(f"{pairname}: GPU/oracle x0 grids differ — frame matching broken")
    Eg = np.array([r[1] for r in rows_gpu]); Er = np.array([r[1] for r in rows_ref]); xs = np.array(xg)
    # absolute offset diagnostics (informational)
    off = Eg - Er
    print(f"  absolute offset GPU-oracle: mean {off.mean()*1000:+.3f} meV  std {off.std()*1000:.3f} meV  (intramolecular/policy content, informational)", flush=True)
    # shifted gate: zero both curves at max x0
    Eg0 = Eg - Eg[-1]; Er0 = Er - Er[-1]
    d = (Eg0 - Er0)
    sel = xs < 5.0
    rms = float(np.sqrt((d[sel] ** 2).mean()) * 1000)
    mx = float(np.abs(d[sel]).max() * 1000)
    ok = (rms <= RMS_TOL_meV) and (mx <= MAX_TOL_meV)
    verdict = 'PASS' if ok else 'FAIL'
    print(f"  shifted-curve residual x0<5A: RMS {rms:.3f} meV max {mx:.3f} meV  (gates {RMS_TOL_meV}/{MAX_TOL_meV}) -> {verdict}", flush=True)
    return ok, rms, mx


def main():
    pairs = [tuple(p.split(':')) for p in sys.argv[1:]] if len(sys.argv) > 1 else STARTER
    repo_root = os.path.abspath(os.path.join(this_dir, '../../..'))
    atom_types = load_paolo_atom_types(repo_root)
    print(f"ORACLE PARITY TEST: {len(pairs)} pairs, predeclared gates RMS<={RMS_TOL_meV} meV max<={MAX_TOL_meV} meV", flush=True)
    nfail = 0
    results = []
    for i, (acc, don) in enumerate(pairs):
        sf = os.path.join(SCAN_DIR, f"{acc}-A1_{don}-D1-y.xyz")
        print(f"[{i+1}/{len(pairs)}] {acc}-{don}", flush=True)
        if not os.path.isfile(sf):
            print(f"  FAIL: no scan file {sf}", flush=True)
            nfail += 1
            continue
        try:
            rows_gpu, pairname, _, _ = evaluate_pair(sf, 'z 00', verbose=False)
            rows_ref = evaluate_reference(sf, 'z 00', atom_types, OUTDIR, verbose=True)
            ok, rms, mx = compare_rows(rows_gpu, rows_ref, f"{acc}-{don}")
            results.append((acc, don, rms, mx, ok))
            if not ok: nfail += 1
        except Exception as e:
            print(f"  FAIL {type(e).__name__}: {str(e)[:200]}", flush=True)
            nfail += 1
    print("\n=== ORACLE PARITY SUMMARY ===", flush=True)
    for acc, don, rms, mx, ok in results:
        print(f"  {acc}-{don}: RMS {rms:.3f} meV max {mx:.3f} meV {'PASS' if ok else 'FAIL'}", flush=True)
    if nfail:
        print(f"ORACLE_PARITY FAIL ({nfail}/{len(pairs)})", flush=True)
        return 1
    print(f"ORACLE_PARITY PASS ({len(pairs)}/{len(pairs)})", flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
