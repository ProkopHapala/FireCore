"""Batch scan-matrix evaluation: evaluate many pairs in one process (GPU context and
kernel binaries are reused), write per-pair CSVs + a consolidated CSV summary.
Thin orchestration over epair_scan/eval_scan_pairs — no logic here.
Usage:  python3 eval_scan_matrix.py [pair1 pair2 ...]   # pair format ACC:DON, default = tier-1 priority set
"""
import sys, os
sys.path.insert(0, os.path.abspath('.'))
sys.path.insert(0, os.path.abspath('../../..'))
import numpy as np
from eval_scan_pairs import evaluate_pair

SCAN_DIR = '/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split'
OUTDIR   = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out_scan')
os.makedirs(OUTDIR, exist_ok=True)

TIER1 = [('H2O','H2O'), ('H2O','NH3'), ('NH3','NH3'), ('H2O','HCN'), ('HCN','H2O'), ('H2O','HCONH2'), ('HCONH2','H2O'), ('H2O','HCOOH'), ('NH3','HCOOH'), ('HCOOH','HCOOH'), ('C5H5N','H2O')]

def summarize(rows):
    """Return dict of key metrics for one z00 pair evaluation. Implementation+fit residual vs wb97m is informational (fit error dominates)."""
    x0max = max(r[0] for r in rows)
    ref = [r for r in rows if r[0] == x0max][0]
    xs  = np.array([r[0] for r in rows])
    Em  = np.array([r[1]-ref[1] for r in rows])
    Er  = np.array([r[2]-ref[2] for r in rows])
    sel = xs < 5.0
    d = (Em - Er)[sel]
    imin, jmin = int(np.argmin(Em)), int(np.argmin(Er))
    return dict(Emin_mod=Em[imin], x0_mod=xs[imin], Emin_ref=Er[jmin], x0_ref=xs[jmin], rms_meV=float(np.sqrt((d**2).mean()))*1000.0, max_meV=float(np.abs(d).max())*1000.0)

def run_matrix(pairs, slice_tag='z 00'):
    print(f"scan matrix batch: {len(pairs)} pairs, slice '{slice_tag}'", flush=True)
    lines = ['acceptor,donor,Emin_mod_eV,x0_mod_A,Emin_ref_eV,x0_ref_A,rms_meV,max_meV,status']
    nfail = 0
    for i, (acc, don) in enumerate(pairs):
        sf = os.path.join(SCAN_DIR, f"{acc}-A1_{don}-D1-y.xyz")
        if not os.path.isfile(sf):
            print(f"[{i+1}/{len(pairs)}] {acc}-{don}: FAIL (no scan file {sf})", flush=True)
            lines.append(f"{acc},{don},,,,,,,no_scan_file")
            nfail += 1
            continue
        print(f"[{i+1}/{len(pairs)}] evaluating {acc}-{don} ...", flush=True)
        try:
            rows, pairname, _, st = evaluate_pair(sf, slice_tag, verbose=False)
            s = summarize(rows)
            print(f"  -> min {s['Emin_mod']:+.4f} eV @{s['x0_mod']:.2f} (ref {s['Emin_ref']:+.4f} @{s['x0_ref']:.2f})  rms {s['rms_meV']:.1f} meV", flush=True)
            lines.append(f"{acc},{don},{s['Emin_mod']:.5f},{s['x0_mod']:.2f},{s['Emin_ref']:.5f},{s['x0_ref']:.2f},{s['rms_meV']:.2f},{s['max_meV']:.2f},ok")
        except Exception as e:
            print(f"  -> FAIL {type(e).__name__}: {str(e)[:120]}", flush=True)
            lines.append(f"{acc},{don},,,,,,,FAIL_{type(e).__name__}")
            nfail += 1
    outcsv = os.path.join(OUTDIR, f"matrix_summary_{slice_tag.replace(' ','')}.csv")
    with open(outcsv, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f"batch done. summary CSV: {outcsv}", flush=True)
    if nfail:
        print(f"SCAN_MATRIX FAIL ({nfail}/{len(pairs)} pairs failed)", flush=True)
        return 1
    print(f"SCAN_MATRIX PASS ({len(pairs)}/{len(pairs)} pairs evaluated)", flush=True)
    return 0

if __name__ == '__main__':
    pairs = [tuple(p.split(':')) for p in sys.argv[1:]] if len(sys.argv) > 1 else TIER1
    sys.exit(run_matrix(pairs))
