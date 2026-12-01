#!/usr/bin/env python3
"""Standalone subprocess runner for the compiled FitREQH reference evaluator.

MUST be import-clean of FireCore's pyBall (both repos ship a 'pyBall' package — same-process
import is impossible). Inputs are fully prepared: injected type table + scan file.
Writes per-frame model energies in FILE order to the output dat (one 'x0 tag E' per line).

Usage: python3 fitref_eval_subprocess.py <scanfile> <injected_AtomTypes.dat> <out.dat>
"""
import sys
import os
import numpy as np

FITREQH = '/home/prokophapala/git/FireCore-fitREQH'
TDIR = os.path.join(FITREQH, 'tests/tFitREQ_PN')


def main():
    scanfile, injfile, outdat = sys.argv[1], sys.argv[2], sys.argv[3]
    print(f"fitref subprocess: {os.path.basename(scanfile)}", flush=True)
    sys.path.insert(0, FITREQH)
    os.chdir(TDIR)   # reference harness resolves some resources relative to cwd
    from pyBall import FitREQ_PN as fit
    fit.setVerbosity(verbosity=0, idebug=0, PrintDOFs=0, PrintfDOFs=0, PrintBeforReg=0, PrintAfterReg=0, PrintOverRepulsive=0)
    fit.setModel(ivdW=4, iCoul=1, iHbond=2, Epairs=1, iEpairs=3, kMorse=1.6, Lepairs=1.2, bPN=True,
                 svdW=1.0, sCoul=1.0, sHcorr=1.0, sEpairs=1.0, SRcut=4.0, SR4m=2, SR4n=2)
    fit.loadTypes(fEtypes='data/ElementTypes.dat', fAtypes=injfile)
    ndof = fit.loadDOFSelection('data/dofSelection_run.dat')   # required for internal allocation even in evaluation-only mode (skipping segfaults)
    nsamp = fit.loadXYZ(scanfile, bAddEpairs=True, bAppend=False)   # reference constructs its OWN sites
    print(f"  loaded {nsamp} samples, evaluating...", flush=True)
    fit.getBuffs()
    Eerr, Es, Fs = fit.getEs(bDOFtoTypes=False, bEs=True)
    Es = np.array(Es, dtype=float)
    if not np.all(np.isfinite(Es)):
        raise RuntimeError(f"reference evaluator produced NaN/inf energies on {scanfile}")

    # parse frame headers in file order for x0/tag alignment
    lines = open(scanfile).read().splitlines()
    rows = []
    i = 0
    while i < len(lines):
        n = int(lines[i].split()[0])
        tk = lines[i + 1].split()
        ix = tk.index('x0')
        rows.append((float(tk[ix + 1]), ' '.join(tk[ix + 2:])))
        i += 2 + n
    if len(rows) != len(Es):
        raise RuntimeError(f"frame count {len(rows)} != energy count {len(Es)}")
    with open(outdat, 'w') as f:
        f.write("# x0 tag E_model_eV   (file order)\n")
        for (x0, tag), E in zip(rows, Es):
            f.write(f"{x0:10.4f} {E:.10f} {tag}\n")
    print(f"  wrote {len(Es)} energies -> {outdat}", flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
