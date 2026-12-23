#!/usr/bin/env python3
"""Checks of pyBall/MMFF_pulling.py on deca-alanine (~20 s): python3 test_pulling.py [UFF|MMFF]
 1 mapping: pinned atoms are the file atoms 0 and 93   2 relaxed force = d(E+Espring)/dL by finite difference   3 spring force = force-field force on the ends
 4 thermostat: T_kin, and <spring force> = <force-field force>   5 --no_hbond zeroes the H2 term, and the correction lowers the energy"""
import os, sys, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, HERE+'/../..')
XYZ, CON = HERE+'/decaalanine.xyz', HERE+'/constraints_decaalanine.txt'

def worker(corr, ff):
    from pyBall import MMFF_pulling as pul
    say = lambda *a: print(*a, file=sys.stderr, flush=True); bad = 0
    def check(ok, msg): nonlocal bad; bad += not ok; say(('PASS ' if ok else 'FAIL ')+msg)
    nS = 32; p = pul.Pull(XYZ, CON, nSys=nS, K=10., hbond_corr=corr, ff=ff)
    if not corr:
        E0 = p.energy()[0]; REQ = np.asarray(p.m.gpu_REQs)[0]; check(np.abs(REQ[:, 3]).max() == 0, "5a H2 amplitudes are zero")
        say(f"     no-correction energy at the start geometry {E0:.5f} eV"); print(f"ENERGY_OFF {E0:.8f}"); sys.exit(bad)
    print(f"ENERGY_ON {p.energy()[0]:.8f}")
    check(p.types[p.ends[0]] == 'N1' and p.types[p.ends[1]] == 'N7' and p.idx[93] != 93, f"1 ends are N1 and N7, file index 93 = library row {p.idx[93]}")
    lam0 = 0.70; p.set_lambda(np.linspace(0, lam0, 1)[0]); p.set_lambda(lam0); p.relax(60000, 1e-4); geo = p.get_positions(); h = 0.02/(p.L(1.)-p.L(0.)); lam = np.full(nS, lam0); lam[1::3] -= h; lam[2::3] += h
    p.set_positions(geo, np.full(nS, lam0)); p.set_lambda(lam); n, res = p.relax(60000, 1e-4); o = p.observe(); U = p.energy()+o['Espring']; fd = (U[2]-U[1])/(p.L(lam[2])-p.L(lam[1]))
    check(abs(fd-o['f'][0]) < 5e-3, f"2 force {o['f'][0]:.5f}, finite difference dU/dL {fd:.5f} eV/A (residual {res:.1e}, {n} steps)")
    check(np.abs(o['f']-o['f_ff']).max() < 3e-4, f"3 spring force = force-field force, max difference {np.abs(o['f']-o['f_ff']).max():.1e} eV/A")
    p.K = 1.; p.set_positions(geo, np.full(nS, lam0)); S = pul.thermal_scan(p, 300., nEq=10000, nProd=40000, log=lambda *a: None)
    T = S['Tkin'].mean(0); check(abs(T.mean()-300) < 4*T.std()/np.sqrt(nS)+3, f"4a T_kin {T.mean():.1f} +- {T.std()/np.sqrt(nS):.1f} K")
    d = (S['f']-S['f_ff']).mean(0); e = d.std()/np.sqrt(nS); check(abs(d.mean()) < 4*e, f"4b <spring force> - <force-field force> = {d.mean():.4f} +- {e:.4f} eV/A; <force> {S['f'].mean():.4f}; error of <force> over replicas: spring {S['f'].mean(0).std()/np.sqrt(nS):.4f}, force-field {S['f_ff'].mean(0).std()/np.sqrt(nS):.4f}")
    sys.exit(bad)

if __name__ == '__main__':
    if len(sys.argv) > 2: worker(sys.argv[1] == 'on', sys.argv[2])
    ff = sys.argv[1] if len(sys.argv) > 1 else 'UFF'; print(ff, flush=True); E, rc = [], 0
    for m in ('on', 'off'):
        r = subprocess.run([sys.executable, os.path.abspath(__file__), m, ff], stdout=subprocess.PIPE, text=True, errors='replace'); rc += r.returncode; ls = [l for l in r.stdout.splitlines() if l.startswith('ENERGY_')]
        if not ls: print(r.stdout[-2000:]); sys.exit("worker died")
        E.append(float(ls[0].split()[1]))
    ok = E[1]-E[0] > 0.05; print(f"{'PASS' if ok else 'FAIL'} 5b correction lowers the start energy by {E[1]-E[0]:.4f} eV"); sys.exit(rc+(not ok))
