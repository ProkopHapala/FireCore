#!/usr/bin/env python3
"""Pull deca-alanine apart by its end N atoms with Paolo's H-bond correction. See README_pulling.md.
  python3 pull_decaalanine.py relaxed              T=0 relaxed scan, pull then release
  python3 pull_decaalanine.py thermal              300 K, starts from the relaxed-scan geometries
  add --ff MMFF for MMFFsp3 bonded terms (default UFF), --no_hbond to switch the H-bond correction off, --plot to draw figures from existing results
"""
import os, sys, argparse, subprocess, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); sys.path.insert(0, os.path.join(HERE, '../..'))
from pyBall import MMFF_pulling as pul

def log(*a): print(*a, file=sys.stderr, flush=True)   # stdout belongs to the C++ library and goes to the log file

def write_xyz(fname, types, frames, comments):
    with open(fname, 'w') as f:
        for X, c in zip(frames, comments): f.write(f"{len(types)}\n{c}\n"+''.join(f"{t[0]} {x[0]:.4f} {x[1]:.4f} {x[2]:.4f}\n" for t, x in zip(types, X)))

def save_table(fname, cols, head):
    with open(fname, 'w') as f: f.write(f"# {head}\n# {' '.join(cols)}\n"); np.savetxt(f, np.column_stack(list(cols.values())), fmt='%12.6f')

def run_relaxed(a, tag):
    p = pul.Pull(a.xyz, a.constraints, nSys=1, K=a.K, hbond_corr=not a.no_hbond, ff=a.ff); lams = np.linspace(0, 1, a.nwin)
    log("pulling (L increasing)");   fw, gf = pul.relaxed_scan(p, lams, a.Fconv, log=log)
    log("releasing (L decreasing)"); bw, gb = pul.relaxed_scan(p, lams[::-1], a.Fconv, log=log); bw, gb = bw[::-1], gb[::-1]
    for d, rows, g in (('pull', fw, gf), ('release', bw, gb)):
        c = {k: np.array([r[k] for r in rows]) for k in ('lam', 'L0', 'L', 'E', 'f', 'f_ff', 'Espring', 'hb7', 'hb10', 'hb13', 'lsite', 'Fres')}
        save_table(f"{tag}_relaxed_{d}.dat", dict([('lambda', c.pop('lam')), ('distance', c.pop('L0'))]+list(c.items())), f"T=0 relaxed scan, K={a.K} eV/A^2, energies eV, force eV/A")
        write_xyz(f"{tag}_relaxed_{d}.xyz", p.types, [x[p.idx, :3] for x in g], [f"L0={r['L0']:.3f} E={r['E']:.5f} f={r['f']:.5f}" for r in rows])
        U = c['E']+c['Espring']; W = pul.integrate(np.array([r['L0'] for r in rows]), c['f'], 0*c['f'])[0]
        log(f"{d}: E+Espring rises by {U[-1]-U[0]:.3f} eV over the scan, integral of force {W[-1]:.3f} eV (equal if the path is smooth; difference = energy released in sudden jumps)")
    np.savez(f"{tag}_relaxed_geoms.npz", lam=lams, pull=np.array(gf), release=np.array(gb))

def run_thermal(a, tag):
    fn = f"{tag}_relaxed_geoms.npz"
    if not os.path.exists(fn): raise SystemExit(f"{fn} missing: run the relaxed scan first")
    g = np.load(fn); nw = len(g['lam']); nS = nw*a.nrep; lam = np.tile(g['lam'], a.nrep)
    p = pul.Pull(a.xyz, a.constraints, nSys=nS, K=a.K_md, hbond_corr=not a.no_hbond, ff=a.ff)
    p.set_positions(np.concatenate([g['pull'] if r % 2 == 0 else g['release'] for r in range(a.nrep)]), lam)   # even replicas start folded-side, odd ones unfolded-side
    log(f"{nw} windows x {a.nrep} replicas, T={a.T} K, {a.nprod} steps ({a.nprod*a.dt*10.18e-3:.0f} ps) per replica"); t = time.time()
    S = pul.thermal_scan(p, a.T, a.gamma, a.dt, a.neq, a.nprod, a.nper, a.seed, log=log); log(f"  {time.time()-t:.0f} s")
    m = {k: v.mean(0).reshape(a.nrep, nw) for k, v in S.items()}; L = p.L(g['lam']); av = {k: v.mean(0) for k, v in m.items()}
    err = m['f'].std(0, ddof=1)/np.sqrt(a.nrep); F, Fe = pul.integrate(L, av['f'], err); dLdl = L[-1]-L[0]
    dirs = [pul.integrate(L, m['f'][r::2].mean(0), 0*L)[0] for r in (0, 1)]
    save_table(f"{tag}_thermal_{a.T:.0f}K.dat", {'lambda': g['lam'], 'TI_dE/dlambda': av['f']*dLdl, 'TI_sigma': err*dLdl, 'TI_F': F, 'TI_err': Fe, 'distance': L, 'Lmean': av['L'], 'f': av['f'], 'f_err': err, 'f_ff': av['f_ff'],
        'F_from_pull': dirs[0], 'F_from_release': dirs[1], 'hb7': av['hb7'], 'hb10': av['hb10'], 'hb13': av['hb13'], 'lsite': av['lsite'], 'Tkin': av['Tkin']},
        f"T={a.T} K, K={a.K_md} eV/A^2, {a.nrep} replicas x {a.nprod} steps; first columns as in Milan's *_free_energy.dat; energies eV, L in A")
    for i in range(nw): log(f"  L0 {L[i]:6.2f} A  mean force {av['f'][i]:8.4f} +- {err[i]:.4f} (from FF force {av['f_ff'][i]:8.4f}) eV/A  F {F[i]:7.3f} +- {Fe[i]:.3f} eV  H-bonds {av['hb7'][i]:.1f}/{av['hb10'][i]:.1f}/{av['hb13'][i]:.1f}")
    log(f"T_kin {S['Tkin'].mean():.1f} K | site length {av['lsite'].mean():.3f} A (nominal 1.2) | F(end): from pull geometries {dirs[0][-1]:.3f}, from release geometries {dirs[1][-1]:.3f} eV; largest gap along the path {np.abs(dirs[0]-dirs[1]).max():.3f} eV")

def plot(a):
    import matplotlib; matplotlib.use('Agg'); import matplotlib.pyplot as plt
    def rd(f): h = [l for l in open(f) if l.startswith('#')][-1][1:].split(); return dict(zip(h, np.loadtxt(f).T))
    fig, ax = plt.subplots(3, 1, figsize=(7, 9), sharex=True)
    for name, lab, c in (('hb', 'H-bond correction on', 'C0'), ('nohb', 'correction off', 'C1')):
        for d, ls in (('pull', '-'), ('release', ':')):
            f = f"{a.out}/{a.ff.lower()}_{name}_relaxed_{d}.dat"
            if os.path.exists(f): t = rd(f); ax[0].plot(t['distance'], t['E']-t['E'].min(), c+ls, label=f"{lab}, T=0 {d}"); ax[1].plot(t['distance'], t['f'], c+ls, lw=0.8)
        f = f"{a.out}/{a.ff.lower()}_{name}_thermal_{a.T:.0f}K.dat"
        if os.path.exists(f):
            t = rd(f); ax[0].errorbar(t['distance'], t['TI_F'], t['TI_err'], color=c, marker='o', ms=3, label=f"{lab}, F at {a.T:.0f} K"); ax[1].errorbar(t['distance'], t['f'], t['f_err'], color=c, marker='o', ms=3)
            ax[2].plot(t['distance'], t['hb7']+t['hb10']+t['hb13'], c+'o-', ms=3)
    ax[0].set_ylabel('E - Emin,  F [eV]'); ax[1].set_ylabel('force dF/dL [eV/A]'); ax[2].set_ylabel(f'H-bonds at {a.T:.0f} K'); ax[2].set_xlabel('distance between the end N atoms [A]'); ax[0].set_title(a.ff); ax[0].legend(fontsize=7)
    for x in ax: x.grid(alpha=0.3)
    fig.tight_layout(); fig.savefig(f"{a.out}/pulling_{a.ff}.png", dpi=130, bbox_inches='tight'); print(f"{a.out}/pulling_{a.ff}.png")

if __name__ == '__main__':
    q = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter); q.add_argument('mode', nargs='?', choices=['relaxed', 'thermal'])
    for n, d in (('xyz', HERE+'/decaalanine.xyz'), ('constraints', HERE+'/constraints_decaalanine.txt'), ('out', HERE+'/out_pull')): q.add_argument('--'+n, default=d)
    q.add_argument('--ff', choices=['UFF', 'MMFF'], default='UFF', help='bonded terms; the non-bonded model is the same'); q.add_argument('--nwin', type=int, default=45, help='windows between lambda=0 and 1'); q.add_argument('--K', type=float, default=10., help='end springs, relaxed scan [eV/A^2]'); q.add_argument('--Fconv', type=float, help='default 2e-4 (UFF), 1e-4 (MMFF)')
    q.add_argument('--K_md', type=float, default=1., help='end springs in MD; softer = less noise in the mean force'); q.add_argument('-T', type=float, default=300.); q.add_argument('--gamma', type=float, default=0.1); q.add_argument('--dt', type=float, default=0.05)
    q.add_argument('--nrep', type=int, default=4, help='replicas per window, even'); q.add_argument('--neq', type=int, default=20000); q.add_argument('--nprod', type=int, default=100000); q.add_argument('--nper', type=int, default=100, help='steps between samples'); q.add_argument('--seed', type=float, default=1.)
    q.add_argument('--no_hbond', action='store_true'); q.add_argument('--plot', action='store_true'); q.add_argument('--worker', action='store_true', help=argparse.SUPPRESS); a = q.parse_args()
    if a.nrep < 2 or a.nrep % 2: q.error('--nrep must be even and >= 2 (error bars and start-dependence check)')
    for k in ('xyz', 'constraints', 'out'): setattr(a, k, os.path.abspath(getattr(a, k)))
    if a.Fconv is None: a.Fconv = 2e-4 if a.ff == 'UFF' else 1e-4
    os.makedirs(a.out, exist_ok=True); tag = f"{a.out}/{a.ff.lower()}_{'nohb' if a.no_hbond else 'hb'}"
    if a.worker: {'relaxed': run_relaxed, 'thermal': run_thermal}[a.mode](a, tag); sys.exit()
    if a.mode:   # the C++ library prints a lot and may call exit(): run it in a child, keep its output in a log, show the end of it on failure
        lg = f"{tag}_{a.mode}.log"
        with open(lg, 'w') as f: rc = subprocess.run([sys.executable, os.path.abspath(__file__), *sys.argv[1:], '--worker'], stdout=f).returncode
        if rc: print(''.join(open(lg, errors='replace').readlines()[-25:]), f"\nFAILED (exit {rc}), full log {lg}"); sys.exit(1)
        print(f"done, results {tag}_{a.mode}*, library log {lg}")
    if a.plot: plot(a)
    if not (a.mode or a.plot): q.error('give a mode (relaxed, thermal) or --plot')
