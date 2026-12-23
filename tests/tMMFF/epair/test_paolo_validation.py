#!/usr/bin/env python3
"""Paolo's validation sequence, checks 1-5 (tests/HBond_MD/reply_to_prokop_hbond_MD.md, section 7).

Reference = Paolo's own fitting code FitREQ_PN.h (float64), called on identical dimer geometries; it builds its OWN sites.
MD side = production OpenCL kernels (float32) + production builder. No DFT data needed (this checks the implementation, not the fit).

  1 isolated monomers: does the correction change energy/forces of one molecule?  + which bonded terms strain the ice-builder water (Q4)
  2 site coordinates of both codes, all acceptor-donor pairs;  interaction energy = E(dimer)-E(A)-E(B)
  3 radial + angular scans, separately for vdW / Coulomb / H2 / SR
  4 nitrogen site geometry: pyridine in-plane, HCN linear, H sites collinear with the X-H bond, N5/N6/N7 without site
  5 forces: MD forces with site forces transmitted to real atoms (chain rule through the site construction) vs
    central differences of the REFERENCE energy, sites rebuilt after every displacement

Tolerances declared before the first run: sites 1e-3 A, each channel 0.1 meV, forces 1e-3 eV/A.
Needs FITREQ_PN_LIBDIR=<dir with libFitREQ_PN_lib.so> if it is not in FireCore-fitREQH/cpp/Build.   Run from tests/tMMFF/epair.
"""
import os, sys, time
from copy import copy
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
from paolo_sr import load_paolo_atom_types, DATA, bundle_revision
from epair_system import load_fragment, assemble, build_system, site_geometry_report
from intramolecular_probe import ChannelEvaluator, CHANNELS, angle
from fitref_oracle import evaluate_reference_frames

OUT = os.path.join(HERE, 'out_paolo_validation'); os.makedirs(OUT, exist_ok=True)
SITE_TOL, CH_TOL, F_TOL = 1e-3, 1e-4, 1e-3    # A, eV, eV/A
CH5 = CHANNELS + ('vdW',)
NAMES = ('vdW', 'Coul', 'H2', 'SR')
SPECIES = ['NH3', 'HCN', 'C5H5N', 'CH2NH', 'C4H5N', 'C4H3NO2', 'HCONH2', 'H2O', 'HCOOH', 'CH2O']
RADII = [1.5, 1.7, 1.8, 1.9, 2.0, 2.2, 2.5, 3.0, 3.5, 4.5, 6.0]     # H(donor)...X(acceptor)
TILTS = [-60, -30, 0, 30, 60]                                       # donor molecule rotated about the acceptor atom
at = load_paolo_atom_types(ROOT)


def rot_to(a, b):
    """Proper rotation matrix R with R@a = b."""
    v, c = np.cross(a, b), a @ b
    if c < -1+1e-9:
        p = np.cross(a, [1., 0, 0] if abs(a[0]) < .9 else [0, 1., 0]); p /= np.linalg.norm(p); return 2*np.outer(p, p) - np.eye(3)
    K = np.array([[0, -v[2], v[1]], [v[2], 0, -v[0]], [-v[1], v[0], 0]]); return np.eye(3) + K + K@K/(1+c)

def rot_axis(u, deg):
    a = np.radians(deg); K = np.array([[0, -u[2], u[1]], [u[2], 0, -u[0]], [-u[1], u[0], 0]]); return np.eye(3) + np.sin(a)*K + (1-np.cos(a))*K@K

def channels(E):   # evaluator energies (base,SR,H2,full,vdW) -> (vdW,Coul,H2,SR)
    return np.array([E[4], E[0]-E[4], E[2]-E[0], E[1]-E[0]])

def real_forces_orig(mm, F):
    out = np.zeros((mm.idum0, 3)); out[mm.atom2orig[:mm.idum0]] = F[:mm.idum0]; return out


class Mono:
    def __init__(s, name):
        s.name = name; s.fr = load_fragment(os.path.join(DATA, 'mol_xyzs', name+'.xyz'), at)
        s.mm, s.info = build_system(*assemble([s.fr])[:4], at, frag_of=[0]*len(s.fr['types']))
        s.ev = ChannelEvaluator(s.mm, s.info, channels=CH5); s.xyz = s.mm.apos[:, :3].astype(np.float64)
        s.E, s.F = s.ev.evaluate(s.xyz, nonbonded_only=True); s.sites = {}
        for q in s.info['sites']:
            d = s.xyz[q['iatom']] - s.xyz[q['host']]; s.sites.setdefault((q['host_type'], q['kind']), (q['host_orig'], d/np.linalg.norm(d)))


def check1(M):
    print('\n=== 1. isolated molecules: effect of the correction on one molecule', flush=True); ok = True
    for m in M.values():
        dE, dF = m.E[3]-m.E[0], np.abs(m.F[3]-m.F[0]).max(); inter0 = abs(dE) < 1e-6 and dF < 1e-5
        print(f'  {m.name:8s} dE(SR+H2)={dE*1000:+9.4f} meV  max|dF|={dF:.2e} eV/A  {"zero" if inter0 else "NONZERO: correction acts between nonbonded atoms of the same molecule"}'); m.intra = not inter0
    ok &= not M['H2O'].intra
    print('  strain of the ice-builder water (O-H 0.9572 A, 109.47 deg); each term alone, other stiffnesses zero:')
    fr = M['H2O'].fr; c = np.radians(109.47122)/2
    ice = 0.9572*np.array([[0, 0, 0], [np.sin(c), np.cos(c), 0], [-np.sin(c), np.cos(c), 0]])
    for tag, pos in (('ice-builder', ice), ("Paolo's H2O", fr['pos'])):
        mm, info = build_system(fr['types'], pos, fr['qs'], fr['bonds'], at, frag_of=[0]*3); nn, i0 = mm.nnode, mm.idum0
        isd = np.asarray(mm.neighs)[:nn] >= i0; isO = np.array([fr['types'][int(o)] == 'O1' for o in mm.atom2orig[:nn]])
        def var(bond_r=0, bond_d=0, angO=0, angH=0, pi=0):
            r = copy(mm); r.bKs = mm.bKs.copy(); r.apars = mm.apars.copy(); r.Ksp = mm.Ksp.copy(); r.Kpp = mm.Kpp.copy()
            r.bKs[:nn] = np.where(isd, bond_d*mm.bKs[:nn], bond_r*mm.bKs[:nn]); r.apars[:nn, 2] *= np.where(isO, angO, angH); r.Ksp *= pi; r.Kpp *= pi; return r
        for name, kw in (('all terms', dict(bond_r=1, bond_d=1, angO=1, angH=1, pi=1)), ('O-H bonds', dict(bond_r=1)), ('site-host bonds', dict(bond_d=1)),
                         ('angles on O', dict(angO=1)), ('angles on H (site-H-O)', dict(angH=1)), ('pi-sigma on O', dict(pi=1))):
            E, F = ChannelEvaluator(var(**kw), info).evaluate(mm.apos[:, :3].astype(np.float64)); Fr = np.linalg.norm(F[3], axis=1)
            print(f'    {tag:12s} {name:24s} E={E[3]:+9.4f} eV  max|F| real {Fr[:i0].max():8.4f}  site {Fr[i0:mm.natoms].max():8.4f}  pi {Fr[mm.natoms:].max():8.4f} eV/A', flush=True)
        if tag == 'ice-builder': print(f'      parameters: apars(cos,sin half angle, K, piC0) O {mm.apars[:nn][isO][0].round(4)}  H {mm.apars[:nn][~isO][0].round(4)}  Ksp(O) {mm.Ksp[:nn][isO][0].round(3)}  bK(O) {mm.bKs[:nn][isO][0].round(2)} bL(O) {mm.bLs[:nn][isO][0].round(4)}')
    return ok


def dimer_frames(A, kA, D, kD, radii, tilts):
    """Donor X-H..acceptor: H on the acceptor site axis at distance r, donor site pointing at the acceptor atom; whole donor then tilted about the acceptor."""
    ia, ua = A.sites[kA]; ih, uh = D.sites[kD]; pa, pd = A.fr['pos'], D.fr['pos']; R = rot_to(uh, -ua)
    ax = np.cross(ua, [0.3, 0.5, 0.81]); ax /= np.linalg.norm(ax); out = []
    for t in tilts:
        T = rot_axis(ax, t)
        for r in radii: out.append({'pos': np.vstack([pa, ((pd-pd[ih])@R.T + r*ua)@T.T + pa[ia]]), 'qs': np.concatenate([A.fr['qs'], D.fr['qs']]), 'n0': len(pa), 'etot': 0.0, 'r': r, 't': t})
    return out


class Dimer:
    def __init__(s, A, D, pos):
        types, _, qs, bonds, frag = assemble([A.fr, D.fr]); s.types = types; s.A, s.D = A, D
        s.mm, s.info = build_system(types, pos, qs, bonds, at, frag_of=frag); s.ev = ChannelEvaluator(s.mm, s.info, channels=CH5); s.nA = len(A.fr['types'])
        s.b2o = np.asarray(s.mm.atom2orig[:s.mm.idum0]); s.hosts = [int(s.mm.atom2orig[int(h)]) for h in s.mm.epairHost[:s.mm.ndum]]

    def match_sites(s, ref):
        """Map MD dummies onto reference sites (same host, nearest). Returns reference column index per MD dummy, and max distance."""
        host = ref['host']; real = np.where(host < 0)[0]; o_of = {int(c): o for o, c in enumerate(real)}
        nA_ref = None; cols = []; dmax = 0.0; used = set()
        dref = [(c, o_of[int(host[c])]) for c in np.where(host >= 0)[0]]
        if sorted(o for _, o in dref) != sorted(s.hosts): raise RuntimeError(f'{s.A.name}-{s.D.name}: site hosts differ MD {sorted(s.hosts)} ref {sorted(o for _, o in dref)}')
        for k, h in enumerate(s.hosts):
            p = s.mm.apos[s.mm.idum0+k, :3]; d, c = min((np.linalg.norm(ref['pos'][0, c]-p), c) for c, o in dref if o == h and c not in used)
            used.add(c); cols.append(c); dmax = max(dmax, d)
        s.real, s.cols = real, cols; return dmax

    def eval_at(s, posref):
        """Production kernels at the geometry (real atoms AND sites) used by the reference frame. Interaction part = dimer - monomers."""
        x = s.mm.apos[:, :3].astype(np.float64).copy(); x[:s.mm.idum0] = posref[s.real][s.b2o]; x[s.mm.idum0:s.mm.natoms] = posref[s.cols]
        return s.ev.evaluate(x, nonbonded_only=True)


def checks23(M):
    print(f'\n=== 2+3. all acceptor site x donor site dimers, {len(RADII)} distances x {len(TILTS)} angles: MD minus Paolo code, per channel', flush=True)
    acc = [(m, k) for m in M.values() for k in m.sites if k[1] == 'lonepair']; don = [(m, k) for m in M.values() for k in m.sites if k[1] == 'sigma']
    rows = []; ok = True; dsite_max = 0; n = 0; rep = open(os.path.join(OUT, 'channels.dat'), 'w'); rep.write('# acceptor donor r tilt | MD: vdW Coul H2 SR | Paolo code: vdW Coul H2 SR  [eV]\n')
    for A, kA in acc:
        for D, kD in don:
            fr = dimer_frames(A, kA, D, kD, RADII, TILTS); dm = Dimer(A, D, fr[0]['pos']); ref = evaluate_reference_frames(dm.types, fr, OUT)
            ds = dm.match_sites(ref); dsite_max = max(dsite_max, ds); e0 = channels(A.E)+channels(D.E)
            md = np.array([channels(dm.eval_at(p)[0])-e0 for p in ref['pos']]); err = np.abs(md-ref['channels']).max(axis=0); n += len(fr)
            for f, a, b in zip(fr, md, ref['channels']): rep.write(f"{A.name}:{kA[0]} {D.name}:{kD[0]} {f['r']} {f['t']} | "+' '.join(f'{v:.7f}' for v in a)+' | '+' '.join(f'{v:.7f}' for v in b)+'\n')
            i = int(np.argmin(ref['total'])); rows.append((ds, err, f"{A.name}:{kA[0]}..{kD[0]}:{D.name}", ref['total'][i], fr[i]['r'], fr[i]['t'])); ok &= ds < SITE_TOL and (err < CH_TOL).all()
    print(f'  {len(rows)} pairs, {n} geometries; largest site-position difference {dsite_max:.2e} A (tol {SITE_TOL})')
    print('  largest |MD - Paolo| per channel [meV]: ' + '  '.join(f'{c} {max(r[1][i] for r in rows)*1000:.4f}' for i, c in enumerate(NAMES)) + f'   (tol {CH_TOL*1000} meV)')
    for r in sorted(rows, key=lambda r: -max(r[1].max()/CH_TOL, r[0]/SITE_TOL))[:5]: print(f'    worst: {r[2]:28s} site {r[0]:.1e} A  channels [meV] {np.round(r[1]*1000, 4)}')
    print('  best scanned geometry of common pairs (not relaxed):')
    for r in rows:
        if r[2] in ('H2O:O1..H7:H2O', 'C5H5N:N3..H7:H2O', 'NH3:N1..H7:H2O', 'HCN:N2..H2:HCN', 'HCONH2:O3..H6:HCONH2', 'HCOOH:O4..H8:HCOOH'): print(f'    {r[2]:26s} E={r[3]*1000:8.1f} meV at r={r[4]} A tilt={r[5]}')
    return ok


def check4(M):
    print('\n=== 4. nitrogen and hydrogen site geometry', flush=True); ok = True
    for name in ('C5H5N', 'HCN', 'CH2NH', 'NH3', 'C4H5N', 'C4H3NO2', 'HCONH2'):
        m = M[name]; p = m.xyz[:m.mm.idum0]; nrm = np.linalg.svd(p-p.mean(0))[2][2]
        nN = sum(1 for s in m.info['sites'] if s['host_type'][0] == 'N'); want = 1 if name in ('C5H5N', 'HCN', 'CH2NH', 'NH3') else 0; ok &= nN == want
        for s in site_geometry_report(m.mm, m.info):
            if s['host_type'][0] not in 'NH': continue
            d = (m.xyz[s['iatom']]-m.xyz[s['host']])/s['r_host']; angs = [a for _, a in s['angles_to_host_bonds']]; oop = np.degrees(np.arcsin(min(1, abs(d@nrm)))); msg = ''
            if name in ('C5H5N', 'CH2NH') and s['kind'] == 'lonepair': good = oop < 1.0; msg = f'out of molecular plane {oop:.2f} deg'
            elif s['kind'] == 'sigma' or name == 'HCN': good = abs(angs[0]-180) < 0.5; msg = 'collinear'
            else: good = True
            ok &= good and abs(s['r_host']-1.2) < 1e-4
            if s['host_type'][0] == 'N' or name == 'HCN': print(f"  {name:8s} {s['host_type']} {s['kind']:8s} r={s['r_host']:.4f} A  angles to bonds {np.round(angs, 1)} deg {msg} {'ok' if good else 'WRONG'}")
        if not want: print(f'  {name:8s} N without lone-pair site: {"ok" if nN == 0 else "WRONG"}')
    return ok


def check5(M, h=1e-4):
    print('\n=== 5. forces on real atoms (site forces transmitted by chain rule) vs finite differences of Paolo energy', flush=True); ok = True
    for a, ka, d, kd in (('H2O', 'O1', 'H2O', 'H7'), ('C5H5N', 'N3', 'H2O', 'H7'), ('HCN', 'N2', 'HCN', 'H2'), ('NH3', 'N1', 'HCN', 'H2'), ('CH2NH', 'N4', 'H2O', 'H7'), ('HCONH2', 'O3', 'HCONH2', 'H6'), ('HCOOH', 'O4', 'HCOOH', 'H8'), ('C4H3NO2', 'O3', 'C4H5N', 'H4')):
        A, D = M[a], M[d]; f0 = dimer_frames(A, (ka, 'lonepair'), D, (kd, 'sigma'), [1.9], [20])[0]; nat = len(f0['pos']); fr = [f0]
        for i in range(nat):
            for c in range(3):
                for sg in (1, -1): p = f0['pos'].copy(); p[i, c] += sg*h; fr.append({**f0, 'pos': p})
        dm = Dimer(A, D, f0['pos']); ref = evaluate_reference_frames(dm.types, fr, OUT); dm.match_sites(ref)
        def fd(x): return (x[1::2]-x[2::2]).reshape((nat, 3)+x.shape[1:])/(2*h)
        Fref = -fd(ref['total']); J = fd(ref['pos'][:, dm.cols])     # J[i,c,k,:] = d site_k / d x_ic
        F = dm.eval_at(ref['pos'][0])[1][3]; Freal = real_forces_orig(dm.mm, F); Fs = F[dm.mm.idum0:dm.mm.natoms].copy()
        for X, off in ((A, 0), (D, dm.nA)):   # remove the intramolecular nonbonded part (monomers at the same internal geometry)
            pX = ref['pos'][0]; x = X.xyz.copy(); mmx = X.mm; x[:mmx.idum0] = pX[dm.real][off+np.asarray(mmx.atom2orig[:mmx.idum0])]
            own = [k for k, hh in enumerate(dm.hosts) if off <= hh < off+len(X.fr['types'])]; order = []
            for k in range(mmx.ndum):       # monomer dummy k -> dimer dummy: same host, k-th site on that host
                hh = off+int(mmx.atom2orig[int(mmx.epairHost[k])]); order.append([q for q in own if dm.hosts[q] == hh and q not in order][0])
            x[mmx.idum0:mmx.natoms] = pX[dm.cols][order]; Fm = X.ev.evaluate(x, nonbonded_only=True)[1][3]
            Freal[off:off+len(X.fr['types'])] -= real_forces_orig(mmx, Fm); Fs[order] -= Fm[mmx.idum0:mmx.natoms]
        Fmd = Freal + np.einsum('icke,ke->ic', J, Fs); err = np.abs(Fmd-Fref).max(); raw = np.abs(Freal-Fref).max(); good = err < F_TOL; ok &= good
        print(f'  {a}..{d:8s} max|F|={np.abs(Fref).max():.4f}  max|MD-FD|={err:.2e} eV/A {"ok" if good else "WRONG"}   (if site forces were dropped: {raw:.2e}; net force MD {np.abs(Fmd.sum(0)).max():.1e})', flush=True)
    return ok


def main():
    t0 = time.time(); np.set_printoptions(linewidth=200, suppress=True); print('bundle', bundle_revision()); M = {s: Mono(s) for s in SPECIES}
    res = {'1 isolated water': check1(M), '2+3 sites, energies per channel': checks23(M), '4 N/H site geometry': check4(M), '5 forces': check5(M)}
    print(f'\n=== SUMMARY  ({time.time()-t0:.0f} s)')
    for k, v in res.items(): print(f'  {k:34s} {"PASS" if v else "FAIL"}')
    print('PAOLO_VALIDATION', 'PASS' if all(res.values()) else 'FAIL'); return 0 if all(res.values()) else 1

if __name__ == '__main__': sys.exit(main())
