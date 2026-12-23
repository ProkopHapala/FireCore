#!/usr/bin/env python3
"""Paolo's H-bond correction on deca-alanine: pyOpenCL against C++ (pyBall/MMFF_multi via MMFF_pulling). Seconds: python3 test_pyocl_vs_cpp.py [UFF|MMFF]
  UFF   pyBall/OCL/UFF_PN.py: forces, energies, 300 K averages
  MMFF  pyBall/OCL/MolecularDynamics.py (topology built independently in Python): forces, energy"""
import os, sys, time
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '../..')); sys.path[:0] = [ROOT, ROOT+'/tests/tMMFF/epair']
from pyBall import MMFF_pulling as pul
from pyBall.OCL.UFF_PN import UFF_PN, export_uff_pn
ff = sys.argv[1] if len(sys.argv) > 1 else 'UFF'; nSys = 64 if ff == 'UFF' else 1; rc = 0; out = [ff]
def check(name, ok, msg): global rc; rc |= not ok; out.append(f"{'PASS' if ok else 'FAIL'} {name}: {msg}")
def stat(x): b = x.mean(0); return b.mean(), b.std(ddof=1)/np.sqrt(len(b))   # replicas are independent
def finish(): print('\n'.join(out), file=sys.stderr); sys.stdout.flush(); sys.stderr.flush(); os._exit(rc)

def test_mmff():
    from paolo_sr import load_paolo_atom_types
    from epair_system import _bonds_by_distance, build_system
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    fn = HERE+'/decaalanine.xyz'; p = pul.Pull(fn, HERE+'/constraints_decaalanine.txt', ff='MMFF'); m = p.m; at = load_paolo_atom_types(ROOT); q = pul.load_xyz_types(fn)[2]
    mm, info = build_system(p.types, p.pos0, q, _bonds_by_distance(p.pos0, [at[t].element_name for t in p.types]), at); bc = info['bconfig']; na, nr, nn = info['natoms'], info['idum0'], info['nnode']
    md = MolecularDynamics(nloc=32, enable_nonbond=True); md.realloc(mm, nSystems=1); md.setup_kernels()
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split', idum0=nr, ndum=info['ndum'], alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp']); md.pack_system(0, mm)
    row = np.full(info['nvecs'], -1); row[:nr] = p.idx[np.array(mm.atom2orig[:nr], int)]; X = p.get_positions()[0, :, :3]; P = np.array(mm.apos)[:, :3]   # row[py] = C++ row
    for s in info['sites']:   # same host, nearest direction
        h = row[s['host']]; c = [int(x) for x, hh in zip(p.sites, p.hosts) if hh == h and x not in row]; row[s['iatom']] = c[int(np.argmin([np.linalg.norm(X[x]-X[h]-P[s['iatom']]+P[s['host']]) for x in c]))]
    row[na:] = p.na+row[:nn]; check('same topology', na == p.na and nn == int(m.nnode) and len(set(row)) == len(row) and row.min() >= 0, f"{nr} atoms, {na-nr} sites, {nn} nodes")
    A = p.get_positions(); A[0, :p.na, :3] += np.random.default_rng(0).normal(0, 0.03, (p.na, 3)); p.set_positions(A, p.lam); E = p.energy()[0]; F = np.array(m.gpu_aforces)[0]
    b = md.download_buf('apos', dtype=np.float32).reshape(-1, 4); b[:, :3] = A[0, row, :3]; md.toGPU('apos', b.reshape(-1)); md._run_PN(move=False); f = md.download_buf('aforce', dtype=np.float32).reshape(-1, 4)
    dF = np.abs(f[:, :3]-F[row, :3]).max(); e = f[:, 3].astype(float).sum(); check('forces', dF < 1e-3, f"max |dF| {dF:.1e} eV/A on atoms, sites and pi rows (max |F| {np.abs(F[:p.na, :3]).max():.1f})"); check('energy', abs(e-E) < 1e-3, f"pyOpenCL {e:.5f}, C++ {E:.5f} eV")
    finish()
if ff == 'MMFF': test_mmff()

p = pul.Pull(HERE+'/decaalanine.xyz', HERE+'/constraints_decaalanine.txt', nSys=nSys, ff='UFF'); p.set_lambda(np.linspace(0, 0.5, nSys)); m = p.m
A = p.get_positions(); A[:, :, :3] += np.random.default_rng(0).normal(0, 0.03, A[:, :, :3].shape); p.set_positions(A, p.lam)   # every replica at another geometry
E = p.energy(); F = np.array(m.gpu_aforces)[:, :, :3]
d = export_uff_pn(m); u = UFF_PN(d, nSys, p.sites); f, e = u.forces(A); u0 = UFF_PN(d, nSys, p.sites, sEpairs=0.0); f0, e0 = u0.forces(A)
check('forces', np.abs(f-F).max() < 1e-3, f"max |dF| {np.abs(f-F).max():.1e} eV/A over {nSys} different geometries (max |F| {np.abs(F).max():.1f})")
check('energy', np.abs(e-E).max() < 1e-3, f"max |dE| {np.abs(e-E).max():.1e} eV")
check('site term active', np.abs(e-e0).min() > 1e-2, f"switching the site term off changes E by {np.abs(e-e0).min():.3f}..{np.abs(e-e0).max():.3f} eV")

# 300 K at one window, same protocol on both paths
p.set_lambda(0.0); p.relax(3000, 1e-3); P0 = p.get_positions(); obs = {}
nEq, ns, nPer = 4000, 100, 100
t = time.time(); S = pul.thermal_scan(p, nEq=nEq, nProd=ns*nPer, nPer=nPer, log=lambda s: None); tc = time.time()-t; obs['C++'] = (stat(S['Tkin'][::10]), stat(S['f']), stat(S['hball']))
u.set_buf('apos', P0); u.set_buf('avel', 0*P0); u.set_buf('constr', np.array(m.gpu_constr)); u.set_buf('constrK', np.array(p.constrK)); u.set_md(T=300., gamma=0.1)
t = time.time(); u.run_MD(nEq); R = {'T': [], 'f': [], 'hb': []}
for i in range(ns):
    u.run_MD(nPer); m.gpu_atoms[:] = u.get('apos'); m.gpu_aforces[:] = u.get('fapos'); o = p.observe(); R['f'].append(o['f']); R['hb'].append(o['hball'])
    if i % 10 == 0: R['T'].append((u.get('avel')[:, :, :3].astype(float)**2).sum((1, 2))/(3*u.natoms*pul.kB))
tp = time.time()-t; obs['pyOpenCL'] = tuple(stat(np.array(R[k])) for k in ('T', 'f', 'hb'))
for k, (T, ff, hb) in obs.items(): check(f'300 K {k}', abs(T[0]-300) < 4*T[1]+3, f"T_kin {T[0]:.1f}+-{T[1]:.1f} K, spring force {ff[0]:.4f}+-{ff[1]:.4f} eV/A, H-bonds {hb[0]:.2f}+-{hb[1]:.2f}")
for i, n in ((1, 'mean force'), (2, 'H-bond count')):
    a, b = obs['C++'][i], obs['pyOpenCL'][i]; s = np.hypot(a[1], b[1]); check(f'{n} C++ = pyOpenCL', abs(a[0]-b[0]) < 4*s, f"difference {a[0]-b[0]:.4f} +- {s:.4f}")
n = nEq+ns*nPer; out.append(f"     {nSys} replicas, incl. sampling every {nPer} steps: C++ {tc/n*1e6:.0f}, pyOpenCL {tp/n*1e6:.0f} us/step"); finish()
