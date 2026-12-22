"""Which groups planarize? (pi-pi terms replace missing torsions; O/N lone pairs conjugate with a pi system, aliphatic carbon never does)
Small typed molecules in data_conjugation/. For each: every pi-pi stiffness is checked against the table, then OH/NH groups start twisted by 55 deg,
run 300 K dynamics (512 replicas) and the out-of-plane angle of the X-H bond must be small for conjugated groups and unrestricted for aliphatic ones.
Run: python3 test_conjugation_planarity.py      (one process per molecule, library is a singleton; ~20 s)"""
import os, sys, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '../../..')); sys.path[:0] = [ROOT, HERE]

# expected Kpp [eV] of every heavy-atom bond; planar: must the XH group stay in the plane?
MOLS = {
    'HCOOH':       ({'C_2-O2': 2.683, 'C_2-O4': 0.0}, True),
    'acetamide':   ({'C_2-C_3': 0.0, 'C_2-N7': 4.025, 'C_2-O4': 0.0}, True),
    'phenol':      ({'C_R-C_R': 3.9, 'C_R-O2': 2.163}, True),
    'aniline_N4':  ({'C_R-C_R': 3.9, 'C_R-N4': 3.245}, True),
    'aniline_N1':  ({'C_R-C_R': 3.9, 'C_R-N1': 2.163}, True),
    'pyrrole':     ({'C_R-C_R': 3.9, 'C_R-N5': 3.9}, True),
    'methanol':    ({'C_3-O2': 0.0}, False),
    'ethanol':     ({'C_3-C_3': 0.0, 'C_3-O2': 0.0}, False),
    'methylamine': ({'C_3-N1': 0.0}, False),
}

def worker(name):
    import test_mdreplica_production as T
    T.XYLITOL = os.path.join(HERE, 'data_conjugation', name + '.xyz')
    L = [l.split() for l in open(T.XYLITOL).readlines()[2:]]; ty = [l[0] for l in L]; X = np.array([[float(q) for q in l[1:4]] for l in L])
    m = T.init_system(512, 0); na, nn = m.natoms, m.nnode
    A = np.asarray(m.gpu_atoms); D = np.linalg.norm(A[0, :na, None, :3] - X[None], axis=2); assert D.min(0).max() < 1e-3
    typ = {int(D[:, j].argmin()): ty[j] for j in range(len(ty))}; assert len(typ) == len(ty)   # C++ row -> type; other rows are lone-pair dummies
    N = np.asarray(m.gpu_neighs).ravel()[:na * 4].reshape(na, 4); K = np.asarray(m.gpu_Kpp)[0]; ok = True; seen = set()
    for i in range(nn):
        for k in range(4):
            j = int(N[i, k])
            if i not in typ or j not in typ: continue
            b = '-'.join(sorted((typ[i], typ[j]))); ref = 0.0 if 'H' in (typ[i][0], typ[j][0]) else MOLS[name][0][b]; seen.add(b)
            if abs(K[i, k] - ref) > 2e-3: ok = False; print(f"  {name} FAIL {b} Kpp={K[i,k]:.3f} expected {ref}")
    if not set(MOLS[name][0]) <= seen: ok = False; print(f"  {name} FAIL missing bonds {set(MOLS[name][0]) - seen}")
    real = lambda i: [int(j) for j in N[i] if int(j) in typ]
    xh = [(x, h, [c for c in real(x) if typ[c][0] == 'C']) for x in typ if typ[x][0] in 'ON' for h in real(x) if typ[h][0] == 'H']; assert xh
    m.setTDriveAll(300., .1, 1.); m.run(20000, dt=.05, Fconv=0.); ang = []
    for _ in range(50):
        m.run(1000, dt=.05, Fconv=0.); p = A[:, :na, :3].astype(float); assert np.isfinite(p).all()
        for x, h, cs in xh:   # plane = C,X + next heavy/any neighbour of C (exocyclic group), or both C neighbours (pyrrole)
            u, v = (p[:, cs[0]] - p[:, x], p[:, cs[1]] - p[:, x]) if len(cs) > 1 else (p[:, cs[0]] - p[:, x], p[:, [j for j in real(cs[0]) if j != x][0]] - p[:, cs[0]])
            n = np.cross(u, v); d = p[:, h] - p[:, x]; ang.append(np.degrees(np.arcsin(np.abs((n * d).sum(1)) / np.linalg.norm(n, axis=1) / np.linalg.norm(d, axis=1))))
    med = float(np.median(ang)); planar = MOLS[name][1]; good = med < 20. if planar else med > 30.
    print(f"  {name:12s} median out-of-plane angle of X-H {med:4.0f} deg ({'must be planar <20' if planar else 'must be free >30'}) {'PASS' if ok and good else 'FAIL'}")
    return 0 if ok and good else 1

if __name__ == '__main__':
    if len(sys.argv) > 1: sys.exit(worker(sys.argv[1]))
    from concurrent.futures import ThreadPoolExecutor
    run = lambda n: subprocess.run([sys.executable, os.path.abspath(__file__), n], capture_output=True, text=True, cwd=HERE)
    with ThreadPoolExecutor(3) as ex: rs = list(ex.map(run, MOLS))
    for n, r in zip(MOLS, rs):
        print('\n'.join(l for l in r.stdout.splitlines() if l.startswith('  ' + n) or l.startswith('ERROR')))
        if r.returncode: print(f"  {n} exit code {r.returncode}\n{r.stderr[-600:]}")
    ok = not any(r.returncode for r in rs); print(f"CONJUGATION_PLANARITY {'PASS' if ok else 'FAIL'}"); sys.exit(0 if ok else 1)
