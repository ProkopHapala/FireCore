#!/usr/bin/env python3
"""Paolo's check 6 (= deferred question Q3): float32 GPU vs float64 CPU forces of the FULL MMFFsp3+PN force field at exactly the same,
relaxed hydrogen-bonded geometry (positions rounded to float32 first, so that only the arithmetic differs).
Also measures what the spring-attached sites do in the relaxed dimer compared with Paolo's rigid construction.
One subprocess per dimer (init() is not re-entrant).  Run from tests/tMMFF/epair; FITREQ_PN_LIBDIR as in test_paolo_validation.py."""
import itertools, os, sys, subprocess
import numpy as np
HERE = os.path.dirname(os.path.abspath(__file__)); ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
OUT = os.path.join(HERE, 'out_paolo_validation'); F_TOL = 1e-4   # eV/A: the convergence level questioned in Q3
PAIRS = [('H2O', 'O1', 'H2O', 'H7'), ('C5H5N', 'N3', 'H2O', 'H7'), ('HCN', 'N2', 'HCN', 'H2'), ('HCONH2', 'O3', 'HCONH2', 'H6'), ('HCOOH', 'O4', 'HCOOH', 'H8')]


def worker(a, ka, d, kd):
    import test_paolo_validation as T
    from epair_system import write_paolo_xyz
    from pyBall import MMFF_multi as mmff
    A, D = T.Mono(a), T.Mono(d); f0 = T.dimer_frames(A, (ka, 'lonepair'), D, (kd, 'sigma'), [1.9], [20])[0]; types, _, qs, _, _ = T.assemble([A.fr, D.fr])
    xyz = write_paolo_xyz(os.path.join(OUT, f'dimer_{a}_{d}.xyz'), types, f0['pos'], f0['qs'], comment='typed dimer')
    mmff.setVerbosity(verbosity=0, idebug=0); mmff.setPNLayout(True); mmff.loadEpairTypes('Paolos_Data/EpairTypes.dat'); mmff.setPnGpuMode(2); mmff.setExclusion2(1); cr = os.path.join(ROOT, 'cpp/common_resources')
    mmff.init(nSys_=1, xyz_name=xyz, surf_name=None, smile_name=None, bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0, sElementTypes=cr+'/ElementTypes.dat', sAtomTypes='Paolos_Data/AtomTypes.dat',
              sBondTypes=cr+'/BondTypes.dat', sAngleTypes=cr+'/AngleTypes.dat', sDihedralTypes=cr+'/DihedralTypes.dat')
    mmff.getBuffs(); mmff.setSwitches2(NonBonded=1); mmff.setSubtractNonBond(0, 0); na, nv = int(mmff.natoms), int(mmff.nvecs)
    x0 = np.array(mmff.gpu_atoms[0, :na, :3], dtype=np.float64); D0 = np.linalg.norm(x0[:, None]-f0['pos'][None], axis=2)   # identify real atoms (builder order) by their input position
    orig = np.where(D0.min(axis=1) < 1e-4, D0.argmin(axis=1), -1); real = np.where(orig >= 0)[0]; dum = np.where(orig < 0)[0]
    if sorted(orig[real]) != list(range(len(types))): raise RuntimeError(f'atom identification failed: {orig}')
    nstep = mmff.run(20000, iParalel=2, Fconv=1e-4)
    Eg = mmff.eval_force_MMFF(iParalel=2); x = np.array(mmff.gpu_atoms[0, :na, :3], dtype=np.float64); Fg = np.array(mmff.gpu_aforces[0, :na, :3], dtype=np.float64); fconv = np.linalg.norm(Fg, axis=1).max()
    Ec = mmff.eval_force_MMFF(iParalel=0); Fc = np.array(mmff.fapos[:na, :3], dtype=np.float64)    # CPU branch works on the pose unpacked from the GPU call above
    dF = np.abs(Fg-Fc).max()
    # sites: relaxed (springs) vs reference construction from the same real atoms
    pos = np.empty((len(types), 3)); pos[orig[real]] = x[real]
    ref = T.evaluate_reference_frames(types, [{**f0, 'pos': pos}], OUT); host = ref['host']; o_of = {int(c): o for o, c in enumerate(np.where(host < 0)[0])}; sites = [(o_of[int(host[c])], ref['pos'][0, c]) for c in np.where(host >= 0)[0]]
    dm = T.Dimer(A, D, pos); dm.match_sites(ref); rigid = ref['pos'][0, dm.cols]; soft = np.empty_like(rigid); ng = np.asarray(mmff.neighs); hostC = np.array([orig[np.nonzero((ng == k).any(axis=1))[0][0]] for k in dum])   # host from topology: in an H-bond the site is NEARER to the partner atom than to its host
    for h in set(dm.hosts):     # pair relaxed and constructed sites on the same host with the smallest total displacement (=> drift is a lower bound)
        ks = [k for k, hh in enumerate(dm.hosts) if hh == h]; cs = dum[hostC == h]
        best = min(itertools.permutations(cs), key=lambda p: sum(np.linalg.norm(x[c]-rigid[k])**2 for k, c in zip(ks, p))); soft[ks] = x[list(best)]
    def e_inter(sites):         # interaction energy per channel (vdW,Coul,H2,SR) for given site positions, same real atoms
        y = np.zeros((dm.mm.nvecs, 3)); y[:dm.mm.idum0] = pos[dm.b2o]; y[dm.mm.idum0:dm.mm.natoms] = sites; e = T.channels(dm.ev.evaluate(y, nonbonded_only=True)[0])
        for X, off in ((A, 0), (D, dm.nA)):
            n = len(X.fr['types']); z = np.zeros((X.mm.nvecs, 3)); z[:X.mm.idum0] = pos[off+np.asarray(X.mm.atom2orig[:X.mm.idum0])]; used = []
            for k in range(X.mm.ndum):
                q = [q for q, hh in enumerate(dm.hosts) if hh == off+int(X.mm.atom2orig[int(X.mm.epairHost[k])]) and q not in used][0]; used.append(q); z[X.mm.idum0+k] = sites[q]
            e = e - T.channels(X.ev.evaluate(z, nonbonded_only=True)[0])
        return e
    er, es = e_inter(rigid), e_inter(soft); drift = np.linalg.norm(soft-rigid, axis=1)
    if abs(er.sum()-ref['total'][0]) > 1e-4: raise RuntimeError(f"rigid-site energy differs from the reference: {er.sum()} vs {ref['total'][0]}")
    hp = pos[dm.hosts]; vr, vs = rigid-hp, soft-hp; ls = np.linalg.norm(vs, axis=1); ang = np.degrees(np.arccos(np.clip((vr*vs).sum(1)/ls/np.linalg.norm(vr, axis=1), -1, 1)))
    for k, h in enumerate(dm.hosts): print(f'@S      site on {types[h]:3s} atom {h:2d}: drift {drift[k]:.3f} A  length {ls[k]:.3f} (constructed 1.200)  rotated {ang[k]:.1f} deg')
    print(f'@S      interaction energy [meV] at the same real atoms: fixed sites {er.sum()*1000:.1f}, spring sites {es.sum()*1000:.1f}, change {(es-er).sum()*1000:+.1f} (all in SR: {er[3]*1000:.1f} -> {es[3]*1000:.1f})')
    print(f'@@ {a:7s}..{d:7s} relax {nstep:5d} steps max|F|={fconv:.1e} | same geometry: max|F32-F64| {dF:.2e} eV/A, dE {abs(Eg-Ec):.1e} eV (F64 max {np.linalg.norm(Fc, axis=1).max():.1e}) | site drift max {max(drift):.3f} mean {np.mean(drift):.3f} A | E_inter(Paolo code) {ref["total"][0]*1000:.1f} meV  {"PASS" if dF < F_TOL else "FAIL"}', flush=True)
    return 0 if dF < F_TOL else 1


if __name__ == '__main__':
    if len(sys.argv) == 5: sys.exit(worker(*sys.argv[1:]))
    os.makedirs(OUT, exist_ok=True); nfail = 0
    for p in PAIRS:
        r = subprocess.run([sys.executable, '-u', os.path.abspath(__file__), *p], capture_output=True, text=True, timeout=60); log = r.stdout+r.stderr
        open(os.path.join(OUT, f'fp_{p[0]}_{p[2]}.log'), 'w').write(log); L = [l[3:] for l in log.splitlines() if l.startswith('@@')]; S = [l[3:] for l in log.splitlines() if l.startswith('@S')]; nfail += r.returncode != 0
        print('  '+(L[0] if L else f'{p}: worker died rc={r.returncode}: '+' / '.join(log.splitlines()[-4:])), *S, sep='\n  ', flush=True)
    print('FP32_FP64_FIXED_GEOMETRY', 'FAIL' if nfail else 'PASS'); sys.exit(1 if nfail else 0)
