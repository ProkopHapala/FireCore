#!/usr/bin/env python3
"""Validation item A — intramolecular action of the PN H-bond correction in nucleobases.

The SR3/H2 correction was fitted on INTERmolecular pairs, but production evaluates it also
INTRAmolecularly beyond 1-3. Question (user 2026-06-25): how large are the fake forces and
geometric distortions inside nucleobase monomers A/T/C/G? Measure, plot visually, user decides
acceptability.

Protocol per monomer:
  1. relax with NEITHER correction term  -> baseline geometry X0
  2. relax with FULL correction          -> distorted geometry X1 (start from the same initial xyz)
  3. fake forces: F_full(X0) - F_neither(X0) evaluated at the baseline equilibrium X0 —
     the pure correction force field pushing atoms off the uncorrected equilibrium
  4. distortion: per-atom |X1-X0| after Kabsch alignment (rigid motion removed)
Modes: full / noSR3 / noH2 / neither — SR3 killed by zeroing H_epair in a copy of EpairTypes.dat
(sEpairs is baked at kernel setup, verified init-time constant); H2 killed by zeroing the live
REQs.w buffer (verified: restore-exact).

Phases (re-init impossible in one process -> subprocess per monomer+mode):
    python3 validate_intra_nucleobases.py split    # extract monomer xyzs + noSR3 bundle copy
    python3 validate_intra_nucleobases.py relax    # 16 relaxation subprocesses
    python3 validate_intra_nucleobases.py eval     # force evals at X0
    python3 validate_intra_nucleobases.py plot     # analysis + PNG plots
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
OUT = os.path.join(HERE, 'out_intra')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
MOLS = ['adenine', 'thymine', 'cytosine', 'guanine']
MODES = ['full', 'noSR3', 'noH2', 'neither']
# fragment atom ranges in the typed pair files: (file, start, count) — verified by element counts 2026-06-25
FRAGS = {
    'adenine':  ('AT_pair.xyz', 0,  15),
    'thymine':  ('AT_pair.xyz', 15, 15),
    'cytosine': ('CG_pair.xyz', 0,  13),
    'guanine':  ('CG_pair.xyz', 13, 16),
}


def split():
    os.makedirs(OUT, exist_ok=True)
    for mol, (f, i0, n) in FRAGS.items():
        lines = open(os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale', f)).read().splitlines()
        body = lines[2 + i0:2 + i0 + n]
        assert len(body) == n
        with open(os.path.join(OUT, f'{mol}.xyz'), 'w') as fo:
            fo.write(f'{n}\nlvs 20 0 0  0 20 0  0 0 20  monomer {mol} split from {f} atoms {i0}..{i0+n-1}\n')
            for L in body: fo.write(L + '\n')
        print(f'  wrote {mol}.xyz ({n} atoms)')
    # noSR3 bundle: zero the H_epair column (4th value) — kills SR3 mixing amplitude H=sEpairs*H_epair*H_real
    src = open(EPAIR_BUNDLE).read().splitlines()
    nmod = 0
    with open(os.path.join(OUT, 'EpairTypes_noSR3.dat'), 'w') as fo:
        for L in src:
            s = L.strip()
            if not s or s.startswith('#') or s.startswith('@'):
                fo.write(L + '\n'); continue
            a = s.split()
            if len(a) == 4:
                try:
                    float(a[1]); float(a[2]); float(a[3])
                    fo.write(f'{a[0]} {a[1]} {a[2]} 0.0\n'); nmod += 1; continue
                except ValueError:
                    pass
            fo.write(L + '\n')
    print(f'  wrote EpairTypes_noSR3.dat ({nmod} type records zeroed)')


CHILD = r"""
import os, sys
import numpy as np
HERE = os.getcwd()
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
OUT = os.path.join(HERE, 'out_intra')
sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
from pyBall import MMFF_multi as mmff

mol, mode, task, reffile = sys.argv[1], sys.argv[2], sys.argv[3], (sys.argv[4] if len(sys.argv) > 4 else '')
bundle = os.path.join(OUT, 'EpairTypes_noSR3.dat') if mode in ('noSR3', 'neither') else os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
mmff.setVerbosity(verbosity=0, idebug=0)
mmff.setPNLayout(True)
mmff.loadEpairTypes(bundle)
mmff.setPnGpuMode(2)
mmff.setExclusion2(1)
mmff.init(nSys_=1, xyz_name=os.path.join(OUT, mol + '.xyz'), surf_name=None, smile_name=None,
    bMMFF=True, bEpairs=True, bUFF=True, nPBC=(0, 0, 0), gridStep=-1.0,
    sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'), sAtomTypes=os.path.join(HERE, 'Paolos_Data/AtomTypes.dat'),
    sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'), sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
    sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'))
mmff.setSubtractNonBond(0, 0)
mmff.getBuffs_UFF()
natoms = int(mmff.natoms)
if mode in ('noH2', 'neither'):
    mmff.REQs[:, 3] = 0.0   # verified live buffer: kills H2 amplification, restore-exact

if task == 'relax':
    pos0 = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()
    confs = np.ascontiguousarray(pos0[None, :, :])
    mmff.scan_relaxed(confs.copy(), niter=1000, dt=0.01, Fconv=1e-6, iParalel=2)
    pos1 = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()
    confs1 = np.ascontiguousarray(pos1[None, :, :])
    F1 = mmff.scan(confs1, iParalel=2)[0]
    fmax = float(np.linalg.norm(F1, axis=1).max())
    np.savez(os.path.join(OUT, f'relax_{mol}_{mode}.npz'), pos0=pos0, pos1=pos1, fmax=fmax)
    print(f'CHILDOK relax {mol} {mode} natoms={natoms} fmax_final={fmax:.5f}')
elif task == 'eval':
    pos = np.load(reffile)['pos1']
    confs = np.ascontiguousarray(pos[None, :, :])
    F = mmff.scan(confs, iParalel=2)[0]
    np.savez(os.path.join(OUT, f'eval_{mol}_{mode}.npz'), F=F)
    print(f'CHILDOK eval {mol} {mode} |F|max={np.linalg.norm(F, axis=1).max():.5f}')
"""


def run_children(task, mol_mode_pairs, extra=None):
    import subprocess
    fails = []
    for mol, mode in mol_mode_pairs:
        args = [sys.executable, '-u', '-c', CHILD, mol, mode, task] + ([extra(mol, mode)] if extra else [])
        r = subprocess.run(args, cwd=HERE, capture_output=True, text=True, timeout=300)
        ok = 'CHILDOK' in r.stdout
        for L in r.stdout.splitlines():
            if 'CHILDOK' in L: print('  ' + L[8:])
        if not ok or r.returncode != 0:
            print(f'  FAIL {mol}/{mode} rc={r.returncode}: ' + (r.stderr or '')[-200:])
            fails.append((mol, mode))
    return fails


def relax():
    print('=== phase relax (16 subprocesses)')
    return run_children('relax', [(m, m2) for m in MOLS for m2 in MODES])


def evalat0():
    print('=== phase eval at baseline X0 (8 subprocesses: full+neither per monomer)')
    def ref(mol, mode): return os.path.join(OUT, f'relax_{mol}_neither.npz')
    return run_children('eval', [(m, m2) for m in MOLS for m2 in ('full', 'neither')], extra=ref)


def kabsch(P, Q):
    """Align P onto Q (both Nx3), return aligned P."""
    Pc = P - P.mean(axis=0); Qc = Q - Q.mean(axis=0)
    H = Pc.T @ Qc
    U, S, Vt = np.linalg.svd(H)
    d = np.sign(np.linalg.det(Vt.T @ U.T))
    D = np.diag([1.0, 1.0, d])
    R = Vt.T @ D @ U.T
    return Pc @ R.T + Q.mean(axis=0)


def plot():
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    print('=== phase plot')
    summary = {}
    for mol in MOLS:
        nreal = FRAGS[mol][2]
        d0 = np.load(os.path.join(OUT, f'relax_{mol}_neither.npz'))
        d1 = np.load(os.path.join(OUT, f'relax_{mol}_full.npz'))
        X0, X1 = d0['pos1'], d1['pos1']
        Ff = np.load(os.path.join(OUT, f'eval_{mol}_full.npz'))['F']
        Fn = np.load(os.path.join(OUT, f'eval_{mol}_neither.npz'))['F']
        Ffake = Ff - Fn    # pure correction force field at baseline equilibrium
        X1a = kabsch(X1[:nreal], X0[:nreal])   # align on real atoms only
        dx = np.linalg.norm(X1a - X0[:nreal], axis=1)
        ff = np.linalg.norm(Ffake[:nreal], axis=1)
        ffmax_i = int(np.argmax(ff)); dxmax_i = int(np.argmax(dx))
        summary[mol] = dict(dx=dx, ff=ff, fmax_conv=(d0['fmax'].item(), d1['fmax'].item()))
        print(f'  {mol}: fake-force max={ff.max():.4f} mean={ff.mean():.4f} eV/A (atom {ffmax_i}) | '
              f'distortion max={dx.max():.4f} mean={dx.mean():.4f} A (atom {dxmax_i}) | conv fmax neither/full={d0["fmax"]:.4f}/{d1["fmax"]:.4f}')

        labels = [L.split()[0] for L in open(os.path.join(OUT, mol + '.xyz')).read().splitlines()[2:2 + nreal]]
        bonds = []
        for i in range(nreal):
            for j in range(i + 1, nreal):
                rcut = 1.25 if (labels[i].startswith('H') or labels[j].startswith('H')) else 1.75
                if np.linalg.norm(X0[i] - X0[j]) < rcut: bonds.append((i, j))
        fig, axs = plt.subplots(1, 3, figsize=(16, 5.5))
        for iax, (V, tit) in enumerate([(Ffake[:nreal], 'fake forces at X0 (eV/A)'),
                                        ((X1a - X0[:nreal]), 'displacement X0->X1 (A)')]):
            ax = axs[iax]
            mag = np.linalg.norm(V, axis=1)
            vsc = 1.5 / max(mag.max(), 1e-9)   # longest arrow = 1.5 A on screen
            for i, j in bonds:
                ax.plot([X0[i, 0], X0[j, 0]], [X0[i, 1], X0[j, 1]], 'k-', lw=1.0, alpha=0.5, zorder=1)
            cols = ['red' if L.startswith('H') else ('blue' if L.startswith('N') else ('green' if L.startswith('O') else 'black')) for L in labels]
            ax.scatter(X0[:nreal, 0], X0[:nreal, 1], c=cols, s=45, zorder=3)
            for i in range(nreal):
                ax.arrow(X0[i, 0], X0[i, 1], V[i, 0] * vsc, V[i, 1] * vsc,
                         head_width=0.05, color='r' if iax == 0 else 'b', alpha=0.85, zorder=2, length_includes_head=True)
                ax.annotate(str(i), X0[i, :2] + 0.06, fontsize=7)
            ax.set_title(f'{mol}: {tit}\nmax={mag.max():.4f} (longest arrow=1.5A)'); ax.set_aspect('equal'); ax.grid(alpha=0.3)
        ax = axs[2]
        idx = np.arange(nreal)
        ax.bar(idx - 0.2, ff, width=0.4, color='r', label='|fake force| eV/A')
        ax.bar(idx + 0.2, dx, width=0.4, color='b', label='|displacement| A')
        ax.set_title(f'{mol}: per-atom magnitudes'); ax.legend(); ax.grid(alpha=0.3)
        fig.tight_layout()
        fig.savefig(os.path.join(OUT, f'intra_{mol}.png'), dpi=110)
        plt.close(fig)
    print('  plots written to out_intra/intra_*.png')
    np.savez(os.path.join(OUT, 'intra_summary.npz'),
             **{f'{mol}_{k}': v for mol, s in summary.items() for k, v in s.items() if k != 'fmax_conv'})


if __name__ == '__main__':
    phase = sys.argv[1] if len(sys.argv) > 1 else 'all'
    if phase in ('split', 'all'): split()
    if phase in ('relax', 'all'):
        if relax(): sys.exit(1)
    if phase in ('eval', 'all'):
        if evalat0(): sys.exit(1)
    if phase in ('plot', 'all'): plot()
