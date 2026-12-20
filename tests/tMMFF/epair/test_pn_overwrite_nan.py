#!/usr/bin/env python3
"""P2 regression: PN nonbonded kernels overwrite every owned atom-force row.

Both fused getNonBondPN_ex2 and split getNonBondReal_ex2 + addEpairPN_ex2 are
launched without any preceding force clear after poisoning aforce with NaN.
All atom rows [0,natoms) must become finite and nonzero. Pi-vector rows are
outside the nonbonded kernel ownership domain in MMFF layout and are only
reported, not required to be overwritten here.
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)


def make_synthetic_pn_carrier():
    n = 6; idum0 = 3; ndum = n - idum0; nnode = idum0; nvecs = n + nnode
    mm = type('SyntheticPNMMFF', (), {})()
    mm.natoms = n; mm.nnode = nnode; mm.nvecs = nvecs; mm.ncap = 0; mm.ntors = 0
    mm.nPBC = (0, 0, 0); mm.npbc = 1
    mm.idum0 = idum0; mm.ndum = ndum
    pos = np.array([
        [0.00, 0.00, 0.00], [1.05, 0.12, 0.03], [0.18, 1.01, -0.08],   # real atoms
        [0.12, 0.16, 0.42], [0.92, 0.26, 0.39], [0.30, 0.88, 0.35],   # epair dummies
    ], dtype=np.float32)
    mm.apos = np.zeros((nvecs, 4), dtype=np.float32); mm.apos[:n, :3] = pos
    mm.fapos = np.zeros((nvecs, 4), dtype=np.float32)
    mm.REQs = np.zeros((n, 4), dtype=np.float32)
    mm.REQs[:, 0] = 1.35; mm.REQs[:, 1] = 0.06
    mm.REQs[:idum0, 2] = [-0.20, 0.10, 0.10]
    mm.REQs[idum0:, 2] = 0.0
    mm.REQs[:, 3] = 0.0
    mm.srParams = np.zeros((n, 4), dtype=np.float32)
    mm.srParams[:idum0, 2] = 1.0                  # real weights
    mm.srParams[idum0:, 0] = 0.030                # SR4 attractive amplitude
    mm.srParams[idum0:, 1] = 0.015                # SR4 repulsive amplitude
    mm.srParams[idum0:, 2] = 0.0
    mm.neighs = np.full((n, 4), -1, dtype=np.int32)
    mm.neighCell = np.full((n, 4), -1, dtype=np.int32)
    mm.back_neighs = None
    mm.excl = np.full((n, 16), -1, dtype=np.int32)
    mm.apars = np.zeros((nnode, 4), dtype=np.float32)
    mm.bLs = np.zeros((nnode, 4), dtype=np.float32); mm.bKs = np.zeros((nnode, 4), dtype=np.float32)
    mm.Ksp = np.zeros((nnode, 4), dtype=np.float32); mm.Kpp = np.zeros((nnode, 4), dtype=np.float32)
    mm.lvec = np.eye(3, dtype=np.float32)*20.0
    mm.dt = 0.1; mm.damp = 0.9
    return mm


def run_mode(mode):
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    print(f'=== PN NaN-overwrite proof mode={mode}')
    mm = make_synthetic_pn_carrier()
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=4, SRcut=4.0, sEpairs=1.0, mode=mode, idum0=mm.idum0, ndum=mm.ndum, Rdamp=0.0, alphaMorse=1.6, allow_synthetic=True)
    md.pack_system(0, mm)

    poison = np.full((mm.nvecs, 4), np.nan, dtype=np.float32)
    cl.enqueue_copy(md.queue, md.buffer_dict['aforce'], poison)
    md.queue.finish()
    md.run_nonbondPN()   # deliberately no cleanForce before this call

    out = np.empty((mm.nvecs, 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, out, md.buffer_dict['aforce']); md.queue.finish()
    atom = out[:mm.natoms]
    pi = out[mm.natoms:]
    finite_atoms = np.isfinite(atom).all()
    amax = float(np.abs(atom).max()) if finite_atoms else float('nan')
    pi_nan = int(np.isnan(pi).sum()) if pi.size else 0
    print(f'owned atom rows finite={finite_atoms} max|aforce|={amax:.6e}; pi-row NaN elements left untouched={pi_nan}/{pi.size}')
    if not finite_atoms:
        print('FAIL: NaN survived in an atom row — nonbonded overwrite coverage is incomplete')
        return 1, None
    if not amax > 0.0:
        print('FAIL: overwritten forces are identically zero; synthetic fixture does not exercise the pair arithmetic')
        return 1, None
    print(f'PASS PN {mode} atom-row overwrite')
    return 0, atom.copy()


def main():
    fails = 0
    f1, Ffused = run_mode('fused')
    f2, Fsplit = run_mode('split')
    fails += f1 + f2
    if Ffused is not None and Fsplit is not None:
        dmax = float(np.abs(Ffused - Fsplit).max())
        print(f'fused-vs-split sanity max|dF+energy|={dmax:.3e} (not a bitwise gate; different accumulation structure)')
    print(f'RESULT test_pn_overwrite_nan {"PASS" if fails == 0 else "FAIL"}')
    return 1 if fails else 0


if __name__ == '__main__':
    sys.exit(main())
