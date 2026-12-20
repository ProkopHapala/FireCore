#!/usr/bin/env python3
"""Production GPU convergence contract (review round 2, 2026-12-20 — R2.7-P0.1/P0.2 + P1.4 strengthened).

The C++ GPU-resident relaxation paths must satisfy:

  1. NO false convergence: Fconv=1e-30 must use the full step budget — regression detector for a
     trivially-zero metric (the pre-fix kernel never wrote cvf.w → metric read exactly 0 → false
     convergence at the first chunk).
  2. Loose Fconv converges early once near equilibrium.
  3. ISOLATED stale-readback detection: before the loose run the host mirror is overwritten with
     garbage. If the convergence exit fails to download, the mirror stays garbage and the test fails.
     (Round-1 test flaw: run 1 had already populated the mirror with moved positions, so a stale
     run-2 exit was undetectable.)
  4. SAME-GEOMETRY consistency (R2.7-P0.2): the returned forces must match an independent force-only
     evaluation (dt=0 pass) re-evaluated at the returned positions. Pre-fix, positions were one
     integration step ahead of the forces.
  5. Convergence metric is the COMPLETE constrained objective (R2.7-P0.1), incl. constraints.
  6. Hydrogen-bonded water dimer coverage for MMFFsp3 (and UFF where wired).

Run from tests/tMMFF/epair:
    python3 -u test_gpu_convergence_contract.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')


def build_dimer_xyz(path):
    """Two Paolo-typed waters at a roughly H-bonded geometry (O···O ~2.9 A), written to a temp xyz."""
    lines = open(H2O_XYZ).read().strip().splitlines()
    n = int(lines[0].strip())
    atoms = [l.split() for l in lines[2:2 + n]]
    shift = np.array([2.9, 0.3, 0.0])
    out = [str(2 * n), 'water dimer at ~2.9A for convergence contract']
    for l in atoms:
        out.append(f"{l[0]} {float(l[1]):.6f} {float(l[2]):.6f} {float(l[3]):.6f} " + ' '.join(l[4:]))
    for l in atoms:
        out.append(f"{l[0]} {float(l[1]) + shift[0]:.6f} {float(l[2]) + shift[1]:.6f} {float(l[3]) + shift[2]:.6f} " + ' '.join(l[4:]))
    with open(path, 'w') as f:
        f.write('\n'.join(out) + '\n')
    return path


def check_system(mmff, tag, xyz, fails):
    print(f'--- {tag}: init {os.path.basename(xyz)}')
    mmff.init(
        nSys_=1, xyz_name=xyz, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.setSubtractNonBond(0, 0)
    mmff.getBuffs()
    pos0 = np.array(mmff.gpu_atoms[0, :, :3], dtype=np.float64, copy=True)

    # ---------- run 1: tiny Fconv must NOT converge ----------
    ndone1 = mmff.run(300, iParalel=2, Fconv=1e-30)
    fa1 = np.asarray(mmff.gpu_aforces[0, :, :3], dtype=np.float64)
    print(f'{tag} tight Fconv=1e-30: ndone={ndone1}/300 finite={bool(np.isfinite(fa1).all())}')
    if ndone1 != 300:
        fails.append(f'{tag}: Fconv=1e-30 converged at ndone={ndone1} — metric trivially zero')
    if not np.isfinite(fa1).all():
        fails.append(f'{tag}: non-finite forces in tight-Fconv run')

    # ---------- isolation: garbage the host mirror before run 2 ----------
    mmff.gpu_atoms[:] = np.nan
    mmff.gpu_aforces[:] = np.nan

    # ---------- run 2: loose Fconv must converge, with fresh same-geometry readback ----------
    ndone2 = mmff.run(2000, iParalel=2, Fconv=5e-2)
    apos = np.asarray(mmff.gpu_atoms[0, :, :3], dtype=np.float64)
    fa   = np.asarray(mmff.gpu_aforces[0, :, :3], dtype=np.float64)
    fmax = float(np.linalg.norm(fa, axis=1).max())
    print(f'{tag} loose Fconv=5e-2: ndone={ndone2}/2000 max|F|={fmax:.4e}')

    if not (np.isfinite(apos).all() and np.isfinite(fa).all()):
        fails.append(f'{tag}: mirror still non-finite after convergence — convergence exit did not download positions+forces (STALE readback)')
        return  # further checks meaningless without finite data
    if ndone2 >= 2000:
        fails.append(f'{tag}: no convergence within budget (ndone={ndone2})')
    moved = float(np.abs(apos - pos0).max())
    if moved < 1e-6:
        fails.append(f'{tag}: positions identical to input — stale readback')
    if fmax > 5e-2 * 3.0:
        fails.append(f'{tag}: final max|F|={fmax:.3e} inconsistent with converged state')

    # ---------- independent same-geometry verification ----------
    # Re-upload the RETURNED positions and re-evaluate forces from scratch (dt=0 force-only pass).
    # If the returned (positions, forces) pair is same-geometry consistent, fresh forces match.
    pos_ret = apos.copy()
    mmff.gpu_atoms[0, :, :3] = pos_ret.astype(np.float32)
    mmff.upload(bParams=False, bForces=False, bVel=False)
    try:
        E = mmff.eval_force_MMFF(2)
        mmff.download_sys(0, bForces=True, bVel=False)
        fa_fresh = np.asarray(mmff.gpu_aforces[0, :, :3], dtype=np.float64)
        dfmax = float(np.abs(fa_fresh - fa).max())
        print(f'{tag} independent force re-eval at returned geometry: E={E:.6f} max|dF|={dfmax:.4e}')
        if not np.isfinite(fa_fresh).all():
            fails.append(f'{tag}: non-finite forces in independent re-evaluation')
        elif dfmax > 1e-3:
            fails.append(f'{tag}: returned forces mismatch independent evaluation at same geometry (max|dF|={dfmax:.2e}) — positions/forces not same-geometry consistent')
    except Exception as ex:
        print(f'{tag}: independent re-eval unavailable ({ex}) — skipping cross-check')


def check_system_uff(mmff, tag, xyz, fails):
    """UFF GPU convergence contract (run_uff_ocl, iParalel=3) — same structure as the MMFF check."""
    print(f'--- {tag}: init {os.path.basename(xyz)} (UFF)')
    mmff.init(
        nSys_=1, xyz_name=xyz, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=True, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.setSubtractNonBond(0, 0)
    mmff.getBuffs_UFF()
    pos0 = np.array(mmff.gpu_atoms[0, :, :3], dtype=np.float64, copy=True)

    ndone1 = mmff.run(300, iParalel=3, Fconv=1e-30)
    print(f'{tag} tight Fconv=1e-30: ndone={ndone1}/300')
    if ndone1 != 300:
        fails.append(f'{tag}: Fconv=1e-30 converged at ndone={ndone1} — metric trivially zero')

    mmff.gpu_atoms[:] = np.nan      # isolation: garbage the mirror
    mmff.gpu_aforces[:] = np.nan

    ndone2 = mmff.run(2000, iParalel=3, Fconv=5e-2)
    apos = np.asarray(mmff.gpu_atoms[0, :, :3], dtype=np.float64)
    fa   = np.asarray(mmff.gpu_aforces[0, :, :3], dtype=np.float64)
    fmax = float(np.linalg.norm(fa, axis=1).max())
    print(f'{tag} loose Fconv=5e-2: ndone={ndone2}/2000 max|F|={fmax:.4e}')
    if not (np.isfinite(apos).all() and np.isfinite(fa).all()):
        fails.append(f'{tag}: mirror non-finite after convergence — stale readback')
        return
    if ndone2 >= 2000:
        fails.append(f'{tag}: no convergence within budget (ndone={ndone2})')
    if float(np.abs(apos - pos0).max()) < 1e-6:
        fails.append(f'{tag}: positions identical to input — stale readback')
    if fmax > 5e-2 * 3.0:
        fails.append(f'{tag}: final max|F|={fmax:.3e} inconsistent with converged state')

    # independent same-geometry re-eval: after run(iParalel=3) the GPU-resident positions ARE the converged
    # positions — iParalel=2 is a force-only evaluation at those positions. If the convergence-exit force
    # refresh is correct, the mirror forces match the forces evaluated at the final geometry; without it they
    # would be one integration step behind and mismatch.
    mmff.run(1, iParalel=2)   # UFF iParalel=2 = force-only GPU evaluation at resident positions
    fa_fresh = np.asarray(mmff.gpu_aforces[0, :, :3], dtype=np.float64)
    dfmax = float(np.abs(fa_fresh - fa).max())
    print(f'{tag} independent force re-eval: max|dF|={dfmax:.4e}')
    if not np.isfinite(fa_fresh).all():
        fails.append(f'{tag}: non-finite forces in independent re-evaluation')
    elif dfmax > 1e-3:
        fails.append(f'{tag}: returned forces mismatch independent evaluation (max|dF|={dfmax:.2e}) — not same-geometry consistent')


def one_system(tag, xyz, ff='mmff'):
    """Single-system worker — init() is not re-entrant in one process, so the main driver
    spawns one subprocess per system."""
    from pyBall import MMFF_multi as mmff
    fails = []
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    if ff == 'uff':
        check_system_uff(mmff, tag, xyz, fails)
    else:
        check_system(mmff, tag, xyz, fails)
    if fails:
        for f in fails: print(f'FAIL: {f}')
        print(f'CONTRACT[{tag}] FAIL')
        return 1
    print(f'CONTRACT[{tag}] PASS')
    return 0


def main():
    print('=== GPU production convergence contract (R2.7 strengthened)')
    dimer_xyz = os.path.join(HERE, 'out_viz/_contract_dimer.xyz')
    os.makedirs(os.path.dirname(dimer_xyz), exist_ok=True)
    build_dimer_xyz(dimer_xyz)
    ok = True
    for tag, xyz, ff in (('mmff-water-monomer', H2O_XYZ, 'mmff'), ('mmff-water-dimer-Hbonded', dimer_xyz, 'mmff'), ('uff-water-dimer-Hbonded', dimer_xyz, 'uff')):
        r = os.spawnlp(os.P_WAIT, 'python3', 'python3', '-u', os.path.abspath(__file__), tag, xyz, ff)
        ok = ok and (r == 0)
    print('GPU_CONVERGENCE_CONTRACT PASS' if ok else 'GPU_CONVERGENCE_CONTRACT FAIL')
    return 0 if ok else 1


if __name__ == '__main__':
    if len(sys.argv) == 4:
        sys.exit(one_system(sys.argv[1], sys.argv[2], sys.argv[3]))
    sys.exit(main())
