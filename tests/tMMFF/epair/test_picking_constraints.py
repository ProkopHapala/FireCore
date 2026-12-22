"""Picking constraint regression tests (third review task 4, 2026-12-22).
Bug 1 (MMFF branch): switching directly from one picked atom to another left the FIRST one constrained
  forever — picked2GPU must restore the previously overridden row before applying the new one.
Bug 2 (UFF branch): the unpicked path wholesale-erased ALL constraint rows of system 0 on every run()
  entry — user constraints written into the flat GPU-mirror arrays were wiped.
Subprocess workers (the library is a singleton). Run: python3 test_picking_constraints.py
"""
import os, sys, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = '/home/prokop/git/FireCore'
XYLITOL = os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/xylitol_paolo.xyz')
PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data')


def worker(mode):
    sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
    import test_mdreplica_production as T
    from pyBall import MMFF_multi as mmff
    bUFF = (mode == 'uff')
    if bUFF:
        mmff.setVerbosity(verbosity=0, idebug=0)
        mmff.init(
            nSys_=2, xyz_name=XYLITOL, surf_name=None, smile_name=None,
            bMMFF=False, bEpairs=False, bUFF=True, nPBC=(0, 0, 0), gridStep=-1.0,
            sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
            sAtomTypes=PAOLO_ATYPES,
            sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
            sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
            sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
        )
        mmff.init_buffers(bUFF=True)
        nd = mmff.getIBuff("ndims", (10,))
        natoms = int(nd[0])
        con  = mmff.getfBuff("gpu_constr",  (2, natoms, 4))
        try:    conK = mmff.getfBuff("gpu_constrK", (2, natoms, 4))
        except Exception: conK = None
    else:
        mmff = T.init_system(2, 1)
    if not bUFF:
        con  = np.asarray(mmff.gpu_constr)
        conK = np.asarray(mmff.gpu_constrK)
    nfail = 0
    def check(cond, msg):
        nonlocal nfail
        print(('  OK  ' if cond else '  FAIL') + ' ' + msg)
        if not cond: nfail += 1

    # write a user constraint on row 3 of system 0 (mimics production constraint API writing flat mirrors)
    iu = 3
    con[0, iu] = (1.0, 2.0, 3.0, 0.5)
    if conK is not None: conK[0, iu] = (0.5, 0.5, 0.5, 0.5)
    user_row_before = con[0, iu].copy()

    # a run must NOT erase the user constraint (bug 2 erase path triggers at run entry — run() entry calls
    # picked2GPU(ipicked=-1); in UFF mode we invoke the identical path directly since the UFF MD harness differs)
    if bUFF:
        mmff.test_pick_atom(-1, 0.0)
    else:
        mmff.upload(False, False, True)
        mmff.run(2, dt=0.05, Fconv=0.0, iParalel=2)
    check(abs(con[0, iu, 3] - 0.5) < 1e-6, f"[{mode}] user constraint row survives run()-entry unpick path (w={con[0,iu,3]:.3f} expect 0.5)")

    # pick atom 5
    mmff.test_pick_atom(5, 2.0)
    check(abs(con[0, 5, 3] - 2.0) < 1e-6, f"[{mode}] picked atom 5 constrained (w={con[0,5,3]:.3f} expect 2.0)")
    check(abs(con[0, iu, 3] - 0.5) < 1e-6, f"[{mode}] user row intact after pick (w={con[0,iu,3]:.3f})")

    # pick-switch directly 5 -> 8: row 5 must be RESTORED, row 8 constrained (bug 1)
    w5_before = -1.0   # template value for an unconstrained row
    mmff.test_pick_atom(8, 2.0)
    check(abs(con[0, 8, 3] - 2.0) < 1e-6, f"[{mode}] picked atom 8 constrained (w={con[0,8,3]:.3f})")
    check(con[0, 5, 3] != 2.0 and abs(con[0, 5, 3] - w5_before) < 1e-6, f"[{mode}] SWITCH: atom 5 released (w={con[0,5,3]:.3f} expect {w5_before}) — bug1 if still 2.0")
    check(abs(con[0, iu, 3] - 0.5) < 1e-6, f"[{mode}] user row intact after switch (w={con[0,iu,3]:.3f})")

    # unpick: row 8 released, user constraint must survive (bug 2 — UFF wholesale erase)
    mmff.test_pick_atom(-1, 0.0)
    check(con[0, 8, 3] != 2.0, f"[{mode}] unpicked atom 8 released (w={con[0,8,3]:.3f})")
    check(abs(con[0, iu, 3] - 0.5) < 1e-6, f"[{mode}] user row SURVIVES unpick (w={con[0,iu,3]:.3f}) — bug2 if -1.0")

    # pick the atom that itself carries the user constraint: overridden while picked, put back exactly on release and on switch
    for release in (-1, 8):
        mmff.test_pick_atom(iu, 2.0); mmff.test_pick_atom(iu, 2.0)   # twice = dragging over several frames
        check(abs(con[0, iu, 3] - 2.0) < 1e-6, f"[{mode}] user-constrained atom picked (w={con[0,iu,3]:.3f} expect 2.0)")
        mmff.test_pick_atom(release, 2.0)
        check(np.array_equal(con[0, iu], user_row_before) and (conK is None or np.allclose(conK[0, iu], 0.5)), f"[{mode}] user row on picked atom restored exactly after {'unpick' if release<0 else 'switch'} {con[0,iu]}")
    mmff.test_pick_atom(-1, 0.0)

    # and a second no-active-pick pass must not erase either
    if bUFF:
        mmff.test_pick_atom(-1, 0.0)
    else:
        mmff.run(2, dt=0.05, Fconv=0.0, iParalel=2)
    check(abs(con[0, iu, 3] - 0.5) < 1e-6, f"[{mode}] user row survives second no-pick pass (w={con[0,iu,3]:.3f})")
    print(f"PICK_TEST[{mode}] {'PASS' if nfail == 0 else 'FAIL'}")
    return 0 if nfail == 0 else 1


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'worker':
        sys.exit(worker(sys.argv[2]))
    ok = True
    for mode in ['mmff', 'uff']:
        r = subprocess.run([sys.executable, os.path.abspath(__file__), 'worker', mode], capture_output=True, text=True, cwd=HERE)
        out = r.stdout + r.stderr
        for ln in out.splitlines():
            if 'OK  ' in ln or 'FAIL' in ln or 'Error' in ln or 'error' in ln: print(ln)
        if r.returncode != 0: ok = False
    print(f"PICKING_CONSTRAINTS {'PASS' if ok else 'FAIL'}")
    sys.exit(0 if ok else 1)
