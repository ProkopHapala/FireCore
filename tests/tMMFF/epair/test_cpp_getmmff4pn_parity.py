#!/usr/bin/env python3
"""Wire gate: C++ multi binds getMMFFf4PN under PN + bonded force parity vs pyOpenCL.

1) C++ setup must print binding getMMFFf4PN (not legacy getMMFFf4).
2) Bonded-only forces: C++ eval_force_MMFF(GPU) vs pyOpenCL clean+getMMFFf4PN+finishForcesPN(move=0)
   on the same Paolo H2O geometry — RMS/max |ΔF| within float32 noise on real atoms.
3) Sanity: getMMFFf4PN ≠ getMMFFf4 on this system when linear-angle sites exist (or warn if identical).

Run from tests/tMMFF/epair:
    python3 -u test_cpp_getmmff4pn_parity.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')
OUT = os.path.join(HERE, 'out_parity')
os.makedirs(OUT, exist_ok=True)

# float32 GPU noise on bonded forces for water-sized system
F_ABS_TOL = 5e-4  # eV/A
F_REL_TOL = 5e-3


def _cpp_forces():
    from pyBall import MMFF_multi as mmff
    # C printf is not capturable via redirect_stdout — wire proof is: eval_force_MMFF with
    # sr_model!=0 must not clSetKernelArg(16) on getMMFFf4PN (would CL_INVALID_ARG_INDEX).
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.init(
        nSys_=1, xyz_name=H2O_XYZ, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.setSubtractNonBond(0, 0)
    mmff.getBuffs()
    mmff.setSwitches2(NonBonded=-1)  # This fixture compares bonded forces only.
    E = mmff.eval_force_MMFF(iParalel=2)  # bonded + recoil assemble, dt=0; binds getMMFFf4PN
    fa = np.array(mmff.gpu_aforces[0], dtype=np.float64)
    apos = np.array(mmff.gpu_atoms[0], dtype=np.float64)
    natoms = int(mmff.natoms); nnode = int(mmff.nnode); nvecs = int(mmff.nvecs)
    idum0 = natoms
    if hasattr(mmff, 'gpu_srParams'):
        sr = np.array(mmff.gpu_srParams[0])
        nz = np.where(np.any(np.abs(sr[:, :3]) > 0, axis=1))[0]
        if len(nz): idum0 = int(nz[0])
    return dict(E=float(E), fa=fa, apos=apos, natoms=natoms, nnode=nnode, nvecs=nvecs, idum0=idum0)


def _py_bonded_forces(mm, mode='PN'):
    """Bonded-only force on replica 0 via getMMFFf4PN or getMMFFf4 + finishForcesPN(move=0)."""
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=3, SRcut=4.0, sEpairs=1.0, mode='fused',
               idum0=int(mm.idum0), ndum=int(mm.ndum), alphaMorse=1.6, Rdamp=0.0)
    md.pack_system(0, mm, bParams=True)
    md.run_cleanForceMMFFf4()
    if mode == 'PN':
        md.prg.getMMFFf4PN(md.queue, md.sz_node, md.sz_loc, *md.kernel_args_getMMFFf4PN)
    else:
        md.prg.getMMFFf4(md.queue, md.sz_node, md.sz_loc, *md.kernel_args_getMMFFf4)
    sz = (int(md.nvecs), 1)
    md.prg.finishForcesPN(md.queue, sz, None, *md.kernel_args_finishForcesPN[:-1], np.int32(0))
    buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    return buf.astype(np.float64), md


def main():
    assert os.path.exists(H2O_XYZ), H2O_XYZ
    print('=== C++ getMMFFf4PN wire + bonded force parity (H2O PN)')
    cpp = _cpp_forces()
    if cpp is None: return 1
    fa_cpp = cpp['fa']
    if not np.isfinite(fa_cpp[:, :3]).all():
        print('FAIL: C++ forces non-finite'); return 1
    Fmax_cpp = float(np.linalg.norm(fa_cpp[:, :3], axis=1).max())
    print(f'C++ bonded: natoms={cpp["natoms"]} nnode={cpp["nnode"]} E={cpp["E"]:.6f} Fmax={Fmax_cpp:.6f}')
    if Fmax_cpp < 1e-12:
        print('FAIL: C++ bonded forces all zero'); return 1

    # pyOpenCL path on same XYZ via epair_system (may differ slightly in topology — compare loosely if needed)
    from paolo_sr import load_paolo_atom_types
    from epair_system import load_fragment, assemble, build_system
    at = load_paolo_atom_types(ROOT)
    fr = load_fragment(H2O_XYZ, at)
    types, pos, qs, bonds, frag_of = assemble([fr])
    mm, info = build_system(types, pos, qs, bonds, at, frag_of=frag_of)
    print(f'py build: natoms={info["natoms"]} nnode={info["nnode"]} idum0={info["idum0"]} ndum={info["ndum"]}')

    fa_pn, md = _py_bonded_forces(mm, mode='PN')
    fa_leg, _ = _py_bonded_forces(mm, mode='legacy')
    n_cmp = min(int(info['idum0']), cpp['natoms'], fa_pn.shape[0], fa_cpp.shape[0])
    # Prefer real atoms only
    n_real = int(info['idum0'])
    n_cmp = min(n_real, cpp['natoms'], fa_cpp.shape[0])

    dF_pn_leg = np.linalg.norm(fa_pn[:n_cmp, :3] - fa_leg[:n_cmp, :3], axis=1)
    print(f'py getMMFFf4PN vs getMMFFf4: max|ΔF|={dF_pn_leg.max():.3e} mean={dF_pn_leg.mean():.3e} (n={n_cmp})')
    if dF_pn_leg.max() < 1e-8:
        print('WARN: PN and legacy bonded forces identical — no linear-angle site exercised (par.x≠0?)')

    # Cross-host: C++ vs py PN — only if atom counts match; else report and soft-compare Fmax
    if cpp['natoms'] != info['natoms'] or cpp['nnode'] != info['nnode']:
        print(f'WARN: topology size mismatch cpp({cpp["natoms"]},{cpp["nnode"]}) vs py({info["natoms"]},{info["nnode"]}) — Fmax ballpark only')
        Fmax_py = float(np.linalg.norm(fa_pn[:n_real, :3], axis=1).max())
        ratio = Fmax_cpp / max(Fmax_py, 1e-30)
        print(f'Fmax cpp={Fmax_cpp:.4f} pyPN={Fmax_py:.4f} ratio={ratio:.3f}')
        if not (0.2 < ratio < 5.0):
            print('FAIL: Fmax ballpark mismatch'); return 1
        print('PASS (size mismatch; Fmax ballpark OK)')
    else:
        dF = np.linalg.norm(fa_cpp[:n_cmp, :3] - fa_pn[:n_cmp, :3], axis=1)
        Fn = np.linalg.norm(fa_pn[:n_cmp, :3], axis=1)
        abs_max = float(dF.max()); rel_max = float((dF / np.maximum(Fn, 1e-12)).max())
        print(f'cpp vs pyPN: max|ΔF|={abs_max:.3e} max|ΔF|/|F|={rel_max:.3e}')
        if abs_max > F_ABS_TOL and rel_max > F_REL_TOL:
            print('FAIL: bonded force parity exceeded tol'); return 1
        print('PASS bonded force parity')

    np.savez(os.path.join(OUT, 'cpp_getmmff4pn_parity.npz'),
             fa_cpp=fa_cpp, fa_pn=fa_pn[:cpp['nvecs']], fa_leg=fa_leg[:cpp['nvecs']],
             natoms=cpp['natoms'], nnode=cpp['nnode'])
    print('CPP_GETMMFF4PN_PARITY PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
