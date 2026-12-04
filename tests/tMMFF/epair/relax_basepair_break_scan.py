#!/usr/bin/env python3
"""Restrained COM-separation diagnostic for nucleobase pairs (CG / AT).

NOT a free binding curve: at each R, translate frag1 along the initial COM axis,
pin one heavy atom per base (harmonic constr; spring energy included in E), relax
a fixed step count, record E(R). Unweighted centroids. Useful for visual break
movies and qualitative CG>AT ordering — not a science acceptance gate until
Paolo RESP typing and unconstrained COM restraint exist.

Usage (from tests/tMMFF/epair):
  python3 -u relax_basepair_break_scan.py CG
  python3 -u relax_basepair_break_scan.py AT
  python3 -u relax_basepair_break_scan.py both [dRmax] [nR] [nrelax]
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
OUT = os.path.join(HERE, 'out_relax', 'break_scan')
OUT_JMOL = os.path.join(OUT, 'jmol')

# defaults — short enough for interactive (~seconds on GTX 1650)
DRMAX = 4.0     # Å beyond equilibrium COM separation
NR = 17         # number of R points (incl. R0)
NPRE = 80       # free pre-relax steps at contact
NRELAX = 120    # constrained relax steps per R
KPIN = 80.0     # eV/Å² pin stiffness
DT = 0.1
DAMP = 0.1


def _setup_md(mm, info):
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    bc = info['bconfig']
    mm.dt = DT; mm.damp = DAMP
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split',
               idum0=info['idum0'], ndum=info['ndum'], alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
    md.pack_system(0, mm, bParams=True)
    return md, cl


def _evaluate(md, cl, info):
    buf = np.empty((int(info['nvecs']), 4), dtype=np.float32)
    md.evaluate_forces_PN()
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    E = float(buf[:, 3].sum(dtype=np.float64))
    Fmax = float(np.linalg.norm(buf[:, :3].astype(np.float64), axis=1)[:info['idum0']].max())
    return E, Fmax, buf


def _zero_vel(md, nvecs):
    md.toGPU('avel', np.zeros((nvecs, 4), dtype=np.float32))


def _upload_pins(md, natoms, pins, K=KPIN):
    """pins: list of (ibuilder, xyz_target). constr.w>0 enables; constrK = (Kx,Ky,Kz)."""
    constr = np.zeros((natoms, 4), dtype=np.float32)
    constrK = np.zeros((natoms, 4), dtype=np.float32)
    for ib, xyz in pins:
        constr[ib, :3] = np.asarray(xyz, dtype=np.float32)
        constr[ib, 3] = 1.0
        constrK[ib, :3] = K
    md.toGPU('constr', constr)
    md.toGPU('constrK', constrK)


def _clear_pins(md, natoms):
    md.toGPU('constr', np.zeros((natoms, 4), dtype=np.float32))
    md.toGPU('constrK', np.zeros((natoms, 4), dtype=np.float32))


def run_break_scan(tag, maker, dRmax=DRMAX, nR=NR, npre=NPRE, nrelax=NRELAX):
    from paolo_sr import load_paolo_atom_types
    from epair_system import (build_from_fragment, frag_builder_sets, com_of, translate_frag,
                              pin_atom_nearest_com)
    from relax_pair_movie import write_xyz_movie
    from pyBall.plotUtils import plot_scan_profile

    os.makedirs(OUT, exist_ok=True); os.makedirs(OUT_JMOL, exist_ok=True)
    at = load_paolo_atom_types(ROOT)
    fr = maker()
    mm, info = build_from_fragment(fr, at)
    types = info['types']
    nfrag = int(info.get('nfrag', 0))
    if nfrag != 2:
        raise RuntimeError(f'{tag}: expected 2 bonded components for break scan, got nfrag={nfrag}')
    real, dums = frag_builder_sets(mm, info)
    idum0 = int(info['idum0']); natoms = int(info['natoms']); nvecs = int(info['nvecs'])
    a2o = np.asarray(mm.atom2orig, dtype=np.int32)
    print(f'=== break scan {tag}  natoms={natoms} idum0={idum0} |frag|={[len(real[i]) for i in range(2)]}', flush=True)

    md, cl = _setup_md(mm, info)
    _clear_pins(md, natoms)
    _zero_vel(md, nvecs)

    # free pre-relax at contact
    print(f'pre-relax {npre} steps (unconstrained)...', flush=True)
    for istep in range(1, npre + 1):
        md.run_step_PN()
        if istep % 40 == 0 or istep == npre:
            E, F, _ = _evaluate(md, cl, info)
            print(f'  pre {istep}: E={E:.4f} Fmax={F:.4f}', flush=True)
    apos = np.empty((nvecs, 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, apos, md.buffer_dict['apos']); md.queue.finish()
    mm.apos[:] = apos

    com0 = com_of(apos, real[0]); com1 = com_of(apos, real[1])
    axis = com1 - com0
    R0 = float(np.linalg.norm(axis))
    if R0 < 1e-6: raise RuntimeError(f'{tag}: COM separation ~0 — bases overlapped?')
    axis = axis / R0
    print(f'R0(COM)={R0:.4f} A  axis={axis}', flush=True)

    Rs = R0 + np.linspace(0.0, float(dRmax), int(nR))
    rows = []  # R_target, R_com, E, Fmax
    traj = []; energies = []

    for ir, R in enumerate(Rs):
        # current COMs → translate frag1 so |COM1-COM0| = R along fixed axis (COM0 stays)
        com0 = com_of(apos, real[0]); com1 = com_of(apos, real[1])
        target1 = com0 + axis * float(R)
        translate_frag(apos, idum0, real[1], dums[1], target1 - com1)
        # pin heavy atoms nearest each COM (after placement)
        ib0, xyz0 = pin_atom_nearest_com(apos, real[0], types, at, a2o)
        ib1, xyz1 = pin_atom_nearest_com(apos, real[1], types, at, a2o)
        mm.apos[:] = apos
        md.pack_system(0, mm, bParams=False)
        _upload_pins(md, natoms, [(ib0, xyz0), (ib1, xyz1)], K=KPIN)
        _zero_vel(md, nvecs)
        for _ in range(nrelax):
            md.run_step_PN()
        E, Fmax, _ = _evaluate(md, cl, info)
        cl.enqueue_copy(md.queue, apos, md.buffer_dict['apos']); md.queue.finish()
        mm.apos[:] = apos
        Rcom = float(np.linalg.norm(com_of(apos, real[1]) - com_of(apos, real[0])))
        rows.append((float(R), Rcom, E, Fmax))
        traj.append(apos.copy()); energies.append(E)
        print(f'  R={R:.3f} Rcom={Rcom:.3f} E={E:.4f} Fmax={Fmax:.4f}  pins=({ib0},{ib1})', flush=True)

    _clear_pins(md, natoms)
    # shift E so E(R0)=0 for binding-style plot
    E0 = rows[0][2]
    csv = os.path.join(OUT, f'{tag}_break_scan.csv')
    with open(csv, 'w') as f:
        f.write('# R_target_A  R_com_A  E_eV  E_rel_eV  Fmax_eV_A\n')
        for R, Rcom, E, Fmax in rows:
            f.write(f'{R:.6f} {Rcom:.6f} {E:.8f} {E - E0:.8f} {Fmax:.6f}\n')
    print(f'CSV: {csv}', flush=True)

    xs = np.array([r[1] for r in rows])
    ys = np.array([r[2] - E0 for r in rows])
    png = os.path.join(OUT, f'{tag}_break_scan.png')
    plot_scan_profile(xs, ys, xlabel='COM separation [A]', ylabel='E - E(R0) [eV]',
                      title=f'{tag} relaxed break scan (pinned bases)', label=tag, fname=png, annotate_min=True)
    print(f'plot: {png}', flush=True)

    xyz = os.path.join(OUT, f'{tag}_break_scan.xyz')
    write_xyz_movie(traj, energies, mm, info, types, at, xyz, include_dummies=True)
    jmol = os.path.join(OUT_JMOL, f'{tag}_break_scan_elem.xyz')
    write_xyz_movie(traj, energies, mm, info, types, at, jmol, include_dummies=False)
    # rewrite comments with R (write_xyz_movie only has E) — patch headers
    _annotate_xyz_R(jmol, rows)
    _annotate_xyz_R(xyz, rows)
    print(f'Jmol traj: {jmol}', flush=True)
    print(f'BREAK_SCAN_{tag} PASS  dE_end={rows[-1][2] - E0:+.4f} eV  R {R0:.2f}->{rows[-1][1]:.2f} A', flush=True)
    return rows


def _annotate_xyz_R(path, rows):
    """Insert R_target/R_com into each frame comment line."""
    with open(path) as f: lines = f.readlines()
    out = []; ifr = 0; i = 0
    while i < len(lines):
        n = int(lines[i].strip()); out.append(lines[i]); i += 1
        R, Rcom, E, Fmax = rows[ifr]
        out.append(f'frame {ifr}  R={R:.3f} Rcom={Rcom:.3f} E={E:.6f} Fmax={Fmax:.4f}\n')
        i += 1  # skip old comment
        for _ in range(n):
            out.append(lines[i]); i += 1
        ifr += 1
    with open(path, 'w') as f: f.writelines(out)


def main():
    sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
    from epair_system import make_basepair_CG, make_basepair_AT
    args = sys.argv[1:] or ['CG']
    which = args[0]
    dRmax = float(args[1]) if len(args) > 1 else DRMAX
    nR = int(args[2]) if len(args) > 2 else NR
    nrelax = int(args[3]) if len(args) > 3 else NRELAX
    jobs = []
    if which in ('CG', 'both'): jobs.append(('CG', make_basepair_CG))
    if which in ('AT', 'both'): jobs.append(('AT', make_basepair_AT))
    if not jobs:
        print(__doc__); return 2
    for tag, maker in jobs:
        run_break_scan(tag, maker, dRmax=dRmax, nR=nR, nrelax=nrelax)
    return 0


if __name__ == '__main__':
    sys.exit(main())
