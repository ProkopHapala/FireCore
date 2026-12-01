#!/usr/bin/env python3
"""Production relaxation of the water dimer with PN/epair nonbonded — xyz movie generation.

Builds the full bonded+nonbonded system with the python builder (toMMFFsp3_loc_PN), relaxes
through the canonical production loop (clean -> nonbondPN -> bonded -> update) and writes an
.xyz movie the user can open in a molecular viewer. Dummies are written as 'X'.

Usage:
    python3 relax_water_dimer_movie.py [nsteps] [frame_every] [mode]
"""
import os, sys
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.join(this_dir, "out_relax")
os.makedirs(out_dir, exist_ok=True)

MOL2 = os.path.join(this_dir, "out_a6", "water_dimer_close.mol2")


def oriented_water_dimer_positions(d0=2.6):
    """Canonical asymmetric H-bonded water dimer: donor O-H points at ONE specific lone pair
    of the acceptor (tetrahedral sp3 arrangement), NOT at the symmetric lone-pair bisector.

    mol2 atom order is (O,H,H | O,H,H): atoms 0-2 donor water, atoms 3-5 acceptor.
    Acceptor tetrahedron is constructed explicitly: reference tetrahedron vertices are rotated
    so lone-pair direction lp1 points along -y (toward donor at origin); acceptor H's are the
    other two tetrahedral vertices. Donor H1 points exactly along +y at that lone pair.
    """
    rOH = 0.9572; aHOH = np.radians(104.52)
    pos = np.zeros((6, 3))
    # reference tetrahedron: a,b = lone pairs; c,d = O-H bond directions
    a = np.array([1.0, 1.0, 1.0]) / np.sqrt(3.0)
    c = np.array([-1.0, 1.0, -1.0]) / np.sqrt(3.0)
    d = np.array([-1.0, -1.0, 1.0]) / np.sqrt(3.0)
    # Rodrigues rotation aligning lp1=a with -y (toward the donor)
    t = np.array([0.0, -1.0, 0.0])
    v = np.cross(a, t); s = np.linalg.norm(v); ca = float(np.dot(a, t))
    v /= s
    ang = np.arccos(np.clip(ca, -1.0, 1.0))
    K = np.array([[0.0, -v[2], v[1]], [v[2], 0.0, -v[0]], [-v[1], v[0], 0.0]])
    R = np.eye(3) + np.sin(ang) * K + (1.0 - np.cos(ang)) * (K @ K)
    # acceptor at (0,d0,0), H's along rotated tetrahedral bond directions
    pos[3] = [0.0, d0, 0.0]
    pos[4] = pos[3] + rOH * (R @ c)
    pos[5] = pos[3] + rOH * (R @ d)
    # donor at origin: H1 exactly along +y (at the acceptor lone pair lp1), H2 at HOH in the xy-plane
    pos[1] = [0.0, rOH, 0.0]
    pos[2] = [rOH * np.sin(aHOH), rOH * np.cos(aHOH), 0.0]
    return pos


def main(nsteps=400, frame_every=5, mode='split'):
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from pyBall.AtomicSystem import AtomicSystem
    from pyBall.OCL.MMFF import MMFF as MMFF_pyocl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    print(f"=== relax_water_dimer_movie nsteps={nsteps} frame_every={frame_every} mode={mode}", flush=True)
    sys.path.insert(0, this_dir)
    from paolo_sr import load_paolo_params, apply_paolo_sr_params, load_paolo_xyz, load_paolo_atom_types

    # --- native input pipeline (S2): types+charges from Paolo's typed xyz, type table from his AtomTypes.dat ---
    repo_root = os.path.abspath(os.path.join(this_dir, "../../.."))
    wtypes, wpos, wqs = load_paolo_xyz(os.path.join(this_dir, "Paolos_Data", "mol_xyzs", "H2O.xyz"))
    paolo_at = load_paolo_atom_types(repo_root)
    print(f"Paolo xyz: {list(zip(wtypes, wqs))}  (types+RESP charges native from file)", flush=True)

    # assemble the dimer: atom order (O,H,H | O,H,H) — donor first, acceptor second; positions analytic
    # pre-oriented H-bonded start (types/charges/topology are what matter, positions relax anyway)
    d0 = 2.6
    pos = oriented_water_dimer_positions(d0=d0)
    enames = [paolo_at[t].element_name for t in wtypes] * 2     # element column of the type table ('O','H')
    types2 = list(wtypes) * 2                                   # donor (O1,H7,H7) + acceptor (O1,H7,H7)
    qs = np.concatenate([wqs, wqs])
    mol = AtomicSystem(apos=pos, atypes=np.zeros(len(pos), dtype=np.int32), enames=enames, qs=qs)   # atypes placeholder: PN pass retypes from atom_types_mmff
    mol.atom_types_mmff = types2                                # explicit fitted types — the native typing channel
    mol.findBonds()
    print(f"start geometry: pre-oriented H-bonded dimer, initial O-O = {d0} A; bonds perceived: {len(mol.bonds)}", flush=True)

    mm = MMFF_pyocl(bTorsion=False, verbosity=0)
    mm.nPBC = (0, 0, 0)
    mm.capping_atoms = set()   # S3: hydrogens are nodes => sigma holes inserted on their tips (Paolo's full topology).
                             # Probe-verified: nnode=6, ndum=8, epairHost=[0,0,3,3,1,2,4,5] — lone pairs on O + sigma holes on all H.
    mm.toMMFFsp3_loc_PN(mol=mol, atom_types=paolo_at)
    mm.make_back_neighs(b_cap_neighs=False)
    mm.dt = 0.1; mm.damp = 0.9   # measured: converges to O-O=2.78 A in ~100 steps without flying apart
    natoms = int(mm.natoms); nvecs = int(mm.nvecs)
    print(f"PN topology: natoms={natoms} nnode={mm.nnode} nvecs={nvecs} idum0={mm.idum0} ndum={mm.ndum}", flush=True)

    # species in builder order via atom2orig — no structural guessing: real atoms map back to input enames
    ndum = int(mm.ndum); idum0 = int(mm.idum0)
    species = []
    for ia in range(natoms):
        if ia >= idum0:
            host = int(mm.epairHost[ia - idum0])
            species.append('He' if enames[int(mm.atom2orig[host])] == 'H' else 'X')   # sigma holes (H-hosted) as He so viewers color them differently from lone pairs (X)
        else:           species.append(enames[int(mm.atom2orig[ia])])
    nX = sum(1 for s in species if s == 'X'); nHe = sum(1 for s in species if s == 'He')
    print(f"species line: {' '.join(species)}  (lone pairs X={nX}, sigma holes He={nHe})", flush=True)

    # inject Paolo's fitted SR parameters from the email table — types now keyed exactly via atom2orig
    realH, ep = load_paolo_params()
    type_of_atom      = lambda ia:   types2[int(mm.atom2orig[ia])]      # exact per-atom fitted type
    epair_type_of_host = lambda host: types2[int(mm.atom2orig[host])]   # dummy carries its host parent's epair params
    apply_paolo_sr_params(mm, type_of_atom, epair_type_of_host, realH, ep)
    print(f"Paolo SR params injected: real O1.H={realH['O1']:.4f} H7.H={realH['H7']:.4f}; epair E_O1.R={ep['O1']['R']:.4f} E_O1.H={ep['O1']['H']:.4f}", flush=True)
    # verify charges flowed natively from the xyz file (RESP) and dummies are zero
    qO = float(mm.REQs[[i for i, s in enumerate(species) if s == 'O'][0], 2])
    qH = float(mm.REQs[[i for i, s in enumerate(species) if s == 'H'][0], 2])
    print(f"charges native from xyz: O={qO:+.6f} H={qH:+.6f} (expect {-0.679310:+.6f}/{+0.339655:+.6f})", flush=True)
    # verify the dummy-charge-zero contract loudly
    qdum = np.abs(np.asarray(mm.REQs)[idum0:, 2]).max() if ndum > 0 else 0.0
    print(f"dummy charge max|Q| = {qdum:.3e}  (must be 0)", flush=True)
    if qdum != 0.0:
        raise RuntimeError("dummy charges must be ZERO")

    md = MolecularDynamics(nloc=32, debug_build_options='-DDBG_UFF=0', enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=3, SRcut=4.0, sEpairs=1.0, mode=mode, idum0=idum0, ndum=ndum, alphaMorse=1.6, Rdamp=0.0)   # Paolo's production: SR3 sech, SRcut=4.0, Lepairs=1.2, kMorse=1.6, exact Coulomb
    md.pack_system(0, mm)

    buf = np.empty((nvecs, 4), dtype=np.float32)
    posbuf = np.empty((nvecs, 4), dtype=np.float32)

    def readback():
        cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce'])
        cl.enqueue_copy(md.queue, posbuf, md.buffer_dict['apos'])
        md.queue.finish()
        # energy/forces meaningful on atom rows only; Fmax = max per-atom force-vector NORM (not Cartesian component) — R2.4 declared units eV/A
        E = float(buf[:natoms, 3].astype(np.float64).sum())
        Fn = float(np.linalg.norm(buf[:natoms, :3].astype(np.float64), axis=1).max())
        return E, Fn, posbuf[:natoms, :3].copy()

    movie_path = os.path.join(out_dir, f"water_dimer_relax_{mode}.xyz")
    log_path = os.path.join(out_dir, f"water_dimer_relax_{mode}.log")
    print(f"writing movie to {movie_path}", flush=True)

    # initial nonbonded oracle check print (informational)
    with open(movie_path, 'w') as fmovie, open(log_path, 'w') as flog:
        nframes = 0
        # warm up / initial evaluation
        md.run_cleanForceMMFFf4()
        md.run_nonbondPN()
        E0, Fmax0, p0 = readback()
        print(f"initial: Etotal(post-move approximate)={E0:.6f} Fmax={Fmax0:.4f}", flush=True)
        flog.write(f"# step Etotal Fmax O-O_dist H-bond_angle  (in-loop diagnostics are post-move approximate; final verdict uses evaluate_forces_PN on final coordinates)\n")

        def oxy_indices():
            return [i for i, s in enumerate(species) if s == 'O']

        for istep in range(nsteps):
            md.run_step_PN()   # canonical production entry point (R1): clean -> nonbondPN -> bonded(+=) -> update(gather+move)
            if istep % frame_every == 0 or istep == nsteps - 1:
                E, Fmax, pos = readback()
                io = oxy_indices()
                doo = float(np.linalg.norm(pos[io[1]] - pos[io[0]])) if len(io) == 2 else -1.0
                # H-bond angle: donor O-H vector vs O-O axis, using the H closest to the acceptor
                ang = -1.0
                if len(io) == 2:
                    hs = [i for i, s in enumerate(species) if s == 'H']
                    best = None
                    for ih in hs:
                        for iod in io:
                            dOH = np.linalg.norm(pos[ih] - pos[iod])
                            if dOH < 1.3:  # covalently bonded to this oxygen
                                v1 = pos[ih] - pos[iod]
                                for ioa in io:
                                    if ioa != iod:
                                        v2 = pos[ioa] - pos[iod]
                                        c = float(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)))
                                        a = float(np.degrees(np.arccos(np.clip(c, -1, 1))))
                                        if best is None or a < best: best = a   # smallest donor-O angle = the H-bonded H (linear: ~0 deg)
                    if best is not None: ang = best
                flog.write(f"{istep} {E:.6f} {Fmax:.6f} {doo:.4f} {ang:.2f}\n"); flog.flush()
                fmovie.write(f"{natoms}\nstep {istep} Etotal={E:.5f} Fmax={Fmax:.4f} O-O={doo:.3f} ang={ang:.1f}\n")
                for ia in range(natoms):
                    fmovie.write(f"{species[ia]} {pos[ia][0]:.6f} {pos[ia][1]:.6f} {pos[ia][2]:.6f}\n")
                nframes += 1
                if istep % (frame_every * 10) == 0:
                    print(f"  step {istep:4d}/{nsteps}: E={E:9.5f} Fmax={Fmax:8.4f} O-O={doo:.3f} ang={ang:6.1f}", flush=True)
        print(f"movie written: {nframes} frames -> {movie_path}", flush=True)

    # final geometry analysis — R2.1/R2.4: evaluate the full objective and RAW unclamped forces on the
    # FINAL coordinates (evaluate_forces_PN performs no move, no clamp, no constraint additions), so the
    # convergence residual is physically meaningful. Declared norm: max per-atom force-vector norm [eV/A].
    FTOL = 0.01   # predeclared convergence gate [eV/A] — validated relaxed state reaches ~0.003-0.005
    md.evaluate_forces_PN()
    E, Fmax, pos = readback()
    io = [i for i, s in enumerate(species) if s == 'O']
    doo = float(np.linalg.norm(pos[io[1]] - pos[io[0]]))
    print(f"FINAL: Etotal={E:.6f} eV (nonbonded+bonded objective)  Fmax_raw={Fmax:.5f} eV/A  O-O distance={doo:.4f} A", flush=True)
    # dummy positions relative to oxygens: report dummy-host distances (spring stretch)
    for ia in range(idum0, natoms):
        h = int(mm.epairHost[ia - idum0])
        dh = float(np.linalg.norm(pos[ia] - pos[h]))
        print(f"  dummy {ia} (host {h}): host distance {dh:.4f} A", flush=True)
    fails = []
    if not np.isfinite(E):    fails.append("total energy is NaN/inf")
    if not np.isfinite(Fmax): fails.append("forces are NaN/inf")
    if Fmax > FTOL:           fails.append(f"not converged: Fmax {Fmax:.5f} eV/A exceeds predeclared threshold {FTOL} eV/A (run longer or check physics)")
    if fails:
        print(f"RELAX_MOVIE FAIL ({len(fails)}):", flush=True)
        for f_ in fails: print(f"  - {f_}", flush=True)
        return 1
    print(f"RELAX_MOVIE PASS (converged: Fmax {Fmax:.5f} <= {FTOL} eV/A)", flush=True)
    return 0


if __name__ == "__main__":
    args = sys.argv[1:]
    nsteps = int(args[0]) if len(args) > 0 else 400
    frame_every = int(args[1]) if len(args) > 1 else 5
    mode = args[2] if len(args) > 2 else 'split'
    sys.exit(main(nsteps, frame_every, mode))
