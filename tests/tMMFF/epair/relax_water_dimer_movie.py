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


def oriented_water_dimer_positions(d0=2.6, tilt_deg=40.0):
    """Pre-oriented H-bonded water dimer: donor O-H points along +y at the acceptor's lone-pair side.

    mol2 atom order is (O,H,H | O,H,H): atoms 0-2 donor water, atoms 3-5 acceptor.
    Donor at origin with H1 pointing straight along +y (H-bond axis); acceptor at (0,d0,0)
    with its HOH bisector pointing AWAY (+y) so its lone pairs face the donor, HOH plane
    tilted about the y axis to avoid the perfectly planar saddle. Ideal water geometry:
    rOH=0.9572 A, angle HOH=104.52 deg.
    """
    rOH = 0.9572; aHOH = np.radians(104.52)
    pos = np.zeros((6, 3))
    # donor: H1 along +y, H2 rotated by aHOH from H1 in the xy-plane (toward +x, away side)
    pos[1] = [0.0, rOH, 0.0]
    pos[2] = [rOH * np.sin(aHOH), rOH * np.cos(aHOH), 0.0]
    # acceptor: H's symmetric about +y at half-angle, then HOH plane tilted about y
    ha = aHOH / 2.0
    v1 = np.array([np.sin(ha), np.cos(ha), 0.0])
    v2 = np.array([-np.sin(ha), np.cos(ha), 0.0])
    phi = np.radians(tilt_deg); c, s = np.cos(phi), np.sin(phi)
    Ry = np.array([[c, 0.0, s], [0.0, 1.0, 0.0], [-s, 0.0, c]])
    pos[3] = [0.0, d0, 0.0]
    pos[4] = pos[3] + rOH * (Ry @ v1)
    pos[5] = pos[3] + rOH * (Ry @ v2)
    return pos


def main(nsteps=400, frame_every=5, mode='split'):
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    import pyopencl as cl
    from pyBall.AtomicSystem import AtomicSystem
    from pyBall.OCL.MMFF import MMFF as MMFF_pyocl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics

    print(f"=== relax_water_dimer_movie nsteps={nsteps} frame_every={frame_every} mode={mode}", flush=True)
    mol = AtomicSystem(fname=MOL2)
    # override positions with a pre-oriented H-bonded start: donor O-H points at the acceptor's
    # lone-pair side (the mol2 stock geometry has both waters oriented the same way, so the
    # H-bond donor-acceptor arrangement could only form by slow rotational diffusion)
    d0 = 2.6
    mol.apos[:, :3] = oriented_water_dimer_positions(d0=d0)
    print(f"start geometry: pre-oriented H-bonded dimer, initial O-O = {d0} A", flush=True)
    mm = MMFF_pyocl(bTorsion=False, verbosity=0)
    mm.nPBC = (0, 0, 0)
    mm.toMMFFsp3_loc_PN(mol=mol, atom_types=mm.atom_types)
    mm.make_back_neighs(b_cap_neighs=False)
    mm.dt = 0.1; mm.damp = 0.9   # measured: converges to O-O=2.78 A in ~100 steps without flying apart
    natoms = int(mm.natoms); nvecs = int(mm.nvecs)
    print(f"PN topology: natoms={natoms} nnode={mm.nnode} nvecs={nvecs} idum0={mm.idum0} ndum={mm.ndum}", flush=True)

    # species in builder order — water-specific structural assignment: nodes-first layout means
    # the first nnode atoms are the two oxygens (verified against positions), the following real
    # caps are hydrogens, and atoms from idum0 on are epair dummies. (mol.enames ordering does not
    # correspond to builder ordering and atom2orig semantics proved unreliable — positions don't lie.)
    ndum = int(mm.ndum); idum0 = int(mm.idum0)
    species = []
    for ia in range(natoms):
        if ia >= idum0:          species.append('X')
        elif ia < int(mm.nnode): species.append('O')
        else:                    species.append('H')
    nX = sum(1 for s in species if s == 'X')
    print(f"species line: {' '.join(species)}  (dummies X={nX})", flush=True)

    md = MolecularDynamics(nloc=32, debug_build_options='-DDBG_UFF=0', enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=4, SRcut=1.5, sEpairs=1.0, mode=mode, idum0=idum0, ndum=ndum)
    md.pack_system(0, mm)

    buf = np.empty((nvecs, 4), dtype=np.float32)
    posbuf = np.empty((nvecs, 4), dtype=np.float32)

    def readback():
        cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce'])
        cl.enqueue_copy(md.queue, posbuf, md.buffer_dict['apos'])
        md.queue.finish()
        return float(buf[:, 3].sum()), float(np.abs(buf[:, :3]).max()), posbuf[:natoms, :3].copy()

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
        print(f"initial: Enonbond={E0:.6f} Fmax={Fmax0:.4f}", flush=True)
        flog.write(f"# step Enonbond Fmax O-O_dist H-bond_angle\n")

        def oxy_indices():
            return [i for i, s in enumerate(species) if s == 'O']

        for istep in range(nsteps):
            md.run_cleanForceMMFFf4()
            md.run_nonbondPN()
            if md.kernel_args_getMMFFf4 is not None: md.run_getMMFFf4()
            if md.kernel_args_updateAtomsMMFFf4 is not None: md.run_updateAtomsMMFFf4()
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
                fmovie.write(f"{natoms}\nstep {istep} Enonbond={E:.5f} Fmax={Fmax:.4f} O-O={doo:.3f} ang={ang:.1f}\n")
                for ia in range(natoms):
                    fmovie.write(f"{species[ia]} {pos[ia][0]:.6f} {pos[ia][1]:.6f} {pos[ia][2]:.6f}\n")
                nframes += 1
                if istep % (frame_every * 10) == 0:
                    print(f"  step {istep:4d}/{nsteps}: E={E:9.5f} Fmax={Fmax:8.4f} O-O={doo:.3f} ang={ang:6.1f}", flush=True)
        print(f"movie written: {nframes} frames -> {movie_path}", flush=True)

    # final geometry analysis
    E, Fmax, pos = readback()
    io = [i for i, s in enumerate(species) if s == 'O']
    doo = float(np.linalg.norm(pos[io[1]] - pos[io[0]]))
    print(f"FINAL: E={E:.6f} Fmax={Fmax:.4f} O-O distance={doo:.4f} A", flush=True)
    # dummy positions relative to oxygens: report dummy-host distances (spring stretch)
    for ia in range(idum0, natoms):
        h = int(mm.epairHost[ia - idum0])
        dh = float(np.linalg.norm(pos[ia] - pos[h]))
        print(f"  dummy {ia} (host {h}): host distance {dh:.4f} A", flush=True)
    print(f"RELAX_MOVIE {'PASS' if np.isfinite(E) else 'FAIL'}", flush=True)
    return 0 if np.isfinite(E) else 1


if __name__ == "__main__":
    args = sys.argv[1:]
    nsteps = int(args[0]) if len(args) > 0 else 400
    frame_every = int(args[1]) if len(args) > 1 else 5
    mode = args[2] if len(args) > 2 else 'split'
    sys.exit(main(nsteps, frame_every, mode))
