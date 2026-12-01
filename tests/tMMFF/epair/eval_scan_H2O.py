#!/usr/bin/env python3
"""S6 acceptance test: production-model water dimer scan curve vs wb97m reference.

Evaluates the full production stack (Paolo types+charges+SR3+sigma holes+H2, GPU kernel)
on the rigid H-bond distance scan H2O-A1_H2O-D1-y.xyz (z00 slice = canonical linear approach)
and compares against the ab-initio reference Etot (eV) baked into the scan file comments.

The scan is a pure rigid translation of the donor water (verified to 3.6e-15 A), so the
topology+dummies are built once and translated frame-by-frame exactly.

Usage: python3 eval_scan_H2O.py
"""
import os, sys
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.join(this_dir, "out_scan")
os.makedirs(out_dir, exist_ok=True)

SCAN = "/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split/H2O-A1_H2O-D1-y.xyz"
ETYPE = {'O_3': 'O1', 'H_O': 'H7'}   # scan-file legacy type names -> Paolo's production types (water O1/H7 per mol_xyzs)


def parse_scan(fname, slice_tag='z 00'):
    """Parse multiframe scan xyz -> sorted list of (x0, etot_eV, pos[6,3], types, qs). Only the given angular slice."""
    lines = open(fname).read().splitlines()
    frames = []
    i = 0
    while i < len(lines):
        n = int(lines[i].split()[0])
        tk = lines[i + 1].split()
        iE = tk.index('Etot'); ix = tk.index('x0')
        s = tk[iE + 1]
        etot = float('0' + s) if s.startswith('.') else (float('-0' + s[1:]) if s.startswith('-.') else float(s))
        tag = ' '.join(tk[ix + 2:])
        types = []; pos = []; qs = []
        for l in lines[i + 2:i + 2 + n]:
            a = l.split()
            types.append(a[0]); pos.append([float(a[1]), float(a[2]), float(a[3])]); qs.append(float(a[4]))
        if tag == slice_tag:
            frames.append((float(tk[ix + 1]), etot, np.array(pos), types, np.array(qs)))
        i += 2 + n
    frames.sort(key=lambda f: f[0])
    if not frames: raise RuntimeError(f"no frames in slice '{slice_tag}'")
    return frames


def main():
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    sys.path.insert(0, this_dir)
    import pyopencl as cl
    from pyBall.AtomicSystem import AtomicSystem
    from pyBall.OCL.MMFF import MMFF as MMFF_pyocl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    from paolo_sr import load_epair_bundle, apply_epair_bundle, load_paolo_atom_types

    frames = parse_scan(SCAN)
    print(f"scan: {len(frames)} frames, x0 {frames[0][0]:.2f}..{frames[-1][0]:.2f} A (H...O distance)", flush=True)

    # build at a mid-range frame; topology is frame-independent (rigid scan, fixed monomers)
    xb, eb, posb, typesb, qsb = frames[len(frames) // 2]
    types2 = [ETYPE[t] for t in typesb]
    repo_root = os.path.abspath(os.path.join(this_dir, "../../.."))
    paolo_at = load_paolo_atom_types(repo_root)
    enames = [paolo_at[t].element_name for t in types2]
    mol = AtomicSystem(apos=posb.copy(), atypes=np.zeros(6, dtype=np.int32), enames=enames, qs=qsb.copy())
    mol.atom_types_mmff = types2
    mol.bonds = np.array([[0, 1], [0, 2], [3, 4], [3, 5]], dtype=np.int32)   # FIXED intramolecular bonds — at close contact bond perception would wrongly join the two molecules
    mm = MMFF_pyocl(bTorsion=False, verbosity=0)
    mm.nPBC = (0, 0, 0)
    mm.capping_atoms = set()
    mm.toMMFFsp3_loc_PN(mol=mol, atom_types=paolo_at)
    mm.make_back_neighs(b_cap_neighs=False)
    natoms = int(mm.natoms); nvecs = int(mm.nvecs); idum0 = int(mm.idum0); ndum = int(mm.ndum)
    print(f"topology: natoms={natoms} nnode={mm.nnode} ndum={ndum}", flush=True)

    bconfig, eptypes = load_epair_bundle()
    apply_epair_bundle(mm, lambda ia: types2[int(mm.atom2orig[ia])], lambda h: types2[int(mm.atom2orig[h])], eptypes, paolo_at)

    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    sEpairs = float(sys.argv[1]) if len(sys.argv) > 1 else 1.0   # channel-isolation experiments: 0.0 disables SR epairs
    md.init_PN(sr_model=int(bconfig['sr_model']), SRcut=bconfig['SRcut'], sEpairs=sEpairs, mode='split', idum0=idum0, ndum=ndum, alphaMorse=bconfig['kMorse'], Rdamp=bconfig['Rdamp'])   # global fit config from the bundle (G1) — no hardcoded model constants

    # donor atoms (input 3,4,5) in builder order + donor-hosted dummies: the rigidly translated set
    donor_builder = set(int(mm.orig2atom[o]) for o in (3, 4, 5))
    donor_dums = [idum for idum in range(ndum) if int(mm.epairHost[idum]) in donor_builder]
    print(f"donor builder atoms {sorted(donor_builder)}, donor dummies {donor_dums}", flush=True)

    baseapos = mm.apos.copy()

    buf = np.empty((nvecs, 4), dtype=np.float32)
    rows = []
    print(f"{'x0':>6} {'E_model[eV]':>12} {'E_ref[eV]':>12}", flush=True)
    for x0, etot, pos, types, qs in frames:
        # rigid donor translation vs the build frame, measured on the donor oxygen (input atom 3)
        delta = pos[3] - posb[3]
        apos = baseapos.copy()
        for ib in donor_builder:      apos[ib, :3] += delta.astype(np.float32)
        for idum in donor_dums:       apos[idum0 + idum, :3] += delta.astype(np.float32)
        mm.apos[:] = apos
        md.pack_system(0, mm)
        md.run_cleanForceMMFFf4()
        md.run_nonbondPN()
        cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
        E = float(buf[:natoms, 3].sum())
        rows.append((x0, E, etot))
        print(f"{x0:6.2f} {E:12.6f} {etot:12.6f}", flush=True)

    rows = np.array(rows)
    # shift both curves to zero at the largest separation (dissociation reference)
    imax = np.argmax(rows[:, 0])
    Em = rows[:, 1] - rows[imax, 1]
    Er = rows[:, 2] - rows[imax, 2]
    x = rows[:, 0]
    np.savetxt(os.path.join(out_dir, "scan_z00_comparison.dat"), np.column_stack([x, Em, Er]), header="x0  E_model_eV  E_ref_eV  (both shifted to zero at dissociation)")
    print(f"curve written: {os.path.join(out_dir, 'scan_z00_comparison.dat')}", flush=True)

    # ---- R0.2 predeclared acceptance gates ----
    # two residual classes, never conflated:
    #   PORT residual  = production GPU vs Paolo's fitref evaluator (implementation correctness) — hard gate
    #   MODEL residual = either evaluator vs wb97m DFT (fit quality)                        — informational only
    PORT_RMS_TOL_meV = 0.02   # water z00, x0<5A, curves aligned at x0=20A — validated value 0.0077 meV
    PORT_MAX_TOL_meV = 0.05   # per-frame absolute bound — validated max 0.0147 meV
    XWINDOW = 5.0

    fails = []
    if not np.all(np.isfinite(Em)): fails.append("production curve contains NaN/inf")
    if not np.all(np.isfinite(Er)): fails.append("wb97m reference curve contains NaN/inf")

    # load the fitref oracle curve (regenerate via eval_scan_fitref.py if missing)
    fitref_dat = os.path.join(out_dir, "scan_z00_fitref.dat")
    if not os.path.exists(fitref_dat):
        print(f"fitref curve missing — running eval_scan_fitref.py to generate it ...", flush=True)
        import subprocess
        r = subprocess.run([sys.executable, os.path.join(this_dir, "eval_scan_fitref.py")], cwd=this_dir)
        if r.returncode != 0 or not os.path.exists(fitref_dat):
            print("SCAN_H2O FAIL: cannot produce fitref oracle curve (eval_scan_fitref.py failed)", flush=True)
            return 1
    fitr = np.loadtxt(fitref_dat)   # x0, E_fitref(raw), E_wb97m(raw)
    if fitr.shape[0] != x.shape[0] or not np.allclose(fitr[:, 0], x, atol=1e-6):
        print(f"SCAN_H2O FAIL: frame mismatch production {x.shape[0]} vs fitref {fitr.shape[0]} frames (or x0 coordinates differ)", flush=True)
        return 1
    Ef = fitr[:, 1] - fitr[imax, 1]   # shift at the SAME x0=20 reference point (imax is argmax x0 — identical frames verified above)
    if not np.all(np.isfinite(Ef)): fails.append("fitref curve contains NaN/inf")

    w = x < XWINDOW
    if w.sum() < 5: fails.append(f"comparison window x0<{XWINDOW}A nearly empty ({w.sum()} frames)")
    else:
        dport = (Em - Ef)[w] * 1000.0    # meV
        port_rms = float(np.sqrt((dport**2).mean())); port_max = float(np.abs(dport).max())
        dmod   = (Ef - Er)[w] * 1000.0   # model error of the fit itself (fitref vs DFT), meV
        mod_rms = float(np.sqrt((dmod**2).mean()));  mod_max = float(np.abs(dmod).max())
        im_m, im_r = int(np.argmin(Em)), int(np.argmin(Er))
        print(f"\n=== SCAN VERDICT (z00 slice, all curves shifted to 0 at x0={x[imax]:.1f} A)", flush=True)
        print(f"production minimum: E={Em[im_m]:+.4f} eV at x0={x[im_m]:.2f} A   (wb97m: {Er[im_r]:+.4f} eV at x0={x[im_r]:.2f} A)", flush=True)
        print(f"PORT  residual (GPU vs fitref, implementation): RMS {port_rms:.5f} meV  max {port_max:.5f} meV   [gate: RMS<={PORT_RMS_TOL_meV}, max<={PORT_MAX_TOL_meV}]", flush=True)
        print(f"MODEL residual (fitref vs wb97m, fit quality):  RMS {mod_rms:.2f} meV  max {mod_max:.2f} meV   [informational — not gated]", flush=True)
        if port_rms > PORT_RMS_TOL_meV: fails.append(f"port RMS {port_rms:.5f} meV exceeds tolerance {PORT_RMS_TOL_meV}")
        if port_max > PORT_MAX_TOL_meV: fails.append(f"port max frame error {port_max:.5f} meV exceeds tolerance {PORT_MAX_TOL_meV}")

    if fails:
        print(f"\nSCAN_H2O FAIL ({len(fails)}):", flush=True)
        for f_ in fails: print(f"  - {f_}", flush=True)
        return 1
    print("\nSCAN_H2O PASS", flush=True)
    return 0


if __name__ == "__main__":
    sys.exit(main())
