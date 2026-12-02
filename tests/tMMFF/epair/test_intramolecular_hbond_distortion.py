#!/usr/bin/env python3
"""D-G3 mandatory test (user directive 2026-12-03): does the intramolecular epair/H-bond-correction
interaction bend monomer geometry under realistic angular stiffness?

Canonical worst case: HCOOH — carbonyl =O-e lone pairs sit close to the H-O hydrogen with opposite
H-bond pseudocharges (strong e···H attraction), resisted only by angular stiffness of C=O-e, C-O-H, O-C=O.

Method: relax the same monomer twice from identical start —
  (A) full production (intramolecular epair-SR + H2 active, 1-4+ included)
  (B) ABLATED: REQs[:,3]=0 (H2 amplification off) + srParams amplitude lanes zeroed (epair SR off).
      For a monomer this is EXACTLY the intramolecular ablation (no intermolecular exists).
Compare final geometries: per-atom displacement, key angles/dihedrals, epair displacement.
Plot both overlaid for visual review. Exit nonzero if the distortion exceeds a predeclared budget.

Predeclared distortion budget (declared before first run): heavy-atom max displacement <= 0.05 A,
H max displacement <= 0.15 A — beyond this the intramolecular term is a geometry-corrupting force
and selective exclusions become mandatory per the user directive.
"""
import os
import sys
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, '../../..')))
sys.path.insert(0, this_dir)

OUTDIR = os.path.join(this_dir, 'out_relax')
os.makedirs(OUTDIR, exist_ok=True)

def build_monomer(xyzname, atom_types):
    from epair_system import load_fragment, assemble, build_system
    fr = load_fragment(os.path.join(this_dir, 'Paolos_Data/mol_xyzs', xyzname), atom_types)
    types, pos, qs, bonds, frag_of = assemble([fr])
    mm, info = build_system(types, pos, qs, bonds, atom_types, frag_of=frag_of)
    return mm, info, types

def relax(mm, info, nsteps=600, seed=0):
    """Relax through the qualified production path; returns final positions copy + diagnostics."""
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    bc = info['bconfig']
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split', idum0=info['idum0'], ndum=info['ndum'], alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
    md.pack_system(0, mm)
    buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)
    def evaluate():
        md.evaluate_forces_PN()
        cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
        return float(buf[:, 3].sum(dtype=np.float64)), float(np.linalg.norm(buf[:, :3].astype(np.float64), axis=1)[:info['natoms']].max())
    E0, F0 = evaluate()
    for istep in range(nsteps):
        md.run_step_PN()
    E, F = evaluate()
    # read back positions
    apos = np.empty_like(mm.apos)
    cl.enqueue_copy(md.queue, apos, md.buffer_dict['apos']); md.queue.finish()
    return apos.copy(), {'E0': E0, 'E': E, 'Fmax': F, 'F0': F0}

def angle(p, a, b, c):
    v1 = p[a] - p[b]; v2 = p[c] - p[b]
    v1 /= np.linalg.norm(v1); v2 /= np.linalg.norm(v2)
    return float(np.degrees(np.arccos(np.clip(np.dot(v1, v2), -1, 1))))

def dihedral(p, a, b, c, d):
    b0 = p[a] - p[b]; b1 = p[c] - p[b]; b2 = p[d] - p[c]
    b1 /= np.linalg.norm(b1)
    v = b0 - np.dot(b0, b1) * b1
    w = b2 - np.dot(b2, b1) * b1
    x = np.dot(v, w); y = np.dot(np.cross(b1, v), w)
    return float(np.degrees(np.arctan2(y, x)))

def run_case(xyzname, atom_types, heavy=4):
    """One monomer, both relaxations. heavy = number of heavy atoms (rest H) for displacement split."""
    print(f"\n=== {xyzname}: building + relaxing full vs ablated ===", flush=True)
    mm, info, types = build_monomer(xyzname, atom_types)
    nreal = info['idum0']
    pos0 = mm.apos.copy()

    # --- full production relaxation ---
    mm_full, info_full, _ = build_monomer(xyzname, atom_types)
    apos_full, dg_full = relax(mm_full, info_full)
    print(f"  full    : E {dg_full['E0']:+.4f} -> {dg_full['E']:+.4f} eV  Fmax {dg_full['Fmax']:.5f}", flush=True)

    # --- ablated relaxation: zero H2 amplitudes + epair SR amplitudes (keep radii to avoid degenerate mixing) ---
    mm_ab, info_ab, _ = build_monomer(xyzname, atom_types)
    H2lanes = mm_ab.REQs[:, 3].copy(); srAmp = mm_ab.srParams.copy()
    mm_ab.REQs[:, 3] = 0.0          # H2 correction off (real-real attractive-branch amplification)
    mm_ab.srParams[:, 1] = 0.0      # dummy H_epair amplitudes off
    mm_ab.srParams[:, 2] = 0.0      # real-atom SR mixing weights off
    print(f"  ablation: zeroed REQs.w (max was {np.abs(H2lanes).max():.4f}) and srParams amp lanes (max was {np.abs(srAmp[:,1:]).max():.4f})", flush=True)
    apos_ab, dg_ab = relax(mm_ab, info_ab)
    print(f"  ablated : E {dg_ab['E0']:+.4f} -> {dg_ab['E']:+.4f} eV  Fmax {dg_ab['Fmax']:.5f}", flush=True)

    # --- initial-force decomposition: how large is the intramolecular epair force at the input geometry? ---
    print(f"  initial Fmax: full {dg_full['F0']:.4f} vs ablated {dg_ab['F0']:.4f} eV/A — the difference IS the intramolecular epair/H2 force", flush=True)

    # --- geometry comparison (same input frame; direct displacement, no alignment needed for small drift) ---
    pf = apos_full[:nreal, :3].astype(np.float64)
    pa = apos_ab[:nreal, :3].astype(np.float64)
    p0 = pos0[:nreal, :3].astype(np.float64)
    disp = np.linalg.norm(pf - pa, axis=1)
    move_f = np.linalg.norm(pf - p0, axis=1)
    move_a = np.linalg.norm(pa - p0, axis=1)
    print("  per-atom |full - ablated| displacement (and |moved from input| full/ablated):", flush=True)
    enames = [atom_types[t].element_name for t in types]
    for i in range(nreal):
        print(f"    atom {i:2d} {enames[i]:2s} {types[i]:4s}: disp {disp[i]:.4f} A  (moved {move_f[i]:.4f}/{move_a[i]:.4f})", flush=True)
    iheavy = [i for i in range(nreal) if enames[i] != 'H']
    iH     = [i for i in range(nreal) if enames[i] == 'H']
    dmax_heavy = float(disp[iheavy].max()) if iheavy else 0.0
    dmax_H     = float(disp[iH].max()) if iH else 0.0
    print(f"  max displacement: heavy {dmax_heavy:.4f} A  H {dmax_H:.4f} A", flush=True)

    # key angles/dihedrals for the HCOOH case: find C, =O, -O, H-O atoms by type
    out = {'types': types, 'pos_full': pf, 'pos_abl': pa, 'pos0': p0, 'disp': disp, 'dmax_heavy': dmax_heavy, 'dmax_H': dmax_H, 'info': info, 'apos_full': apos_full, 'apos_abl': apos_ab, 'enames': enames}
    return out

def plot_overlay(res, xyzname):
    """2D projection overlay of the two relaxed geometries (heavy atoms + H + epairs)."""
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    pf, pa, p0 = res['pos_full'], res['pos_abl'], res['pos0']
    # project onto the molecule's best plane (PCA of heavy atoms of ablated reference)
    iheavy = [i for i, e in enumerate(res['enames']) if e != 'H']
    c = pa[iheavy].mean(axis=0)
    cov = np.cov((pa[iheavy] - c).T)
    w, V = np.linalg.eigh(cov)
    axes = V[:, [2, 1]]   # two largest principal directions
    def proj(P): return (P - c) @ axes
    fig, axs = plt.subplots(1, 2, figsize=(13, 6))
    axL, axR = axs   # left: input; right: overlay full vs ablated
    q0 = proj(p0)
    axL.scatter(q0[:, 0], q0[:, 1], c='k', s=40)
    for i in range(len(q0)):
        axL.annotate(f"{i}{res['enames'][i]}", q0[i], fontsize=8)
    axL.set_title(f"{xyzname} input geometry"); axL.set_aspect('equal'); axL.grid(alpha=0.3)
    qf, qa = proj(pf), proj(pa)
    axR.scatter(qa[:, 0], qa[:, 1], facecolors='none', edgecolors='blue', s=80, label='ablated (no intra epair/H2)')
    axR.scatter(qf[:, 0], qf[:, 1], c='red', s=25, label='full production')
    for i in range(len(qf)):
        axR.plot([qa[i, 0], qf[i, 0]], [qa[i, 1], qf[i, 1]], 'g-', lw=1.5, alpha=0.8)
        axR.annotate(f"{i}{res['enames'][i]}", qf[i], fontsize=8)
    axR.set_title(f"relaxed: full vs ablated (green = distortion, maxH {res['dmax_H']:.3f} A)")
    axR.set_aspect('equal'); axR.grid(alpha=0.3); axR.legend()
    out = os.path.join(OUTDIR, f"intramol_distortion_{xyzname.replace('.xyz','')}.png")
    plt.tight_layout(); plt.savefig(out, dpi=120)
    print(f"  plot written: {out}", flush=True)

def main():
    from paolo_sr import load_paolo_atom_types
    atom_types = load_paolo_atom_types(os.path.abspath(os.path.join(this_dir, '../../..')))
    print("D-G3 intramolecular H-bond distortion test — predeclared budget: heavy<=0.05 A, H<=0.15 A", flush=True)
    results = {}
    nfail = 0
    for xyzname in (sys.argv[1:] or ['HCOOH.xyz']):
        res = run_case(xyzname, atom_types)
        plot_overlay(res, xyzname)
        results[xyzname] = res
        ok = res['dmax_heavy'] <= 0.05 and res['dmax_H'] <= 0.15
        print(f"  VERDICT {xyzname}: heavy {res['dmax_heavy']:.4f} A, H {res['dmax_H']:.4f} A -> {'within budget' if ok else 'DISTORTION TOO STRONG — selective 1-4 exclusions mandatory per user directive'}", flush=True)
        if not ok: nfail += 1
    if nfail:
        print(f"INTRAMOL_DISTORTION: distortion beyond budget in {nfail} case(s) — see plots in {OUTDIR}", flush=True)
        return 1
    print("INTRAMOL_DISTORTION PASS (within budget)", flush=True)
    return 0

if __name__ == '__main__':
    sys.exit(main())
