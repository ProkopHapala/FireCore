#!/usr/bin/env python3
"""Corrected PN/epair relaxation movies — production physics end-to-end.

Difference vs viz_relax_trajectories.py (the OLD broken pipeline):
  - typed Paolo inputs (O1/H7 water, O2/H8 xylitol) with RESP charges — not generic mol2 typing
  - apply_epair_bundle() injects the FITTED SR parameters (Paolos_Data/EpairTypes.dat) —
    the old pipeline ran the hardcoded synthetic placeholder table (uniform 0.80/0.15), which is
    qualitatively wrong physics (no donor/acceptor sign structure, no mixing weights)
  - Morse base (kMorse=1.6), exact Coulomb (Rdamp=0), Lepairs=1.2 — Paolo's production fit configuration
  - ice-Ic crystal builder: diamond O lattice + Bernal-Fowler ice rules (2 covalent H per O,
    exactly 1 H per O-O bond) via violation-minimizing Monte Carlo
  - convergence measured every step chunk-wise down to the fp32 floor (no premature stop at 0.05)

Outputs: xyz movies (dummies as X, Lattice in extended-xyz headers), convergence CSVs, analysis printout.
"""
import os, sys
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
sys.path.insert(0, this_dir)
out_dir = os.path.join(this_dir, "out_viz")
os.makedirs(out_dir, exist_ok=True)

XYLITOL_PAOLO = os.path.join(this_dir, "Paolos_Data", "mol_xyzs_scale", "xylitol_paolo.xyz")
H2O_PAOLO     = os.path.join(this_dir, "Paolos_Data", "mol_xyzs", "H2O.xyz")


# ---------------------------------------------------------------------------
# Ice Ic builder: diamond oxygen lattice + ice-rule protons
# ---------------------------------------------------------------------------
def diamond_oxygens(ncell, a):
    """Oxygen positions of ice Ic (cubic diamond lattice), conventional cell param a, ncell^3 replication.
    Returns (posO [N,3], L) with L = ncell*a cubic box."""
    fcc = np.array([[0, 0, 0], [0, .5, .5], [.5, 0, .5], [.5, .5, 0]], dtype=np.float64)
    basis = []
    for t in fcc:
        for b in ([0, 0, 0], [.25, .25, .25]):
            basis.append((t + np.array(b)))
    basis = np.array(basis)  # 8 positions, fractional
    pos = []
    for iz in range(ncell):
        for iy in range(ncell):
            for ix in range(ncell):
                for b in basis:
                    pos.append((b + np.array([ix, iy, iz], dtype=np.float64)) * a)
    return np.array(pos, dtype=np.float64), float(ncell * a)


def find_nn_bonds(posO, L, dnn):
    """O-O nearest-neighbor bonds under minimum image in cubic box L. Returns (bonds, dirs) — dirs[i] = unit vector i->j."""
    n = len(posO)
    bonds, dirs = [], []
    for i in range(n):
        for j in range(i + 1, n):
            d = posO[j] - posO[i]
            d -= L * np.round(d / L)
            r = np.linalg.norm(d)
            if abs(r - dnn) < 0.01:
                bonds.append((i, j)); dirs.append(d / r)
    return bonds, dirs


def ice_rules_mc(nO, bonds, seed=0, max_restart=200):
    """Bernal-Fowler ice rules: assign each bond's proton to one endpoint so every O owns exactly 2.
    Returns owner array [nbond] (0=first endpoint, 1=second). Greedy violation minimization with restarts."""
    rng = np.random.default_rng(seed)
    nb = len(bonds)
    barr = np.array(bonds)
    for attempt in range(max_restart):
        owner = rng.integers(0, 2, nb)
        def counts(own):
            c = np.zeros(nO, dtype=np.int32)
            for k, (i, j) in enumerate(bonds):
                c[i if own[k] == 0 else j] += 1
            return c
        c = counts(owner)
        V = int(np.abs(c - 2).sum())
        stall = 0
        for it in range(20000):
            if V == 0: return owner
            k = int(rng.integers(0, nb))
            i, j = barr[k]
            old = i if owner[k] == 0 else j
            new = j if owner[k] == 0 else i
            dV = abs(c[old] - 1 - 2) - abs(c[old] - 2) + abs(c[new] + 1 - 2) - abs(c[new] - 2)
            if dV <= 0:
                owner[k] = 1 - owner[k]
                c[old] -= 1; c[new] += 1; V += dV
                stall = 0 if dV < 0 else stall + 1
            else:
                stall += 1
            if stall > 4000: break
        if V == 0: return owner
    raise RuntimeError("ice_rules_mc: no valid configuration found — increase max_restart")


def gen_ice_ic(ncell=2, a=6.35, rOH=0.9572, seed=0, noise=0.0):
    """Ideal ice-Ic crystal as Paolo-typed water fragments.
    Returns dict(types, pos, qs, bonds, L, nwater). a=6.351 for nn=2.75 (ice Ih experimental)."""
    posO, L = diamond_oxygens(ncell, a)
    dnn = a * np.sqrt(3.0) / 4.0
    bondsOO, dirsOO = find_nn_bonds(posO, L, dnn)
    nO = len(posO)
    cn = np.zeros(nO, dtype=np.int32)
    for i, j in bondsOO: cn[i] += 1; cn[j] += 1
    assert np.all(cn == 4), f"ice lattice broken: coordination {cn.min()}..{cn.max()} (expect 4) — check a/ncell"
    owner = ice_rules_mc(nO, bondsOO, seed=seed)
    # per-water: O then its 2 owned H, positions grouped by water
    types, pos, qs, bonds = [], [], [], []
    H2O_q = {'O1': -0.679310, 'H7': 0.339655}   # Paolos_Data/mol_xyzs/H2O.xyz RESP charges
    iw = 0
    idxH = {}
    for k, (i, j) in enumerate(bondsOO):
        hi = i if owner[k] == 0 else j
        u = dirsOO[k] if owner[k] == 0 else -dirsOO[k]
        idxH.setdefault(hi, []).append(posO[hi] + u * rOH)
    assert all(len(v) == 2 for v in idxH.values()) and len(idxH) == nO
    for i in range(nO):
        i0 = len(types)
        types += ['O1', 'H7', 'H7']
        pos.append(posO[i]); pos.extend(idxH[i])
        qs += [H2O_q['O1'], H2O_q['H7'], H2O_q['H7']]
        bonds += [(i0, i0 + 1), (i0, i0 + 2)]
        iw += 1
    pos = np.array(pos, dtype=np.float64)
    if noise > 0.0:
        # Rigid per-molecule perturbation: random translation (sigma=noise A) + rotation (sigma~noise rad).
        # Two failure modes are deliberately avoided here:
        #  - per-atom noise stretches covalent O-H bonds to ~2 A, so "reformation" partly measures
        #    covalent repair rather than network reconstruction;
        #  - wrapping positions modulo L tears bonds across the boundary (the Python builder has no
        #    image-aware bonded construction). Unwrapped positions are fine — kernels use minimum image.
        rng = np.random.default_rng(seed + 1)
        for iw in range(nO):
            i0 = iw * 3
            t = rng.standard_normal(3) * noise
            axis = rng.standard_normal(3); axis /= np.linalg.norm(axis)
            ang = abs(rng.standard_normal()) * noise
            K = np.array([[0, -axis[2], axis[1]], [axis[2], 0, -axis[0]], [-axis[1], axis[0], 0]])
            R = np.eye(3) + np.sin(ang) * K + (1 - np.cos(ang)) * (K @ K)
            o = pos[i0].copy()
            for k in range(3):
                pos[i0 + k] = o + R @ (pos[i0 + k] - o) + t
    frag_of = [i // 3 for i in range(len(types))]   # each water molecule is its own fragment
    return {'types': types, 'pos': pos, 'qs': qs, 'bonds': bonds, 'L': L, 'nwater': nO, 'dnn': dnn, 'frag_of': frag_of}


# ---------------------------------------------------------------------------
# relaxation driver (production physics)
# ---------------------------------------------------------------------------
def build_relax(tag, types, pos, qs, bonds, L, nPBC=(1, 1, 1), dt=0.15, damp=0.98, max_steps=8000, fconv=1e-4, frame_every=100, seed_shift=None, frag_of=None, brake_warmup=200, wbrake_init=0.0, wbrake_after=1.0):
    """Build production PN system, relax, record convergence. Returns dict with frames/hist/info.
    Frames saved every frame_every steps plus first/last.

    Integrator (2026-12-21 brake/hessian analysis, see out_viz/brake_experiment.png + damping_experiment.png):
    per-particle full quench (md.w=0) destroys collective momentum in coupled systems — hard force floor
    ~2e-2 and trapping in worse minima. Correct protocol: full brake ONLY during the first ~brake_warmup
    steps while initial strain is large, then brake off (md.w=1) + damped MD tuned near-critical for the
    soft modes (damp ~ 1-2*omega_min*dt ~ 0.97-0.98 for H-bonded systems at dt=0.15). Reaches maxF<1e-3
    in ~1650 steps on ice64 noise0.25 vs never in 20k with the old protocol."""
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    from paolo_sr import load_paolo_atom_types
    from epair_system import build_system

    atom_types = load_paolo_atom_types(os.path.abspath(os.path.join(this_dir, "../../..")))
    lvec = np.diag([L, L, L])
    mm, info = build_system(types, pos, qs, bonds, atom_types, nPBC=nPBC, lvec=lvec, frag_of=frag_of)
    natoms, idum0, nvec = int(mm.natoms), int(mm.idum0), int(mm.nvecs)
    print(f"  [{tag}] natoms={natoms} real={idum0} ndum={mm.ndum} nvec={nvec} nPBC={mm.nPBC} L={L}", flush=True)

    bc = info['bconfig']
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.queue = cl.CommandQueue(md.ctx)
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split',
               idum0=idum0, ndum=int(mm.ndum), alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
    md.pack_system(0, mm)
    md.toGPU('MDparams', np.array([dt, damp, 1000.0, wbrake_init], dtype=np.float32), byte_offset=0)   # warm-up: full per-particle brake while initial strain is large

    def capture():
        # P1.9 consistency fix: forces in the buffer after run_MD_PN were evaluated at the PRE-move
        # positions of the last step, while apos is post-move. Re-evaluate in-place (move=False) so the
        # saved (positions, forces, energy) triple is consistent at one geometry. Finiteness checked on
        # coordinates AND forces incl. pi rows (nvec covers the vector tail).
        md._run_PN(move=False)
        apos = md.download_buf('apos').astype(np.float32).reshape(-1, 4)
        af = md.download_buf('aforce').astype(np.float32).reshape(-1, 4)
        if not np.isfinite(apos[:nvec, :3]).all(): raise FloatingPointError(f"non-finite coordinates in capture (incl. pi rows)")
        if not np.isfinite(af[:nvec]).all(): raise FloatingPointError(f"non-finite forces/energies in capture (incl. pi rows)")
        E = float(af[:natoms, 3].sum())
        maxf = float(np.linalg.norm(af[:natoms, :3], axis=1).max())
        return apos[:nvec].copy(), E, maxf

    md._run_PN(move=False)
    posf, E, maxf = capture()
    frames = [(0, posf, E, maxf)]; hist = [(0, E, maxf)]
    conv_step = -1; floor_f = maxf
    chunk = 20
    istep = 0
    while istep < max_steps:
        md.run_MD_PN(chunk)
        istep += chunk
        if istep >= brake_warmup and wbrake_after != wbrake_init:
            wbrake_init = wbrake_after   # switch once
            md.toGPU('MDparams', np.array([dt, damp, 1000.0, wbrake_after], dtype=np.float32), byte_offset=0)   # brake off: damped MD preserves collective momentum for the final descent
            print(f"  [{tag}] warm-up done at step {istep} — brake off (md.w={wbrake_after})", flush=True)
        posf, E, maxf = capture()
        hist.append((istep, E, maxf))
        floor_f = min(floor_f, maxf) if maxf == maxf else floor_f
        if istep % frame_every == 0 or maxf < fconv:
            frames.append((istep, posf, E, maxf))
        if maxf < fconv:
            conv_step = istep
            print(f"  [{tag}] CONVERGED step {istep}: maxF={maxf:.3e} < {fconv:.0e}", flush=True)
            break
        if not np.isfinite(E):
            print(f"  [{tag}] NON-FINITE energy at step {istep} — aborting", flush=True)
            break
    if conv_step < 0:
        print(f"  [{tag}] not converged in {max_steps}: final maxF={hist[-1][2]:.4e}, floor seen={floor_f:.4e}", flush=True)
    print(f"  [{tag}] E {hist[0][1]:.4f} -> {hist[-1][1]:.4f} | maxF {hist[0][2]:.4f} -> {hist[-1][2]:.4e}", flush=True)
    return {'tag': tag, 'frames': frames, 'hist': hist, 'mm': mm, 'info': info, 'md': md, 'L': L, 'conv_step': conv_step, 'types': types}


def write_movie(res, ename_of):
    """xyz movie: real atoms by element, dummies as X, extended-xyz Lattice header."""
    mm, info, L = res['mm'], res['info'], res['L']
    natoms, idum0 = int(mm.natoms), int(mm.idum0)
    path = os.path.join(out_dir, f"{res['tag']}.xyz")
    lat = f'Lattice="{L} 0 0 0 {L} 0 0 0 {L}"'
    with open(path, 'w') as fo:
        for istep, pos, E, maxf in res['frames']:
            fo.write(f"{natoms}\nstep={istep} E={E:.6f} maxF={maxf:.4e} {lat}\n")
            for ia in range(natoms):
                nm = ename_of(ia) if ia < idum0 else 'X'
                fo.write(f"{nm:2s} {pos[ia,0]:12.6f} {pos[ia,1]:12.6f} {pos[ia,2]:12.6f}\n")
    csvp = path.replace('.xyz', '_convergence.csv')
    with open(csvp, 'w') as fo:
        fo.write("step,E,maxF\n")
        for s, e, mf in res['hist']:
            fo.write(f"{s},{e:.8f},{mf:.8e}\n")
    print(f"  wrote {path} ({len(res['frames'])} frames) + csv", flush=True)
    return path


def analyze_hbonds(res, label):
    """H-bond geometry validation with full periodic-image and fragment identity tracking.
    For each O···O contact: reports the image shift of the pair and whether the two oxygens belong
    to the same fragment (intramolecular) or different ones. H-bond criterion: a covalent H of one
    oxygen within H···O < 2.4 A of the other, with O-H···O angle reported (180 = linear)."""
    mm, L = res['mm'], res['L']
    idum0 = int(mm.idum0)
    types = res['types']
    pos = res['frames'][-1][1]
    a2o = np.asarray(mm.atom2orig)
    frag = res['info'].get('frag_of') if isinstance(res.get('info'), dict) else None
    if frag is None:
        # single fragment systems (xylitol): every real atom same molecule, but images still distinct
        frag = [0] * len(types)
    iO = [ia for ia in range(idum0) if types[int(a2o[ia])].startswith('O')]
    iH = [ia for ia in range(idum0) if types[int(a2o[ia])].startswith('H')]
    iHset = set(iH)
    O = pos[iO, :3].astype(np.float64)
    neighs = np.asarray(mm.neighs)
    contacts = []
    for a in range(len(O)):
        for b in range(a + 1, len(O)):
            dr = O[b] - O[a]
            sh = np.round(dr / L).astype(int)          # image shift of b relative to a
            d = dr - L * sh                            # minimum-image vector
            r = np.linalg.norm(d)
            if r > 3.4: continue
            fa = frag[int(a2o[iO[a]])]; fb = frag[int(a2o[iO[b]])]
            same_mol = (fa == fb) and not np.any(sh)
            best = None
            for io, oi, sgn in ((a, iO[a], 1.0), (b, iO[b], -1.0)):
                for hh in [int(x) for x in neighs[oi] if 0 <= int(x) < idum0]:
                    if hh not in iHset: continue
                    hp = pos[hh, :3].astype(np.float64)
                    dhv = hp - O[io]; shh = np.round(dhv / L); dhv = dhv - L * shh
                    rh = np.linalg.norm(dhv)
                    if not (0.8 < rh < 1.2): continue
                    other = O[b] if io == a else O[a]
                    rho_v = other - hp; rho_v = rho_v - L * np.round(rho_v / L)
                    rho = np.linalg.norm(rho_v)
                    # O-H···O angle at H: 180 = perfectly linear
                    cosang = np.dot(-dhv / rh, rho_v / rho)
                    ang = np.degrees(np.arccos(np.clip(cosang, -1, 1)))
                    if best is None or rho < best[0]: best = (rho, ang)
            contacts.append({'r': r, 'shift': tuple(int(v) for v in sh), 'same_mol': bool(same_mol), 'hb': best})
    hb = [c for c in contacts if c['hb'] is not None and c['hb'][0] < 2.4]
    n_inter = sum(1 for c in hb if not c['same_mol'])
    n_intra = sum(1 for c in hb if c['same_mol'])
    n_img   = sum(1 for c in hb if any(c['shift']))
    print(f"  [{label}] O···O<3.4A: {len(contacts)} | H-bonds(H···O<2.4): {len(hb)}  inter-mol {n_inter} intra-mol {n_intra} across-images {n_img}", flush=True)
    if hb:
        roo = np.array([c['r'] for c in hb]); rho = np.array([c['hb'][0] for c in hb]); ang = np.array([c['hb'][1] for c in hb])
        print(f"  [{label}] O···O {roo.mean():.2f}±{roo.std():.2f} A | H···O {rho.mean():.2f}±{rho.std():.2f} A | O-H···O angle {ang.mean():.1f}±{ang.std():.1f} deg (180=linear)", flush=True)
        print(f"  [{label}] H···O range {rho.min():.2f}..{rho.max():.2f} A | angle>150deg: {int((ang>150).sum())}/{len(hb)}", flush=True)
    for c in hb[:6]:
        print(f"    detail: r={c['r']:.2f} shift={c['shift']} same_mol={c['same_mol']} H···O={c['hb'][0]:.2f} ang={c['hb'][1]:.1f}", flush=True)
    return contacts


def main():
    print("=== corrected PN relaxation movies (production bundle physics) ===", flush=True)

    # ---- 1. ideal ice Ic, ncell=2 (64 waters, L=12.7) ----
    ice = gen_ice_ic(ncell=2, a=6.35, noise=0.0)
    print(f"ice: {ice['nwater']} waters, L={ice['L']:.2f}, dnn={ice['dnn']:.3f}", flush=True)
    res_i0 = build_relax("ice64_ideal_relax", ice['types'], ice['pos'], ice['qs'], ice['bonds'], ice['L'], frag_of=ice['frag_of'])
    write_movie(res_i0, lambda ia: res_i0['types'][int(res_i0['mm'].atom2orig[ia])][0])
    analyze_hbonds(res_i0, "ice ideal")

    # ---- 2. perturbed ice (0.25 A noise) — does the network re-form? ----
    ice_n = gen_ice_ic(ncell=2, a=6.35, noise=0.25)
    res_in = build_relax("ice64_noise025_relax", ice_n['types'], ice_n['pos'], ice_n['qs'], ice_n['bonds'], ice_n['L'], frag_of=ice_n['frag_of'])
    write_movie(res_in, lambda ia: res_in['types'][int(res_in['mm'].atom2orig[ia])][0])
    analyze_hbonds(res_in, "ice noise0.25")

    # ---- 3. xylitol Paolo-typed in 12 A PBC box ----
    from epair_system import load_fragment
    from paolo_sr import load_paolo_atom_types
    atom_types = load_paolo_atom_types(os.path.abspath(os.path.join(this_dir, "../../..")))
    fr = load_fragment(XYLITOL_PAOLO, atom_types)
    p = fr['pos'].astype(np.float64)
    Lx = 12.0
    shift = np.array([Lx / 2] * 3) - (p.max(axis=0) + p.min(axis=0)) / 2.0
    p = p + shift
    res_x = build_relax("xylitol_paolo_pbc12_relax", fr['types'], p, fr['qs'], fr['bonds'], Lx, frag_of=[0]*len(fr['types']))
    write_movie(res_x, lambda ia: res_x['types'][int(res_x['mm'].atom2orig[ia])][0])
    analyze_hbonds(res_x, "xylitol pbc12")

    # ---- convergence plot ----
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5))
    for res, c in ((res_i0, 'tab:blue'), (res_in, 'tab:green'), (res_x, 'tab:orange')):
        h = np.array([(s, e, mf) for s, e, mf in res['hist']])
        axs[0].plot(h[:, 0], h[:, 1], '.-', ms=2, label=res['tag'], color=c)
        axs[1].semilogy(h[:, 0], h[:, 2], '.-', ms=2, label=res['tag'], color=c)
    axs[0].set_xlabel("MD step"); axs[0].set_ylabel("E"); axs[0].set_title("energy"); axs[0].legend(fontsize=7); axs[0].grid(alpha=0.3)
    axs[1].set_xlabel("MD step"); axs[1].set_ylabel("max|F| (eV/A)"); axs[1].set_title("force convergence to fp32 floor")
    axs[1].axhline(1e-4, color='k', ls=':', lw=0.8); axs[1].legend(fontsize=7); axs[1].grid(alpha=0.3)
    fig.suptitle("PN relaxation — production bundle physics (typed inputs, fitted SR, Morse 1.6, exact Coulomb)")
    fig.tight_layout()
    png = os.path.join(out_dir, "relax_convergence_correct.png")
    fig.savefig(png, dpi=130)
    print(f"wrote {png}", flush=True)
    print("VIZ_CORRECT DONE", flush=True)


if __name__ == "__main__":
    main()
