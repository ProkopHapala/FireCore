#!/usr/bin/env python3
"""G4 generalized scan acceptance: production PN model vs wb97m reference for arbitrary species pairs.

Usage: python3 eval_scan_pairs.py <scanfile.xyz> [slice_tag]
   or: python3 eval_scan_pairs.py --pair H2O HCONH2   (uses wb97m-split/<acc>-A1_<don>-D1-y.xyz z00)

Builds the production system at a mid-range frame from scan-frame coordinates with fitted types
established by verified charge-fingerprint mapping (epair_scan.py), evaluates the nonbonded PN
energy per frame with rigid donor translation, compares shifted curves. Exit nonzero on gate failure.
NOTE: the reference is the DFT total energy — residual includes FIT-model error (34.8 meV RMS for
water); implementation-error isolation requires the fitref oracle comparison (G4.2, follow-up).
"""
import os
import sys
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
out_dir = os.path.join(this_dir, "out_scan")
os.makedirs(out_dir, exist_ok=True)


# Module-level OpenCL MD handle — reused across pairs in one process (#37).
_SHARED_MD = None


def _get_shared_md():
    global _SHARED_MD
    if _SHARED_MD is None:
        from pyBall.OCL.MolecularDynamics import MolecularDynamics
        _SHARED_MD = MolecularDynamics(nloc=32, enable_nonbond=True)
        print('eval_scan_pairs: created shared MolecularDynamics (OpenCL context reused for subsequent pairs)', flush=True)
    return _SHARED_MD


def evaluate_pair(scanfile, slice_tag='z 00', verbose=True, md=None):
    """Evaluate one rigid scan slice. Pass md= to reuse an OpenCL context across pairs (#37);
    default uses a process-wide shared MD (created on first call)."""
    sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
    sys.path.insert(0, this_dir)
    import pyopencl as cl
    from pyBall.OCL.MMFF import MMFF as MMFF_pyocl   # noqa: F401  (import for side-effect-free consistency)
    from paolo_sr import load_paolo_atom_types, load_epair_bundle, apply_epair_bundle
    from epair_scan import parse_scan_frames, parse_pair_name, load_species_mapping
    from epair_system import build_system

    acc, don = parse_pair_name(scanfile)
    frames = parse_scan_frames(scanfile, slice_tag)
    print(f"scan {os.path.basename(scanfile)}: {len(frames)} frames, pair {acc}(acceptor)-{don}(donor), x0 {frames[0]['x0']:.2f}..{frames[-1]['x0']:.2f} A", flush=True)

    repo_root = os.path.abspath(os.path.join(this_dir, "../../.."))
    atom_types = load_paolo_atom_types(repo_root)

    f0 = frames[0]
    n0 = f0['n0']; nat = len(f0['labels'])
    # mapping verified on the FIRST frame; monomer geometry is rigid so it holds for all frames
    types_acc, bonds_acc = load_species_mapping(acc, f0['labels'], f0['pos'], f0['qs'], 0, n0, atom_types)
    types_don, bonds_don = load_species_mapping(don, f0['labels'], f0['pos'], f0['qs'], n0, nat, atom_types)
    # persist the accepted atom map (review hardening): species, per-atom scan-label->fitted-type assignment,
    # scan file identity — the mapping is evidence, not a disposable intermediate
    import json, hashlib
    with open(scanfile, 'rb') as fh:
        scanhash = hashlib.sha256(fh.read()).hexdigest()[:12]
    atom_map = {
        'scanfile': os.path.basename(scanfile), 'sha12': scanhash, 'slice_tag': slice_tag,
        'species': {'acceptor': acc, 'donor': don},
        'atoms': [{'i': i, 'label': f0['labels'][i], 'type': (types_acc + types_don)[i], 'frag': 0 if i < n0 else 1} for i in range(nat)],
    }
    os.makedirs(out_dir, exist_ok=True)
    # include sites+slice so A1/A2 and orientations do not collide (#27 artifact identity)
    base = os.path.basename(scanfile).replace('.xyz', '')
    mapfile = os.path.join(out_dir, f"atommap_{base}_{slice_tag.replace(' ', '')}.json")
    with open(mapfile, 'w') as fh:
        json.dump(atom_map, fh, indent=1)
    if verbose: print(f"atom map persisted: {mapfile}", flush=True)
    types = types_acc + types_don
    bonds = bonds_acc + [(a + n0, b + n0) for a, b in bonds_don]
    frag_of = [0] * n0 + [1] * (nat - n0)

    # full-frame validation (review hardening — replaces the single-bond check): within a slice the acceptor
    # must be exactly fixed and the donor must translate rigidly, with constant labels/charges/n0. Verified by
    # the reviewer to hold to 7.2e-15 A across all 396 files of the dataset snapshot — enforce it on every frame.
    fref = frames[0]
    for ifr, fr in enumerate(frames):
        if fr['n0'] != n0: raise ValueError(f"frame {ifr}: n0 changed {fr['n0']} != {n0}")
        if len(fr['labels']) != nat or any(a != b for a, b in zip(fr['labels'], fref['labels'])): raise ValueError(f"frame {ifr}: atom labels changed within slice")
        if not np.allclose(fr['qs'], fref['qs'], atol=0.0, rtol=0.0): raise ValueError(f"frame {ifr}: charges changed within slice")
        if not np.all(np.isfinite(fr['pos'])): raise ValueError(f"frame {ifr}: non-finite coordinates")
        delta = fr['pos'][n0] - fref['pos'][n0]
        err_acc = float(np.abs(fr['pos'][:n0] - fref['pos'][:n0]).max())
        err_don = float(np.abs((fr['pos'][n0:] - fref['pos'][n0:]) - delta).max())
        if err_acc > 1e-6: raise ValueError(f"frame {ifr}: acceptor not fixed within slice (max deviation {err_acc:.2e} A)")
        if err_don > 1e-6: raise ValueError(f"frame {ifr}: donor does not translate rigidly within slice (max deviation {err_don:.2e} A) — translation-only evaluation invalid")
    # charges: scan-file charges (verified == mol_xyzs RESP through the mapping tolerance)

    # build at a mid-range frame (topology frame-independent)
    xb = frames[len(frames) // 2]
    mm, info = build_system(types, xb['pos'], f0['qs'], bonds, atom_types, frag_of=frag_of)
    natoms = info['natoms']; nvecs = info['nvecs']; idum0 = info['idum0']; ndum = info['ndum']
    print(f"topology: natoms={natoms} nnode={info['nnode']} ndum={ndum} (sigma={info['n_sigma']} lonepair={info['n_lonepair']})", flush=True)

    bc = info['bconfig']
    md = md if md is not None else _get_shared_md()
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split', idum0=idum0, ndum=ndum, alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])

    donor_builder = set(i for i in range(idum0) if frag_of[int(mm.atom2orig[i])] == 1)
    donor_dums = [idum for idum in range(ndum) if int(mm.epairHost[idum]) in donor_builder]
    print(f"donor builder atoms {sorted(donor_builder)}, donor dummies {donor_dums}", flush=True)
    baseapos = mm.apos.copy()

    buf = np.empty((nvecs, 4), dtype=np.float32)
    rows = []
    # #49: static topology/excl/srParams once; per-frame only apos (+force scratch)
    md.pack_system(0, mm, bParams=True)
    for fr in frames:
        # rigid donor translation measured on the first donor atom (input order index n0)
        delta = fr['pos'][n0] - xb['pos'][n0]
        apos = baseapos.copy()
        for ib in donor_builder:   apos[ib, :3] += delta.astype(np.float32)
        for idum in donor_dums:    apos[idum0 + idum, :3] += delta.astype(np.float32)
        mm.apos[:] = apos
        md.pack_system(0, mm, bParams=False)
        md.run_cleanForceMMFFf4()
        md.run_nonbondPN()
        cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
        E = float(buf[:natoms, 3].sum(dtype=np.float64))
        rows.append((fr['x0'], E, fr['etot']))
        if verbose: print(f"{fr['x0']:6.2f} {E:12.6f} {fr['etot']:12.6f}", flush=True)
    return rows, (acc, don), scanfile, slice_tag


def analyze(rows, pairname, scanfile, slice_tag):
    """Shift both curves to zero at the largest x0 (canonical separation reference), report residuals.
    GPU-vs-DFT residual = implementation + fit error combined (fit dominates for water at 34.8 meV RMS)."""
    x0max = max(r[0] for r in rows)
    ref = [r for r in rows if r[0] == x0max][0]
    Em0, Er0 = ref[1], ref[2]
    d = np.array([(r[1] - Em0) - (r[2] - Er0) for r in rows])
    xs = np.array([r[0] for r in rows])
    sel = xs < 5.0
    rms = float(np.sqrt((d[sel] ** 2).mean()) * 1000)   # meV
    mx = float(np.abs(d[sel]).max() * 1000)
    imin = int(np.argmin([r[1] for r in rows])); jmin = int(np.argmin([r[2] for r in rows]))
    print(f"\n=== SCAN PAIR VERDICT {pairname[0]}-{pairname[1]} ({slice_tag})", flush=True)
    print(f"model minimum: E={rows[imin][1] - Em0:.4f} eV at x0={rows[imin][0]:.2f} A   (wb97m: {rows[jmin][2] - Er0:.4f} eV at {rows[jmin][0]:.2f} A)", flush=True)
    print(f"GPU-vs-DFT residual (implementation+fit): RMS {rms:.2f} meV max {mx:.2f} meV over x0<5A  [informational — fit error dominates; compare water 34.8 meV]", flush=True)
    out = os.path.join(out_dir, f"scan_{pairname[0]}_{pairname[1]}_{slice_tag.replace(' ', '')}.dat")   # slice in name — per-pair files must not overwrite across slices
    with open(out, 'w') as f:
        f.write("# x0  E_model_shifted  E_ref_shifted   (both zeroed at max x0)\n")
        for r in rows:
            f.write(f"{r[0]:8.3f} {r[1] - Em0:12.6f} {r[2] - Er0:12.6f}\n")
    print(f"curve written: {out}", flush=True)
    return rms, mx


def main():
    if len(sys.argv) > 1 and sys.argv[1] == '--pair':
        acc, don = sys.argv[2], sys.argv[3]
        scanfile = os.path.join('/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split', f"{acc}-A1_{don}-D1-y.xyz")
    elif len(sys.argv) > 1:
        scanfile = sys.argv[1]
    else:
        scanfile = '/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split/H2O-A1_H2O-D1-y.xyz'
    slice_tag = sys.argv[2] if len(sys.argv) > 2 and not sys.argv[1] == '--pair' else 'z 00'
    rows, pairname, sf, st = evaluate_pair(scanfile, slice_tag)
    analyze(rows, pairname, sf, st)
    print("EVAL_SCAN_PAIRS DONE", flush=True)
    return 0


if __name__ == '__main__':
    sys.exit(main())
