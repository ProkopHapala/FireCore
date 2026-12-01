#!/usr/bin/env python3
"""Reference-oracle evaluation for scan files (G4.2) — reusable module.

Drives the compiled FitREQH reference evaluator (pyBall.FitREQ_PN) on wb97m-split scan files
with the production SR3 configuration and Paolo's fitted bundle injected into the reference
type table. Injection is keyed by REFERENCE labels (scan files and the reference table both
use them); the label->Paolo-type mapping comes from the charge-fingerprint machinery in
epair_scan (no hardcoded per-species tables).

Known limitation, fails loudly: if the SAME reference label maps to DIFFERENT Paolo types
within one pair (e.g. H_N is H1 in NH3 but H6 in HCONH2), a single type-table row cannot
represent both — the reference evaluator would need per-atom type override (dofSelection
machinery), which is not wired here. Such pairs raise rather than evaluate wrongly.
"""
import os
import sys
import numpy as np

FITREQH = '/home/prokophapala/git/FireCore-fitREQH'
TDIR    = os.path.join(FITREQH, 'tests/tFitREQ_PN')
REF_ATYPES = os.path.join(TDIR, 'data/AtomTypes.dat')
REF_ETYPES = os.path.join(TDIR, 'data/ElementTypes.dat')

from epair_scan import parse_scan_frames, parse_pair_name, load_species_mapping


def parse_all_frames(fname):
    """Parse ALL frames of a scan xyz in file order (reference evaluator consumes the whole file).
    Returns list of dicts with x0/etot/pos/labels/qs/n0/tag — same parsing as epair_scan but tag kept."""
    lines = open(fname).read().splitlines()
    frames = []
    i = 0
    while i < len(lines):
        n = int(lines[i].split()[0])
        tk = lines[i + 1].split()
        iE = tk.index('Etot'); ix = tk.index('x0'); i0 = tk.index('n0')
        s = tk[iE + 1]
        etot = float('0' + s) if s.startswith('.') else (float('-0' + s[1:]) if s.startswith('-.') else float(s))
        tag = ' '.join(tk[ix + 2:])
        labels = []; pos = []; qs = []
        for l in lines[i + 2:i + 2 + n]:
            a = l.split()
            labels.append(a[0]); pos.append([float(a[1]), float(a[2]), float(a[3])]); qs.append(float(a[4]))
        frames.append({'x0': float(tk[ix + 1]), 'etot': etot, 'pos': np.array(pos), 'labels': labels,
                       'qs': np.array(qs), 'n0': int(tk[i0 + 1]), 'tag': tag})
        i += 2 + n
    return frames


def derive_pair_label_map(scanfile, atom_types, verbose=False):
    """Derive {reference_label: paolo_type} for both species of a scan pair.
    Fails loudly on label collision (same label, different Paolo types across the two fragments)."""
    acc, don = parse_pair_name(scanfile)
    frames = parse_scan_frames(scanfile, 'z 00')   # mapping is frame-independent; any slice works
    f0 = frames[0]; n0 = f0['n0']; nat = len(f0['labels'])
    label_map = {}
    coll = {}
    for species, i0, i1 in ((acc, 0, n0), (don, n0, nat)):
        # reuse the verified mapping machinery; reconstruct per-label types from scan-local order
        types_local, _ = load_species_mapping(species, f0['labels'], f0['pos'], f0['qs'], i0, i1, atom_types, verbose=False)
        for k, lab in enumerate(f0['labels'][i0:i1]):
            pt = types_local[k]
            if lab in label_map and label_map[lab] != pt:
                coll.setdefault(lab, set()).update([label_map[lab], pt])
            label_map.setdefault(lab, pt)
    if coll:
        raise ValueError(f"reference-label collision in {acc}-{don}: {coll} — same label needs different fitted types per species; reference evaluator needs per-atom type override (not wired) — oracle comparison unsupported for this pair")
    if verbose: print(f"  oracle label map: {label_map}", flush=True)
    return label_map


def write_injected_types(dst, label_map, bundle_types, src=REF_ATYPES):
    """Write reference AtomTypes.dat with Paolo's bundle coefficients injected by reference label.
    Real rows: col12 = H_real of the mapped Paolo type. The epair row declared in col3 of each
    active real row: col9 = R_epair, col12 = H_epair. Rows whose labels never appear stay default.
    Fails loudly if an epair-active mapped type declares no epair row in the reference table."""
    # epair row declared per real label (col3 of the real row)
    decl = {}
    with open(src) as f:
        for line in f:
            tk = line.split()
            if len(tk) > 12 and not line.startswith('#') and tk[0] in label_map:
                decl[tk[0]] = tk[3]
    epair_rows = {}   # epair row name -> paolo type whose coefficients it takes
    need = {}
    for lab, pt in label_map.items():
        if pt not in bundle_types: continue   # correction-inactive (C_1/C_2/C_R/H_) — exact-zero lanes are the reference default already
        need[lab] = pt
        er = decl.get(lab, '*')
        if er in ('*', 'E', ''):
            raise ValueError(f"write_injected_types: label {lab} (Paolo {pt}) declares no epair row in reference table — cannot inject epair coefficients")
        if er in epair_rows and epair_rows[er] != pt:
            raise ValueError(f"write_injected_types: epair row {er} shared by labels mapping to different Paolo types — ambiguous injection")
        epair_rows[er] = pt
    ninjected = 0
    with open(src) as f, open(dst, 'w') as g:
        for line in f:
            tk = line.split()
            if len(tk) > 12 and not line.startswith('#'):
                if tk[0] in need:
                    pt = need[tk[0]]
                    tk[12] = f"{bundle_types[pt]['H_real']:.10g}"
                    line = '  '.join(tk) + '\n'
                    ninjected += 1
                elif tk[0] in epair_rows:
                    pt = epair_rows[tk[0]]
                    tk[9]  = f"{bundle_types[pt]['R_epair']:.10g}"
                    tk[12] = f"{bundle_types[pt]['H_epair']:.10g}"
                    line = '  '.join(tk) + '\n'
                    ninjected += 1
            g.write(line)
    print(f"  oracle injection: {ninjected} rows ({len(need)} real + {len(epair_rows)} epair) -> {os.path.basename(dst)}", flush=True)
    if ninjected != len(need) + len(epair_rows):
        raise RuntimeError(f"write_injected_types: injected {ninjected} rows but expected {len(need)+len(epair_rows)} — reference table row matching broken")
    return ninjected


def evaluate_reference(scanfile, slice_tag, atom_types, outdir, verbose=True):
    """Run the compiled reference evaluator on one scan file with production SR3 config.
    Returns rows [(x0, E_model, E_wb97m)] for the requested slice, sorted by x0 — same row format
    as eval_scan_pairs.evaluate_pair for direct frame-matched comparison.
    NOTE: energies are the reference TOTALS as loaded (interaction-shifted comparability depends
    on matching intramolecular content; the test driver handles shift policy)."""
    from paolo_sr import load_epair_bundle
    label_map = derive_pair_label_map(scanfile, atom_types, verbose=verbose)
    _, bundle_types = load_epair_bundle()
    os.makedirs(outdir, exist_ok=True)
    injfile = os.path.abspath(os.path.join(outdir, 'AtomTypes_injected.dat'))
    write_injected_types(injfile, label_map, bundle_types)

    # subprocess isolation: both repos ship a 'pyBall' package — same-process import impossible
    import subprocess
    outdat = os.path.abspath(os.path.join(outdir, 'oracle_energies.dat'))
    runner = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'fitref_eval_subprocess.py')
    r = subprocess.run([sys.executable, '-u', runner, scanfile, injfile, outdat], capture_output=True, text=True)
    if r.returncode != 0:
        raise RuntimeError(f"reference oracle subprocess failed on {scanfile}:\n{r.stdout[-500:]}\n{r.stderr[-500:]}")
    if verbose: print('\n'.join('  ' + l for l in r.stdout.strip().splitlines()), flush=True)

    # read per-frame energies (file order), align with parsed frames, select slice
    erows = []
    with open(outdat) as f:
        for line in f:
            if line.startswith('#') or not line.strip(): continue
            tk = line.split()
            erows.append((float(tk[0]), float(tk[1]), ' '.join(tk[2:])))
    frames = parse_all_frames(scanfile)
    if len(frames) != len(erows): raise RuntimeError(f"frame count {len(frames)} != oracle energy count {len(erows)} on {scanfile}")
    rows = []
    for fr, (x0, E, tag) in zip(frames, erows):
        if abs(fr['x0'] - x0) > 1e-9 or tag != fr['tag']: raise RuntimeError(f"oracle/frame alignment broken at x0={x0} tag='{tag}'")
        if tag == slice_tag:
            rows.append((fr['x0'], E, fr['etot']))
    rows.sort(key=lambda r: r[0])
    if not rows: raise RuntimeError(f"no frames in slice '{slice_tag}' of {scanfile}")
    if verbose:
        imin = int(np.argmin([r[1] for r in rows]))
        print(f"  oracle slice '{slice_tag}': {len(rows)} rows, model min {rows[imin][1]:+.4f} eV @{rows[imin][0]:.2f}", flush=True)
    return rows
