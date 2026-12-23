#!/usr/bin/env python3
"""Generalized pair-scan harness (G4) — reusable module.

Validates the production PN model on wb97m-split rigid scan files for arbitrary species pairs.
Key problem solved here: scan frames carry REFERENCE labels (O_3, H_O, ...) not Paolo's fitted
types. Atom identity is established per species by CHARGE FINGERPRINT matching against the typed
mol_xyzs monomers (charges are the fitted RESP values — distinct per atom except symmetry-equivalent
atoms, which share fitted types anyway), with element, count and internal-geometry cross-checks.
Incomplete or ambiguous mappings are rejected loudly — never silently renamed.
"""
import os
import numpy as np

SCAN_DIR = os.environ.get('WB97M_SCAN_DIR', '/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split')
MOL_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Paolos_Data', 'mol_xyzs')


def parse_scan_frames(fname, slice_tag='z 00'):
    """Parse multiframe scan xyz -> sorted list of dicts (x0, etot, pos, labels, qs, n0). One angular slice."""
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
        if tag == slice_tag:
            frames.append({'x0': float(tk[ix + 1]), 'etot': etot, 'pos': np.array(pos), 'labels': labels,
                           'qs': np.array(qs), 'n0': int(tk[i0 + 1])})
        i += 2 + n
    frames.sort(key=lambda f: f['x0'])
    if not frames: raise RuntimeError(f"no frames in slice '{slice_tag}' of {fname}")
    return frames


def parse_pair_name(fname):
    """Return (frag0_species, frag1_species) from basename.

    For acceptor-first files ('H2O-A1_HCONH2-D1-y.xyz') this is (acceptor, donor).
    For donor-first files ('HCONH2-D1_H2O-A1-y.xyz') it is (donor, acceptor) — role names
    in callers are labels for fragment order, not physics roles. Rigid scans keep frag0 fixed
    and translate frag1 in both orientations.
    """
    base = os.path.basename(fname).replace('.xyz', '')
    a, b = base.split('_')
    return a.split('-')[0], b.split('-')[0]


def label_element(label):
    """'O_3' -> 'O', 'H_O' -> 'H', 'C_R' -> 'C', 'H_a' -> 'H' — reference-label element."""
    return label.split('_')[0]


def map_fragment_types(scan_labels, scan_pos, scan_qs, mono_types, mono_pos, mono_qs, atom_types, fragname):
    """Establish scan-index -> monomer-index correspondence within one fragment by charge fingerprint,
    verified by element/count/geometry. Returns cmap (scan-local index -> monomer index).
    Fails loudly on count/charge/element mismatch or ambiguous non-symmetric multiplicity."""
    n = len(scan_labels)
    if len(mono_types) != n:
        raise ValueError(f"{fragname}: atom count mismatch scan {n} vs monomer {len(mono_types)}")
    mono_enames = [atom_types[t].element_name for t in mono_types]
    cmap = np.full(n, -1, dtype=np.int32)
    used = np.zeros(n, dtype=bool)
    for i in range(n):
        el = label_element(scan_labels[i])
        cands = [j for j in range(n) if not used[j] and mono_enames[j] == el and abs(mono_qs[j] - scan_qs[i]) < 1e-4]
        if len(cands) == 0:
            raise ValueError(f"{fragname}: no monomer atom matches scan atom {i} ({scan_labels[i]}, q={scan_qs[i]:.5f}) — charge/element conventions inconsistent; explicit mapping required")
        # ambiguity is acceptable ONLY if all candidates share the same fitted type (symmetry-equivalent atoms)
        ctypes = {mono_types[j] for j in cands}
        if len(ctypes) > 1:
            raise ValueError(f"{fragname}: scan atom {i} ({scan_labels[i]}, q={scan_qs[i]:.5f}) matches multiple DIFFERENT fitted types {sorted(ctypes)} — ambiguous mapping, explicit table required")
        j = cands[0]
        cmap[i] = j; used[j] = True
    # geometry cross-check: internal distances of corresponding pairs must match (same molecule geometry)
    maxdev = 0.0
    for a in range(n):
        for b in range(a + 1, n):
            ds = np.linalg.norm(scan_pos[a] - scan_pos[b])
            dm = np.linalg.norm(mono_pos[cmap[a]] - mono_pos[cmap[b]])
            maxdev = max(maxdev, abs(ds - dm))
    if maxdev > 2e-3:
        raise ValueError(f"{fragname}: scan/monomer internal geometry mismatch max {maxdev*1000:.2f} mA — scan uses different monomer geometry than mol_xyzs; cannot transfer fitted types")
    return cmap


def load_species_mapping(species, scan_labels, scan_pos, scan_qs, i0, i1, atom_types, verbose=True):
    """Map one fragment (scan local indices i0:i1) of the given species to fitted types.
    Returns (types_local, bonds_local) in scan-local atom order."""
    from paolo_sr import load_paolo_xyz
    from epair_system import load_fragment
    fname = os.path.join(MOL_DIR, species + '.xyz')
    if not os.path.exists(fname):
        raise FileNotFoundError(f"species '{species}' has no typed monomer {fname} — input provenance missing (HF is absent from the ten supplied XYZs; ask Paolo)")
    mono_types, mono_pos, mono_qs = load_paolo_xyz(fname)
    fr = load_fragment(fname, atom_types)   # bonds perceived once per isolated monomer
    labels = scan_labels[i0:i1]; pos = scan_pos[i0:i1]; qs = scan_qs[i0:i1]
    # AUTHORITATIVE typing: the frozen per-species scan-label -> production-type table (user directive
    # 2026-12-03: types come from explicit versioned data, not runtime inference). cmap below is retained
    # purely as fail-loud validation that scan charges/geometry still match the authoritative monomer xyz.
    from paolo_sr import load_scan_type_map
    tmap = load_scan_type_map()
    types_local = []
    for i in range(len(labels)):
        key = (species, labels[i])
        if key not in tmap:
            raise KeyError(f"ScanTypeMap.dat has no entry for {key} — the frozen correspondence table is incomplete; regenerate with gen_scan_type_map.py and REVIEW THE DIFF")
        types_local.append(tmap[key][0])
    cmap = map_fragment_types(labels, pos, qs, mono_types, mono_pos, mono_qs, atom_types, species)
    for i in range(len(labels)):   # evidence validation: independent charge/geometry matching must reproduce the frozen table exactly
        if mono_types[cmap[i]] != types_local[i]:
            raise ValueError(f"{species}: scan atom {i} ({labels[i]}): frozen table says {types_local[i]} but charge/geometry evidence says {mono_types[cmap[i]]} — scan data or monomer xyz drifted; DO NOT patch, review provenance")
    inv = np.empty_like(cmap); inv[cmap] = np.arange(len(cmap))
    bonds_local = [(int(inv[a]), int(inv[b])) for a, b in fr['bonds']]
    if verbose:
        pairs = {}
        for i in range(len(labels)):
            pairs.setdefault(scan_labels[i0 + i], set()).add(types_local[i])
        mapping_str = {k: sorted(v) for k, v in pairs.items()}
        if any(len(v) > 1 for v in mapping_str.values()):
            raise ValueError(f"{species}: inconsistent label->type mapping within fragment: {mapping_str} (same reference label maps to different fitted types — positions not interchangeable)")
        print(f"  {species}: label->type mapping { {k: v[0] for k, v in ((k, sorted(vv)) for k, vv in mapping_str.items())} }", flush=True)
    return types_local, bonds_local
