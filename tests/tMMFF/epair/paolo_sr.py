#!/usr/bin/env python3
"""FitREQ_PN H-bond correction bundle — loader and injection helpers (G1: machine-readable bundle).

Canonical parameter source: Paolos_Data/EpairTypes.dat (versioned datafile; the email is provenance
only and is NEVER parsed at runtime — G1.4). Type eligibility semantics (user directive, see
generalization_plan.md):
  - type present in the bundle                       => correction-ACTIVE, fitted coefficients
  - type absent but declaring an epair in AtomTypes.dat (ePairType>=0) => active type missing
    coefficients => hard error (omission is NOT zero)
  - type absent with no epair declaration (C_1, C_R, H_, ...) => correction-INACTIVE by design:
    typed base parameters + input RESP charges retained, exactly zero H2/SR lanes, no sites
  - type in neither table                            => unknown label => hard error

Mixing semantics (validated numerically against the FitREQH reference,
doc/DevNotes/Hbond_epair_implementation_review.md), epair e vs real atom a:
    A = sEpairs * R_epair[e] * H_real[a]     (kernel: sEpairs*e0*wreal)
    B = sEpairs * H_epair[e] * H_real[a]     (kernel: sEpairs*e1*wreal)
srParams layout: x = R_SR (epairs only), y = H_SR (epairs only), z = H_SR (real atoms only).
Dummy charges are ZERO — always. SR is the only dummy interaction channel.

H1-H8 typing is PROVISIONAL (user will confirm with Paolo): assigned by sigma-hole strength.
"""
import os
import numpy as np

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Paolos_Data")
BUNDLE = os.path.join(DATA, "EpairTypes.dat")

REQUIRED_CONFIG = ('sr_model', 'SRcut', 'Lepairs', 'kMorse', 'Rdamp', 'ihbond', 'sEpairs')

SCAN_TYPE_MAP = os.path.join(DATA, "ScanTypeMap.dat")


def load_scan_type_map(fname=SCAN_TYPE_MAP):
    """Load the FROZEN scan-label -> production-type correspondence (ScanTypeMap.dat).
    Returns dict (species, scan_label) -> (production_type, scan_charge).
    This table is the AUTHORITATIVE typing source for scan validation (user directive 2026-12-03:
    types come from explicit data, never runtime inference). Regenerate ONLY via gen_scan_type_map.py;
    any diff is a reviewable event."""
    out = {}
    with open(fname) as src:
        for lineno, line in enumerate(src, 1):
            fields = line.split('#', 1)[0].split()
            if not fields:
                continue
            if len(fields) != 4:
                raise ValueError(f"{fname}:{lineno}: expected species, scan label, fitted type and representative charge")
            species, label, fitted, charge = fields
            key = (species, label)
            if key in out:
                raise ValueError(f"{fname}:{lineno}: duplicate scan type map key {key}")
            q = float(charge)
            if not np.isfinite(q):
                raise ValueError(f"{fname}:{lineno}: nonfinite representative charge for {key}")
            out[key] = (fitted, q)
    if not out: raise RuntimeError(f"ScanTypeMap {fname} is empty or unreadable — typing provenance missing")
    return out


def load_paolo_xyz(fname):
    """Parse Paolo's typed+charged xyz format: natom / comment / 'type x y z Qresp' per atom.
    Returns (types, pos, qs): types are explicit fitted type names ('O1','H7',...), qs the RESP charges
    the model was fitted with. Provenance: Paolos_Data/mol_xyzs/, format confirmed in Paolos_email_2.md."""
    with open(fname) as f:
        lines = f.read().splitlines()
    natom = int(lines[0].split()[0])
    types, pos, qs = [], [], []
    for line in lines[2:2 + natom]:
        tk = line.split()
        if len(tk) < 5: raise ValueError(f"load_paolo_xyz: line incomplete (need type x y z q): '{line}'")
        types.append(tk[0])
        pos.append([float(tk[1]), float(tk[2]), float(tk[3])])
        qs.append(float(tk[4]))
    if len(types) != natom: raise ValueError(f"load_paolo_xyz: expected {natom} atoms, got {len(types)}")
    pos = np.array(pos, dtype=np.float64); qs = np.array(qs, dtype=np.float64)   # R4.1 validate-before-return
    if not np.all(np.isfinite(pos)): raise ValueError("load_paolo_xyz: NaN/inf in coordinates")
    if not np.all(np.isfinite(qs)):  raise ValueError("load_paolo_xyz: NaN/inf in charges")
    extra = [l for l in lines[2 + natom:] if l.strip()]
    if extra: raise ValueError(f"load_paolo_xyz: {len(extra)} unexpected non-empty rows after {natom} atoms (count mismatch)")
    return types, pos, qs


def load_paolo_atom_types(repo_root):
    """Load Paolo's AtomTypes.dat resolved against the CANONICAL ElementTypes.dat.
    Paolo's own ElementTypes.dat is the stale pre-npi column format (unparseable); elements are universal
    constants, not fitted parameters, so the canonical table is the correct resolution base. Verified:
    O1.ePairType->E_O1, H7.ePairType->E_H7, nepair/npi/valence all correct."""
    import sys
    sys.path.insert(0, os.path.abspath(repo_root))
    from pyBall.OCL import MMparams
    et = MMparams.read_element_types(os.path.join(repo_root, 'cpp/common_resources/ElementTypes.dat'))
    at = MMparams.read_atom_types(os.path.join(DATA, 'AtomTypes.dat'), et)
    if len(at) < 80: raise RuntimeError(f"load_paolo_atom_types: only {len(at)} types parsed — resolution broken")
    for t in ('O1', 'H7', 'E_O1', 'E_H7'):
        if t not in at: raise KeyError(f"load_paolo_atom_types: required type '{t}' missing")
    if getattr(at['O1'], 'ePairType', -1) < 0: raise RuntimeError("load_paolo_atom_types: ePairType resolution failed (O1)")
    return at


def load_epair_bundle(fname=BUNDLE):
    """Parse and strictly validate the machine-readable epair bundle (G1.1/G1.2).
    Returns (config, types): config = dict of global fit scalars (sr_model, SRcut, ...),
    types[name] = {'H_real', 'R_epair', 'H_epair'} for each correction-active fitted type.
    All validation happens BEFORE anything else can consume the values; malformed records
    fail loudly with file/line provenance."""
    config = {}; types = {}
    with open(fname) as f:
        for iline, line in enumerate(f):
            line = line.split('#', 1)[0].strip()   # trailing comments allowed on any line
            if not line: continue
            tk = line.split()
            if tk[0].startswith('@'):
                if len(tk) != 2: raise ValueError(f"{fname}:{iline+1}: malformed metadata line (need '@key value'): '{line}'")
                key = tk[0][1:]
                try: v = float(tk[1])
                except ValueError: raise ValueError(f"{fname}:{iline+1}: non-numeric metadata value: '{line}'")
                if not np.isfinite(v): raise ValueError(f"{fname}:{iline+1}: non-finite metadata value: '{line}'")
                if key in config: raise ValueError(f"{fname}:{iline+1}: duplicate metadata key '@{key}'")
                config[key] = v
                continue
            if len(tk) != 4: raise ValueError(f"{fname}:{iline+1}: malformed type record (need 'name H_real R_epair H_epair'): '{line}'")
            name = tk[0]
            try: vals = [float(x) for x in tk[1:]]
            except ValueError: raise ValueError(f"{fname}:{iline+1}: non-numeric coefficient: '{line}'")
            if not all(np.isfinite(vals)): raise ValueError(f"{fname}:{iline+1}: non-finite coefficient in record: '{line}'")
            if name in types: raise ValueError(f"{fname}:{iline+1}: duplicate type record '{name}' — ambiguous coefficient table")
            if vals[1] <= 0: raise ValueError(f"{fname}:{iline+1}: R_epair must be positive for SR3 (negative/zero overflows sech); got {vals[1]} for '{name}'")
            types[name] = {'H_real': vals[0], 'R_epair': vals[1], 'H_epair': vals[2]}
    for key in REQUIRED_CONFIG:
        if key not in config: raise ValueError(f"{fname}: required global config '@{key}' missing (need {REQUIRED_CONFIG})")
    if config['sr_model'] != 3.0: raise ValueError(f"{fname}: this bundle is fitted for sr_model=3 (SR3 sech); got {config['sr_model']} — do not silently substitute models (exact match required, no integer truncation)")
    if config['ihbond'] != 2.0: raise ValueError(f"{fname}: this bundle is fitted for ihbond=2 (H2 correction, hardcoded kernel semantics in getRealRealD5_pn); got {config['ihbond']} — other modes are not dispatched, do not silently substitute")
    if config['Rdamp'] != 0.0: raise ValueError(f"{fname}: fitted point-Coulomb law requires Rdamp=0.0; got {config['Rdamp']} (nonzero damping is a model change requiring approval)")
    if not types: raise ValueError(f"{fname}: no type records parsed — empty or corrupt bundle")
    return config, types


def bundle_revision(fname=BUNDLE):
    """Short content hash of the bundle file for recording in validation outputs (G1.4)."""
    import hashlib
    with open(fname, 'rb') as f:
        return hashlib.sha256(f.read()).hexdigest()[:12]


def check_type_eligibility(type_names, atom_types, bundle_types):
    """Classify each type as active/inactive or fail loudly — the three-way semantics (G1.3).
    Returns dict name -> bool (True=active). Validation is pure: no state mutated anywhere."""
    eligibility = {}
    for t in sorted(set(type_names)):
        in_bundle = t in bundle_types
        in_table  = t in atom_types
        declares  = in_table and getattr(atom_types[t], 'ePairType', -1) >= 0
        if in_bundle:
            real_only = bundle_types[t]['H_epair'] == 0.0   # N5/N6/N7 in bundle v2: fitted H on the real atom, no site (ne=0)
            if not declares and not real_only: raise RuntimeError(f"bundle/type-table inconsistency: '{t}' has fitted coefficients but declares no epair in AtomTypes.dat — tables out of sync")
            eligibility[t] = True
        elif not in_table:
            raise KeyError(f"unknown type label '{t}' — present in neither EpairTypes.dat nor AtomTypes.dat; misspelled or unsupported type (no silent fallback to anything)")
        elif declares:
            raise KeyError(f"active type '{t}' declares epair E_{t} in AtomTypes.dat but has no fitted coefficients in the bundle — omission is NOT zero; extend the bundle (Paolo) or retype the input")
        else:
            eligibility[t] = False   # correction-inactive by design: zero lanes, no sites
    return eligibility


def apply_epair_bundle(mm, type_of_atom, epair_type_of_host, bundle_types, atom_types, config=None):
    """Inject bundle SR parameters into mm.srParams/REQs in-place (G1.3 three-way semantics).

    mm: built MMFF object after toMMFFsp3_loc_PN (needs .srParams, .idum0, .natoms, .epairHost)
    type_of_atom(ia) -> type name for real atom ia (e.g. 'O1', 'C_1')   [builder order]
    epair_type_of_host(host_builder_index) -> parent type name whose epair params the dummy carries
    bundle_types: types dict from load_epair_bundle; atom_types: resolved type table (eligibility source)
    config: global fit scalars from load_epair_bundle — stored on mm for the pack_system consistency check (R2.7-P2)
    """
    natoms = int(mm.natoms); idum0 = int(mm.idum0)
    if mm.srParams is None or mm.srParams.shape[0] < natoms:
        raise RuntimeError("apply_epair_bundle: mm.srParams missing/wrong shape")
    real_types = [type_of_atom(ia) for ia in range(idum0)]
    check_type_eligibility(real_types, atom_types, bundle_types)   # fails BEFORE any mutation
    mm.srParams[:, :] = 0.0
    for ia in range(idum0):
        t = real_types[ia]
        if t not in bundle_types:
            mm.REQs[ia, 3] = 0.0   # correction-inactive: explicit zero lanes (H2 amplitude + SR weight)
            continue               # srParams already zeroed — no correction for this atom by design
        h = bundle_types[t]['H_real']
        mm.srParams[ia, 2] = h                # real atoms: z lane (wreal — SR mixing weight)
        mm.REQs[ia, 3]     = h                # H_SR IS Hb (FitREQ reference: one parameter, two roles —
                                              # epair SR mixing weight AND H2 correction amplitude; REQ.w is the reference REQH.w channel)
    # dummies keep REQs.w = 0 => H2 correction automatically absent for any pair involving a dummy
    for idum in range(natoms - idum0):
        host = int(mm.epairHost[idum])
        t = epair_type_of_host(host)
        if t not in bundle_types:
            raise KeyError(f"no bundle epair params for host type '{t}' (host {host}) — a site-creating host type must be correction-active; inactive types must not create sites (builder bug if reached)")
        mm.srParams[idum0 + idum, 0] = bundle_types[t]['R_epair']   # dummies: x = R_SR
        mm.srParams[idum0 + idum, 1] = bundle_types[t]['H_epair']   # dummies: y = H_SR
    # provenance flags set only AFTER all parameter assignment completes (R2.7-P2 — a partially-applied
    # bundle must never carry the 'fitted' flag)
    mm.srParams_origin = 'fitted'   # provenance flag checked by pack_system preflight (synthetic placeholder table is wrong physics for production)
    if config is not None:
        mm.srParams_config = dict(config)   # global fit scalars — pack_system validates init_PN settings against these
    return mm.srParams
