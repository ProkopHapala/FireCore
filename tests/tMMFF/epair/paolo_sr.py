#!/usr/bin/env python3
"""Paolo's fitted FitREQH SR4 parameter bundle — loader and injection helpers.

Provenance: tests/tMMFF/epair/Paolos_Data/Paolos_email.md (Paolo's email, fitREQH branch,
"best parameter set for the big set of atom types"), with AtomTypes.dat/ElementTypes.dat
in the same directory. Units: energies eV, distances implicit in the global SRcut=1.5 A
SR4 polynomial scaling (R/H are both energy amplitudes for SR4 per the reference mixing rules).

Semantics (decoded against FitREQH reference review doc/DevNotes/Hbond_epair_implementation_review.md
and kernel mixing in cpp/common_resources/cl/relax_epair.cl):
  SR4 pair amplitudes for epair e interacting with REAL atom a:
      A = sEpairs * R_SR[e] * H_SR[a]     (kernel: sEpairs*e0*wreal)
      B = sEpairs * H_SR[e] * H_SR[a]     (kernel: sEpairs*e1*wreal)
  => srParams layout per atom: x = R_SR (epairs only), y = H_SR (epairs only), z = H_SR (real atoms only)
  Dummy charges are ZERO — always. SR is the only dummy interaction channel (plus LJ placeholders).

H1-H8 typing is PROVISIONAL (user will confirm with Paolo): assigned by sigma-hole strength.
"""
import os
import numpy as np

DATA = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Paolos_Data")
EMAIL = os.path.join(DATA, "Paolos_email.md")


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


def load_paolo_params(fname=EMAIL):
    """Parse Paolo's email table -> (realH, epair) dicts.
    realH[type]  = H_SR of the real atom type (positive for H donors, negative for acceptors)
    epair[type]  = {'R': R_SR, 'H': H_SR} of the epair type belonging to that parent type
    """
    params = {}
    with open(fname) as f:
        for iline, line in enumerate(f):
            tk = line.split()
            if len(tk) == 2:
                try:
                    v = float(tk[1])
                except ValueError:
                    continue
                if not np.isfinite(v): raise ValueError(f"load_paolo_params: non-finite value at line {iline+1}: '{line.strip()}'")   # R4.1: reject NaN/inf coefficients
                if tk[0] in params:    raise ValueError(f"load_paolo_params: duplicate key '{tk[0]}' (line {iline+1}) — ambiguous coefficient table")   # R4.1: silent last-wins overwrite forbidden
                params[tk[0]] = v
    realH = {}; ep = {}
    for k, v in params.items():
        if k.startswith('E_'):
            base = k[2:-2]
            ep.setdefault(base, {})
            if k.endswith('.R'):   ep[base]['R'] = v
            elif k.endswith('.H'): ep[base]['H'] = v
        elif k.endswith('.H'):
            realH[k[:-2]] = v
    for t in realH:
        if t not in ep or 'R' not in ep[t] or 'H' not in ep[t]:
            raise KeyError(f"Paolo bundle incomplete for type {t}: {ep.get(t)}")
        if ep[t]['R'] <= 0: raise ValueError(f"load_paolo_params: epair radius R must be positive for SR3 (negative/zero overflows sech); got {ep[t]['R']} for E_{t}")   # R4.1
    return realH, ep


def apply_paolo_sr_params(mm, type_of_atom, epair_type_of_host, realH, ep):
    """Inject Paolo's SR parameters into mm.srParams in-place, overriding the synthetic table.

    mm: built MMFF object after toMMFFsp3_loc_PN (needs .srParams, .idum0, .natoms, .epairHost)
    type_of_atom[ia] -> fitted type name for real atom ia (e.g. 'O1', 'H8')   [builder order]
    epair_type_of_host[host_builder_index] -> parent type name whose epair params the dummy carries
    """
    natoms = int(mm.natoms); idum0 = int(mm.idum0)
    if mm.srParams is None or mm.srParams.shape[0] < natoms:
        raise RuntimeError("apply_paolo_sr_params: mm.srParams missing/wrong shape")
    mm.srParams[:, :] = 0.0
    for ia in range(idum0):
        t = type_of_atom(ia)
        if t not in realH:
            raise KeyError(f"no Paolo H_SR for real atom type '{t}' (atom {ia})")
        mm.srParams[ia, 2] = realH[t]           # real atoms: only z (wreal)
        mm.REQs[ia, 3] = realH[t]               # H_SR IS Hb (FitREQ reference: one parameter, two roles — epair SR mixing
                                                # weight AND H2 H-bond correction amplitude). REQ.w is the reference REQH.w
                                                # channel; type tables carry Hb=0, the fitted values live in the email table.
    # dummies keep REQs.w = 0 => H2 correction automatically absent for any pair involving a dummy
    for idum in range(natoms - idum0):
        host = int(mm.epairHost[idum])
        t = epair_type_of_host(host)
        if t not in ep:
            raise KeyError(f"no Paolo epair params for host type '{t}' (host {host})")
        mm.srParams[idum0 + idum, 0] = ep[t]['R']   # dummies: x = R_SR
        mm.srParams[idum0 + idum, 1] = ep[t]['H']   # dummies: y = H_SR
    return mm.srParams
