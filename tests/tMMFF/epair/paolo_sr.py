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

EMAIL = os.path.join(os.path.dirname(os.path.abspath(__file__)), "Paolos_Data", "Paolos_email.md")


def load_paolo_params(fname=EMAIL):
    """Parse Paolo's email table -> (realH, epair) dicts.
    realH[type]  = H_SR of the real atom type (positive for H donors, negative for acceptors)
    epair[type]  = {'R': R_SR, 'H': H_SR} of the epair type belonging to that parent type
    """
    params = {}
    with open(fname) as f:
        for line in f:
            tk = line.split()
            if len(tk) == 2:
                try:
                    params[tk[0]] = float(tk[1])
                except ValueError:
                    pass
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
    for idum in range(natoms - idum0):
        host = int(mm.epairHost[idum])
        t = epair_type_of_host(host)
        if t not in ep:
            raise KeyError(f"no Paolo epair params for host type '{t}' (host {host})")
        mm.srParams[idum0 + idum, 0] = ep[t]['R']   # dummies: x = R_SR
        mm.srParams[idum0 + idum, 1] = ep[t]['H']   # dummies: y = H_SR
    return mm.srParams
