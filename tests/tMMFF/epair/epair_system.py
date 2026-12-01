#!/usr/bin/env python3
"""Generic epair-system builder (G2) — reusable module; drivers are thin wrappers.

Builds arbitrary typed molecules into the PN production layout:
  - bonds perceived ONCE PER ISOLATED MONOMER before placement (no cross-molecule perception artifacts)
  - typing-driven node/cap assignment (G2.1): fitted donor types are nodes with sigma holes;
    generic H_ stays a cap — no capping_atoms hack anywhere
  - epair insertion per type table (lone pairs on O/N hosts, sigma holes on donor H)
  - bundle injection by stable input identity (atom2orig), three-way eligibility semantics
  - fragment membership tracked explicitly for intramolecular-policy analysis (G3) and output
"""
import os
import numpy as np

from pyBall.AtomicSystem import AtomicSystem
from pyBall.OCL.MMFF import MMFF as MMFF_pyocl
from paolo_sr import load_paolo_xyz, load_paolo_atom_types, load_epair_bundle, apply_epair_bundle, check_type_eligibility

REPO_ROOT = os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', '..'))


def load_fragment(fname, atom_types):
    """Load one typed monomer xyz and perceive its bonds in isolation.
    Returns fragment dict with types/pos/qs/bonds — atoms in original input order."""
    types, pos, qs = load_paolo_xyz(fname)
    enames = [atom_types[t].element_name for t in types]   # unknown types fail HERE, before any build
    from pyBall import elements
    atypes = np.array([elements.ELEMENT_DICT[e][0] for e in enames], dtype=np.int32)   # real Z — findBonds uses vdW radii per element; zeros silently yield no/few bonds
    mol = AtomicSystem(apos=pos.copy(), atypes=atypes, enames=enames, qs=qs.copy())
    bonds, rs = mol.findBonds()
    return {'types': list(types), 'pos': pos.copy(), 'qs': qs.copy(), 'enames': enames, 'bonds': [tuple(map(int, b)) for b in bonds], 'name': os.path.splitext(os.path.basename(fname))[0]}


def assemble(fragments, placements=None):
    """Concatenate fragments into one system. placements: list of (dx,dy,dz) translations per fragment
    (None => keep input coordinates). Returns (types, pos, qs, bonds, frag_of) with original per-fragment
    atom order preserved and fragment membership explicit."""
    if placements is None: placements = [None] * len(fragments)
    if len(placements) != len(fragments): raise ValueError("assemble: placements count mismatch")
    types, poss, qs, bonds, frag_of = [], [], [], [], []
    i0 = 0
    for ifrag, (fr, pl) in enumerate(zip(fragments, placements)):
        n = len(fr['types'])
        types += fr['types']
        p = fr['pos'] + (np.asarray(pl, dtype=np.float64) if pl is not None else 0.0)
        poss.append(p)
        qs += list(fr['qs'])
        bonds += [(a + i0, b + i0) for a, b in fr['bonds']]
        frag_of += [ifrag] * n
        i0 += n
    return types, np.vstack(poss), np.array(qs), bonds, frag_of


def build_system(types, pos, qs, bonds, atom_types, frag_of=None, verbosity=0):
    """Build the PN production layout for an assembled typed system and inject the bundle.
    Returns (mm, info) with info carrying identity/eligibility/site metadata for validation and output."""
    enames = [atom_types[t].element_name for t in types]
    mol = AtomicSystem(apos=pos.copy(), atypes=np.zeros(len(types), dtype=np.int32), enames=enames, qs=qs.copy())
    mol.atom_types_mmff = list(types)
    mol.bonds = np.array(bonds, dtype=np.int32)
    bconfig, eptypes = load_epair_bundle()   # load+validate BEFORE any topology construction (review: bundle is the source of Lepairs/model settings)
    mm = MMFF_pyocl(bTorsion=False, verbosity=verbosity)
    mm.nPBC = (0, 0, 0)
    # NO capping_atoms hack: default {'H'} + epair_node_exemption inside toMMFFsp3_loc_PN (G2.1)
    mm.toMMFFsp3_loc_PN(mol=mol, atom_types=atom_types, Lepair=float(bconfig['Lepairs']))
    mm.make_back_neighs(b_cap_neighs=False)
    type_of_atom       = lambda ia:   types[int(mm.atom2orig[ia])]
    epair_type_of_host = lambda host: types[int(mm.atom2orig[host])]
    apply_epair_bundle(mm, type_of_atom, epair_type_of_host, eptypes, atom_types)

    natoms = int(mm.natoms); idum0 = int(mm.idum0); ndum = int(mm.ndum)
    sites = []
    for idum in range(ndum):
        host = int(mm.epairHost[idum])
        ht = type_of_atom(host)
        sites.append({'idum': idum, 'iatom': idum0 + idum, 'host': host, 'host_orig': int(mm.atom2orig[host]), 'host_type': ht,
                      'kind': 'sigma' if atom_types[ht].element_name == 'H' else 'lonepair'})
    info = {
        'natoms': natoms, 'nvecs': int(mm.nvecs), 'nnode': int(mm.nnode), 'idum0': idum0, 'ndum': ndum,
        'types': types, 'frag_of': frag_of, 'sites': sites, 'bconfig': bconfig, 'eptypes': eptypes,
        'atom_types': atom_types, 'mol': mol,
        'n_sigma': sum(1 for s in sites if s['kind'] == 'sigma'),
        'n_lonepair': sum(1 for s in sites if s['kind'] == 'lonepair'),
    }
    return mm, info


def site_geometry_report(mm, info):
    """Automated site-geometry checks (G2 gate): for every site, angle vs host neighbors and host distance.
    Returns list of per-site dicts with angles to each real bonded neighbor of the host."""
    out = []
    apos = np.asarray(mm.apos)
    neighs = np.asarray(mm.neighs)
    for s in info['sites']:
        host = s['host']
        pd = apos[s['iatom'], :3].astype(np.float64) - apos[host, :3].astype(np.float64)
        rd = float(np.linalg.norm(pd)); pd /= rd
        ngs = [int(x) for x in neighs[host] if 0 <= int(x) < info['idum0']]
        angs = []
        for j in ngs:
            vb = apos[j, :3].astype(np.float64) - apos[host, :3].astype(np.float64)
            vb /= np.linalg.norm(vb)
            angs.append((j, float(np.degrees(np.arccos(np.clip(np.dot(pd, vb), -1, 1))))))
        out.append({**s, 'r_host': rd, 'angles_to_host_bonds': angs})
    return out
