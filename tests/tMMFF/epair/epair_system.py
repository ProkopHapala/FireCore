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


def build_system(types, pos, qs, bonds, atom_types, frag_of=None, verbosity=0, nPBC=(0, 0, 0), lvec=None):
    """Build the PN production layout for an assembled typed system and inject the bundle.
    Returns (mm, info) with info carrying identity/eligibility/site metadata for validation and output.
    nPBC/lvec: periodic cell for PBC relaxation (nPBC must be set before toMMFFsp3_loc_PN realloc; lvec is uploaded at pack time)."""
    enames = [atom_types[t].element_name for t in types]
    mol = AtomicSystem(apos=pos.copy(), atypes=np.zeros(len(types), dtype=np.int32), enames=enames, qs=qs.copy())
    mol.atom_types_mmff = list(types)
    mol.bonds = np.array(bonds, dtype=np.int32)
    if lvec is not None: mol.lvec = np.asarray(lvec, dtype=np.float32)   # toMMFFsp3_loc copies mol.lvec -> mm.lvec (setting mm.lvec directly is overwritten)
    bconfig, eptypes = load_epair_bundle()   # load+validate BEFORE any topology construction (review: bundle is the source of Lepairs/model settings)
    mm = MMFF_pyocl(bTorsion=False, verbosity=verbosity)
    mm.nPBC = tuple(int(v) for v in nPBC)
    # NO capping_atoms hack: default {'H'} + epair_node_exemption inside toMMFFsp3_loc_PN (G2.1)
    mm.toMMFFsp3_loc_PN(mol=mol, atom_types=atom_types, Lepair=float(bconfig['Lepairs']))
    mm.make_back_neighs(b_cap_neighs=False)
    type_of_atom       = lambda ia:   types[int(mm.atom2orig[ia])]
    epair_type_of_host = lambda host: types[int(mm.atom2orig[host])]
    apply_epair_bundle(mm, type_of_atom, epair_type_of_host, eptypes, atom_types, config=bconfig)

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


# ---------------------------------------------------------------------------
# #48 scale geometries (Paolo-typed). See doc/Tasks/HbondEpair/done/scale_systems_prep.md
# ---------------------------------------------------------------------------

SCALE_DIR = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Paolos_Data', 'mol_xyzs_scale')

def paolo_type_to_element(t):
    """Map Paolo subtype (C_2, H8, O4, N7, …) → bare element for Jmol. SSOT: pyBall.elements.to_element_symbol."""
    from pyBall.elements import to_element_symbol
    return to_element_symbol(t)


def write_paolo_xyz(path, types, pos, qs, comment='', lvec=None):
    """Paolo mol_xyzs style: N / comment-or-lvs / type x y z q."""
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    n = len(types)
    with open(path, 'w') as f:
        f.write(f'{n}\n')
        if lvec is not None:
            a, b, c = lvec
            f.write(f'lvs {a[0]:.6f} {a[1]:.6f} {a[2]:.6f}  {b[0]:.6f} {b[1]:.6f} {b[2]:.6f}  {c[0]:.6f} {c[1]:.6f} {c[2]:.6f}  {comment}\n')
        else:
            f.write(f'{comment}\n' if comment else '\n')
        for t, p, q in zip(types, pos, qs):
            f.write(f'{t:<6s} {p[0]:15.9f} {p[1]:15.9f} {p[2]:15.9f} {q:12.6f}\n')
    return path


def write_elem_xyz(path, types, pos, qs=None, comment='', lvec=None):
    """Jmol-friendly: bare elements H/C/N/O only (no Paolo subtypes, no charges required)."""
    os.makedirs(os.path.dirname(path) or '.', exist_ok=True)
    n = len(types)
    with open(path, 'w') as f:
        f.write(f'{n}\n')
        if lvec is not None:
            a, b, c = lvec
            f.write(f'{a[0]:.4f} {a[1]:.4f} {a[2]:.4f} {b[0]:.4f} {b[1]:.4f} {b[2]:.4f} {c[0]:.4f} {c[1]:.4f} {c[2]:.4f} {comment}\n')
        else:
            f.write(f'{comment}\n' if comment else 'elem-only for Jmol\n')
        for i, (t, p) in enumerate(zip(types, pos)):
            el = paolo_type_to_element(t)
            if qs is not None:
                f.write(f'{el:2s} {p[0]:15.8f} {p[1]:15.8f} {p[2]:15.8f} {float(qs[i]):10.5f}\n')
            else:
                f.write(f'{el:2s} {p[0]:15.8f} {p[1]:15.8f} {p[2]:15.8f}\n')
    return path


def make_diacid_fragment(n_ch2):
    """HOOC–(CH₂)ₙ–COOH all-trans along +x. Types from HCOOH ends + C_3/H_ linker.
    Charges: HCOOH RESP on carboxyls; CH₂ near-neutral (C −0.18, H +0.09) then shift to net 0.
    Returns fragment dict + recommended PBC a-length for head–tail H-bond (~1.8 Å gap)."""
    # HCOOH reference charges (Paolo mol_xyzs/HCOOH.xyz)
    qO4, qC2, qO2, qH8 = -0.44981, 0.49816, -0.50172, 0.40179
    qCm, qHm = -0.18, 0.09
    types, pos, qs, bonds = [], [], [], []
    def add(t, xyz, q):
        types.append(t); pos.append(np.asarray(xyz, dtype=np.float64)); qs.append(float(q)); return len(types) - 1
    # left carboxyl: C0 bonded to first methylene (or right carboxyl if n=0)
    # layout: O4=carbonyl up, O2-H8 down, chain along +x
    iC0 = add('C_2', [0.0, 0.0, 0.0], qC2)
    iO4 = add('O4',  [0.0, 1.20, 0.0], qO4)
    iO2 = add('O2',  [0.0, -1.30, 0.0], qO2)
    iH8 = add('H8',  [0.80, -1.85, 0.0], qH8)
    bonds += [(iC0, iO4), (iC0, iO2), (iO2, iH8)]
    prev = iC0
    x = 1.52
    for k in range(n_ch2):
        iC = add('C_3', [x, 0.0, 0.0], qCm)
        bonds.append((prev, iC))
        # staggered H's in ±y/±z
        sgn = 1.0 if (k % 2 == 0) else -1.0
        iHa = add('H_', [x, 0.89 * sgn, 0.63], qHm)
        iHb = add('H_', [x, 0.89 * sgn, -0.63], qHm)
        bonds += [(iC, iHa), (iC, iHb)]
        prev = iC; x += 1.54
    # right carboxyl (mirrored): carbonyl -y so acids face for PBC chain head-tail
    iC1 = add('C_2', [x, 0.0, 0.0], qC2)
    bonds.append((prev, iC1))
    iO4b = add('O4', [x, -1.20, 0.0], qO4)
    iO2b = add('O2', [x, 1.30, 0.0], qO2)
    iH8b = add('H8', [x - 0.80, 1.85, 0.0], qH8)  # H points back toward left image for PBC
    bonds += [(iC1, iO4b), (iC1, iO2b), (iO2b, iH8b)]
    pos = np.vstack(pos); qs = np.array(qs, dtype=np.float64)
    qs -= qs.mean()  # charge-balanced cell
    Lx = float(pos[:, 0].max() - pos[:, 0].min()) + 1.85  # H-bond gap across a
    Ly = Lz = 10.0
    return {
        'types': types, 'pos': pos, 'qs': qs, 'bonds': bonds,
        'enames': None, 'name': f'diacid_n{n_ch2}',
        'lvec': np.array([[Lx, 0, 0], [0, Ly, 0], [0, 0, Lz]], dtype=np.float64),
        'n_ch2': n_ch2,
    }


def make_xylitol_paolo(xyz_path=None):
    """Remap element-only xylitol XYZ → Paolo types C_3 / O2 / H8 (OH) / H_ (CH)."""
    if xyz_path is None:
        xyz_path = os.path.join(REPO_ROOT, 'cpp/common_resources/xyz/xylitol.xyz')
    lines = open(xyz_path).read().splitlines()
    n = int(lines[0].split()[0])
    elems, pos = [], []
    for L in lines[2:2 + n]:
        p = L.split(); elems.append(p[0]); pos.append([float(p[1]), float(p[2]), float(p[3])])
    pos = np.asarray(pos, dtype=np.float64)
    # connectivity by distance
    bonds = []
    for i in range(n):
        for j in range(i + 1, n):
            if np.linalg.norm(pos[i] - pos[j]) < 1.65: bonds.append((i, j))
    # O bonded only to C+H → O2; H bonded to O → H8; H bonded to C → H_; C → C_3
    neigh = [[] for _ in range(n)]
    for a, b in bonds:
        neigh[a].append(b); neigh[b].append(a)
    types, qs = [], []
    for i, e in enumerate(elems):
        if e == 'C':
            types.append('C_3'); qs.append(-0.10)
        elif e == 'O':
            types.append('O2'); qs.append(-0.50)
        elif e == 'H':
            if any(elems[j] == 'O' for j in neigh[i]):
                types.append('H8'); qs.append(0.40)
            else:
                types.append('H_'); qs.append(0.05)
        else:
            raise ValueError(f'xylitol unexpected element {e}')
    qs = np.array(qs, dtype=np.float64); qs -= qs.mean()
    return {'types': types, 'pos': pos, 'qs': qs, 'bonds': bonds, 'name': 'xylitol_paolo',
            'lvec': np.diag([25.0, 25.0, 25.0])}


def _load_elem_xyz_charges(path):
    """Load element XYZ: 'El x y z [q ...]' or Paolo-style. Returns elems, pos, qs."""
    lines = [L for L in open(path).read().splitlines() if L.strip()]
    n = int(lines[0].split()[0])
    # skip comment / lvs
    body = lines[2:2 + n] if len(lines) > 2 else lines[1:1 + n]
    if len(body) < n:
        # no comment line
        body = lines[1:1 + n]
    elems, pos, qs = [], [], []
    for L in body:
        p = L.split()
        elems.append(p[0].strip())
        pos.append([float(p[1]), float(p[2]), float(p[3])])
        qs.append(float(p[4]) if len(p) > 4 else 0.0)
    pos = np.asarray(pos, dtype=np.float64)
    qs = np.asarray(qs, dtype=np.float64)
    if len(elems) != n:
        raise ValueError(f'_load_elem_xyz_charges({path}): expected {n} atoms, got {len(elems)}')
    return elems, pos, qs


def _bonds_by_distance(pos, elems, cut=None):
    """Covalent bonds by element-pair distance cutoffs."""
    # Å cutoffs slightly above typical single bonds
    cuts = {('C','C'): 1.70, ('C','N'): 1.60, ('C','O'): 1.55, ('C','H'): 1.25,
            ('N','N'): 1.55, ('N','H'): 1.20, ('O','H'): 1.20, ('N','O'): 1.50}
    def cut_ij(a, b):
        key = tuple(sorted((a, b)))
        return cuts.get(key, 1.55 if 'H' not in key else 1.25)
    bonds = []
    n = len(pos)
    for i in range(n):
        for j in range(i + 1, n):
            rij = float(np.linalg.norm(pos[i] - pos[j]))
            if rij < cut_ij(elems[i], elems[j]):
                bonds.append((i, j))
    return bonds


def _assign_paolo_nucleobase_types(elems, pos, bonds):
    """Heuristic Paolo types for DNA/RNA base pairs from element connectivity.
    Fitted names: C_R/C_2/C_3, N3/N4/N7, O3/O4, H5/H6, H_.
    Caveat (review 2026-12-04): protonated vs unprotonated ring N still conflated as N3
    until Paolo ScanTypeMap; #30 planar-N deferred. Not a science gate."""
    n = len(elems)
    neigh = [[] for _ in range(n)]
    for a, b in bonds:
        neigh[a].append(b); neigh[b].append(a)
    types = [''] * n
    for i, e in enumerate(elems):
        nb = neigh[i]
        ne = [elems[j] for j in nb]
        if e == 'C':
            if len(nb) == 4:
                types[i] = 'C_3'   # tetrahedral (e.g. thymine methyl) — NOT C_R
            elif any(x == 'O' for x in ne) and sum(1 for x in ne if x == 'O') >= 1 and len(nb) == 3:
                types[i] = 'C_2'   # carbonyl carbon
            else:
                types[i] = 'C_R'   # ring / aromatic (3-coord)
        elif e == 'O':
            types[i] = 'O3' if len(nb) == 1 else 'O2'  # carbonyl vs hydroxy
        elif e == 'N':
            nH = sum(1 for x in ne if x == 'H')
            if nH >= 2:
                types[i] = 'N4'    # -NH2
            elif nH == 1:
                types[i] = 'N3'    # ring NH / donor (vs acceptor — same label until Paolo map)
            else:
                types[i] = 'N3'    # ring N acceptor
        elif e == 'H':
            if any(elems[j] == 'N' for j in nb):
                types[i] = 'H5'    # H-bond donor on N
            elif any(elems[j] == 'O' for j in nb):
                types[i] = 'H8'
            else:
                types[i] = 'H_'
        else:
            raise ValueError(f'nucleobase unexpected element {e} at atom {i}')
    if any(t == '' for t in types):
        raise RuntimeError('incomplete nucleobase typing')
    return types


def make_basepair_from_xyz(path, tag, lbox=20.0):
    """Load real base-pair XYZ (elements [+charges]), assign Paolo types, return fragment."""
    elems, pos, qs = _load_elem_xyz_charges(path)
    # normalize element symbols
    elems = [e[0].upper() + e[1:].lower() if len(e) > 1 else e.upper() for e in elems]
    bonds = _bonds_by_distance(pos, elems)
    if len(bonds) < len(elems) - 2:
        raise RuntimeError(f'{path}: only {len(bonds)} bonds for {len(elems)} atoms — geometry/cutoff broken')
    types = _assign_paolo_nucleobase_types(elems, pos, bonds)
    qs = qs.copy()
    if not np.any(np.abs(qs) > 1e-8):
        # no charges in file — assign rough defaults then neutralize
        for i, t in enumerate(types):
            qs[i] = {'C_2': 0.4, 'C_R': 0.1, 'O3': -0.45, 'O2': -0.5, 'N3': -0.4, 'N4': -0.5,
                     'H5': 0.3, 'H8': 0.35, 'H_': 0.05}.get(t, 0.0)
    qs -= qs.mean()
    return {'types': types, 'pos': pos, 'qs': qs, 'bonds': bonds, 'name': tag,
            'lvec': np.diag([lbox, lbox, lbox]), 'note': f'real geometry from {path}', 'source': path}


def make_basepair_CG():
    """Real G·C pair from repo XYZ (tests/tEFF/.../CG.xyz preferred; else guanine-cytosine.xyz)."""
    candidates = [
        os.path.join(REPO_ROOT, 'tests/tEFF/common_resources/xyz/CG.xyz'),
        os.path.join(REPO_ROOT, 'cpp/common_resources/xyz/CG.xyz'),
        os.path.join(REPO_ROOT, 'cpp/common_resources/xyz/guanine-cytosine.xyz'),
    ]
    for p in candidates:
        if os.path.isfile(p):
            return make_basepair_from_xyz(p, 'CG_pair', lbox=20.0)
    raise FileNotFoundError('make_basepair_CG: no CG.xyz / guanine-cytosine.xyz found in repo')


def make_basepair_AT():
    """Real A·T pair from adenine-thymine.xyz (or tests/blender/AT.xyz)."""
    candidates = [
        os.path.join(REPO_ROOT, 'cpp/common_resources/xyz/adenine-thymine.xyz'),
        os.path.join(REPO_ROOT, 'tests/blender/AT.xyz'),
        os.path.join(REPO_ROOT, 'tests/dftb/inputs/AT.xyz'),
    ]
    for p in candidates:
        if os.path.isfile(p):
            return make_basepair_from_xyz(p, 'AT_pair', lbox=20.0)
    raise FileNotFoundError('make_basepair_AT: no adenine-thymine.xyz / AT.xyz found')


def prepare_scale_geometries(outdir=None, diacid_ns=(2, 4, 8, 16)):
    """Write all #48 scale XYZ into mol_xyzs_scale/ (Paolo types) and jmol/ (bare elements)."""
    outdir = outdir or SCALE_DIR
    jmol = os.path.join(outdir, 'jmol')
    os.makedirs(outdir, exist_ok=True); os.makedirs(jmol, exist_ok=True)
    written = []
    def both(tag, fr, nPBC, comment):
        path = os.path.join(outdir, f'{tag}.xyz')
        write_paolo_xyz(path, fr['types'], fr['pos'], fr['qs'], comment=comment, lvec=fr['lvec'])
        pe = os.path.join(jmol, f'{tag}_elem.xyz')
        write_elem_xyz(pe, fr['types'], fr['pos'], qs=fr['qs'], comment=comment + ' [elem]', lvec=fr['lvec'])
        written.append((tag, path, {'n_real': len(fr['types']), 'lvec': fr['lvec'], 'nPBC': nPBC, 'elem': pe}))
    for n in diacid_ns:
        fr = make_diacid_fragment(n)
        both(f'diacid_n{n}', fr, (1, 0, 0), f'HOOC-(CH2){n}-COOH scale')
    xy = make_xylitol_paolo()
    both('xylitol_paolo', xy, (0, 0, 0), 'xylitol Paolo remap')
    for maker, tag in ((make_basepair_CG, 'CG_pair'), (make_basepair_AT, 'AT_pair')):
        fr = maker()
        both(tag, fr, (0, 0, 0), fr.get('note', tag))
    return written


def connected_components(n, bonds):
    """Return frag_of[i] = component id from undirected bonds. Fail loud if any atom is isolated from a multi-atom graph incorrectly — isolates get their own id."""
    adj = [[] for _ in range(n)]
    for a, b in bonds:
        a = int(a); b = int(b)
        if not (0 <= a < n and 0 <= b < n):
            raise ValueError(f'connected_components: bond ({a},{b}) out of range n={n}')
        adj[a].append(b); adj[b].append(a)
    frag_of = [-1] * n; nf = 0
    for i in range(n):
        if frag_of[i] >= 0: continue
        stack = [i]
        while stack:
            u = stack.pop()
            if frag_of[u] >= 0: continue
            frag_of[u] = nf
            stack.extend(adj[u])
        nf += 1
    return frag_of, nf


def build_from_fragment(fr, atom_types, verbosity=0):
    """Build PN system from an in-memory fragment dict (types/pos/qs/bonds).
    frag_of from bond connected components (base pairs → 2 frags)."""
    types, pos, qs, bonds = fr['types'], fr['pos'], fr['qs'], fr['bonds']
    frag_of, nfrag = connected_components(len(types), bonds)
    mm, info = build_system(types, pos, qs, bonds, atom_types, frag_of=frag_of, verbosity=verbosity)
    info['bonds_input'] = bonds
    info['lvec'] = fr.get('lvec')
    info['name'] = fr.get('name', 'frag')
    info['nfrag'] = nfrag
    return mm, info


def frag_builder_sets(mm, info):
    """Builder-index sets per input fragment + their epair dummies. Requires info['frag_of']."""
    frag_of = info.get('frag_of')
    if frag_of is None:
        raise ValueError('frag_builder_sets: info lacks frag_of')
    idum0 = int(info['idum0']); ndum = int(info['ndum'])
    a2o = np.asarray(mm.atom2orig, dtype=np.int32)
    nfrag = int(max(frag_of)) + 1 if frag_of else 1
    real = [set() for _ in range(nfrag)]
    for ib in range(idum0):
        real[int(frag_of[int(a2o[ib])])].add(ib)
    dums = [[] for _ in range(nfrag)]
    for idum in range(ndum):
        host = int(mm.epairHost[idum])
        dums[int(frag_of[int(a2o[host])])].append(idum)
    return real, dums


def com_of(apos, idxs):
    idxs = list(idxs)
    if not idxs: raise ValueError('com_of: empty index set')
    return np.asarray(apos, dtype=np.float64)[idxs, :3].mean(axis=0)


def translate_frag(apos, idum0, real_idxs, dum_idxs, delta):
    """In-place translate real builder atoms + their epair sites by delta (Å)."""
    d = np.asarray(delta, dtype=np.float32)
    for ib in real_idxs: apos[ib, :3] += d
    for idum in dum_idxs: apos[idum0 + idum, :3] += d


def pin_atom_nearest_com(apos, real_idxs, types, atom_types, a2o, prefer_heavy=True):
    """Pick builder index in real_idxs nearest COM (prefer non-H). Returns (ib, xyz)."""
    idxs = list(real_idxs)
    com = com_of(apos, idxs)
    cands = idxs
    if prefer_heavy:
        heavy = [ib for ib in idxs if atom_types[types[int(a2o[ib])]].element_name.strip('_') != 'H']
        if heavy: cands = heavy
    ib = min(cands, key=lambda i: float(np.linalg.norm(apos[i, :3].astype(np.float64) - com)))
    return ib, apos[ib, :3].astype(np.float64).copy()
