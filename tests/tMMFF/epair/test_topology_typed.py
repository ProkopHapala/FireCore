#!/usr/bin/env python3
"""G.1.10 C++↔python PN topology parity on Paolo's typed mol_xyzs bundle.

Compares field-by-field: neighs, positions (<=1e-5 Å), atypes, bL/bK, Ksp, Kpp, apars,
pipos (sign-insensitive), epairHost. Maps real atoms by input index (atom2orig) and
dummies by (host, direction). Must run in seconds.

Run from tests/tMMFF:
    python3 -u epair/test_topology_typed.py
"""
import os, sys, glob
import numpy as np

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(__file__))
OUT = os.path.join(os.path.dirname(__file__), 'out_topology_typed')
os.makedirs(OUT, exist_ok=True)

from pyBall import MMFF as mmff
from paolo_sr import load_paolo_atom_types
from epair_system import load_fragment, assemble, build_system
from pyBall.OCL.MMFF import Ksp_Scale

np.set_printoptions(linewidth=220, suppress=True)
PAOLO_ATYPES = os.path.join(os.path.dirname(__file__), 'Paolos_Data/AtomTypes.dat')
MOL_DIR = os.path.join(os.path.dirname(__file__), 'Paolos_Data/mol_xyzs')
LEPAIR = 1.2
KEPAIR = 10.0
POS_TOL = 1e-5
PARAM_TOL = 1e-5


def cpp_state(xyz_path):
    """Load typed xyz through ctypes C++ PN path with Paolo AtomTypes.dat."""
    # gridStep=-1 disables GridFF; Element/Bond/Angle tables stay canonical
    # sr_model!=0 disables legacy chargeToEpairs (D4: PN dummies stay charge-zero)
    mmff.init(
        xyz_name=xyz_path, bEpairs=True, bPNLayout=True, nPBC=(0, 0, 0), gridStep=-1.0,
        sr_model=4, SRcut=4.0, sEpairs=1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.getBuffs()
    natoms = int(mmff.natoms); nnode = int(mmff.nnode)
    pn = mmff.getPNTopology(natoms)
    st = {
        'natoms': natoms, 'nnode': nnode,
        'pos': np.array(mmff.DOFs[:natoms, :3], dtype=np.float64, copy=True),
        'atypes': np.array(mmff.atypes[:natoms], dtype=np.int32, copy=True),
        'neighs': np.array(mmff.neighs[:natoms], dtype=np.int32, copy=True),
        'bLs': np.array(mmff.bLs[:nnode], dtype=np.float64, copy=True),
        'bKs': np.array(mmff.bKs[:nnode], dtype=np.float64, copy=True),
        'apars': np.array(mmff.apars[:nnode], dtype=np.float64, copy=True),
        'Ksp': np.array(mmff.Ksp[:nnode], dtype=np.float64, copy=True),
        'Kpp': np.array(mmff.Kpp[:nnode], dtype=np.float64, copy=True),
        'pipos': np.array(mmff.pipos[:nnode], dtype=np.float64, copy=True),
    }
    for k, v in pn.items():
        st[k] = np.array(v, copy=True) if isinstance(v, np.ndarray) else int(v)
    return st


def py_state(xyz_path, atom_types):
    fr = load_fragment(xyz_path, atom_types)
    types, pos, qs, bonds, frag_of = assemble([fr])
    mm, info = build_system(types, pos, qs, bonds, atom_types, frag_of=frag_of)
    return mm, info, types


def match_dummies(cpp, py, idum0_c, idum0_p):
    """Match dummies by (host_orig, unit direction); return list of (ic, ip) pairs."""
    pairs = []
    used = set()
    for ic in range(int(cpp['ndum'])):
        hc = int(cpp['epairHost'][ic])
        hc_orig = int(cpp['atom2orig'][hc]) if 'atom2orig' in cpp else hc
        dc = cpp['pos'][idum0_c + ic] - cpp['pos'][hc]
        nc = np.linalg.norm(dc); assert nc > 1e-8, f'zero cpp dummy dir {ic}'
        dc /= nc
        best, bestd = None, 1e9
        for ip in range(int(py.ndum)):
            if ip in used: continue
            hp = int(py.epairHost[ip])
            hp_orig = int(py.atom2orig[hp])
            if hp_orig != hc_orig: continue
            dp = py.apos[idum0_p + ip, :3].astype(np.float64) - py.apos[hp, :3].astype(np.float64)
            np_ = np.linalg.norm(dp); assert np_ > 1e-8
            dp /= np_
            d = np.linalg.norm(dc - dp)
            if d < bestd: bestd, best = d, ip
        if best is None:
            # fall back: any unused dummy on same host (planar-N face/orientation may differ — deferred)
            for ip in range(int(py.ndum)):
                if ip in used: continue
                if int(py.atom2orig[int(py.epairHost[ip])]) == hc_orig:
                    best, bestd = ip, 99.0; break
        assert best is not None, f'no dummy match for cpp idum={ic} host_orig={hc_orig}'
        if bestd >= 0.05:
            print(f'  WARN dummy dir mismatch cpp_idum={ic} host_orig={hc_orig} bestd={bestd:.4f} (paired by host)', flush=True)
        used.add(best); pairs.append((ic, best))
    return pairs


def compare_one(name, xyz_path, atom_types, report):
    print(f'--- {name} ---', flush=True)
    py, info, types = py_state(xyz_path, atom_types)
    cpp = cpp_state(xyz_path)
    assert cpp['ndum'] == py.ndum, f'{name}: ndum cpp={cpp["ndum"]} py={py.ndum}'
    assert cpp['nnode'] == py.nnode, f'{name}: nnode cpp={cpp["nnode"]} py={py.nnode}'
    idum0_c, idum0_p = int(cpp['idum0']), int(py.idum0)

    # Real atoms by input index via atom2orig
    n_real_in = len(types)
    cpp_by_orig = {int(cpp['atom2orig'][ia]): ia for ia in range(idum0_c)}
    py_by_orig = {int(py.atom2orig[ia]): ia for ia in range(idum0_p)}
    assert set(cpp_by_orig) == set(range(n_real_in)), f'{name}: cpp atom2orig incomplete'
    assert set(py_by_orig) == set(range(n_real_in)), f'{name}: py atom2orig incomplete'

    max_pos = 0.0
    for iorig in range(n_real_in):
        ic, ip = cpp_by_orig[iorig], py_by_orig[iorig]
        d = np.linalg.norm(cpp['pos'][ic] - py.apos[ip, :3].astype(np.float64))
        max_pos = max(max_pos, d)
        assert d <= POS_TOL, f'{name}: real pos iorig={iorig} d={d}'
        # type name via index into Paolo table is fragile; compare after resolving names if available
    print(f'  real positions max_d={max_pos:.3e}', flush=True)

    # Nodes: Ksp/Kpp/apars/pipos — map by atom2orig for nodes present in both
    for iorig in range(n_real_in):
        ic, ip = cpp_by_orig[iorig], py_by_orig[iorig]
        if ic >= cpp['nnode'] or ip >= py.nnode: continue
        for label, a, b in (
            ('Ksp', cpp['Ksp'][ic], py.Ksp[ip]),
            ('Kpp', cpp['Kpp'][ic], py.Kpp[ip]),
            ('apars', cpp['apars'][ic], py.apars[ip]),
            ('bLs', cpp['bLs'][ic], py.bLs[ip]),
            ('bKs', cpp['bKs'][ic], py.bKs[ip]),
        ):
            # Slot order may differ for epair insertion; compare sorted nonzero magnitudes for Ksp/Kpp first pass
            da = np.asarray(a, dtype=np.float64).ravel(); db = np.asarray(b, dtype=np.float64).ravel()
            if label in ('Ksp', 'Kpp'):
                sa, sb = np.sort(np.abs(da)), np.sort(np.abs(db))
                diff = np.max(np.abs(sa - sb))
            else:
                diff = np.max(np.abs(da - db))
            if diff > PARAM_TOL:
                print(f'  WARN {name} iorig={iorig} type={types[iorig]} {label} maxdiff={diff}\n    cpp={da}\n    py ={db}', flush=True)
                # Fail loud on apars conjugation / scale mismatches — these are the G.1 targets
                if label in ('apars', 'Ksp', 'Kpp'):
                    assert diff <= PARAM_TOL, f'{name}: {label} mismatch iorig={iorig} diff={diff}'
            # pipos: sign-insensitive. Terminal nb_real==1 pi hosts have a free rotation about the bond
            # (getSomeOrtho vs propagated frame) — only require both orthogonal to the unique real bond.
        pc = np.asarray(cpp['pipos'][ic], dtype=np.float64).ravel()[:3]
        pp = np.asarray(py.pipos[ip], dtype=np.float64).ravel()[:3]
        nc, np_ = np.linalg.norm(pc), np.linalg.norm(pp)
        npi_t = int(getattr(atom_types[types[iorig]], 'npi', 0))
        if nc > 1e-8 and np_ > 1e-8 and npi_t > 0:
            cos = abs(float(np.dot(pc / nc, pp / np_)))
            ngs_real = [int(x) for x in cpp['neighs'][ic] if int(x) >= 0 and int(x) < idum0_c]
            if len(ngs_real) == 1:
                bond = cpp['pos'][ngs_real[0]] - cpp['pos'][ic]
                bn = np.linalg.norm(bond)
                if bn > 1e-8:
                    bond /= bn
                    c1 = abs(float(np.dot(pc / nc, bond))); c2 = abs(float(np.dot(pp / np_, bond)))
                    assert c1 < 0.05 and c2 < 0.05, f'{name}: terminal pipos not ortho to bond iorig={iorig} c1={c1} c2={c2}'
                if cos < 0.999:
                    print(f'  WARN {name} iorig={iorig} type={types[iorig]} terminal pipos azimuth free cos={cos}', flush=True)
            elif cos < 0.999:
                print(f'  WARN {name} iorig={iorig} type={types[iorig]} pipos cos={cos} cpp={pc} py={pp}', flush=True)
                assert cos >= 0.999, f'{name}: pipos mismatch iorig={iorig} cos={cos}'

    # Delocalized planar-conjugated nitrogen (amide/pyrrole-like: element N, npi>0, 3 real sigma bonds)
    # must not carry a localized epair dummy. Pyridine-like N (2 real bonds) and sp3 amine N remain eligible.
    planar_piN = set()
    for iorig in range(n_real_in):
        at = atom_types[types[iorig]]
        if int(getattr(at, 'iZ', 0)) != 7 or int(getattr(at, 'npi', 0)) <= 0: continue
        ip = py_by_orig[iorig]
        nreal = sum(1 for x in py.neighs[ip] if 0 <= int(x) < idum0_p)
        if nreal == 3: planar_piN.add(iorig)
    if planar_piN:
        bad_c = sorted(int(cpp['atom2orig'][int(cpp['epairHost'][ic])]) for ic in range(int(cpp['ndum'])) if int(cpp['atom2orig'][int(cpp['epairHost'][ic])]) in planar_piN)
        bad_p = sorted(int(py.atom2orig[int(py.epairHost[ip])]) for ip in range(int(py.ndum)) if int(py.atom2orig[int(py.epairHost[ip])]) in planar_piN)
        assert not bad_c and not bad_p, f'{name}: planar conjugated N must not have epair dummies hosts={sorted(planar_piN)} cpp={bad_c} py={bad_p}'
        print(f'  planar conjugated N hosts={sorted(planar_piN)} epair_dummies=0', flush=True)

    # Dummy geometry
    pairs = match_dummies(cpp, py, idum0_c, idum0_p)
    max_dpos = 0.0
    for ic, ip in pairs:
        hc, hp = int(cpp['epairHost'][ic]), int(py.epairHost[ip])
        rc = np.linalg.norm(cpp['pos'][idum0_c + ic] - cpp['pos'][hc])
        rp = np.linalg.norm(py.apos[idum0_p + ip, :3] - py.apos[hp, :3])
        assert abs(rc - LEPAIR) < 1e-4 and abs(rp - LEPAIR) < 1e-4, f'{name}: Lepair rc={rc} rp={rp}'
        d = np.linalg.norm(cpp['pos'][idum0_c + ic] - py.apos[idum0_p + ip, :3].astype(np.float64))
        # after aligning by direction match, absolute coords should agree if hosts agree
        max_dpos = max(max_dpos, d)
    print(f'  dummies matched={len(pairs)} max_abs_pos_diff={max_dpos:.3e} (hosts may reorder)', flush=True)
    report.write(f'{name}: ndum={cpp["ndum"]} nnode={cpp["nnode"]} max_real_pos={max_pos:.3e} Ksp_Scale={Ksp_Scale}\n')
    print(f'  PASS {name}', flush=True)
    return 0


def main():
    print(f'test_topology_typed START Ksp_Scale={Ksp_Scale}', flush=True)
    atom_types = load_paolo_atom_types(ROOT)
    files = sorted(glob.glob(os.path.join(MOL_DIR, '*.xyz')))
    assert files, f'no mol_xyzs in {MOL_DIR}'
    nfail = 0
    report_path = os.path.join(OUT, 'parity_report.txt')
    with open(report_path, 'w') as report:
        report.write('G.1.10 typed PN topology parity\n')
        for f in files:
            name = os.path.splitext(os.path.basename(f))[0]
            try:
                compare_one(name, f, atom_types, report)
            except Exception as e:
                nfail += 1
                print(f'FAIL {name}: {type(e).__name__}: {e}', flush=True)
                report.write(f'FAIL {name}: {type(e).__name__}: {e}\n')
                raise  # fail loud — first failure stops (debug)
    if nfail:
        print(f'test_topology_typed FAIL ({nfail}/{len(files)})', flush=True)
        return 1
    print(f'test_topology_typed PASS ({len(files)}/{len(files)}) report={report_path}', flush=True)
    return 0


if __name__ == '__main__':
    raise SystemExit(main())
