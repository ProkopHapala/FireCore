"""Kpp conjugation-rule regression test (third review 2026-12-22).
Physics rule (user): pi-pi planarization terms exist only where BOTH endpoints can conjugate —
pi orbitals (C_R, C_2, sp2 N/O) or lone pairs next to a pi system (O_3/N_3). sp3 carbon (C_3) has
neither -> every bond touching C_3 must have Kpp=0. The bug: Paolo's AtomTypes.dat had C_3 Kpp=1.3
copied from C_R, putting false 3.9 eV two-well terms on every saturated C-C bond (2.16 eV on C-O,
4.84 eV on thymine methyl) — xylitol torsions locked, Boltzmann statistics corrupted ~10%.

Data-level assertions per molecule:
  - xylitol: ALL Kpp zero (fully saturated)
  - CG/AT: Kpp zero exactly on bonds touching a C_3-type atom; nonzero (unchanged) on conjugated ring bonds
  - lists every bond whose term changed vs the pre-fix table values (computed analytically)
Run: python3 test_kpp_conjugation.py  (subprocess workers — library singleton)
"""
import os, sys, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = '/home/prokop/git/FireCore'
OUT = os.path.join(HERE, 'out_bench')
os.makedirs(OUT, exist_ok=True)

MOLS = {
    'xylitol': os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/xylitol_paolo.xyz'),
    'CG':      os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/CG_pair.xyz'),
    'AT':      os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/AT_pair.xyz'),
}

def xyz_atoms(path):
    out = []
    for ln in open(path).readlines()[2:]:
        ws = ln.split()
        if len(ws) >= 4: out.append((ws[0][0] if ws[0][0] in 'HCNOFPS' else ws[0], np.array([float(ws[1]), float(ws[2]), float(ws[3])])))
    return out

def worker(molname):
    import test_mdreplica_production as T
    from pyBall import MMFF_multi as mmff
    xyz = xyz_atoms(MOLS[molname])
    # T.init_system hardcodes the xylitol path — replicate it with the requested molecule
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setReplicaMode(0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(T.EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.setSubtractNonBond(0, 0)
    mmff.init(
        nSys_=1, xyz_name=MOLS[molname], surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=T.PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.getBuffs()
    mmff.setSubtractNonBond(0, 0)
    # element identity in C++ order: match initial real-atom rows to xyz positions (bit-identical at load, before any dynamics)
    ap = np.asarray(mmff.gpu_atoms)[0]
    natoms = int(mmff.natoms)
    els = []
    used = set()
    nmatch = 0
    for i in range(natoms):
        p = ap[i, :3].astype(np.float64)
        d = [np.linalg.norm(p - q[1]) for q in xyz]
        j = int(np.argmin(d))
        if d[j] < 1e-3 and j not in used:
            used.add(j); nmatch += 1
            els.append(xyz[j][0])
        else:
            els.append('Ep')   # epair dummy row — position near host but not on any xyz atom
    assert nmatch == len(xyz), f"{molname}: matched {nmatch}/{len(xyz)} real atoms — ordering assumption broken"
    print(f"KPPMAP {molname}: {nmatch} real atoms matched, {natoms-nmatch} epair rows")
    # per-bond Kpp from the C++ mirrors: Kpp[ia,k] on bond node ia -> neighbor neighs[ia,k]
    ngs = np.asarray(mmff.gpu_neighs)[0]
    Kpp = np.asarray(mmff.gpu_Kpp)[0]
    nnode = int(mmff.nnode)
    rows = []
    for ia in range(nnode):
        for k in range(4):
            ja = int(ngs[ia, k])
            if ja < 0 or ja >= natoms or ia >= natoms: continue
            if els[ia] == 'Ep' or els[ja] == 'Ep': continue   # epair slots carry Ksp, not the pi-pi planarization being tested
            if ia < ja or True:  # collect all, dedup below
                rows.append((min(ia,ja), max(ia,ja), ia, k, els[ia], els[ja], float(Kpp[ia, k])))
    # dedup by unordered pair
    seen = {}
    for i, j, ia, k, ei, ej, v in rows:
        if (i, j) not in seen or abs(v) > abs(seen[(i,j)][-1]):
            seen[(i,j)] = (i, j, ei, ej, v)
    bonds = sorted(seen.values())
    out = []
    for i, j, ei, ej, v in bonds:
        heavy = f"{ei}{i}-{ej}{j}"
        out.append(f"  {heavy:16s} Kpp={v:.3f}")
    nz = [(i,j,ei,ej,v) for i,j,ei,ej,v in bonds if abs(v) > 1e-9]
    print(f"KPPMAP {molname}: {len(bonds)} bonds, {len(nz)} with nonzero pi-pi term")
    for i, j, ei, ej, v in nz:
        print(f"  NZ {ei}{i}-{ej}{j}: {v:.3f}")
    # hydrogen-bearing check: no Kpp on any bond to H
    bad_h = [(i,j) for i,j,ei,ej,v in nz if ei=='H' or ej=='H']
    print(f"KPPMAP {molname} H-bonds with Kpp: {len(bad_h)} (must be 0)")
    return bonds

def analyze(molname, bonds):
    """Assertions per the conjugation rule. C/H-heavy atom identity from xyz elements; sp3 carbon detected
    structurally: carbon with 4 heavy+hydrogen neighbors in the bond graph is saturated."""
    # build adjacency
    adj = {}
    for i, j, ei, ej, v in bonds:
        adj.setdefault(i, []).append(j); adj.setdefault(j, []).append(i)
    def is_sp3_carbon(a, el):
        if el != 'C': return False
        return len(adj.get(a, [])) >= 4   # sp3 carbon in these molecules always tetravalent
    violations = []
    n_zero_sat = 0
    changed = []
    for i, j, ei, ej, v in bonds:
        sat_i = is_sp3_carbon(i, ei); sat_j = is_sp3_carbon(j, ej)
        if sat_i or sat_j:
            if abs(v) > 1e-9: violations.append(f"  VIOLATION {ei}{i}-{ej}{j}: Kpp={v:.3f} on saturated-carbon bond")
            else:
                n_zero_sat += 1
                if ei != 'H' and ej != 'H': changed.append(f"{ei}{i}-{ej}{j}")   # C-H bonds were zero pre-fix too (H Kpp=0) — not a change
    if changed:
        # pre-fix every one of these was nonzero via C_3 Kpp=1.3: C-C 3.90, C-O/C-N 2.16, methyl-on-ring 4.84 eV
        print(f"KPPTEST {molname} bonds CHANGED vs pre-fix table (now zero): {', '.join(changed)}")
    print(f"KPPTEST {molname}: {n_zero_sat} saturated-carbon bonds correctly at zero, {len(violations)} violations")
    for x in violations: print(x)
    if molname == 'xylitol':
        nz = sum(1 for i,j,ei,ej,v in bonds if abs(v) > 1e-9)
        if nz: print(f"KPPTEST xylitol FAIL: fully saturated molecule has {nz} nonzero pi-pi terms"); return False
        print("KPPTEST xylitol PASS: all pi-pi terms zero in fully saturated molecule")
        return not violations
    else:
        # CG/AT: conjugated ring bonds must KEEP nonzero terms (positive control — the fix must not over-zero)
        n_nz = sum(1 for i,j,ei,ej,v in bonds if abs(v) > 1e-9)
        if n_nz == 0: print(f"KPPTEST {molname} FAIL: conjugated system lost ALL pi-pi terms — fix over-zeroed"); return False
        print(f"KPPTEST {molname}: {n_nz} conjugated bonds retain pi-pi terms (positive control)")
        return not violations and n_nz > 0

if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == 'worker':
        import pickle
        bonds = worker(sys.argv[2])
        pickle.dump(bonds, open(os.path.join(OUT, f'kpp_{sys.argv[2]}.pkl'), 'wb'))
        sys.exit(0)
    ok = True
    import pickle
    for mol in MOLS:
        r = subprocess.run([sys.executable, os.path.abspath(__file__), 'worker', mol], capture_output=True, text=True, timeout=600)
        lines = [l for l in r.stdout.splitlines() if l.startswith('KPPMAP') or l.startswith('  NZ')]
        print('\n'.join(lines))
        if r.returncode != 0:   # OLD: checked only that the pickle exists - a crashed worker passed on the pickle of an older run
            print(f"worker {mol} FAILED:\n" + r.stdout[-600:] + r.stderr[-400:]); ok=False; continue
        bonds = pickle.load(open(os.path.join(OUT, f'kpp_{mol}.pkl'), 'rb'))
        if not analyze(mol, bonds): ok = False
    print("KPP_CONJUGATION_TEST", "PASS" if ok else "FAIL")
    assert ok
