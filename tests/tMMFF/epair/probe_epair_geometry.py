"""Compare production epair placement vs fitREQH reference placement for the
z00 x0=2.0 scan frame, and evaluate the SR3 epair channel both ways in numpy.
Isolates geometry/placement differences from kernel implementation differences.
"""
import os, sys
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
sys.path.insert(0, this_dir)

from eval_scan_H2O import parse_scan, SCAN, ETYPE
from pyBall.AtomicSystem import AtomicSystem
from pyBall.OCL.MMFF import MMFF as MMFF_pyocl
from paolo_sr import load_paolo_params, apply_paolo_sr_params, load_paolo_atom_types

# ---- reference epair positions (extracted from fitREQH getSampleGeom, x0=2.0 z00) ----
REF = {  # label: position
    'accO':    ( 0.000,  0.000,  0.000),
    'accH1':   (-0.605, -0.757,  0.000),
    'accH2':   (-0.605,  0.757,  0.000),
    'accLP1':  ( 0.693,  0.000, -0.980),   # lone pair 1, host accO
    'accLP2':  ( 0.693,  0.000,  0.980),   # lone pair 2, host accO
    'donO':    ( 2.969,  0.000,  0.000),
    'donH1':   ( 2.000,  0.000,  0.000),   # H-bond donor hydrogen
    'donH2':   ( 3.182,  0.945,  0.000),
    'donLP1':  ( 3.401, -0.541, -0.980),
    'donLP2':  ( 3.401, -0.541,  0.980),
    'accSig1': (-1.354, -1.694,  0.000),   # sigma holes
    'accSig2': (-1.354,  1.694,  0.000),
    'donSig1': ( 0.800, -0.000,  0.000),   # sigma hole of the H-bond donor H!
    'donSig2': ( 3.447,  2.115,  0.000),
}

# Paolo params (water): epair radii/amplitudes, real Hb
E_O3 = dict(R=0.595195513569, H=-1.47201916372)
E_HO = dict(R=0.91880454975,  H=+0.10173302848)
Hb_O = -0.9504; Hb_H = +0.1751
SRcut = 4.0

def sr3(r, H, R0):
    """Reference SR3 energy: H*sech(r/R0)*smooth(r/SRcut), zero beyond SRcut."""
    if r >= SRcut: return 0.0
    x = r / SRcut
    smooth = 1.0 - 3.0*x*x + 2.0*x*x*x
    u = r / R0
    ep = np.exp(u); em = 1.0/ep
    s = 1.0/(ep+em)
    return H * 2.0*s*smooth

def epair_channel(geo):
    """Sum SR3 epair-real energies over all intermolecular pairs for a geometry dict.
    Acceptor = first molecule, donor = second. Pairs: {accLP,accSig} x {donO,donH} + {donLP,donSig} x {accO,accH}."""
    acc_ep = [('accLP1',E_O3), ('accLP2',E_O3), ('accSig1',E_HO), ('accSig2',E_HO)]
    don_ep = [('donLP1',E_O3), ('donLP2',E_O3), ('donSig1',E_HO), ('donSig2',E_HO)]
    acc_real = [('accO',Hb_O), ('accH1',Hb_H), ('accH2',Hb_H)]
    don_real = [('donO',Hb_O), ('donH1',Hb_H), ('donH2',Hb_H)]
    E = 0.0; rows = []
    for en, ep in acc_ep:
        for rn, hb in don_real:
            r = np.linalg.norm(np.array(geo[en]) - np.array(geo[rn]))
            H = ep['H']*hb
            e = sr3(r, H, ep['R'])
            E += e; rows.append((en, rn, r, H, e))
    for en, ep in don_ep:
        for rn, hb in acc_real:
            r = np.linalg.norm(np.array(geo[en]) - np.array(geo[rn]))
            H = ep['H']*hb
            e = sr3(r, H, ep['R'])
            E += e; rows.append((en, rn, r, H, e))
    return E, rows

print("=" * 70, flush=True)
print("probe_epair_geometry: reference vs production epair placement, x0=2.0 z00", flush=True)
print("=" * 70, flush=True)

# ---- 1. verify numpy SR3 reproduction of the reference channel total ----
Eref_ep, rows = epair_channel(REF)
print(f"\nreference geometry: Epairs numpy = {Eref_ep:+.5f} eV (harness gave -0.06891)", flush=True)
for en, rn, r, H, e in sorted(rows, key=lambda t: t[4]):
    if abs(e) > 1e-4:
        print(f"  {en:8s}-{rn:6s} r={r:5.2f} H={H:+.3f} E={e:+.5f}", flush=True)

# ---- 2. production build, same frame ----
frames = parse_scan(SCAN)
ifr = min(range(len(frames)), key=lambda k: abs(frames[k][0] - 2.0))
xb, eb, posb, typesb, qsb = frames[len(frames) // 2]
x0f, ef, posf, typesf, qsf = frames[ifr]
print(f"\nproduction frame: x0={x0f}", flush=True)
types2 = [ETYPE[t] for t in typesb]
repo_root = os.path.abspath(os.path.join(this_dir, "../../.."))
paolo_at = load_paolo_atom_types(repo_root)
enames = [paolo_at[t].element_name for t in types2]
mol = AtomicSystem(apos=posb.copy(), atypes=np.zeros(6, dtype=np.int32), enames=enames, qs=qsb.copy())
mol.atom_types_mmff = types2
mol.bonds = np.array([[0, 1], [0, 2], [3, 4], [3, 5]], dtype=np.int32)
mm = MMFF_pyocl(bTorsion=False, verbosity=0)
mm.nPBC = (0, 0, 0)
mm.capping_atoms = set()
mm.toMMFFsp3_loc_PN(mol=mol, atom_types=paolo_at)
mm.make_back_neighs(b_cap_neighs=False)
natoms = int(mm.natoms); nvecs = int(mm.nvecs); idum0 = int(mm.idum0); ndum = int(mm.ndum)

donor_builder = set(int(mm.orig2atom[o]) for o in (3, 4, 5))
donor_dums = [i for i in range(ndum) if int(mm.epairHost[i]) in donor_builder]
delta = posf[3] - posb[3]
apos = mm.apos.copy()
for ib in donor_builder:  apos[ib, :3] += delta.astype(np.float32)
for i in donor_dums:      apos[idum0 + i, :3] += delta.astype(np.float32)

print(f"\nproduction positions (builder order, natoms={natoms} ndum={ndum}):", flush=True)
print(f"{'ia':>3} {'orig':>4} {'host':>4}  pos", flush=True)
for ia in range(nvecs):
    if ia < natoms:
        io = int(mm.atom2orig[ia])
        print(f"{ia:3d} {io:4d} {'--':>4}  ({apos[ia,0]:7.3f},{apos[ia,1]:7.3f},{apos[ia,2]:7.3f}) real", flush=True)
    elif ia >= idum0 and ia < idum0+ndum:
        i = ia - idum0
        h = int(mm.epairHost[i])
        ho = int(mm.atom2orig[h])
        print(f"{ia:3d} {'--':>4} {ho:4d}  ({apos[ia,0]:7.3f},{apos[ia,1]:7.3f},{apos[ia,2]:7.3f}) epair", flush=True)

print("\nreference epair positions for comparison:", flush=True)
for k in ('accLP1','accLP2','donLP1','donLP2','donSig1'):
    print(f"  {k:8s} ({REF[k][0]:7.3f},{REF[k][1]:7.3f},{REF[k][2]:7.3f})", flush=True)
print("DONE", flush=True)
