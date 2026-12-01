"""Probe: does the bonded kernel apply angular force to a sigma-hole dummy?
Displaces one sigma hole off-axis by a controlled angle, evaluates forces through the
production GPU pipeline, compares with the numpy replication of evalAngleCosHalf.
"""
import os, sys
import numpy as np

this_dir = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.abspath(os.path.join(this_dir, "../../..")))
sys.path.insert(0, this_dir)

import pyopencl as cl
from pyBall.AtomicSystem import AtomicSystem
from pyBall.OCL.MMFF import MMFF as MMFF_pyocl
from pyBall.OCL.MolecularDynamics import MolecularDynamics
from paolo_sr import load_paolo_xyz, load_paolo_atom_types, load_paolo_params, apply_paolo_sr_params

print("probe_sigma_angle_force: starting", flush=True)
wtypes, wpos, wqs = load_paolo_xyz(os.path.join(this_dir, 'Paolos_Data/mol_xyzs/H2O.xyz'))
pos = np.vstack([wpos, wpos + np.array([5.0, 0.3, 0.1])])   # far apart: intermolecular forces small
types2 = wtypes + wtypes
qs = np.concatenate([wqs, wqs])
repo_root = os.path.abspath(os.path.join(this_dir, "../../.."))
paolo_at = load_paolo_atom_types(repo_root)
enames = [paolo_at[t].element_name for t in types2]
mol = AtomicSystem(apos=pos.copy(), atypes=np.zeros(6, dtype=np.int32), enames=enames, qs=qs.copy())
mol.atom_types_mmff = types2
mol.bonds = np.array([[0, 1], [0, 2], [3, 4], [3, 5]], dtype=np.int32)
mm = MMFF_pyocl(bTorsion=False, verbosity=0)
mm.nPBC = (0, 0, 0)
mm.capping_atoms = set()
mm.toMMFFsp3_loc_PN(mol=mol, atom_types=paolo_at)
mm.make_back_neighs(b_cap_neighs=False)
natoms = int(mm.natoms); nvecs = int(mm.nvecs); idum0 = int(mm.idum0); ndum = int(mm.ndum)

realH, ep = load_paolo_params()
apply_paolo_sr_params(mm, lambda ia: types2[int(mm.atom2orig[ia])], lambda h: types2[int(mm.atom2orig[h])], realH, ep)

md = MolecularDynamics(nloc=32, enable_nonbond=True)
md.realloc(mm, nSystems=1)
md.setup_kernels()
md.init_PN(sr_model=3, SRcut=4.0, sEpairs=1.0, mode='split', idum0=idum0, ndum=ndum, alphaMorse=1.6, Rdamp=0.0)

# pick sigma hole dummy 10 (idum0+4), host H1 (builder idx 1), grandparent O0 (idx 0)
idum_sig = idum0 + 4
host = int(mm.epairHost[4])
print(f"sigma dummy idx {idum_sig}, host H idx {host}, host neighs {mm.neighs[host]}", flush=True)

def evaluate(apos):
    mm.apos[:] = apos
    md.pack_system(0, mm)
    md.run_cleanForceMMFFf4()
    md.run_getMMFFf4()   # bonded only - no nonbondPN, isolate the angular/bonded forces
    if md.kernel_args_updateAtomsMMFFf4 is not None: md.run_updateAtomsMMFFf4()   # recoil forces are gathered onto atoms inside the update kernel (and written back to aforce)
    buf = np.empty((nvecs, 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    return buf.copy()

apos0 = mm.apos.copy()
# bond axis H->O and current sigma direction
pO = apos0[0, :3].astype(np.float64); pH = apos0[host, :3].astype(np.float64); pS = apos0[idum_sig, :3].astype(np.float64)
axis = (pS - pH); axis /= np.linalg.norm(axis)
bond = (pO - pH); bond /= np.linalg.norm(bond)
print(f"initial angle sigma-H-O: {np.degrees(np.arccos(np.dot(axis, bond))):.2f} deg (expect 180)", flush=True)

# force at exact construction (should be ~0 angular)
f0 = evaluate(apos0)
print(f"force on sigma at 180deg construction: |F|={np.linalg.norm(f0[idum_sig,:3]):.5f} (bonded only)", flush=True)

# rotate sigma direction by delta degrees around an arbitrary perpendicular axis
for delta in (5.0, 20.0):
    perp = np.cross(axis, [1.0, 0.0, 0.0])
    if np.linalg.norm(perp) < 0.1: perp = np.cross(axis, [0.0, 1.0, 0.0])
    perp /= np.linalg.norm(perp)
    th = np.radians(delta)
    rot = axis * np.cos(th) + perp * np.sin(th)
    apos1 = apos0.copy()
    apos1[idum_sig, :3] = (pH + rot * 1.2).astype(np.float32)
    # verify the angle
    newaxis = (apos1[idum_sig, :3].astype(np.float64) - pH); newaxis /= np.linalg.norm(newaxis)
    ang = np.degrees(np.arccos(np.dot(newaxis, bond)))
    f1 = evaluate(apos1)
    Fsig = f1[idum_sig, :3].astype(np.float64)
    # tangential direction (in the rotation plane, pointing back toward the bond axis)
    tang_back = -(perp)   # restoring direction: opposite to the displacement
    Ftang = np.dot(Fsig, tang_back)
    # numpy prediction: E = k(1-cos(d/2)), torque dE/dd = k/2 sin(d/2) — force at lever 1.2: F = torque/lever
    k = 24.0
    torque = k / 2 * np.sin(th / 2)
    Fpred = torque / 1.2
    print(f"delta={delta:5.1f}deg (measured ang {ang:.1f}): |F|={np.linalg.norm(Fsig):.4f} F_tangential_back={Ftang:+.4f}  numpy-pred={Fpred:+.4f} eV/A", flush=True)
print("DONE", flush=True)
