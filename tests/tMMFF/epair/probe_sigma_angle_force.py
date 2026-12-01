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
from paolo_sr import load_paolo_xyz, load_paolo_atom_types, load_epair_bundle, apply_epair_bundle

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

bconfig, eptypes = load_epair_bundle()
apply_epair_bundle(mm, lambda ia: types2[int(mm.atom2orig[ia])], lambda h: types2[int(mm.atom2orig[h])], eptypes, paolo_at)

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
    md.prg.getMMFFf4PN(md.queue, md.sz_node, md.sz_loc, *md.kernel_args_getMMFFf4PN)
    md.prg.finishForcesPN(md.queue, (nvecs, 1), None, *md.kernel_args_finishForcesPN)
    buf = np.empty((nvecs, 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    if not np.isfinite(buf).all():
        raise FloatingPointError("Nonfinite bonded energy or force in the PN angle probe")
    return buf

apos0 = mm.apos.copy()
# bond axis H->O and current sigma direction
pO = apos0[0, :3].astype(np.float64); pH = apos0[host, :3].astype(np.float64); pS = apos0[idum_sig, :3].astype(np.float64)
axis = (pS - pH); axis /= np.linalg.norm(axis)
bond = (pO - pH); bond /= np.linalg.norm(bond)
print(f"initial angle sigma-H-O: {np.degrees(np.arccos(np.clip(np.dot(axis, bond), -1, 1))):.2f} deg (expect 180)", flush=True)

axis = -bond  # use the actual relaxed-axis direction for the fixture
perp = np.cross(axis, [1.0, 0.0, 0.0])
if np.linalg.norm(perp) < 0.1: perp = np.cross(axis, [0.0, 1.0, 0.0])
perp /= np.linalg.norm(perp)

def at_angle(delta):
    apos = apos0.copy()
    apos[idum_sig, :3] = pH + 1.2 * (axis * np.cos(delta) + perp * np.sin(delta))
    return evaluate(apos)

baseline = at_angle(0.0)
np.testing.assert_allclose(baseline[idum_sig, :3], 0.0, atol=2e-5)
for deg in (0.01, 5.0, 20.0):
    delta = np.radians(deg)
    forces = at_angle(delta)
    tangent = -axis * np.sin(delta) + perp * np.cos(delta)
    torque = -1.2 * float(forces[idum_sig, :3] @ tangent)
    expected = 12.0 * np.sin(delta / 2.0)
    np.testing.assert_allclose(torque, expected, rtol=2e-3, atol=1e-5)
    h = 2e-4
    fd = (at_angle(delta + h)[:, 3].sum(dtype=np.float64) - at_angle(delta - h)[:, 3].sum(dtype=np.float64)) / (2 * h)
    np.testing.assert_allclose(fd, torque, rtol=2e-3, atol=4e-4)
    print(f"delta={deg:5.2f} deg: analytic torque={torque:.7f} FD={fd:.7f} eV/rad", flush=True)
print("PN SIGMA ANGLE PASS", flush=True)

unrestrained = evaluate(apos0)
constr = np.zeros((natoms, 4), dtype=np.float32)
constrK = np.zeros_like(constr)
constr[host] = [*(apos0[host, :3] + [0.2, 0.0, -0.1]), 1.0]
constrK[host, :3] = [2.0, 0.0, 3.0]
box = np.zeros((3, 4), dtype=np.float32)
box[0, 2] = apos0[:natoms, 2].min() - 1.0
box[1, 2] = apos0[host, 2] - 0.25
box[2, 2] = 4.0
md.toGPU('constr', constr)
md.toGPU('constrK', constrK)
md.toGPU('bboxes', box)
restrained = evaluate(apos0)
disp = constr[host, :3] - apos0[host, :3]
delta = np.zeros((natoms, 4), dtype=np.float32)
delta[host, :3] = constrK[host, :3] * disp
delta[host, 3] = 0.5 * (disp @ delta[host, :3])
z = apos0[:natoms, 2]
dz = np.clip(z, box[0, 2], box[1, 2]) - z
delta[:, 2] += box[2, 2] * dz
delta[:, 3] += 0.5 * box[2, 2] * dz**2
np.testing.assert_allclose(restrained[:natoms] - unrestrained[:natoms], delta, atol=2e-6)
radial = np.sum(restrained[natoms:, :3] * apos0[natoms:, :3], axis=1)
np.testing.assert_allclose(radial, 0.0, atol=2e-6)
print("PN RESTRAINT, WALL AND PI PROJECTION PASS", flush=True)
