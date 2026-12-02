import sys, os
sys.path.insert(0, os.path.abspath('.'))
sys.path.insert(0, os.path.abspath('../../..'))
import numpy as np
from paolo_sr import load_paolo_atom_types
from epair_system import load_fragment, assemble, build_system
print("probe: HCOOH force decomposition vs O-H torsion rotation (trans -> cis)", flush=True)
atom_types = load_paolo_atom_types(os.path.abspath('../../..'))
fr = load_fragment('Paolos_Data/mol_xyzs/HCOOH.xyz', atom_types)
types, pos, qs, bonds, frag_of = assemble([fr])
enames = [atom_types[t].element_name for t in types]
print(f"types {types}", flush=True)
# identify atoms: H8 hydroxyl H, O2 hydroxyl O, C, O4 carbonyl
iC = types.index('C_2'); iO4 = types.index('O4'); iO2 = types.index('O2'); iH8 = types.index('H8')
print(f"C={iC} O4carbonyl={iO4} O2hydroxyl={iO2} H8={iH8}", flush=True)

def eval_forces(mm, info):
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    bc = info['bconfig']
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='split', idum0=info['idum0'], ndum=info['ndum'], alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
    md.pack_system(0, mm)
    buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)
    md.run_cleanForceMMFFf4()
    md.run_nonbondPN()
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    return buf[:, :3].astype(np.float64).copy(), float(buf[:info['natoms'], 3].sum(dtype=np.float64))

def rotate_point(p, axis0, axis1, ang):
    a = (axis1 - axis0); a /= np.linalg.norm(a)
    v = p - axis0
    vpar = np.dot(v, a) * a; vperp = v - vpar
    w = np.cross(a, vperp)
    return axis0 + vpar + vperp*np.cos(ang) + w*np.sin(ang)

print(f"{'rot':>5s} {'Efull':>10s} {'Eabl':>10s} {'dE':>8s} {'|dF|max':>9s} {'dF_H8':>8s} {'r(X-H8)':>8s}", flush=True)
for deg in [0, 60, 120, 180]:
    ang = np.radians(deg)
    pos_r = pos.copy()
    pos_r[iH8] = rotate_point(pos[iH8], pos[iO2], pos[iC], ang)
    # full
    mm1, info1 = build_system(types, pos_r, qs, bonds, atom_types, frag_of=frag_of)
    F1, E1 = eval_forces(mm1, info1)
    # ablated
    mm2, info2 = build_system(types, pos_r, qs, bonds, atom_types, frag_of=frag_of)
    mm2.REQs[:, 3] = 0.0; mm2.srParams[:, 1] = 0.0; mm2.srParams[:, 2] = 0.0
    F2, E2 = eval_forces(mm2, info2)
    dF = np.linalg.norm(F1 - F2, axis=1)
    nreal = info1['idum0']
    # nearest epair-H8 distance
    apos = mm1.apos
    idum0 = info1['idum0']; ndum = info1['ndum']
    dXH = min(np.linalg.norm(apos[idum0+k,:3] - apos[iH8,:3]) for k in range(ndum))
    print(f"{deg:5d} {E1:+10.4f} {E2:+10.4f} {(E1-E2)*1000:+8.2f} {dF[:nreal].max():9.4f} {dF[iH8]:8.4f} {dXH:8.3f}", flush=True)
print("dE = intramolecular epair+H2 energy contribution (meV); |dF|max/dF_H8 = force contribution eV/A; r(X-H8) = nearest epair-to-H8 distance A", flush=True)
