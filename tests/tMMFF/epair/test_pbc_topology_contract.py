#!/usr/bin/env python3
"""#47 — PBC topology contract + scenario regression batch.

Canonical encoding/composition helpers (must match C++ makeSecondNeighsPN + kernels):
  key = ((ipbc+1)<<24)|atom ; sort atom-major then image-minor
  1–3 compose: T_ac = T_ab + T_bc (lattice), OOB rejected

Scenarios (oracle harness): chain_1_3, excl_image, multi_image, translate, triclinic.
Plus: hetero water–ammonia across x-face (builder excl → GPU↔oracle).

Run from tests/tMMFF/epair:
    python3 -u test_pbc_topology_contract.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from test_pbc_oracle import image_key, image_list


def compose_1_3(Tab, Tbc, nPBC):
    T = (Tab[0]+Tbc[0], Tab[1]+Tbc[1], Tab[2]+Tbc[2])
    for d, n in zip(T, nPBC):
        if abs(d) > n:
            raise ValueError(f'composed image {T} OOB nPBC={nPBC}')
    return T


def test_encoding_contract():
    print('=== encoding/composition contract')
    nPBC = (1, 1, 0)
    imgs = image_list(nPBC)
    assert len(imgs) == 9
    # self-image key
    assert image_key((0, 0, 0), nPBC) == 1 + nPBC[0] + (2*nPBC[0]+1)*(nPBC[1] + (2*nPBC[1]+1)*nPBC[2])
    # composition matching chain_1_3
    Tac = compose_1_3((1, 0, 0), (0, 0, 0), (1, 0, 0))
    assert Tac == (1, 0, 0)
    try:
        compose_1_3((1, 0, 0), (1, 0, 0), (1, 0, 0))
        print('FAIL: OOB composition should raise'); return 1
    except ValueError:
        pass
    # atom-major sort of mixed keys
    nPBC1 = (1, 0, 0)
    keys = [
        (image_key((1, 0, 0), nPBC1) << 24) | 2,
        (image_key((0, 0, 0), nPBC1) << 24) | 1,
        (image_key((1, 0, 0), nPBC1) << 24) | 1,
    ]
    def excl_less(a, b):
        aa, bb = a & 0xFFFFFF, b & 0xFFFFFF
        if aa != bb: return aa < bb
        return (a >> 24) < (b >> 24)
    from functools import cmp_to_key
    sorted_keys = sorted(keys, key=cmp_to_key(lambda a, b: -1 if excl_less(a, b) else (1 if excl_less(b, a) else 0)))
    atoms = [k & 0xFFFFFF for k in sorted_keys]
    assert atoms == sorted(atoms), sorted_keys
    print('  PASS encoding/composition')
    return 0


def run_oracle_scenarios():
    import test_pbc_oracle as o
    rc = 0
    for name, fn in [
        ('chain_1_3', o.scenario_chain_1_3),
        ('excl_image', o.scenario_excl_image),
        ('multi_image', o.scenario_multi_image),
        ('translate', o.scenario_translate),
        ('triclinic', o.scenario_triclinic),
    ]:
        print(f'\n--- scenario {name}')
        r = fn()
        if r != 0:
            print(f'FAIL scenario {name}'); rc = 1
    return rc


def scenario_hetero_across_face():
    """Water + NH3 placed across x-face; builder MMFFsp3+PN excl → GPU↔oracle."""
    from pyBall import MMFF as mmff
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    import pyopencl as cl
    from test_pbc_oracle import oracle_pbc, make_pbc_carrier

    print('\n=== hetero_across_face: H2O + NH3')
    # Build a combined XYZ: H2O near x=0, NH3 near x=L
    h2o = open(os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')).read().splitlines()
    nh3 = open(os.path.join(HERE, 'Paolos_Data/mol_xyzs/NH3.xyz')).read().splitlines()
    n0 = int(h2o[0].split()[0]); n1 = int(nh3[0].split()[0])
    L = 10.0
    out = os.path.join(HERE, 'out_a12', 'hetero_H2O_NH3_pbc.xyz')
    with open(out, 'w') as f:
        f.write(f'{n0+n1}\n')
        f.write(f'lvs {L} 0 0  0 {L} 0  0 0 {L}\n')
        for line in h2o[2:2+n0]:
            a = line.split()
            # shift H2O toward x≈1
            x, y, z = float(a[1]) + 1.0, float(a[2]) + 5.0, float(a[3]) + 5.0
            f.write(f'{a[0]} {x:.6f} {y:.6f} {z:.6f} {a[4] if len(a)>4 else 0}\n')
        for line in nh3[2:2+n1]:
            a = line.split()
            x, y, z = float(a[1]) + 8.5, float(a[2]) + 5.0, float(a[3]) + 5.0
            f.write(f'{a[0]} {x:.6f} {y:.6f} {z:.6f} {a[4] if len(a)>4 else 0}\n')

    nPBC = (1, 0, 0)
    mmff.setVerbosity(0, 0)
    # Synthetic SR: fitted H_real for NH3 N can exceed NBFF REQ.w limits (|-1.68|>1) — topology/PBC gate only
    mmff.useSyntheticSRFixtures()
    mmff.init(
        xyz_name=out, bMMFF=True, bUFF=False, bEpairs=True, bPNLayout=True,
        nPBC=nPBC, gridStep=-1.0, sr_model=4, SRcut=4.0, sEpairs=1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=os.path.join(HERE, 'Paolos_Data/AtomTypes.dat'),
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.init_buffers(); mmff.getBuffs()
    natoms = int(mmff.natoms)
    pn = mmff.getPNTopology(natoms)
    excl = np.array(pn['excl'], dtype=np.int32)
    pos = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()
    req = np.array(mmff.REQs[:natoms], dtype=np.float64).reshape(-1, 4).copy()
    # Keep charges for hetero interaction; wrap gate is separate (neutral)
    srp = np.array(pn['srParams'][:natoms], dtype=np.float64).copy()
    idum0 = int(pn['idum0'])
    lvec = np.diag([L, L, L]).astype(np.float64)
    excl_or = {ia: set(int(v) for v in excl[ia] if v >= 0) for ia in range(natoms)}
    Eo, _, _, Fo, _ = oracle_pbc(pos, req, srp, excl_or, lvec, nPBC, idum0, 4.0, 1.0, 1.6, 0.0, sr_model=4)
    fx = type('Fx', (), {})()
    fx.n = natoms; fx.idum0 = idum0; fx.req = req; fx.srp = srp
    fx.SRcut = 4.0; fx.sEpairs = 1.0; fx.alpha = 1.6; fx.Rdamp = 0.0
    mm = make_pbc_carrier(fx, pos, lvec, nPBC, excl)
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1); md.setup_kernels()
    md.init_PN(sr_model=4, SRcut=4.0, sEpairs=1.0, mode='fused', idum0=idum0, ndum=natoms-idum0, Rdamp=0.0, alphaMorse=1.6, allow_synthetic=True)
    md.pack_system(0, mm); md.run_cleanForceMMFFf4(); md.run_nonbondPN()
    buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    Ek = float(buf[:natoms, 3].sum()); Fk = buf[:natoms, :3].astype(np.float64)
    dE = abs(Ek - Eo); dF = float(np.abs(Fk - Fo).max())
    print(f'  natoms={natoms} idum0={idum0} Eo={Eo:.6e} Ek={Ek:.6e} |dE|={dE:.3e} max|dF|={dF:.3e}')
    if dE > 2e-4 or dF > 5e-3:
        print('FAIL hetero_across_face'); return 1
    print('  PASS hetero_across_face')
    return 0


def main():
    rc = 0
    rc |= test_encoding_contract()
    rc |= run_oracle_scenarios()
    rc |= scenario_hetero_across_face()
    if rc == 0:
        print('\nPBC_TOPOLOGY_CONTRACT PASS')
    return rc


if __name__ == '__main__':
    sys.exit(main())
