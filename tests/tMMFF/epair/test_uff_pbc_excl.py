#!/usr/bin/env python3
"""#46 — UFF+PN PBC image-aware excl + GPU↔oracle parity (same gates as #45 MMFFsp3).

Run from tests/tMMFF/epair:
    python3 -u test_uff_pbc_excl.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

PAOLO = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
MOL = os.path.join(HERE, 'Paolos_Data/mol_xyzs')
nPBC = (1, 0, 0)


def main():
    from pyBall import MMFF as mmff
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    import pyopencl as cl
    from test_pbc_oracle import oracle_pbc, make_pbc_carrier

    h2o = os.path.join(MOL, 'H2O.xyz')
    lines = open(h2o).read().splitlines()
    outdir = os.path.join(HERE, 'out_a12'); os.makedirs(outdir, exist_ok=True)
    xyz = os.path.join(outdir, 'H2O_pbc_cell.xyz')
    n = int(lines[0].split()[0])
    with open(xyz, 'w') as f:
        f.write(f'{n}\n'); f.write('lvs 8 0 0  0 8 0  0 0 8\n')
        for L in lines[2:2+n]: f.write(L + '\n')

    print(f'#46 UFF+PN PBC: {xyz} nPBC={nPBC}')
    mmff.setVerbosity(0, 0)
    mmff.loadEpairTypes(os.path.join(HERE, 'Paolos_Data/EpairTypes.dat'))
    mmff.init(
        xyz_name=xyz, bMMFF=True, bUFF=True, bEpairs=True, bPNLayout=True,
        nPBC=nPBC, gridStep=-1.0, sr_model=3, SRcut=4.0, sEpairs=1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.init_buffers(bUFF=True)
    mmff.getBuffs_UFF()
    natoms = int(mmff.natoms)
    pn = mmff.getPNTopology(natoms)
    excl = np.array(pn['excl'], dtype=np.int32)
    neighCell = pn['neighCell']
    print(f'  natoms={natoms} idum0={pn["idum0"]} ndum={pn["ndum"]}')
    flat = excl[:natoms].ravel()
    encoded = [int(v) for v in flat if v >= 0 and (int(v) >> 24) != 0]
    plain = [int(v) for v in flat if v >= 0 and (int(v) >> 24) == 0]
    print(f'  encoded={len(encoded)} plain={len(plain)}')
    if len(encoded) < 1 or plain:
        print('FAIL: UFF+PN under nPBC must use image-encoded excl only'); return 1
    if neighCell is None:
        print('FAIL: neighCell not exposed'); return 1
    print('  PASS UFF image-encoded excl')

    pos = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()
    req = np.array(mmff.REQs[:natoms], dtype=np.float64).reshape(-1, 4).copy()
    req[:, 2] = 0.0  # neutral wrap
    srp = np.array(pn['srParams'][:natoms], dtype=np.float64).copy()
    idum0 = int(pn['idum0'])
    L = 8.0
    lvec = np.array([[L, 0, 0], [0, L, 0], [0, 0, L]], dtype=np.float64)
    excl_or = {ia: set(int(v) for v in excl[ia] if v >= 0) for ia in range(natoms)}
    SRcut, sEpairs, alpha, Rdamp = 4.0, 1.0, 1.6, 0.0
    Eo, _, _, Fo, _ = oracle_pbc(pos, req, srp, excl_or, lvec, nPBC, idum0, SRcut, sEpairs, alpha, Rdamp, sr_model=3)

    fx = type('Fx', (), {})()
    fx.n = natoms; fx.idum0 = idum0; fx.req = req; fx.srp = srp
    fx.SRcut = SRcut; fx.sEpairs = sEpairs; fx.alpha = alpha; fx.Rdamp = Rdamp
    mm = make_pbc_carrier(fx, pos, lvec, nPBC, excl)
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=3, SRcut=SRcut, sEpairs=sEpairs, mode='fused', idum0=idum0, ndum=natoms-idum0, Rdamp=Rdamp, alphaMorse=alpha, allow_synthetic=True)
    md.pack_system(0, mm)
    md.run_cleanForceMMFFf4()
    md.run_nonbondPN()
    buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    Ek = float(buf[:natoms, 3].sum()); Fk = buf[:natoms, :3].astype(np.float64)
    dE = abs(Ek - Eo); dF = float(np.abs(Fk - Fo).max())
    print(f'  GPU↔oracle: Eo={Eo:.8e} Ek={Ek:.8e} |dE|={dE:.3e} max|dF|={dF:.3e}')
    if dE > 2e-4 or dF > 5e-3:
        print('FAIL: UFF builder excl GPU↔oracle'); return 1
    print('UFF_PBC_EXCL PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
