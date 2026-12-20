#!/usr/bin/env python3
"""#45 — Builder image-aware 1–2 / composed 1–3 excl under nPBC (MMFFsp3+PN).

Water monomer in a small cell with nPBC=(1,0,0): topology is intra-cell (Bond.ipbc=0),
so excl keys must still be image-encoded at the self-image. Then a straddling 3-atom
geometry (if autoBondsPBC creates cross-boundary bonds) checks composition.

Gates:
  - excl keys image-encoded ((ipbc+1)<<24)|atom under nPBC≠0 (no plain ids)
  - atom-major row sort
  - neighCell reciprocity for every bonded pair
  - self-image ipbc0 present on 1–2 keys for intra-cell water

Run from tests/tMMFF/epair:
    python3 -u test_pbc_excl_compose.py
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


def to_ijk(ipbc, nPBC):
    nxim = 2*nPBC[0]+1; nyim = 2*nPBC[1]+1
    ix = (ipbc % nxim) - nPBC[0]
    iy = ((ipbc // nxim) % nyim) - nPBC[1]
    iz = (ipbc // (nxim*nyim)) - nPBC[2]
    return ix, iy, iz


def check_system(label, xyz_name, expect_cross=False):
    from pyBall import MMFF as mmff
    print(f'\n=== {label}: {xyz_name} nPBC={nPBC}')
    mmff.setVerbosity(verbosity=0, idebug=0)
    # sr_model=4 + synthetic fixtures (topology/excl gate; not production SR3 ranking)
    mmff.useSyntheticSRFixtures()
    mmff.init(
        xyz_name=xyz_name, bMMFF=True, bUFF=False, bEpairs=True, bPNLayout=True,
        nPBC=nPBC, gridStep=-1.0, sr_model=4, SRcut=4.0, sEpairs=1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.init_buffers()
    mmff.getBuffs()
    natoms = int(mmff.natoms)
    pn = mmff.getPNTopology(natoms)
    excl = pn['excl']
    neighCell = pn['neighCell']
    neighs = np.array(mmff.neighs, dtype=np.int32).reshape(-1, 4)
    print(f'  natoms={natoms} idum0={pn["idum0"]} ndum={pn["ndum"]}')
    if excl is None or neighCell is None:
        print('FAIL: excl/neighCell not exposed'); return 1

    ipbc0 = nPBC[0] + (2*nPBC[0]+1)*(nPBC[1] + (2*nPBC[1]+1)*nPBC[2])
    flat = excl[:natoms].ravel()
    encoded = [int(v) for v in flat if v >= 0 and (int(v) >> 24) != 0]
    plain = [int(v) for v in flat if v >= 0 and (int(v) >> 24) == 0]
    print(f'  encoded={len(encoded)} plain={len(plain)} ipbc0={ipbc0}')
    print(f'  excl[0]={[hex(int(v)) for v in excl[0] if v>=0][:8]}')
    if len(encoded) < 1:
        print('FAIL: expected image-encoded excl under nPBC'); return 1
    if plain:
        print(f'FAIL: plain keys under nPBC: {plain[:8]}'); return 1

    for ia in range(natoms):
        row = [int(v) for v in excl[ia] if v >= 0]
        atoms = [v & 0xFFFFFF for v in row]
        if any(atoms[i] > atoms[i+1] for i in range(len(atoms)-1)):
            print(f'FAIL: excl[{ia}] not atom-major: {row}'); return 1

    n_cross = 0
    for ia in range(natoms):
        for k in range(4):
            ja = int(neighs[ia, k])
            if ja < 0: continue
            Tipbc = int(neighCell[ia, k])
            if Tipbc < 0:
                print(f'FAIL: unset neighCell ia={ia} k={k} ja={ja}'); return 1
            t = to_ijk(Tipbc, nPBC)
            if t != (0, 0, 0):
                n_cross += 1
            found = False
            for m in range(4):
                if int(neighs[ja, m]) != ia: continue
                u = to_ijk(int(neighCell[ja, m]), nPBC)
                if (t[0]+u[0], t[1]+u[1], t[2]+u[2]) != (0, 0, 0):
                    print(f'FAIL: neighCell not reciprocal ia={ia}@{t} ja={ja}@{u}'); return 1
                found = True
                break
            if not found:
                print(f'FAIL: no reciprocal neigh ia={ia} ja={ja}'); return 1
    print(f'  cross-boundary neigh slots (count both dirs)={n_cross}')
    if expect_cross and n_cross < 1:
        print('FAIL: expected at least one cross-boundary bond'); return 1

    # Self-image 1-2 keys present for real–real neighbors of atom 0
    row0 = [int(v) for v in excl[0] if v >= 0]
    self_img_keys = [v for v in row0 if (v >> 24) == (ipbc0 + 1)]
    print(f'  row0 self-image keys={len(self_img_keys)}')
    if len(self_img_keys) < 1:
        print('FAIL: no self-image excl keys on atom 0'); return 1
    print(f'  PASS {label}')
    return 0


def parity_builder_excl_vs_oracle_gpu(xyz_name, sr_model=4, use_fitted=False):
    """Builder-composed excl → GPU fused PN vs explicit-image oracle."""
    from pyBall import MMFF as mmff
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    import pyopencl as cl
    from test_pbc_oracle import oracle_pbc, make_pbc_carrier

    tag = f'sr{sr_model}' + ('_fitted' if use_fitted else '_synth')
    print(f'\n=== builder_excl GPU↔oracle [{tag}]: {xyz_name}')
    mmff.setVerbosity(verbosity=0, idebug=0)
    if use_fitted:
        mmff.loadEpairTypes(os.path.join(HERE, 'Paolos_Data/EpairTypes.dat'))
    else:
        mmff.useSyntheticSRFixtures()
    SRcut = 4.0; sEpairs = 1.0; alpha = 1.6; Rdamp = 0.0
    mmff.init(
        xyz_name=xyz_name, bMMFF=True, bUFF=False, bEpairs=True, bPNLayout=True,
        nPBC=nPBC, gridStep=-1.0, sr_model=sr_model, SRcut=SRcut, sEpairs=sEpairs,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.init_buffers(); mmff.getBuffs()
    natoms = int(mmff.natoms)
    pn = mmff.getPNTopology(natoms)
    excl = np.array(pn['excl'], dtype=np.int32).copy()
    pos0 = np.array(mmff.apos[:natoms, :3], dtype=np.float64).copy()
    req = np.array(mmff.REQs[:natoms], dtype=np.float64).reshape(-1, 4).copy()
    srp = np.array(pn['srParams'][:natoms], dtype=np.float64).copy()
    idum0 = int(pn['idum0'])
    L = 8.0
    lvec = np.array([[L, 0, 0], [0, L, 0], [0, 0, L]], dtype=np.float64)
    excl_or = {ia: set(int(v) for v in excl[ia] if v >= 0) for ia in range(natoms)}

    def eval_pair(pos):
        Eo, _, _, Fo, _ = oracle_pbc(pos, req, srp, excl_or, lvec, nPBC, idum0, SRcut, sEpairs, alpha, Rdamp, sr_model=sr_model)
        fx = type('Fx', (), {})()
        fx.n = natoms; fx.idum0 = idum0; fx.req = req; fx.srp = srp
        fx.SRcut = SRcut; fx.sEpairs = sEpairs; fx.alpha = alpha; fx.Rdamp = Rdamp
        mm = make_pbc_carrier(fx, pos, lvec, nPBC, excl)
        md = MolecularDynamics(nloc=32, enable_nonbond=True)
        md.realloc(mm, nSystems=1)
        md.setup_kernels()
        md.init_PN(sr_model=sr_model, SRcut=SRcut, sEpairs=sEpairs, mode='fused', idum0=idum0, ndum=natoms-idum0, Rdamp=Rdamp, alphaMorse=alpha, allow_synthetic=True)
        md.pack_system(0, mm)
        md.run_cleanForceMMFFf4()
        md.run_nonbondPN()
        buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)
        cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
        Ek = float(buf[:natoms, 3].sum())
        Fk = buf[:natoms, :3].astype(np.float64)
        return Eo, Fo, Ek, Fk

    # Neutral for wrap exactness on Coulomb (design: charged systems are window-dependent)
    req[:, 2] = 0.0
    Eo, Fo, Ek, Fk = eval_pair(pos0)
    dE = abs(Ek - Eo); dF = float(np.abs(Fk - Fo).max())
    print(f'  base: oracle E={Eo:.8e} kernel E={Ek:.8e} |dE|={dE:.3e} max|dF|={dF:.3e}')
    if dE > 2e-4 or dF > 5e-3:
        print('FAIL: builder excl GPU↔oracle mismatch'); return 1
    # Wrap equivalence: shift by +a
    Eo2, Fo2, Ek2, Fk2 = eval_pair(pos0 + lvec[0])
    dEw = abs(Ek2 - Ek); dFw = float(np.abs(Fk2 - Fk).max())
    print(f'  wrap +a: kernel E={Ek2:.8e} |ΔE|={dEw:.3e} max|ΔF|={dFw:.3e}')
    if dEw > 2e-4 or dFw > 5e-3:
        print('FAIL: wrap equivalence broken'); return 1
    print(f'  PASS builder_excl GPU↔oracle+wrap [{tag}]')
    return 0


def smoke_run_step_PN_under_pbc(nsteps=8):
    """Full bonded+nonbond PN step under nPBC≠0 (regression after lifting host-only reject)."""
    import pyopencl as cl
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    from paolo_sr import load_paolo_atom_types
    from epair_system import load_fragment, assemble, build_system

    print(f'\n=== smoke run_step_PN under nPBC={nPBC} nsteps={nsteps}')
    atom_types = load_paolo_atom_types(ROOT)
    frags = [load_fragment(os.path.join(MOL, 'H2O.xyz'), atom_types)]
    types, pos, qs, bonds, frag_of = assemble(frags, [None])
    mm, info = build_system(types, pos, qs, bonds, atom_types, frag_of=frag_of)
    L = 8.0
    mm.nPBC = tuple(nPBC)
    mm.npbc = int((2*nPBC[0]+1)*(2*nPBC[1]+1)*(2*nPBC[2]+1))
    mm.lvec = np.diag([L, L, L]).astype(np.float64)
    zsi = nPBC[0] + (2*nPBC[0]+1)*(nPBC[1] + (2*nPBC[1]+1)*nPBC[2])
    mm.neighCell = np.full_like(mm.neighCell, zsi)  # all bonds intra-cell → zero-shift image
    bc = info['bconfig']
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'], mode='fused',
               idum0=info['idum0'], ndum=info['ndum'], alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
    md.pack_system(0, mm)
    # Must not raise ValueError on nPBC
    md.run_MD_PN(nsteps)
    buf = np.empty((int(mm.nvecs), 4), dtype=np.float32)
    cl.enqueue_copy(md.queue, buf, md.buffer_dict['aforce']); md.queue.finish()
    E = float(buf[:, 3].sum(dtype=np.float64))
    Fmax = float(np.linalg.norm(buf[:, :3].astype(np.float64), axis=1)[:info['natoms']].max())
    print(f'  after {nsteps} steps: E={E:.6e} Fmax={Fmax:.6e} finite={np.isfinite(buf).all()}')
    if not np.isfinite(buf).all():
        print('FAIL: non-finite forces after run_step_PN under PBC'); return 1
    if not np.isfinite(E):
        print('FAIL: non-finite energy'); return 1
    print('  PASS smoke run_step_PN under PBC')
    return 0


def main():
    h2o = os.path.join(MOL, 'H2O.xyz')
    lines = open(h2o).read().splitlines()
    outdir = os.path.join(HERE, 'out_a12'); os.makedirs(outdir, exist_ok=True)
    h2o_pbc = os.path.join(outdir, 'H2O_pbc_cell.xyz')
    n = int(lines[0].split()[0])
    with open(h2o_pbc, 'w') as f:
        f.write(f'{n}\n')
        f.write('lvs 8 0 0  0 8 0  0 0 8\n')
        for L in lines[2:2+n]:
            f.write(L + '\n')
    rc = check_system('water_self_image', h2o_pbc, expect_cross=False)
    if rc == 0:
        rc |= parity_builder_excl_vs_oracle_gpu(h2o_pbc, sr_model=4, use_fitted=False)
    if rc == 0:
        rc |= parity_builder_excl_vs_oracle_gpu(h2o_pbc, sr_model=3, use_fitted=True)
    if rc == 0:
        rc |= smoke_run_step_PN_under_pbc()
    if rc == 0:
        print('\nPBC_EXCL_COMPOSE PASS')
    return rc


if __name__ == '__main__':
    sys.exit(main())
