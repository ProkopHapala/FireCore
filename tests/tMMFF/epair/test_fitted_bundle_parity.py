#!/usr/bin/env python3
"""#54 — C++ fitted EpairTypes.dat loader parity vs Python paolo_sr.apply_epair_bundle.

Gates:
  1. Python build_system vs C++ MMFF (sr_model=3 + loadEpairTypes) on H2O:
     srParams (matched by atom2orig / dummy host+dir) and REQ.w == H_real.
  2. GPU packed FP32 srParams match host float64 within float32 round-trip.
  3. Negative: missing file / malformed / successive reload still works.
  4. Production gate: sr_model=3 without loadEpairTypes must abort (subprocess).

Run from tests/tMMFF/epair:
    python3 -u test_fitted_bundle_parity.py
"""
import os, sys, subprocess, tempfile
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
H2O_XYZ = os.path.join(HERE, 'Paolos_Data/mol_xyzs/H2O.xyz')
OUT = os.path.join(HERE, 'out_fitted_parity')
os.makedirs(OUT, exist_ok=True)

SR_TOL = 1e-6   # Python pyOpenCL MMFF may hold coeffs in float32; C++ is float64 from the same text
FP32_TOL = 2e-6


def py_h2o():
    from paolo_sr import load_paolo_atom_types, load_epair_bundle
    from epair_system import load_fragment, assemble, build_system
    at = load_paolo_atom_types(ROOT)
    fr = load_fragment(H2O_XYZ, at)
    types, pos, qs, bonds, frag_of = assemble([fr])
    mm, info = build_system(types, pos, qs, bonds, at, frag_of=frag_of)
    cfg, ept = load_epair_bundle(EPAIR_BUNDLE)
    return mm, info, types, cfg, ept


def cpp_h2o_mmff():
    from pyBall import MMFF as mmff
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.init(
        xyz_name=H2O_XYZ, bEpairs=True, bPNLayout=True, nPBC=(0, 0, 0), gridStep=-1.0,
        sr_model=3, SRcut=4.0, sEpairs=1.0, Rdamp=0.0, alphaMorse=1.6,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.getBuffs()
    natoms = int(mmff.natoms)
    pn = mmff.getPNTopology(natoms)
    REQs = np.array(mmff.REQs[:natoms], dtype=np.float64, copy=True)
    pos = np.array(mmff.DOFs[:natoms, :3], dtype=np.float64, copy=True)
    return mmff, natoms, pn, REQs, pos


def match_dummies(cpp_pos, cpp_pn, py_mm):
    idum0_c, idum0_p = int(cpp_pn['idum0']), int(py_mm.idum0)
    pairs = []
    used = set()
    for ic in range(int(cpp_pn['ndum'])):
        hc = int(cpp_pn['epairHost'][ic])
        hc_orig = int(cpp_pn['atom2orig'][hc])
        dc = cpp_pos[idum0_c + ic] - cpp_pos[hc]
        nc = np.linalg.norm(dc); assert nc > 1e-8
        dc /= nc
        best, bestd = None, 1e9
        for ip in range(int(py_mm.ndum)):
            if ip in used: continue
            hp = int(py_mm.epairHost[ip])
            if int(py_mm.atom2orig[hp]) != hc_orig: continue
            dp = py_mm.apos[idum0_p + ip, :3].astype(np.float64) - py_mm.apos[hp, :3].astype(np.float64)
            dp /= np.linalg.norm(dp)
            d = float(np.linalg.norm(dc - dp))
            if d < bestd: bestd, best = d, ip
        assert best is not None, f'no dummy match for cpp idum={ic} host_orig={hc_orig}'
        used.add(best); pairs.append((ic, best, bestd))
    return pairs


def test_sr_parity():
    print('=== #54 srParams/REQ.w Python↔C++ H2O')
    py_mm, info, types, cfg, ept = py_h2o()
    mmff, natoms, pn, REQs, pos = cpp_h2o_mmff()
    assert int(pn['ndum']) == int(py_mm.ndum), f"ndum cpp={pn['ndum']} py={py_mm.ndum}"
    idum0_c, idum0_p = int(pn['idum0']), int(py_mm.idum0)
    cpp_sr = np.array(pn['srParams'], dtype=np.float64)
    py_sr = np.array(py_mm.srParams, dtype=np.float64)
    py_REQ = np.array(py_mm.REQs, dtype=np.float64)

    # Real atoms by input index
    cpp_by_orig = {int(pn['atom2orig'][ia]): ia for ia in range(idum0_c)}
    py_by_orig = {int(py_mm.atom2orig[ia]): ia for ia in range(idum0_p)}
    max_sr = 0.0; max_w = 0.0
    for iorig in range(len(types)):
        ic, ip = cpp_by_orig[iorig], py_by_orig[iorig]
        dsr = float(np.max(np.abs(cpp_sr[ic, :3] - py_sr[ip, :3])))
        dw = abs(float(REQs[ic, 3]) - float(py_REQ[ip, 3]))
        max_sr = max(max_sr, dsr); max_w = max(max_w, dw)
        t = types[iorig]
        print(f'  real orig={iorig} type={t}: cpp_sr={cpp_sr[ic,:3]} py_sr={py_sr[ip,:3]} REQ.w cpp={REQs[ic,3]:.12g} py={py_REQ[ip,3]:.12g}')
        if t in ept:
            assert abs(float(REQs[ic, 3]) - ept[t]['H_real']) < SR_TOL, f'REQ.w != H_real for {t}'
            assert abs(float(cpp_sr[ic, 2]) - ept[t]['H_real']) < SR_TOL, f'srParams.z != H_real for {t}'
        else:
            assert abs(float(REQs[ic, 3])) < SR_TOL and abs(float(cpp_sr[ic, 2])) < SR_TOL
    dum_pairs = match_dummies(pos, pn, py_mm)
    for ic, ip, bestd in dum_pairs:
        dsr = float(np.max(np.abs(cpp_sr[idum0_c + ic, :2] - py_sr[idum0_p + ip, :2])))
        max_sr = max(max_sr, dsr)
        print(f'  dummy cpp={ic} py={ip} dirΔ={bestd:.4e}: cpp_sr.xy={cpp_sr[idum0_c+ic,:2]} py={py_sr[idum0_p+ip,:2]}')
        assert abs(float(REQs[idum0_c + ic, 3])) < SR_TOL, 'dummy REQ.w must be 0'
    print(f'  max |ΔsrParams|={max_sr:.3e}  max |ΔREQ.w|={max_w:.3e}')
    if max_sr > SR_TOL or max_w > SR_TOL:
        print(f'FAIL: sr/REQ parity exceeds tol {SR_TOL}'); return 1
    print('PASS srParams/REQ.w parity')
    return 0


def test_gpu_fp32_pack():
    print('=== #54 GPU FP32 srParams pack vs host')
    from pyBall import MMFF_multi as mmff
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(True)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.setPnGpuMode(2)
    mmff.setExclusion2(1)
    mmff.init(
        nSys_=1, xyz_name=H2O_XYZ, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO_ATYPES,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.getBuffs()
    host = np.array(mmff.gpu_srParams[0], dtype=np.float64)
    # Round-trip: values were packed as float32 — compare to float32 cast of same
    f32 = host.astype(np.float32).astype(np.float64)
    d = float(np.max(np.abs(host - f32)))
    print(f'  n_sr_nonzero={int((np.abs(host[:,:3])>0).any(1).sum())}  float32 roundtrip maxΔ={d:.3e}')
    if d > FP32_TOL:
        print('FAIL: host gpu_srParams not float32-clean'); return 1
    if int((np.abs(host[:, :3]) > 0).any(axis=1).sum()) == 0:
        print('FAIL: packed srParams all zero'); return 1
    # Spot-check O1 H_real / R_epair against bundle (any nonzero real z lane)
    from paolo_sr import load_epair_bundle
    _, ept = load_epair_bundle(EPAIR_BUNDLE)
    zs = host[:3, 2]  # first 3 atoms are real for water
    # At least one real atom should carry O1 or H7 H_real
    expect = {ept['O1']['H_real'], ept['H7']['H_real']}
    hit = any(any(abs(float(z) - e) < 1e-5 for e in expect) for z in zs)
    print(f'  real z lanes={zs} expect subset of {sorted(expect)} hit={hit}')
    if not hit:
        print('FAIL: packed real H_real not matching fitted O1/H7'); return 1
    print('PASS GPU FP32 pack')
    return 0


def test_negatives():
    print('=== #54 negative / successive load')
    from pyBall import MMFF as mmff
    # Malformed temp bundle
    bad = os.path.join(OUT, 'bad_epair.dat')
    with open(bad, 'w') as f:
        f.write('@sr_model 3\n@SRcut 4\n')  # missing required keys + no types
    rc = subprocess.run([sys.executable, '-c',
        f"import sys; sys.path.insert(0,{ROOT!r}); from pyBall import MMFF as m; m.loadEpairTypes({bad!r})"],
        capture_output=True, text=True)
    if rc.returncode == 0:
        print('FAIL: malformed bundle did not abort'); print(rc.stdout, rc.stderr); return 1
    print(f'  malformed abort OK (rc={rc.returncode})')

    # Missing file
    rc = subprocess.run([sys.executable, '-c',
        f"import sys; sys.path.insert(0,{ROOT!r}); from pyBall import MMFF as m; m.loadEpairTypes('/no/such/EpairTypes.dat')"],
        capture_output=True, text=True)
    if rc.returncode == 0:
        print('FAIL: missing file did not abort'); return 1
    print(f'  missing-file abort OK (rc={rc.returncode})')

    # sr_model=3 without loadEpairTypes must fail at makeMMFFs
    rc = subprocess.run([sys.executable, '-c',
        f"""import sys,os; sys.path.insert(0,{ROOT!r}); from pyBall import MMFF as m
m.setPNLayout(True); m.setPNConfig(3,4.0,1.0,0.0,1.6)
m.init(xyz_name={H2O_XYZ!r}, bEpairs=True, bPNLayout=True, nPBC=(0,0,0), gridStep=-1.0, sr_model=3,
 sElementTypes={os.path.join(ROOT,'cpp/common_resources/ElementTypes.dat')!r},
 sAtomTypes={PAOLO_ATYPES!r},
 sBondTypes={os.path.join(ROOT,'cpp/common_resources/BondTypes.dat')!r},
 sAngleTypes={os.path.join(ROOT,'cpp/common_resources/AngleTypes.dat')!r},
 sDihedralTypes={os.path.join(ROOT,'cpp/common_resources/DihedralTypes.dat')!r})
print('UNEXPECTED_COMPLETE')
"""], capture_output=True, text=True)
    if rc.returncode == 0 or 'UNEXPECTED_COMPLETE' in rc.stdout:
        print('FAIL: sr_model=3 without fitted bundle did not abort'); print(rc.stdout[-500:], rc.stderr[-500:]); return 1
    print(f'  no-bundle SR3 abort OK (rc={rc.returncode})')

    # Successive reload in one process
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.loadEpairTypes(EPAIR_BUNDLE)
    mmff.loadEpairTypes(EPAIR_BUNDLE)  # clear+reload
    print('  successive loadEpairTypes OK')
    print('PASS negatives')
    return 0


def main():
    assert os.path.exists(EPAIR_BUNDLE) and os.path.exists(H2O_XYZ)
    fails = 0
    fails += test_sr_parity()
    fails += test_gpu_fp32_pack()
    fails += test_negatives()
    if fails:
        print(f'FITTED_BUNDLE_PARITY FAIL ({fails} sections)')
        return 1
    print('FITTED_BUNDLE_PARITY PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
