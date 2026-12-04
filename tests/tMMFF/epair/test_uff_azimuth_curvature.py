#!/usr/bin/env python3
"""#56 — UFF+PN azimuth collective curvature vs coordination.

assignUFFparams_azimuth_PN places one planar dihedral E–host–R–W per real wing
with k = Ksp*Ksp_Scale (=Ksp*3). UFF form K(1+cos(nφ−d)), n=2,d=−1 →
E = K(1−cos(2φ)) = 2K sin²(φ) ≈ 2K φ² (φ in rad).

Gate: rotate one epair about the host–R bond; Ed must rise as ~ n_wings * 2K φ²
near planar equilibrium (collective curvature scales with wing count).

Run from tests/tMMFF/epair:
    python3 -u test_uff_azimuth_curvature.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
MOL = os.path.join(HERE, 'Paolos_Data/mol_xyzs')


def _init(xyz):
    from pyBall import MMFF as mmff
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.init(
        xyz_name=os.path.join(MOL, xyz), bMMFF=True, bUFF=True, bEpairs=True, bPNLayout=True,
        nPBC=(0, 0, 0), gridStep=-1.0, sr_model=0, SRcut=4.0, sEpairs=1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=PAOLO,
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
    )
    mmff.init_buffers(bUFF=True)
    mmff.getBuffs_UFF()
    return mmff


def _rotate_about_axis(p, origin, axis, phi):
    """Rodrigues rotate point p about origin+axis by phi (rad)."""
    a = axis / np.linalg.norm(axis)
    v = p - origin
    c, s = np.cos(phi), np.sin(phi)
    return origin + v * c + np.cross(a, v) * s + a * np.dot(a, v) * (1.0 - c)


def measure(xyz, phi_deg=(2.0, 4.0, 6.0), rel_tol=0.25):
    print(f'\n=== UFF azimuth curvature: {xyz}')
    mmff = _init(xyz)
    natoms = int(mmff.natoms)
    ndih = int(mmff.ndihedrals)
    pn = mmff.getPNTopology(natoms)
    idum0 = int(pn['idum0']); ndum = int(pn['ndum'])
    dihAtoms = np.array(mmff.dihAtoms, dtype=np.int32).reshape(-1, 4)
    dihParams = np.array(mmff.dihParams, dtype=np.float64).reshape(-1, 3)
    print(f'  natoms={natoms} idum0={idum0} ndum={ndum} ndihedrals={ndih}')
    if ndih < 1:
        print('FAIL: need azimuth dihedrals'); return 1
    # Pick first epair endpoint that appears as dihedral atom[0]
    iE = None; iH = None; iR = None; Ks = []; n_wings = 0
    for id_ in range(ndih):
        a = dihAtoms[id_]
        if a[0] < idum0: continue
        if iE is None:
            iE, iH, iR = int(a[0]), int(a[1]), int(a[2])
        if int(a[0]) == iE and int(a[1]) == iH and int(a[2]) == iR:
            n_wings += 1
            Ks.append(float(dihParams[id_, 0]))
    if iE is None:
        print('FAIL: no epair-leading dihedral'); return 1
    K = float(np.mean(Ks))
    if not (K > 0) or abs(max(Ks) - min(Ks)) > 1e-12:
        print(f'FAIL: inconsistent/nonpositive Ks={Ks}'); return 1
    print(f'  epair iE={iE} host={iH} R={iR} n_wings={n_wings} K={K:.6f} eV')
    apos0 = np.array(mmff.apos[:, :3], dtype=np.float64).copy()
    origin = apos0[iH].copy()
    axis = apos0[iR] - apos0[iH]
    # Baseline Ed at construction (should be ~0)
    mmff.eval()
    Ed0 = float(mmff.Es[3])
    print(f'  Ed0={Ed0:+.6e} eV')
    # Small-φ quadratic: E ≈ n_wings * 2 K φ² → E/φ² ≈ 2 * n_wings * K
    pred_coeff = 2.0 * n_wings * K   # E/φ²
    print(f'  predicted E/φ² = 2*n_wings*K = {pred_coeff:.6f} eV/rad²')
    coeffs = []
    for deg in phi_deg:
        phi = np.deg2rad(deg)
        apos = apos0.copy()
        apos[iE] = _rotate_about_axis(apos0[iE], origin, axis, phi)
        mmff.apos[:, :3] = apos
        mmff.DOFs[:, :3] = apos   # DOFs view may share or mirror apos
        mmff.eval()
        Ed = float(mmff.Es[3]) - Ed0
        coeff = Ed / (phi * phi)
        coeffs.append(coeff)
        print(f'  φ={deg:.1f}°  ΔEd={Ed:+.6e}  E/φ²={coeff:.6f}  (pred {pred_coeff:.6f})')
        if not np.isfinite(Ed) or Ed < 0:
            print(f'FAIL: nonfinite or negative ΔEd at φ={deg}'); return 1
    # Use smallest φ (least anharmonic) for ratio gate
    ratio = coeffs[0] / pred_coeff
    print(f'  curvature ratio measured/pred @ {phi_deg[0]}° = {ratio:.4f} (tol ±{rel_tol})')
    if abs(ratio - 1.0) > rel_tol:
        print(f'FAIL: collective curvature not matching n_wings*2K'); return 1
    # Cross-check: larger φ still within 2x (anharmonicity allowed)
    for c, deg in zip(coeffs, phi_deg):
        if abs(c / pred_coeff - 1.0) > max(rel_tol * 2, 0.5):
            print(f'FAIL: curvature drifted badly at φ={deg}'); return 1
    print(f'  PASS {xyz} (n_wings={n_wings})')
    return 0


def main():
    rc = 0
    # CH2O: carbonyl O → 2 H wings on C → n_wings=2 per epair
    rc |= measure('CH2O.xyz')
    # HCOOH: carbonyl O same pattern (C has H + OH as wings; OH is real → typically 2 wings)
    rc |= measure('HCOOH.xyz')
    if rc == 0:
        print('\nUFF_AZIMUTH_CURVATURE PASS')
    return rc


if __name__ == '__main__':
    sys.exit(main())
