#!/usr/bin/env python3
"""G4.3 / #36 — float64-aware oracle gates + channel-level force decomposition + permutation freeze.

Predeclared gates (do not tune after first run):
  Water GPU↔FitREQH shifted-curve: RMS <= 0.02 meV, max <= 0.1 meV (x0 < 5 A) — G4.3 R0.2 carry-over
  Larger/collision pair (C4H3NO2–C4H5N H_N): RMS <= 0.5 meV, max <= 2.0 meV (float32 portable)
  Channel additivity (nonbonded): E_full ≈ E_base+ΔSR+ΔH2; same for forces (atol 2e-5 eV/A)
  FD plateau at h=1e-3: relative |Ffd−Fana| < 5e-2 on real atoms (float32 energy noise)
  Bond-transfer permutation freeze: 3 seeded shuffles of H2O dimer input — energy + remapped forces match

Run from tests/tMMFF/epair:
    python3 -u test_g43_channel_forces.py
"""
import os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)

from epair_scan import SCAN_DIR, parse_scan_frames, parse_pair_name, load_species_mapping
from epair_system import build_system
from fitref_oracle import evaluate_reference
from eval_scan_pairs import evaluate_pair
from intramolecular_probe import ChannelEvaluator, CHANNELS
from paolo_sr import load_paolo_atom_types

OUT = os.path.join(HERE, 'out_scan')
os.makedirs(OUT, exist_ok=True)

# Predeclared tolerances
WATER_RMS_meV, WATER_MAX_meV = 0.02, 0.1
LARGE_RMS_meV, LARGE_MAX_meV = 0.5, 2.0
FD_REL_TOL = 5e-2
PERM_E_ATOL = 1e-4   # eV; float32 gather noise across rebuilds
PERM_F_ATOL = 5e-4   # eV/A


def shifted_residual(rows_gpu, rows_ref, rms_tol, max_tol, tag):
    xg = [r[0] for r in rows_gpu]; xr = [r[0] for r in rows_ref]
    if len(xg) != len(xr) or max(abs(a - b) for a, b in zip(xg, xr)) > 1e-9:
        raise ValueError(f'{tag}: x0 grids differ')
    Eg = np.array([r[1] for r in rows_gpu]); Er = np.array([r[1] for r in rows_ref]); xs = np.array(xg)
    d = (Eg - Eg[-1]) - (Er - Er[-1])
    sel = xs < 5.0
    rms = float(np.sqrt((d[sel] ** 2).mean()) * 1000)
    mx = float(np.abs(d[sel]).max()) * 1000
    ok = rms <= rms_tol and mx <= max_tol
    print(f'  {tag}: RMS {rms:.4f} meV max {mx:.4f} meV (gates {rms_tol}/{max_tol}) -> {"PASS" if ok else "FAIL"}', flush=True)
    return ok, rms, mx


def build_scan_system(scanfile, slice_tag, x0_target):
    frames = parse_scan_frames(scanfile, slice_tag)
    iframe = int(np.argmin([abs(f['x0'] - x0_target) for f in frames]))
    f0, fs = frames[0], frames[iframe]
    n0, nat = f0['n0'], len(f0['labels'])
    acc, don = parse_pair_name(scanfile)
    at = load_paolo_atom_types(ROOT)
    ta, ba = load_species_mapping(acc, f0['labels'], f0['pos'], f0['qs'], 0, n0, at, verbose=False)
    td, bd = load_species_mapping(don, f0['labels'], f0['pos'], f0['qs'], n0, nat, at, verbose=False)
    types = ta + td
    bonds = ba + [(a + n0, b + n0) for a, b in bd]
    frag_of = [0] * n0 + [1] * (nat - n0)
    mm, info = build_system(types, fs['pos'].copy(), f0['qs'].copy(), bonds, at, frag_of=frag_of)
    return mm, info, types, fs['x0'], frames


def channel_force_checks(scanfile, slice_tag, x0):
    """Channel additivity + FD force plateau on one frozen frame (nonbonded-only)."""
    mm, info, types, x_used, _ = build_scan_system(scanfile, slice_tag, x0)
    print(f'  channel frame x0={x_used:.2f} natoms={info["natoms"]} ndum={info["ndum"]}', flush=True)
    ev = ChannelEvaluator(mm, info)
    xyz = mm.apos[:, :3].astype(np.float64)
    E, F = ev.evaluate(xyz, nonbonded_only=True)
    for ch, e in zip(CHANNELS, E):
        print(f'    {ch:4s}: E={e:+.8f} eV  Fmax={np.abs(F[CHANNELS.index(ch)][:info["idum0"]]).max():.4e}', flush=True)
    # additivity: full - base == (SR - base) + (H2 - base)
    de = E[1:] - E[0]
    df = F[1:] - F[0]
    e_err = abs(de[2] - (de[0] + de[1]))
    f_err = float(np.abs(df[2] - (df[0] + df[1])).max())
    print(f'    additivity: |E_full-(SR+H2)|={e_err:.3e} eV  |F|max={f_err:.3e} eV/A', flush=True)
    if e_err > 2e-6 or f_err > 2e-5:
        print('    FAIL channel additivity'); return False
    # FD of full-channel nonbonded energy vs analytic forces (real atoms only)
    idum0 = info['idum0']
    Fana = F[3]  # full
    def E_at(pos):
        return float(ev.evaluate(pos, nonbonded_only=True)[0][3])
    h = 1e-3
    Ffd = np.zeros((idum0, 3), dtype=np.float64)
    for i in range(idum0):
        for d in range(3):
            pp = xyz.copy(); pm = xyz.copy()
            pp[i, d] += h; pm[i, d] -= h
            Ffd[i, d] = -(E_at(pp) - E_at(pm)) / (2 * h)
    err = float(np.abs(Ffd - Fana[:idum0]).max())
    mag = float(np.abs(Fana[:idum0]).max())
    rel = err / max(mag, 1e-12)
    print(f'    FD h={h:g}: max|Ffd-Fana|={err:.3e} Fmax={mag:.3e} rel={rel:.3e} (tol {FD_REL_TOL})', flush=True)
    if rel > FD_REL_TOL:
        print('    FAIL FD force plateau'); return False
    print('    channel+FD PASS', flush=True)
    return True


def permutation_freeze(scanfile, slice_tag, x0, n_perm=3, seed=7):
    """Shuffle input atom order; energy and forces remapped by atom2orig must match."""
    frames = parse_scan_frames(scanfile, slice_tag)
    iframe = int(np.argmin([abs(f['x0'] - x0) for f in frames]))
    f0, fs = frames[0], frames[iframe]
    n0, nat = f0['n0'], len(f0['labels'])
    acc, don = parse_pair_name(scanfile)
    at = load_paolo_atom_types(ROOT)
    ta, ba = load_species_mapping(acc, f0['labels'], f0['pos'], f0['qs'], 0, n0, at, verbose=False)
    td, bd = load_species_mapping(don, f0['labels'], f0['pos'], f0['qs'], n0, nat, at, verbose=False)
    types0 = ta + td
    bonds0 = ba + [(a + n0, b + n0) for a, b in bd]
    frag0 = [0] * n0 + [1] * (nat - n0)
    pos0, qs0 = fs['pos'].copy(), f0['qs'].copy()
    mm0, info0 = build_system(types0, pos0, qs0, bonds0, at, frag_of=frag0)
    ev0 = ChannelEvaluator(mm0, info0)
    E0, F0 = ev0.evaluate(mm0.apos[:, :3].astype(np.float64), nonbonded_only=True)
    # reference forces in original input order for real atoms
    F0_orig = np.zeros((nat, 3), dtype=np.float64)
    for ib in range(info0['idum0']):
        F0_orig[int(mm0.atom2orig[ib])] = F0[3, ib]
    rng = np.random.default_rng(seed)
    ok = True
    for ip in range(n_perm):
        # shuffle within each fragment separately (preserves n0 split / frag identity)
        p_acc = rng.permutation(n0); p_don = rng.permutation(nat - n0) + n0
        perm = np.concatenate([p_acc, p_don])
        inv = np.empty_like(perm); inv[perm] = np.arange(nat)
        types = [types0[i] for i in perm]
        pos = pos0[perm]; qs = qs0[perm]
        bonds = [(int(inv[a]), int(inv[b])) for a, b in bonds0]
        frag = [frag0[i] for i in perm]
        mm, info = build_system(types, pos, qs, bonds, at, frag_of=frag)
        if info['ndum'] != info0['ndum'] or info['natoms'] != info0['natoms']:
            print(f'    FAIL perm{ip}: topology size changed'); ok = False; continue
        ev = ChannelEvaluator(mm, info)
        E, F = ev.evaluate(mm.apos[:, :3].astype(np.float64), nonbonded_only=True)
        # map forces back to original input indices
        F_orig = np.zeros((nat, 3), dtype=np.float64)
        for ib in range(info['idum0']):
            # builder atom ib came from permuted input atom atom2orig[ib]; original index = perm[that]
            F_orig[int(perm[int(mm.atom2orig[ib])])] = F[3, ib]
        dE = abs(float(E[3] - E0[3]))
        dF = float(np.abs(F_orig - F0_orig).max())
        print(f'    perm{ip}: |dE|={dE:.3e} eV  |dF|max={dF:.3e} eV/A', flush=True)
        if dE > PERM_E_ATOL or dF > PERM_F_ATOL:
            print(f'    FAIL perm{ip} freeze'); ok = False
    if ok: print('    permutation freeze PASS', flush=True)
    return ok


def main():
    t0 = time.time()
    nfail = 0
    atom_types = load_paolo_atom_types(ROOT)

    # --- 1) tightened water oracle + portable large-pair oracle
    print('=== G4.3 oracle tolerances', flush=True)
    for (acc, don), rms_tol, max_tol in [
        (('H2O', 'H2O'), WATER_RMS_meV, WATER_MAX_meV),
        (('C4H3NO2', 'C4H5N'), LARGE_RMS_meV, LARGE_MAX_meV),  # H_N label collision
    ]:
        sf = os.path.join(SCAN_DIR, f'{acc}-A1_{don}-D1-y.xyz')
        print(f'[{acc}-{don}]', flush=True)
        rows_gpu, _, _, _ = evaluate_pair(sf, 'z 00', verbose=False)
        rows_ref = evaluate_reference(sf, 'z 00', atom_types, OUT, verbose=False)
        ok, _, _ = shifted_residual(rows_gpu, rows_ref, rms_tol, max_tol, f'{acc}-{don}')
        if not ok: nfail += 1

    # --- 2) channel force decomposition + FD
    print('\n=== channel force decomposition', flush=True)
    for acc, don in [('H2O', 'H2O'), ('C4H3NO2', 'C4H5N')]:
        sf = os.path.join(SCAN_DIR, f'{acc}-A1_{don}-D1-y.xyz')
        print(f'[{acc}-{don}]', flush=True)
        if not channel_force_checks(sf, 'z 00', 2.5):
            nfail += 1

    # --- 3) bond-transfer permutation freeze
    print('\n=== bond-transfer permutation freeze', flush=True)
    sf = os.path.join(SCAN_DIR, 'H2O-A1_H2O-D1-y.xyz')
    if not permutation_freeze(sf, 'z 00', 2.5, n_perm=3, seed=7):
        nfail += 1

    print(f'\nwall {time.time()-t0:.1f}s', flush=True)
    if nfail:
        print(f'G4.3_CHANNEL_FORCES FAIL ({nfail} checks)'); return 1
    print('G4.3_CHANNEL_FORCES PASS'); return 0


if __name__ == '__main__':
    sys.exit(main())
