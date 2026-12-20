#!/usr/bin/env python3
"""pack_system preflight rejection regression tests (review 2026-12-20, P2.14).

Each guard must REJECT the defect it was written for, with a clear error — these are the
silent-wrong-physics channels the review uncovered:
  1. P0.6 synthetic SR placeholder params must be rejected unless init_PN(allow_synthetic=True)
  2. P0.7 missing/singular lattice under active PBC must be rejected (the zero-lattice NaN channel)
  3. P2.12 exclusion rows violating the kernel's atom-major/image-minor ordering must be rejected
     (the merge cursor in relax_nonbond_pn.cl silently misses exclusions for misordered rows)
  4. positive control: a correctly built system passes all preflights

Run from tests/tMMFF/epair:
    python3 -u test_pack_preflight.py
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)
sys.path.insert(0, HERE)


def build_water_pbc():
    """Canonical small system: 4 waters in a 10 A cubic box, fitted bundle injected."""
    from epair_system import build_system, load_paolo_atom_types
    atom_types = load_paolo_atom_types(ROOT)
    types, pos, qs, bonds, frags = [], [], [], [], []
    r0, a = 0.9572, 104.52 * np.pi / 180.0
    for iw in range(4):
        i0 = len(types)
        c = np.array([2.0 + iw * 2.2, 2.0, 2.0])
        types += ['O1', 'H7', 'H7']
        qs += [-0.679, 0.340, 0.339]
        pos.append(c)
        pos.append(c + np.array([r0, 0, 0]))
        pos.append(c + np.array([r0 * np.cos(a), r0 * np.sin(a), 0]))
        bonds += [[i0, i0 + 1], [i0, i0 + 2]]
        frags += [iw, iw, iw]
    L = 10.0
    lvec = np.array([[L, 0, 0], [0, L, 0], [0, 0, L]], dtype=np.float32)
    mm, info = build_system(types, np.array(pos), np.array(qs), bonds, atom_types,
                            frag_of=frags, nPBC=(1, 1, 1), lvec=lvec)
    return mm, info


def make_md(mm):
    from pyBall.OCL.MolecularDynamics import MolecularDynamics
    md = MolecularDynamics(nloc=32, enable_nonbond=True)
    md.realloc(mm, nSystems=1)
    md.setup_kernels()
    md.init_PN(sr_model=3, SRcut=4.0, sEpairs=1.0, mode='split', idum0=int(mm.idum0), ndum=int(mm.ndum),
               Rdamp=0.0, alphaMorse=1.6)
    md.nPBC = (1, 1, 1)
    return md


def expect_raise(label, fn, needle):
    try:
        fn()
    except ValueError as e:
        if needle in str(e):
            print(f'  PASS {label}: rejected with expected error')
            return True
        print(f'  FAIL {label}: raised ValueError but wrong message: {e}')
        return False
    except Exception as e:
        print(f'  FAIL {label}: raised unexpected {type(e).__name__}: {e}')
        return False
    print(f'  FAIL {label}: NOT rejected — preflight guard missing/inactive')
    return False


def main():
    print('=== pack_system preflight rejection tests')
    fails = []

    mm, info = build_water_pbc()

    # --- positive control first: valid system must pack cleanly ---
    try:
        md = make_md(mm)
        md.pack_system(0, mm)
        print('  PASS positive control: valid fitted system packs without error')
    except Exception as e:
        fails.append(f'positive control failed: {type(e).__name__}: {e}')

    # --- P0.6: synthetic provenance rejected ---
    origin_bak = mm.srParams_origin
    mm.srParams_origin = 'synthetic'
    ok = expect_raise('P0.6 synthetic-params guard', lambda: make_md(mm).pack_system(0, mm), 'synthetic')
    if not ok: fails.append('P0.6 synthetic guard did not reject')
    mm.srParams_origin = origin_bak

    # --- P0.7: missing lattice under PBC rejected ---
    lvec_bak = getattr(mm, 'lvec', None)
    mm.lvec = None
    ok = expect_raise('P0.7 missing-lattice guard', lambda: make_md(mm).pack_system(0, mm), 'lvec')
    if not ok: fails.append('P0.7 missing-lattice guard did not reject')
    # singular lattice
    mm.lvec = np.zeros((3, 3), dtype=np.float32)
    ok = expect_raise('P0.7 singular-lattice guard', lambda: make_md(mm).pack_system(0, mm), 'singular')
    if not ok: fails.append('P0.7 singular-lattice guard did not reject')
    mm.lvec = lvec_bak

    # --- P2.12: exclusion atom-major violation rejected ---
    # Craft a row violating atom-major ordering: entries for atom 3 then atom 1 (image-encoded so
    # raw-int sort would misleadingly accept/reject wrong rows). Valid rows must be atom-non-decreasing.
    excl_bak = mm.excl.copy() if getattr(mm, 'excl', None) is not None else None
    if excl_bak is None:
        fails.append('mm.excl missing — cannot test exclusion ordering guard')
    else:
        natoms = int(mm.natoms)
        row = np.full(16, -1, dtype=np.int32)
        key_a3 = ((13 + 1) << 24) | 3   # atom 3 in image 13 (zero-shift for nPBC=(1,1,1) is index 13)
        key_a1 = ((13 + 1) << 24) | 1   # atom 1 same image — atoms descend 3 -> 1: violation
        row[0], row[1] = key_a3, key_a1
        mm.excl[0, :] = row
        ok = expect_raise('P2.12 atom-major ordering guard', lambda: make_md(mm).pack_system(0, mm), 'atom-major')
        if not ok: fails.append('P2.12 ordering guard did not reject atom-descending row')
        mm.excl[:] = excl_bak

    # --- R2.7-P2: init_PN settings inconsistent with the fitted bundle config rejected ---
    def pack_mismatched():
        from pyBall.OCL.MolecularDynamics import MolecularDynamics
        md = MolecularDynamics(nloc=32, enable_nonbond=True)
        md.realloc(mm, nSystems=1)
        md.setup_kernels()
        md.init_PN(sr_model=3, SRcut=3.0, sEpairs=1.0, mode='split', idum0=int(mm.idum0), ndum=int(mm.ndum), Rdamp=0.0, alphaMorse=1.6)  # SRcut 3.0 != bundle 4.0
        md.nPBC = (1, 1, 1)
        md.pack_system(0, mm)
    ok = expect_raise('R2.7-P2 bundle-config consistency guard', pack_mismatched, 'inconsistent with the fitted bundle')
    if not ok: fails.append('R2.7-P2 consistency guard did not reject SRcut mismatch')

    # --- R2.7-P0.4: post-encoding canonicalization — bare-then-encoded mixed row gets fixed, not silently broken ---
    if excl_bak is not None:
        row = np.full(16, -1, dtype=np.int32)
        row[0] = 5                                  # bare atom 5 (encodes to central image 14 key)
        row[1] = ((1 + 1) << 24) | 5                # atom 5 pre-encoded in image 1 — post-encoding order becomes [14,2]: violation
        mm.excl[0, :] = row
        import io, contextlib
        buf = io.StringIO()
        try:
            with contextlib.redirect_stdout(buf):
                make_md(mm).pack_system(0, mm)
            if 'canonicalized' in buf.getvalue():
                print('  PASS R2.7-P0.4 post-encoding canonicalization fired on mixed bare/encoded row')
            else:
                fails.append('R2.7-P0.4 canonicalization did not fire (no NOTE in output)')
        except Exception as e:
            fails.append(f'R2.7-P0.4 canonicalization test errored: {type(e).__name__}: {e}')
        mm.excl[:] = excl_bak

    if fails:
        for f in fails: print(f'FAIL: {f}')
        print('PACK_PREFLIGHT FAIL')
        return 1
    print('PACK_PREFLIGHT PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
