#!/usr/bin/env python3
"""#56 — Frozen scan-matrix site/slice manifest + permitted-skip list.

Gates (no GPU eval — validates discovery + scan-file integrity):
  - discover_full_manifest() matches matrix_manifest_frozen.csv exactly (key, order, sites, status)
  - every non-ok status is in matrix_permitted_skips.txt
  - for every ok entry: scan file present, finite Etot, strictly increasing unique x0, valid n0 fragment bound

Run from tests/tMMFF/epair:
    python3 -u test_matrix_manifest.py
"""
import os, sys, csv
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.abspath(os.path.join(HERE, '../../..')))

from eval_scan_matrix import discover_full_manifest, SCAN_DIR
from epair_scan import parse_scan_frames

FROZEN = os.path.join(HERE, 'matrix_manifest_frozen.csv')
SKIPS  = os.path.join(HERE, 'matrix_permitted_skips.txt')


def load_frozen():
    rows = []
    with open(FROZEN) as f:
        for r in csv.DictReader(f):
            rows.append(r)
    return rows


def load_permitted_skips():
    keys = set()
    with open(SKIPS) as f:
        for line in f:
            line = line.strip()
            if not line or line.startswith('#'): continue
            keys.add(line.split('\t')[0].split()[0])
    return keys


def check_scan_integrity(path, slice_tag='z 00'):
    frames = parse_scan_frames(path, slice_tag)
    if not frames:
        raise ValueError(f'empty slice {slice_tag!r} in {path}')
    xs = np.array([fr['x0'] for fr in frames], dtype=np.float64)
    Es = np.array([fr['etot'] for fr in frames], dtype=np.float64)
    if not np.isfinite(Es).all():
        raise ValueError(f'nonfinite Etot in {path}')
    if len(xs) != len(set(xs.tolist())):
        raise ValueError(f'duplicate x0 in {path}: {xs}')
    if not np.all(np.diff(xs) > 0):
        raise ValueError(f'x0 not strictly increasing in {path}: {xs}')
    n0 = int(frames[0]['n0'])
    nat = frames[0]['pos'].shape[0]
    if not (1 <= n0 < nat):
        raise ValueError(f'invalid fragment bound n0={n0} nat={nat} in {path}')
    for fr in frames:
        if int(fr['n0']) != n0:
            raise ValueError(f'n0 changes across frames in {path}')
        if fr['pos'].shape[0] != nat:
            raise ValueError(f'natoms changes across frames in {path}')
    return len(frames), float(xs[0]), float(xs[-1]), n0, nat


def main():
    assert os.path.isfile(FROZEN), FROZEN
    assert os.path.isfile(SKIPS), SKIPS
    frozen = load_frozen()
    permitted = load_permitted_skips()
    live = discover_full_manifest()
    print(f'#56 matrix manifest: frozen={len(frozen)} live={len(live)} permitted_skips={len(permitted)}')
    if len(frozen) != len(live):
        print(f'FAIL count mismatch frozen={len(frozen)} live={len(live)}'); return 1
    live_by_key = {e['key']: e for e in live}
    n_ok = n_skip = 0
    for i, fr in enumerate(frozen):
        key = fr['key']
        if key not in live_by_key:
            print(f'FAIL frozen key missing from discovery: {key}'); return 1
        e = live_by_key[key]
        for fld in ('order', 'sp0', 'site0', 'sp1', 'site1', 'orient'):
            if str(e[fld]) != str(fr[fld]):
                print(f'FAIL {key}.{fld}: frozen={fr[fld]!r} live={e[fld]!r}'); return 1
        if str(e['status']) != str(fr['expected_status']):
            print(f'FAIL {key}.status: frozen={fr["expected_status"]!r} live={e["status"]!r}'); return 1
        if e['status'] != 'ok':
            if key not in permitted:
                print(f'FAIL skip {key} status={e["status"]} not in permitted list'); return 1
            n_skip += 1
            continue
        n_ok += 1
        # integrity on every ok entry (cheap — parse xyz only)
        try:
            nf, xlo, xhi, n0, nat = check_scan_integrity(e['path'], e['slice_tag'])
        except Exception as ex:
            print(f'FAIL scan integrity {key}: {ex}'); return 1
        if i < 3 or i == len(frozen) - 1:
            print(f'  ok {key}: nframes={nf} x0=[{xlo:.2f},{xhi:.2f}] n0={n0}/{nat}')
    # every live skip must be permitted + frozen
    frozen_keys = {fr['key'] for fr in frozen}
    for e in live:
        if e['key'] not in frozen_keys:
            print(f'FAIL live key not in frozen: {e["key"]}'); return 1
        if e['status'] != 'ok' and e['key'] not in permitted:
            print(f'FAIL unpermitted skip {e["key"]}'); return 1
    print(f'  evaluated_ok={n_ok} permitted_skip={n_skip} SCAN_DIR={SCAN_DIR}')
    print('MATRIX_MANIFEST PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
