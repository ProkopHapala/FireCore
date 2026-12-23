"""Batch scan-matrix evaluation: evaluate many pairs in one process (GPU context and
kernel binaries are reused via eval_scan_pairs._get_shared_md), write per-pair CSVs + a
consolidated CSV summary.
Thin orchestration over epair_scan/eval_scan_pairs — no logic here.

Usage:
  python3 eval_scan_matrix.py [pair1 pair2 ...]   # ACC:DON, default = tier-1
  python3 eval_scan_matrix.py --full              # all 198 pair/site combos (prefer -y)
  python3 eval_scan_matrix.py --full --acc-first  # acceptor-first names only (~99)
"""
import sys, os, re, glob, time
sys.path.insert(0, os.path.abspath('.'))
sys.path.insert(0, os.path.abspath('../../..'))
import numpy as np
from eval_scan_pairs import evaluate_pair

SCAN_DIR = os.environ.get('WB97M_SCAN_DIR', '/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split')
MOL_DIR  = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'Paolos_Data', 'mol_xyzs')
OUTDIR   = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out_scan')
os.makedirs(OUTDIR, exist_ok=True)

TIER1 = [('H2O','H2O'), ('H2O','NH3'), ('NH3','NH3'), ('H2O','HCN'), ('HCN','H2O'), ('H2O','HCONH2'), ('HCONH2','H2O'), ('H2O','HCOOH'), ('NH3','HCOOH'), ('HCOOH','HCOOH'), ('C5H5N','H2O')]


def summarize(rows):
    """Return dict of key metrics for one z00 pair evaluation. Implementation+fit residual vs wb97m is informational (fit error dominates)."""
    x0max = max(r[0] for r in rows)
    ref = [r for r in rows if r[0] == x0max][0]
    xs  = np.array([r[0] for r in rows])
    Em  = np.array([r[1]-ref[1] for r in rows])
    Er  = np.array([r[2]-ref[2] for r in rows])
    sel = xs < 5.0
    d = (Em - Er)[sel]
    imin, jmin = int(np.argmin(Em)), int(np.argmin(Er))
    return dict(Emin_mod=Em[imin], x0_mod=xs[imin], Emin_ref=Er[jmin], x0_ref=xs[jmin], rms_meV=float(np.sqrt((d**2).mean()))*1000.0, max_meV=float(np.abs(d).max())*1000.0)


def discover_full_manifest(acc_first_only=False):
    """198 unique pair/site keys (orientation stripped). Prefer -y scan; fall back to -z.
    Returns list of dicts: key, path, slice_tag, sp0, sp1, status ('ok'|'no_monomer'|'no_scan')."""
    have = {os.path.splitext(f)[0] for f in os.listdir(MOL_DIR) if f.endswith('.xyz')}
    combos = {}
    for f in glob.glob(os.path.join(SCAN_DIR, '*.xyz')):
        b = os.path.basename(f)
        m = re.match(r'(.+)-([xyz])\.xyz$', b)
        if not m: continue
        key, orient = m.group(1), m.group(2)
        combos.setdefault(key, []).append((orient, f))
    entries = []
    for key in sorted(combos):
        # ACC-Ax_DON-Dy  OR  DON-Dx_ACC-Ay (donor-first half of the 198)
        m_acc = re.match(r'^(.+)-(A\d+)_(.+)-(D\d+)$', key)
        m_don = re.match(r'^(.+)-(D\d+)_(.+)-(A\d+)$', key)
        if m_acc:
            sp0, site0, sp1, site1 = m_acc.groups()
            order = 'acc_first'
        elif m_don:
            if acc_first_only: continue
            sp0, site0, sp1, site1 = m_don.groups()
            order = 'don_first'
        else:
            raise ValueError(f'unparsed pair/site key: {key}')
        orients = {o: p for o, p in combos[key]}
        prefer = 'y' if 'y' in orients else sorted(orients)[0]
        path = orients[prefer]
        # z 00 is the canonical in-plane slice used by G4.2/G4.4 drivers
        slice_tag = 'z 00'
        if 'HF' in (sp0, sp1) or sp0 not in have or sp1 not in have:
            status = 'no_monomer'
        elif not os.path.isfile(path):
            status = 'no_scan'
        else:
            status = 'ok'
        entries.append(dict(key=key, path=path, orient=prefer, slice_tag=slice_tag,
                            sp0=sp0, sp1=sp1, site0=site0, site1=site1, order=order, status=status))
    return entries


def run_matrix(pairs, slice_tag='z 00'):
    """Legacy ACC:DON tier interface — always A1_D1-y."""
    print(f"scan matrix batch: {len(pairs)} pairs, slice '{slice_tag}'", flush=True)
    lines = ['acceptor,donor,Emin_mod_eV,x0_mod_A,Emin_ref_eV,x0_ref_A,rms_meV,max_meV,status']
    nfail = 0
    t0 = time.time()
    for i, (acc, don) in enumerate(pairs):
        sf = os.path.join(SCAN_DIR, f"{acc}-A1_{don}-D1-y.xyz")
        if not os.path.isfile(sf):
            print(f"[{i+1}/{len(pairs)}] {acc}-{don}: FAIL (no scan file {sf})", flush=True)
            lines.append(f"{acc},{don},,,,,,,no_scan_file")
            nfail += 1
            continue
        print(f"[{i+1}/{len(pairs)}] evaluating {acc}-{don} ...", flush=True)
        try:
            rows, pairname, _, st = evaluate_pair(sf, slice_tag, verbose=False)
            s = summarize(rows)
            print(f"  -> min {s['Emin_mod']:+.4f} eV @{s['x0_mod']:.2f} (ref {s['Emin_ref']:+.4f} @{s['x0_ref']:.2f})  rms {s['rms_meV']:.1f} meV", flush=True)
            lines.append(f"{acc},{don},{s['Emin_mod']:.5f},{s['x0_mod']:.2f},{s['Emin_ref']:.5f},{s['x0_ref']:.2f},{s['rms_meV']:.2f},{s['max_meV']:.2f},ok")
        except Exception as e:
            print(f"  -> FAIL {type(e).__name__}: {str(e)[:120]}", flush=True)
            lines.append(f"{acc},{don},,,,,,,FAIL_{type(e).__name__}")
            nfail += 1
    outcsv = os.path.join(OUTDIR, f"matrix_summary_{slice_tag.replace(' ','')}.csv")
    with open(outcsv, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    print(f"batch done in {time.time()-t0:.1f}s. summary CSV: {outcsv}", flush=True)
    if nfail:
        print(f"SCAN_MATRIX FAIL ({nfail}/{len(pairs)} pairs failed)", flush=True)
        return 1
    print(f"SCAN_MATRIX PASS ({len(pairs)}/{len(pairs)} pairs evaluated)", flush=True)
    return 0


def _load_frozen_manifest():
    """Frozen expected key→status from matrix_manifest_frozen.csv (+ permitted skips)."""
    import csv
    here = os.path.dirname(os.path.abspath(__file__))
    path = os.path.join(here, 'matrix_manifest_frozen.csv')
    skips_path = os.path.join(here, 'matrix_permitted_skips.txt')
    if not os.path.isfile(path):
        raise FileNotFoundError(f'frozen matrix manifest missing: {path}')
    frozen = {}
    with open(path) as f:
        for r in csv.DictReader(f):
            frozen[r['key']] = r['expected_status']
    permitted = set()
    if os.path.isfile(skips_path):
        with open(skips_path) as f:
            for line in f:
                line = line.strip()
                if not line or line.startswith('#'): continue
                permitted.add(line.split('\t')[0].split()[0])
    return frozen, permitted


def run_full_matrix(acc_first_only=False):
    """Full 198-pair/site manifest. Unavailable (HF) recorded explicitly; only hard failures count as FAIL."""
    entries = discover_full_manifest(acc_first_only=acc_first_only)
    frozen, permitted = _load_frozen_manifest()
    if not acc_first_only and len(entries) != len(frozen):
        raise RuntimeError(f'manifest size drift: live={len(entries)} frozen={len(frozen)}')
    for e in entries:
        exp = frozen.get(e['key'])
        if exp is None and not acc_first_only:
            raise RuntimeError(f'live key not in frozen manifest: {e["key"]}')
        if exp is not None and e['status'] != exp:
            raise RuntimeError(f'status drift {e["key"]}: live={e["status"]} frozen={exp}')
        if e['status'] != 'ok' and e['key'] not in permitted:
            raise RuntimeError(f'unpermitted skip {e["key"]} status={e["status"]}')
    n_ok = sum(1 for e in entries if e['status'] == 'ok')
    n_skip = sum(1 for e in entries if e['status'] != 'ok')
    print(f"FULL MATRIX: {len(entries)} pair/site keys, {n_ok} mappable, {n_skip} unavailable/skipped (frozen OK)", flush=True)
    lines = ['key,order,sp0,site0,sp1,site1,orient,Emin_mod_eV,x0_mod_A,Emin_ref_eV,x0_ref_A,rms_meV,max_meV,status']
    nfail = 0
    t0 = time.time()
    i_eval = 0
    for i, e in enumerate(entries):
        if e['status'] != 'ok':
            print(f"[{i+1}/{len(entries)}] {e['key']}: SKIP ({e['status']})", flush=True)
            lines.append(f"{e['key']},{e['order']},{e['sp0']},{e['site0']},{e['sp1']},{e['site1']},{e['orient']},,,,,,,{e['status']}")
            continue
        i_eval += 1
        t1 = time.time()
        print(f"[{i+1}/{len(entries)}] evaluating {e['key']} ({i_eval}/{n_ok}) ...", flush=True)
        try:
            rows, _, _, _ = evaluate_pair(e['path'], e['slice_tag'], verbose=False)
            if not rows or not all(np.isfinite([r[1] for r in rows])):
                raise FloatingPointError('nonfinite model energies')
            s = summarize(rows)
            print(f"  -> min {s['Emin_mod']:+.4f} @{s['x0_mod']:.2f}  rms {s['rms_meV']:.1f} meV  ({time.time()-t1:.2f}s)", flush=True)
            lines.append(f"{e['key']},{e['order']},{e['sp0']},{e['site0']},{e['sp1']},{e['site1']},{e['orient']},"
                         f"{s['Emin_mod']:.5f},{s['x0_mod']:.2f},{s['Emin_ref']:.5f},{s['x0_ref']:.2f},{s['rms_meV']:.2f},{s['max_meV']:.2f},ok")
        except Exception as ex:
            print(f"  -> FAIL {type(ex).__name__}: {str(ex)[:160]}", flush=True)
            lines.append(f"{e['key']},{e['order']},{e['sp0']},{e['site0']},{e['sp1']},{e['site1']},{e['orient']},,,,,,,FAIL_{type(ex).__name__}")
            nfail += 1
    tag = 'accfirst' if acc_first_only else 'full198'
    outcsv = os.path.join(OUTDIR, f"matrix_summary_{tag}.csv")
    with open(outcsv, 'w') as f:
        f.write('\n'.join(lines) + '\n')
    wall = time.time() - t0
    print(f"full matrix done in {wall:.1f}s. summary CSV: {outcsv}", flush=True)
    print(f"  evaluated={n_ok-nfail}/{n_ok}  skipped_unavailable={n_skip}  hard_fail={nfail}", flush=True)
    if nfail:
        print(f"SCAN_MATRIX FAIL ({nfail} hard failures)", flush=True)
        return 1
    print(f"SCAN_MATRIX PASS (all mappable entries ok; HF/unavailable recorded)", flush=True)
    return 0


if __name__ == '__main__':
    args = sys.argv[1:]
    if '--full' in args:
        acc_first = '--acc-first' in args
        sys.exit(run_full_matrix(acc_first_only=acc_first))
    pairs = [tuple(p.split(':')) for p in args if not p.startswith('--')] if args else TIER1
    sys.exit(run_matrix(pairs))
