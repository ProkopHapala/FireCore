"""N4: honest sampling statistics — torsion observables, global-mean autocorrelation, NOT CONVERGED reporting.
Implements doc/Tasks/HbondEpair/next_steps_after_T4_experiment_2026-12-22.md section N4:
  - observables are cos/sin of all heavy-atom torsions (never one end-to-end distance)
  - mean and variance over ALL replicas and times — never per-replica means (subtracting a per-replica mean
    from a series shorter than tau makes tau appear to grow with run length — the old metric's crime)
  - if correlation has not dropped below 0.05 within a third of the run: report NOT CONVERGED, tau > X
"""
import numpy as np


def heavy_torsions_from_neighs(neighs, natoms, zmax=1):
    """Enumerate unique heavy-atom torsions i-j-k-l from a neighbor table.
    neighs: (natoms,4) int — neighbor atom indices, -1 = none. Heavy = index < natoms and not hydrogen:
    caller passes only heavy-atom connectivity (hydrogens excluded by mask). zmax: atomic numbers <= zmax are 'light' (H=1).
    Returns list of (i,j,k,l) tuples with i<j canonical orientation dedup."""
    raise NotImplementedError  # use heavy_torsions_from_bonds — neighbor tables are kernel-layout dependent


def heavy_torsions_from_bonds(bonds, atomic_numbers):
    """Enumerate unique heavy-atom torsions from a bond list. bonds: (nb,2) int atom indices.
    atomic_numbers: (na,) int — H (Z=1) excluded. A torsion i-j-k-l exists when i-j, j-k, k-l are bonds,
    all four atoms heavy, i!=l. Canonicalized so each geometrical torsion appears once.
    Returns (nt,4) int array."""
    heavy = set(np.nonzero(np.asarray(atomic_numbers) > 1)[0].tolist())
    adj = {a: set() for a in heavy}
    for a, b in bonds:
        a, b = int(a), int(b)
        if a in heavy and b in heavy:
            adj[a].add(b); adj[b].add(a)
    tors = set()
    for j in heavy:
        for k in adj[j]:
            if k <= j: continue   # central bond once
            for i in adj[j]:
                if i == k: continue
                for l in adj[k]:
                    if l == j or l == i: continue
                    t = (i, j, k, l)
                    tcan = min(t, t[::-1])
                    tors.add(tcan)
    return np.array(sorted(tors), dtype=np.int32)


def torsion_cos_sin(pos, tors):
    """pos: (...,na,3) float positions; tors: (nt,4). Returns (...,nt,2) cos/sin of each dihedral.
    Standard dihedral: angle between planes (i,j,k) and (j,k,l), sign convention irrelevant for autocorrelation."""
    i, j, k, l = tors[:, 0], tors[:, 1], tors[:, 2], tors[:, 3]
    p0 = pos[..., i, :]; p1 = pos[..., j, :]; p2 = pos[..., k, :]; p3 = pos[..., l, :]
    b0 = p1 - p0; b1 = p2 - p1; b2 = p3 - p2
    b1n = b1 / (np.linalg.norm(b1, axis=-1, keepdims=True) + 1e-30)
    v = b0 - (b0 * b1n).sum(-1, keepdims=True) * b1n
    w = b2 - (b2 * b1n).sum(-1, keepdims=True) * b1n
    x = (v * w).sum(-1)
    cr = np.cross(b1n, v, axis=-1) if hasattr(np, 'cross') else np.cross(b1n, v)
    y = (cr * w).sum(-1)
    nrm = np.sqrt(x * x + y * y) + 1e-30
    return np.stack([x / nrm, y / nrm], axis=-1)   # normalized — robust to degenerate linear geometries


def pooled_autocorr(series, nlag):
    """series: (ntime, nrep[, nchan]) float — observable values. Returns normalized autocorrelation C(lag),
    lags 0..nlag-1, averaged over replicas and channels.
    Mean subtraction is PER CHANNEL but pooled over replicas x times (third review 2026-12-22): a single scalar
    mean over all channels is wrong whenever channel equilibrium means differ (e.g. cos<t> != 0 vs sin<t> == 0) —
    the unsubtracted offset never decorrelates and fakes an infinite tau (synthetic tau=100 read as NOT CONVERGED).
    Per-replica means stay forbidden: they are noisy estimates of the equilibrium mean and erase slow modes."""
    if series.ndim == 2: series = series[:, :, None]
    nt, nr, nc = series.shape
    mu = series.mean(axis=(0, 1), keepdims=True)          # (1,1,nc) — ensemble estimate of each channel's equilibrium mean
    x = series - mu
    var = (x ** 2).mean(axis=(0, 1))                      # (nc,) per-channel variance
    live = var > 1e-30
    if not live.any(): return np.zeros(nlag)              # frozen observable — zero variance means no decorrelation information
    ac = np.zeros(nlag)
    cnt = np.zeros(nlag)
    for lag in range(nlag):
        num = (x[:nt - lag] * x[lag:]).mean(axis=(0, 1))  # (nc,) per-channel unnormalized autocovariance pooled over replicas
        w = live.astype(float)
        ac[lag] = float((num * w / np.where(live, var, 1.0)).sum() / w.sum())
    return ac


def estimate_tau(ac, stride, ntime, thresh=0.05):
    """ac: normalized autocorrelation at lags (in units of stride). stride: steps between samples.
    ntime: total run length in steps. Returns (tau_steps, converged, detail).

    Method: exponential fit of log(C) over the well-sampled decay region C in [thresh, 0.8] — robust for the
    approximately-exponential decay of physical observables, unlike truncated integration which is noise-dominated.
    Convergence requires ALL of (N4.3 plus noise-awareness):
      1. C drops below thresh within a third of the run (the spec's explicit rule)
      2. the fit uses >= 3 points in the decay window (a real decay curve, not a noise spike)
      3. ntime >= 10*tau — the run must contain enough correlation times for the global mean/variance to be
         equilibrated; without this a short noise-dominated series fake-crosses the threshold"""
    lags = np.arange(len(ac)) * stride
    win = (ac >= thresh) & (ac <= 0.8) & (lags > 0)
    nwin = int(win.sum())
    below = np.nonzero(ac < thresh)[0]
    lag_cross = int(below[0]) * stride if len(below) else None
    # spec rule: crossing within a third of the run
    if lag_cross is None or lag_cross > ntime // 3:
        reason = "C never below thresh" if lag_cross is None else f"C<{thresh} first at lag {lag_cross} > runlen/3"
        return None, False, f"NOT CONVERGED, tau > {ntime // 3} steps ({reason}; min C={ac.min():.2f})"
    if nwin < 3:
        return None, False, f"NOT CONVERGED — decay window has only {nwin} points (noise crossing, not a measured decay)"
    # multi-crossing estimator: for a pure exponential C=exp(-lag/tau), lag(C<c) = tau*ln(1/c) at EVERY level c —
    # so tau = lag_c/ln(1/c). Averaging over several levels c in the well-sampled region is far more robust than a
    # log-linear fit, which suffers survivorship bias near the noise floor (lags where noise pushed C up survive,
    # lags where it pushed C down leave the window -> shallow slope -> huge tau overestimates; measured 35x on AR(1)).
    taus = []
    for c in (0.4, 0.3, 0.2, 0.1):
        bl = np.nonzero(ac < c)[0]
        if len(bl) and bl[0] > 0:
            # interpolate the crossing for noise immunity
            i0 = int(bl[0])
            if i0 > 0 and ac[i0 - 1] > ac[i0]:
                frac = (ac[i0 - 1] - c) / (ac[i0 - 1] - ac[i0])
                lagc = (i0 - 1 + frac) * stride
            else:
                lagc = i0 * stride
            taus.append(lagc / np.log(1.0 / c))
    if len(taus) < 2:
        return None, False, "NOT CONVERGED — fewer than 2 usable crossing levels"
    tau = float(np.mean(taus))
    spread = float(np.std(taus) / tau)
    if spread > 0.5:
        return None, False, f"NOT CONVERGED — crossing levels inconsistent (spread {spread:.2f}); decay is not a clean exponential or noise-dominated"
    if ntime < 10 * tau:
        return None, False, f"NOT CONVERGED, tau ~= {tau:.0f} steps but runlen/ntau = {ntime / tau:.1f} < 10 — too few independent epochs to trust means/variances"
    return tau, True, f"tau = {tau:.0f} steps (multi-crossing, spread {spread:.2f}, runlen/ntau = {ntime / tau:.0f}, C<{thresh} at lag {lag_cross})"


def validate_estimator_ar1(tau_true=100.0, ntime_factor=100, seed=0, stride=1):
    """N4 test: AR(1) series x_{t+1}=a*x_t+eps with a=exp(-1/tau) — estimator must return tau within 10%.
    Short series (ntime < tau) must report NOT CONVERGED."""
    a = np.exp(-1.0 / tau_true)
    ntime = int(tau_true * ntime_factor)
    rng = np.random.default_rng(seed)
    n = ntime // stride
    x = np.zeros(n)
    eps = rng.standard_normal(n) * np.sqrt(1 - a * a)
    for it in range(1, n):
        x[it] = a * x[it - 1] + eps[it]
    series = x[:, None]   # single 'replica'
    nlag = min(n // 2, int(tau_true * 20 / stride))
    ac = pooled_autocorr(series, nlag)
    tau, conv, detail = estimate_tau(ac, stride, ntime)
    return tau, conv, detail, tau_true


def selftest():
    """AR(1) validation battery — the estimator is only trusted if these pass."""
    print("=== sampling_stats AR(1) self-test (N4 validation) ===")
    ok_all = True
    for tau_true in (50.0, 200.0):
        tau, conv, detail, tt = validate_estimator_ar1(tau_true, ntime_factor=100)
        ok = conv and tau is not None and abs(tau - tt) / tt < 0.10
        ok_all &= ok
        print(f"  long run (100x tau): tau_true={tt:.0f} estimated={tau if tau else float('nan'):.1f} -> {'PASS' if ok else 'FAIL: ' + detail}")
    # short series: ntime = tau/2 — must NOT CONVERGE
    tau, conv, detail, tt = validate_estimator_ar1(200.0, ntime_factor=0.5)
    ok = not conv
    ok_all &= ok
    print(f"  short run (0.5x tau): converged={conv} -> {'PASS' if ok else 'FAIL'}  [{detail}]")
    # medium-short: ntime = 3x tau — C(0.05) crossing at ~3 tau for AR(1) — exactly at boundary; just report
    tau, conv, detail, tt = validate_estimator_ar1(200.0, ntime_factor=10)
    print(f"  medium run (10x tau): conv={conv} [{detail}]")
    print(f"=== self-test {'PASS' if ok_all else 'FAIL'} ===")
    return ok_all


if __name__ == "__main__":
    import sys
    sys.exit(0 if selftest() else 1)


def production_torsions(mmff, xyz_path):
    """Torsion definitions in C++ production atom order (third review 2026-12-22): the xyz file order differs
    from the C++ builder order (nodes reordered first, caps after, epairs interleaved), so the old xyz-order
    torsion list addressed wrong atoms — only 15/51 "torsions" followed real bonds. Bonds are read from the
    gpu_neighs mirror (the ACTUAL bond graph the kernels use — every link is a real bond by construction);
    element identity by matching initial positions to the xyz (bit-identical at load, before any dynamics).
    Element labels may be Paolo type labels (C_R, N3, H8, H_) — first character is the element (H8/H_ are H —
    the old code counted them heavy). Asserts every torsion link is a real bond."""
    xyz = []
    for ln in open(xyz_path).readlines()[2:]:
        ws = ln.split()
        if len(ws) >= 4: xyz.append((ws[0][0], np.array([float(ws[1]), float(ws[2]), float(ws[3])])))
    ap = np.asarray(mmff.gpu_atoms)[0]
    natoms = int(mmff.natoms)
    els, z, used = [], [], set()
    for i in range(natoms):
        p = ap[i, :3].astype(np.float64)
        d = [np.linalg.norm(p - q[1]) for q in xyz]
        j = int(np.argmin(d))
        if d[j] < 1e-3 and j not in used:
            used.add(j)
            e = xyz[j][0]
        else:
            e = 'Ep'   # epair dummy row
        els.append(e)
        z.append(1 if e in ('H', 'Ep') else 8)   # Ep treated light — excluded from heavy torsions either way
    ngs = np.asarray(mmff.gpu_neighs)[0]
    bonds = set()
    for ia in range(natoms):
        if els[ia] == 'Ep': continue
        for k in range(4):
            ja = int(ngs[ia, k])
            if ja < 0 or ja >= natoms or els[ja] == 'Ep': continue
            bonds.add((min(ia, ja), max(ia, ja)))
    bonds = sorted(bonds)
    bondset = set(bonds)
    tors = heavy_torsions_from_bonds(np.array(bonds), np.array(z))
    # hard assert per third review: every link of every torsion must be a real bond in the C++ graph
    for i, j, k, l in tors:
        for a, b in ((i, j), (j, k), (k, l)):
            assert (min(a, b), max(a, b)) in bondset, f"torsion link {a}-{b} not a real bond — extraction broken"
    print(f"production_torsions: {len(tors)} heavy torsions from {len(bonds)} real C++-graph bonds (all links asserted)")
    return tors
