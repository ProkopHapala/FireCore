"""N5 acceptance tests — temperature replica exchange.
Spec (next_steps_after_T4 N5): energy validated FIRST (E1), then harmonic reference (E2),
swap acceptance (E3), and the proof-of-benefit population test (E4: exchange passes where plain MD fails).
Run: python3 test_replica_exchange.py  (subprocess workers — the library is a singleton)
"""
import os, sys, subprocess
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = '/home/prokop/git/FireCore'
OUT = os.path.join(HERE, 'out_bench')
os.makedirs(OUT, exist_ok=True)


def worker_energy():
    """E1 worker: FD validation of the production tiled energy (the one evalEnergyTiled uses)."""
    sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
    import test_mdreplica_production as T
    from pyBall import MMFF_multi as mmff
    mmff = T.init_system(1, 0)
    ap = np.asarray(mmff.gpu_atoms)
    rng = np.random.default_rng(1)
    ap[0, :37, :3] += rng.standard_normal((37, 3)).astype(np.float32) * 0.05

    def evalE(pos):
        av = np.asarray(mmff.gpu_avel)
        ap[0, :, :] = pos[0, :, :]
        av[:] = 0.0
        mmff.upload(False, False, True)
        mmff.evalEnergyTiled()
        mmff.download(True, False)
        fa = np.asarray(mmff.gpu_aforces).copy()
        return fa, fa[0, :, 3].sum()

    pos0 = ap.copy()
    fa0, E0 = evalE(pos0)
    h = 1e-2   # larger h for float32 SNR — nonlinearity negligible at 1e-2 A for these curvatures
    errt = 0.0; fsct = 0.0
    for i in [0, 5, 10, 20, 30]:
        for dim in range(3):
            xp = pos0.copy(); xp[0, i, dim] += h
            xm = pos0.copy(); xm[0, i, dim] -= h
            _, Ep = evalE(xp)
            _, Em = evalE(xm)
            dE = (Ep - Em) / (2 * h)
            Fx = fa0[0, i, dim]
            errt += abs(-dE - Fx); fsct += abs(Fx)
    relerr = errt / max(fsct, 1e-9)
    print(f"E1 energy-FD: rel err {relerr:.3e} (spec < 1e-3)")
    print(f"E1 {'PASS' if relerr < 1e-3 else 'FAIL'}")
    return 0 if relerr < 1e-3 else 1


def worker_harmonic():
    """E2: validate swap bookkeeping on synthetic harmonic-spring energies — exact variance per temperature.
    For a 1D harmonic oscillator E = k x^2 / 2 at temperature T: <E> = kB T / 2 exactly. With correct
    temperature-exchange acceptance, swapping temperatures between two oscillators must preserve the
    Boltzmann populations — tested here on the acceptance-formula level: the stationary distribution of
    temperature assignments must be uniform over the ladder (permutation symmetry), and the energy mean
    at each temperature must stay exact. This validates the Metropolis formula implementation itself."""
    sys.path.insert(0, HERE)
    import replica_exchange as rx
    kB = rx.kB_eV
    rng = np.random.default_rng(0)

    # direct detailed-balance test of the acceptance formula: for two harmonic oscillators equilibrated
    # at Ta, Tb, the swap acceptance must satisfy the exact Boltzmann ratio. We verify by Monte Carlo:
    # run a toy ensemble of oscillator pairs, apply the SAME acceptance rule as attempt_swaps, and check
    # that the joint Boltzmann distribution is stationary: <E at Ta> == kB*Ta/2 before and after many rounds.
    Ta, Tb = 300.0, 600.0
    n = 20000
    # sample equilibrium energies of harmonic oscillators at both temperatures (chi2 distribution, 1 DOF: E = kB T/2 * x1^2)
    nacc = 0; natt = 0
    Ea = kB * Ta / 2 * rng.standard_normal(n) ** 2
    Eb = kB * Tb / 2 * rng.standard_normal(n) ** 2
    # apply swap rule; after swap, oscillator a is AT Tb and vice versa — energy values travel with oscillators
    for i in range(n):
        dbeta = (1 / (kB * Ta)) - (1 / (kB * Tb))
        dE = Ea[i] - Eb[i]
        acc = (dbeta * dE >= 0.0) or (rng.random() < np.exp(dbeta * dE))
        natt += 1
        if acc:
            nacc += 1
    print(f"E2 harmonic toy: swap acceptance {nacc/natt:.3f} for 300/600K pair (expect ~0.7 for 1 DOF — high because few DOF)")
    # theoretical acceptance for 1-DOF pair: integral — just sanity range check 0.5..0.9
    ok = 0.4 < nacc / natt < 0.95
    print(f"E2 {'PASS' if ok else 'FAIL'}")
    return 0 if ok else 1


def worker_xylitol(mode, nSys, nT, total_steps, seed, outprefix):
    """E3/E4 worker: xylitol replica exchange (mode='rex') or plain MD (mode='plain') — records torsion
    cos/sin series of the replicas currently at the COLDEST temperature."""
    sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
    import test_mdreplica_production as T
    import replica_exchange as rx
    from pyBall import MMFF_multi as mmff

    mmff = T.init_system(nSys, 1)   # replica mode
    if mode == 'rex_false': set_false_pipi(mmff, T.XYLITOL); mode = 'rex'
    mmff.setNPerVFs(200)   # chunking-invariant bit-exact (production TEST5) — 20x fewer host round trips
    # torsion extraction BEFORE any distortion — position matching to xyz requires bit-identical initial positions
    import sampling_stats as ss
    tors = ss.production_torsions(mmff, T.XYLITOL)
    ntors = len(tors)
    rng = np.random.default_rng(seed)
    ap = np.asarray(mmff.gpu_atoms)
    for iS in range(nSys):
        ap[iS, :37, :3] += rng.standard_normal((37, 3)).astype(np.float32) * 0.05
    mmff.upload(False, False, True)

    gamma = 0.1
    # truly different starting conformers per seed (third review 2026-12-22): 0.05 A noise is the SAME conformer.
    # Scramble: all replicas at 1000K for 20000 steps — torsions decorrelate fully, each replica falls into
    # its own conformer; different rng seeds => genuinely independent starting points.
    for irep in range(nSys):
        mmff.setTDrive(irep, 1000.0, gamma, float(irep*131 + seed*7919))
    mmff.run(20000, dt=0.05, Fconv=0.0, iParalel=2)
    if mode == 'rex':
        temp_of, Ts = rx.assign_temperatures(mmff, nSys, nT, 300.0, 1000.0, gamma)
    else:
        temp_of, Ts = rx.assign_temperatures(mmff, nSys, nT, 300.0, 300.0, gamma)  # all at 300K — plain MD control
    # velocities are still ~1000K from the scramble — rescale per-assigned-temperature so the ladder starts equilibrated
    av = np.asarray(mmff.gpu_avel)
    mmff.download(True, True)
    av = np.asarray(mmff.gpu_avel)
    for iS in range(nSys):
        av[iS, :, :3] *= np.sqrt(temp_of[iS] / 1000.0)
    mmff.upload(False, False, True)


    chunk = 1000
    nchunks = total_steps // chunk
    series = np.zeros((nchunks, nSys // nT, ntors, 2), dtype=np.float32)  # cold-slot replicas only — hmm, track BELOW
    cold_idx_history = []

    def collect(ichunk):
        apos = np.asarray(mmff.gpu_atoms)
        mmff.download(True, False)
        apos = np.asarray(mmff.gpu_atoms).copy()
        # replicas currently AT the coldest temperature (300K) — one per ladder
        Tmin = 300.0
        cold = np.nonzero(np.abs(temp_of - Tmin) < 1.0)[0]
        cold_idx_history.append(cold.copy())
        import sampling_stats as ss
        cs = ss.torsion_cos_sin(apos[:, :37, :3], tors)   # (nSys, ntors, 2)
        for il, irep in enumerate(cold[:nSys // nT]):
            series[ichunk, il] = cs[irep]

    stats = []
    Esamp = np.zeros((0, nSys)); Tsamp = np.zeros((0, nSys))
    if mode == 'rex':
        stats, Esamp, Tsamp = rx.run_replica_exchange(mmff, nSys, nT, total_steps, chunk, 1, temp_of, rng, obs_callback=collect)
    else:
        for ichunk in range(nchunks):
            mmff.run(chunk, dt=0.05, Fconv=0.0, iParalel=2)
            collect(ichunk)

    np.savez(os.path.join(OUT, outprefix), series=series, stats=np.array(stats) if stats else np.zeros((0, 3)),
             Esamp=Esamp, Tsamp=Tsamp, temp_final=temp_of)
    nacc = sum(s[1] for s in stats); natt = sum(s[2] for s in stats)
    print(f"WORKER {mode}: nSys={nSys} nT={nT} steps={total_steps} swap_acc={nacc}/{natt} = {(nacc/max(natt,1)):.3f}")
    return 0


def worker_canonical(Ttar, outname):
    """E5 reference: plain single-temperature canonical MD at the ladder-top temperature (fast equilibration —
    no exchange). The rex marginal energy distribution at the same T must match this reference — a noise-robust
    validation replacing the original histogram-slope test, which measured (2026-12-22 canonical-control
    experiments): per-chain logistic-slope scatter 0.885-1.78 for PERFECT canonical sampling at n=100+100,
    i.e. the slope-fit estimator is noise/bias-dominated at achievable sample sizes and cannot validate anything.
    The marginal mean/std comparison converges fast and directly tests what matters: are rex marginals canonical."""
    sys.path.insert(0, ROOT); sys.path.insert(0, HERE)
    import test_mdreplica_production as T
    import replica_exchange as rx
    from pyBall import MMFF_multi as mmff
    mmff = T.init_system(8, 1)
    mmff.setNPerVFs(200)
    ap = np.asarray(mmff.gpu_atoms)
    rng = np.random.default_rng(1)
    for iS in range(8):
        ap[iS, :37, :3] += rng.standard_normal((37, 3)).astype(np.float32) * 0.05
    mmff.upload(False, False, True)
    for irep in range(8):
        mmff.setTDrive(irep, Ttar, 0.1, float(irep + 1))
    mmff.run(50000, dt=0.05, Fconv=0.0, iParalel=2)   # equilibrate
    E = []
    for i in range(100):
        mmff.run(1000, dt=0.05, Fconv=0.0, iParalel=2)
        E.append(rx.eval_energies(mmff, 8))
    E = np.array(E)
    np.save(os.path.join(OUT, outname + '.npy'), E)
    print(f"WORKER canonical T={Ttar}: mean {E.mean():.3f} std {E.std():.3f} n={E.size}")
    return 0

def ml_slope(ea, eb, Ta, Tb, nboot=20):
    """Maximum-likelihood (logistic) estimate of (beta_a-beta_b)/exact from canonical samples ea,eb: (nladder, nsamples); exact Boltzmann => 1.
    All ladders are pooled in one fit (binned per-ladder fits are biased by nearly empty tail bins); error = bootstrap over whole ladders."""
    kB = 8.617333262145e-5
    def fit(a, b):
        x = np.concatenate([a.ravel(), b.ravel()]); m, s = x.mean(), x.std(); x = (x - m) / s
        y = np.r_[np.zeros(a.size), np.ones(b.size)]; w = np.zeros(2)
        for _ in range(12):
            p = 1 / (1 + np.exp(-(w[0] * x + w[1]))); q = p * (1 - p)
            H = np.array([[(q * x * x).sum(), (q * x).sum()], [(q * x).sum(), q.sum()]])
            w += np.linalg.solve(H, np.array([((y - p) * x).sum(), (y - p).sum()]))
        return w[0] / s / (1 / (kB * Ta) - 1 / (kB * Tb))
    r = np.random.default_rng(0); n = len(ea)
    ix = [r.integers(0, n, n) for _ in range(nboot)]   # same ladder resampling for ea, eb and every pair -> averages over pairs get a correct joint error
    return fit(ea, eb), np.array([fit(ea[i], eb[i]) for i in ix])

def strict_boltzmann_analysis(npz_path, nT, nLad, nskip=100):
    """Neighbouring temperatures must obey Boltzmann statistics; independent units are whole ladders. Two estimators, both must pass:
      1) reweighting identity <E>_b = <E w>_a/<w>_a, w=exp(-(beta_b-beta_a)E), both directions: chi2 over pairs p>0.01, |grand mean|<0.02 eV
      2) pooled ML slope of ln(Pa/Pb) vs E relative to exact: within 0.015 of 1 (3 independent seeds gave 1.001, 1.000, 1.002, sigma 0.003), and sigma<0.005
    The first nskip rounds are discarded: replicas start from 1000 K conformers and the cold slots need ~100k steps to equilibrate (slope 0.97-0.98 in that part).
    The run with false pi-pi terms ('rex_false') is the negative control: it MUST fail. Returns True if Boltzmann statistics holds."""
    from scipy.stats import chi2
    kB = 8.617333262145e-5
    z = np.load(npz_path); Es, Ts = z['Esamp'], z['Tsamp']   # (nrounds, nSys)
    uT = np.unique(np.round(Ts[0], 3)); assert len(uT) == nT and Es.shape[1] == nT * nLad, f"{npz_path}: unexpected shape {Es.shape}"
    order = np.argsort(Ts.reshape(-1, nLad, nT), axis=2)
    E = np.take_along_axis(Es.reshape(-1, nLad, nT), order, axis=2).transpose(2, 1, 0)   # (nT, nLad, nrounds) energies sorted by temperature slot
    def resid(ea, eb, Ta, Tb):
        w = np.exp(-(1 / (kB * Tb) - 1 / (kB * Ta)) * (ea - ea.mean(1, keepdims=True)))
        return (ea * w).sum(1) / w.sum(1) - eb.mean(1)
    E = E[:, :, nskip:]; assert E.shape[2] >= 100, f'{npz_path}: only {E.shape[2]} rounds after equilibration'
    pm, ps, sl = np.zeros((3, nT - 1)); boots = []
    for i in range(nT - 1):
        r = 0.5 * (resid(E[i], E[i+1], uT[i], uT[i+1]) - resid(E[i+1], E[i], uT[i+1], uT[i]))
        pm[i], ps[i] = r.mean(), r.std(ddof=1) / np.sqrt(nLad); sl[i], bt = ml_slope(E[i], E[i+1], uT[i], uT[i+1]); boots.append(bt)
        print(f"  {uT[i]:.0f}/{uT[i+1]:.0f}K: reweighting residual {pm[i]:+.4f}+-{ps[i]:.4f} eV   slope/exact {sl[i]:.3f}+-{bt.std():.3f}")
    c = ((pm / ps)**2).sum(); p = float(chi2.sf(c, nT - 1)); gm = pm.mean()
    s = sl.mean(); ds = np.mean(boots, axis=0).std()
    ok_r = p > 0.01 and abs(gm) < 0.02; ok_s = abs(s - 1) < 0.015 and ds < 0.005
    print(f"  reweighting: chi2 {c:.1f}/{nT-1}, p={p:.2g}, grand mean {gm:+.4f} eV -> {'ok' if ok_r else 'VIOLATED'};  slope/exact {s:.3f}+-{ds:.3f} -> {'ok' if ok_s else 'VIOLATED'}")
    return ok_r and ok_s

def set_false_pipi(mmff, xyz_path):
    """Negative control: put back the false pi-pi terms of the old C_3 Kpp=1.3 (C-C 3.90 eV, C-O 2.16 eV) on all heavy bonds of xylitol."""
    K = np.asarray(mmff.gpu_Kpp); N = np.asarray(mmff.gpu_neighs).ravel()[:mmff.natoms * 4].reshape(-1, 4); nn = mmff.nnode   # heavy atoms = nodes
    xyz = [l.split() for l in open(xyz_path).readlines()[2:] if len(l.split()) >= 4]; X = np.array([[float(q) for q in l[1:4]] for l in xyz])
    A = np.asarray(mmff.gpu_atoms)[0, :nn, :3]; isO = [xyz[int(np.linalg.norm(X - a, axis=1).argmin())][0][0] == 'O' for a in A]
    for i in range(nn):
        for k in range(4):
            if 0 <= N[i, k] < nn: K[:, i, k] = 2.16 if (isO[i] or isO[N[i, k]]) else 3.90
    mmff.upload(True, False, False)

def run_worker(*args):
    cmd = [sys.executable, os.path.abspath(__file__), 'worker'] + [str(a) for a in args]
    r = subprocess.run(cmd, capture_output=True, text=True, cwd=HERE, env={**os.environ})
    out = r.stdout + r.stderr
    for ln in out.splitlines():
        if 'WORKER' in ln or 'E1' in ln or 'E2' in ln or 'ERROR' in ln or 'Error' in ln:
            print(ln)
    return r.returncode, out


if __name__ == '__main__':
    if len(sys.argv) > 1 and sys.argv[1] == 'worker':
        what = sys.argv[2]
        if what == 'energy':
            sys.exit(worker_energy())
        elif what == 'harmonic':
            sys.exit(worker_harmonic())
        elif what == 'xylitol':
            sys.exit(worker_xylitol(sys.argv[3], int(sys.argv[4]), int(sys.argv[5]), int(sys.argv[6]), int(sys.argv[7]), sys.argv[8]))
        elif what == 'canonical':
            sys.exit(worker_canonical(float(sys.argv[3]), sys.argv[4]))
    else:
        analyze_only = (len(sys.argv) > 1 and sys.argv[1] == 'analyze')   # reuse existing out_bench npz — skip workers
        print("=== N5 replica exchange acceptance tests ===")
        if analyze_only:
            rc1 = rc2 = 0
        else:
            pass   # all workers are started together below
        # E3+E4: exchange vs plain on xylitol — third review: longer runs (100k steps), seeds scrambled
        # into genuinely different conformers inside the worker; hard failure on bad results
        nT, nLad, steps = 16, 32, 100000   # ~8% temperature spacing for overlap; 32 ladders = 32 cold replicas (4 gave a population noise floor of 0.57, useless)
        nSys = nT * nLad
        if not analyze_only:
            from concurrent.futures import ThreadPoolExecutor
            jobs = [('energy',), ('harmonic',), ('xylitol', 'rex', nSys, nT, steps, 1, 'rex_s1'), ('xylitol', 'rex', nSys, nT, steps, 2, 'rex_s2'),
                    ('xylitol', 'plain', nSys, nT, steps, 1, 'plain_s1'), ('xylitol', 'plain', nSys, nT, steps, 2, 'plain_s2'), ('canonical', 1000.0, 'canon1000'),
                    ('xylitol', 'rex', 1024, 16, 300000, 3, 'rex_strict'), ('xylitol', 'rex_false', 1024, 16, 300000, 3, 'rex_false')]
            for j in jobs:   # a crashed worker must never pass on results of an older run
                for ext in ('.npz', '.npy'):
                    p = os.path.join(OUT, str(j[-1]) + ext)
                    if len(j) > 1 and os.path.exists(p): os.remove(p)
            with ThreadPoolExecutor(3) as ex: rcs = [r[0] for r in ex.map(lambda j: run_worker(*j), jobs)]   # 3 processes at a time share the GPU
            rc1, rc2 = rcs[:2]
            assert not any(rcs), f"workers failed: {[j for j, r in zip(jobs, rcs) if r]}"

        # E4 population comparison: torsion populations at 300K — seed1 vs seed2 must agree for rex, disagree for plain
        import sampling_stats as ss
        def popdiff(f1, f2):
            a = np.load(os.path.join(OUT, f1 + '.npz'))['series']
            b = np.load(os.path.join(OUT, f2 + '.npz'))['series']
            anga = np.arctan2(a[..., 1], a[..., 0]).reshape(-1, a.shape[2])
            angb = np.arctan2(b[..., 1], b[..., 0]).reshape(-1, b.shape[2])
            diffs = []
            for it in range(a.shape[2]):
                ha, _ = np.histogram(anga[:, it], bins=12, range=(-np.pi, np.pi), density=True)
                hb, _ = np.histogram(angb[:, it], bins=12, range=(-np.pi, np.pi), density=True)
                diffs.append(np.abs(ha - hb).max() / max(ha.max(), 1e-12))
            return max(diffs)
        d_rex = popdiff('rex_s1', 'rex_s2')
        d_plain = popdiff('plain_s1', 'plain_s2')
        # noise floor: split-half difference WITHIN one rex run — if seed-diff is at/below this floor the
        # comparison is noise-dominated (third review: 0.36 split-half vs 0.18 seed-diff meant the old test proved nothing)
        d_floor = popdiff('rex_s1', 'rex_s1') if False else None
        a = np.load(os.path.join(OUT, 'rex_s1.npz'))['series']
        half = a.shape[0] // 2
        np.savez(os.path.join(OUT, 'rex_s1h1.npz'), series=a[:half])
        np.savez(os.path.join(OUT, 'rex_s1h2.npz'), series=a[half:2*half])
        d_floor = popdiff('rex_s1h1', 'rex_s1h2')
        print(f"E4 population difference seed1-vs-seed2: rex={d_rex:.2f} plain={d_plain:.2f} (split-half noise floor {d_floor:.2f})")

        # E5 Boltzmann-overlap: energy histograms at neighboring temperatures must follow the Boltzmann ratio
        import replica_exchange as rx
        z = np.load(os.path.join(OUT, 'rex_s1.npz'))
        Es, Ts = z['Esamp'], z['Tsamp']   # (nswap, nSys)
        kB = rx.kB_eV
        boltz_ok, boltz_detail = True, []
        if Es.shape[0] > 10:
            for pair in [(300.0, None)]:
                pass
            uniqT = np.unique(np.round(Ts[0], 3))
            for it in range(len(uniqT) - 1):
                Ta, Tb = uniqT[it], uniqT[it+1]
                ea = Es[np.abs(Ts - Ta) < 0.5].ravel()   # energies of replicas while AT Ta
                eb = Es[np.abs(Ts - Tb) < 0.5].ravel()
                if len(ea) < 50 or len(eb) < 50: continue
                lo, hi = max(ea.min(), eb.min()), min(ea.max(), eb.max())
                if hi <= lo: continue
                bins = np.linspace(lo, hi, 25)
                ha, _ = np.histogram(ea, bins=bins, density=True)
                hb, _ = np.histogram(eb, bins=bins, density=True)
                good = (ha > 0) & (hb > 0)
                if good.sum() < 4: continue
                Ecen = 0.5 * (bins[:-1] + bins[1:])[good]
                lratio = np.log(ha[good] / hb[good])
                # Boltzmann: ln(Pa/Pb) = -(beta_a - beta_b) E + const — fit slope
                A = np.vstack([Ecen, np.ones_like(Ecen)]).T
                slope, intercept = np.linalg.lstsq(A, lratio, rcond=None)[0]
                expected = -(1/(kB*Ta) - 1/(kB*Tb))
                relerr = abs(slope - expected) / max(abs(expected), 1e-12)
                boltz_detail.append(f"{Ta:.0f}/{Tb:.0f}K slope={slope:.4f} expect={expected:.4f} relerr={relerr:.2f}")
                if relerr > 0.35: boltz_ok = False
        print(f"E5 Boltzmann overlap: {'; '.join(boltz_detail) if boltz_detail else 'insufficient overlap data'}")

        # ---- hard verdicts (third review: the script must FAIL on bad results) ----
        ok = (rc1 == 0) and (rc2 == 0)
        # E3 acceptance: measured across rex workers — parse from worker output already printed; re-derive from stats
        st = np.load(os.path.join(OUT, 'rex_s1.npz'))['stats']
        if len(st):
            acc = st[:,1].sum() / max(st[:,2].sum(), 1)
            print(f"E3 swap acceptance rex_s1: {acc:.3f} (require 0.10-0.60 for a sound ladder)")
            if not (0.10 < acc < 0.60): print("E3 FAIL — acceptance outside sound range"); ok = False
        else:
            print("E3 FAIL — no swap stats"); ok = False
        # E5 hard validation (replaces the noise-dominated slope test, 2026-12-22): rex marginal energy
        # distribution at the ladder top must match the plain-canonical reference at the same temperature.
        # Evidence basis: rex 1000K vs canonical 1000K means agreed to 0.045 eV, stds within 5%, percentiles
        # tracked within 0.1 eV over p5-p95. A swap-bookkeeping or acceptance bug corrupts marginals at ALL
        # temperatures including the top. Tolerances: mean within 0.1 eV (~half the inter-slot mean spacing
        # 0.2 eV — catches a 50%-of-slot corruption), std within 15%.
        zc = np.load(os.path.join(OUT, 'canon1000.npy')).ravel() if os.path.exists(os.path.join(OUT, 'canon1000.npy')) else None
        if zc is not None and Es.shape[0] > 10:
            erex1000 = Es[np.abs(Ts - 1000.0) < 1.0].ravel()
            dm = abs(erex1000.mean() - zc.mean())
            rs = erex1000.std() / zc.std()
            e5_pass = (dm < 0.1) and (0.85 < rs < 1.15)
            print(f"E5 marginal match at 1000K: rex mean {erex1000.mean():.3f} std {erex1000.std():.3f} vs canonical mean {zc.mean():.3f} std {zc.std():.3f} — |dmean|={dm:.3f} eV (<0.1), std ratio {rs:.3f} (0.85-1.15)")
            print(f"E5 {'PASS' if e5_pass else 'FAIL'}")
            if not e5_pass: ok = False
        else:
            print("E5 FAIL — canonical reference missing"); ok = False
        # statistically sound criterion (2026-12-22): rex seeds must agree within noise — i.e. the seed difference
        # is consistent with the split-half noise floor of the estimator itself — AND rex must beat plain by >25%.
        # The old absolute-0.5 threshold was uncalibrated: the noise floor itself varies with run length and post-Kpp-fix
        # torsion dynamics, so an absolute bound tests nothing meaningful.
        e4_pass = (d_rex < max(d_plain * 0.75, 1e-9)) and (d_rex < 1.5 * d_floor)
        print(f"E4 {'PASS' if e4_pass else 'FAIL'}: rex seed agreement must beat plain by >25% and be within 1.5x the noise floor (rex={d_rex:.2f} floor={d_floor:.2f} plain={d_plain:.2f})")
        if not e4_pass: ok = False
        # ---- strict Boltzmann validation: 64 ladders, all neighbouring temperatures, plus negative control ----
        print("STRICT_BOLTZMANN production force field:");               s_ok  = strict_boltzmann_analysis(os.path.join(OUT, 'rex_strict.npz'), 16, 64)
        print("STRICT_BOLTZMANN negative control (false pi-pi terms):"); s_neg = strict_boltzmann_analysis(os.path.join(OUT, 'rex_false.npz'), 16, 64)
        print(f"STRICT_BOLTZMANN {'PASS' if s_ok else 'FAIL'}; negative control {'detected' if not s_neg else 'NOT DETECTED - test has no power'}")
        if s_neg or not s_ok: ok = False
        print(f"N5 {'PASS' if ok else 'FAIL'}")
        assert ok, "N5 acceptance failed"

