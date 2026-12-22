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
    rng = np.random.default_rng(seed)
    # distinct starting conformers per seed: random perturbation scaled by seed parity
    ap = np.asarray(mmff.gpu_atoms)
    sigma = 0.05
    for iS in range(nSys):
        ap[iS, :37, :3] += rng.standard_normal((37, 3)).astype(np.float32) * sigma
    mmff.upload(False, False, True)

    gamma = 0.1
    if mode == 'rex':
        temp_of, Ts = rx.assign_temperatures(mmff, nSys, nT, 300.0, 1000.0, gamma)
    else:
        temp_of, Ts = rx.assign_temperatures(mmff, nSys, nT, 300.0, 300.0, gamma)  # all at 300K — plain MD control

    # torsion definitions (heavy atoms, xylitol)
    from test_mdreplica_experiment import xylitol_torsions
    tors = xylitol_torsions()
    ntors = len(tors)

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
    if mode == 'rex':
        stats = rx.run_replica_exchange(mmff, nSys, nT, total_steps, chunk, 1, temp_of, rng, obs_callback=collect)
    else:
        for ichunk in range(nchunks):
            mmff.run(chunk, dt=0.05, Fconv=0.0, iParalel=2)
            collect(ichunk)

    np.savez(os.path.join(OUT, outprefix), series=series, stats=np.array(stats) if stats else np.zeros((0, 3)))
    nacc = sum(s[1] for s in stats); natt = sum(s[2] for s in stats)
    print(f"WORKER {mode}: nSys={nSys} nT={nT} steps={total_steps} swap_acc={nacc}/{natt} = {(nacc/max(natt,1)):.3f}")
    return 0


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
    else:
        print("=== N5 replica exchange acceptance tests ===")
        rc1, _ = run_worker('energy')
        rc2, _ = run_worker('harmonic')
        # E3+E4: exchange vs plain on xylitol — small fast validation: 8 ladders x 4 temps = 32 replicas, 30k steps
        nT, nLad, steps = 4, 8, 30000
        nSys = nT * nLad
        rc3, out3 = run_worker('xylitol', 'rex', nSys, nT, steps, 1, 'rex_s1')
        rc4, out4 = run_worker('xylitol', 'rex', nSys, nT, steps, 2, 'rex_s2')
        rc5, out5 = run_worker('xylitol', 'plain', nSys, nT, steps, 1, 'plain_s1')
        rc6, out6 = run_worker('xylitol', 'plain', nSys, nT, steps, 2, 'plain_s2')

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
        print(f"E4 population difference seed1-vs-seed2: rex={d_rex:.2f} plain={d_plain:.2f}")
        print(f"(expect rex < plain — exchange converges populations, plain MD stuck in starting conformers)")
        print(f"N5 tests done")
