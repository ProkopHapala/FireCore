"""N5: temperature replica exchange for the mdReplica production path.
Design: doc/Tasks/HbondEpair/N5_temperature_replica_exchange_design_2026-12-22.md

Layout: nT temperatures (geometric ladder), nLadders = nSys/nT independent ladders.
Replica irep = ladder*nT + slot starts at temperature T[slot]. Swaps exchange TEMPERATURES
between replicas (coordinates stay), velocities rescale by sqrt(Tnew/Told).

Correctness order per spec: TEST-E1 energy FD validation BEFORE any population claims.
"""
import numpy as np

kB_eV = 8.617333262145e-5   # eV/K


def geometric_ladder(Tmin=300.0, Tmax=1000.0, nT=8):
    return np.exp(np.linspace(np.log(Tmin), np.log(Tmax), nT))


def assign_temperatures(mmff, nSys, nT, Tmin=300.0, Tmax=1000.0, gamma=0.1):
    """Initial ladder assignment: replica irep=ladder*nT+slot gets T[slot]. Distinct noise seed per replica
    (seed stays with the REPLICA, not the temperature — noise identity is arbitrary but must stay distinct)."""
    Ts = geometric_ladder(Tmin, Tmax, nT)
    temp_of = np.zeros(nSys)
    for irep in range(nSys):
        slot = irep % nT
        temp_of[irep] = Ts[slot]
        mmff.setTDrive(irep, float(Ts[slot]), gamma, float(irep + 1))
    return temp_of, Ts


def eval_energies(mmff, nSys):
    """Per-replica total potential energy at current positions — tiled dt=0 pass, then sum aforce.w over rows.
    Returns (nSys,) float64. Validated by TEST-E1 before use."""
    mmff.evalEnergyTiled()
    mmff.download(True, False)
    fa = np.asarray(mmff.gpu_aforces)
    return fa[:, :, 3].sum(axis=1).astype(np.float64)


def attempt_swaps(mmff, temp_of, E, nT, ladder_parity, rng):
    """One round of adjacent-temperature swap attempts. ladder_parity alternates odd/even slot pairs per round
    (standard replica exchange — each pair attempted independently, no replica double-counted).
    Swaps temperatures between replicas; rescales velocities on the host mirror + re-uploads.
    Returns (naccept, nattempt)."""
    nSys = len(temp_of)
    nLadders = nSys // nT
    nacc = 0; natt = 0
    av = np.asarray(mmff.gpu_avel)
    mmff.download(True, True)   # need current velocities for exact rescaling
    vscale = np.ones(nSys)
    swapped = []
    for il in range(nLadders):
        base = il * nT
        # adjacent pairs (slot,slot+1) with slot parity alternating per round
        for slot in range(ladder_parity, nT - 1, 2):
            a = base + slot
            b = base + slot + 1
            Ta, Tb = temp_of[a], temp_of[b]
            if Ta == Tb: continue
            natt += 1
            # Metropolis for temperature swap: configs stay, temperatures exchange
            # acc = min(1, exp( (beta_a - beta_b) * (E_a - E_b) ))  with beta = 1/kB/T
            dbeta = (1.0 / (kB_eV * Ta)) - (1.0 / (kB_eV * Tb))
            dE = E[a] - E[b]
            if dbeta * dE >= 0.0 or rng.random() < np.exp(dbeta * dE):
                temp_of[a], temp_of[b] = Tb, Ta
                vscale[a] = np.sqrt(Tb / Ta)
                vscale[b] = np.sqrt(Ta / Tb)
                swapped.append((a, Tb))
                swapped.append((b, Ta))
                nacc += 1
    if swapped:
        # rescale velocities of swapped replicas, upload; update TDrives (uploaded at next run() call)
        for irep, Tnew in swapped:
            av[irep, :, :3] *= vscale[irep]
            mmff.setTDrive(irep, float(Tnew), 0.1, float(irep + 1))
        mmff.upload(False, False, True)   # positions+velocities back (positions unchanged but harmless)
    return nacc, natt


def run_replica_exchange(mmff, nSys, nT, total_steps, chunk_steps, swap_every, temp_of, rng, obs_callback=None):
    """Main N5 loop: run chunk_steps mdReplica steps per chunk; attempt swaps every swap_every chunks.
    obs_callback(ichunk) called per chunk AFTER the MD run (before swaps) for observable collection.
    Returns (stats, Esamp, Tsamp): per-swap-round energies/temperatures — the Boltzmann-overlap validation
    (third review): histograms at neighboring temperatures must follow the Boltzmann ratio."""
    nLadders = nSys // nT
    nchunks = total_steps // chunk_steps
    stats = []
    Esamp, Tsamp = [], []
    step = 0
    ichunk_swap = 0
    for ichunk in range(nchunks):
        mmff.run(chunk_steps, dt=0.05, Fconv=0.0, iParalel=2)
        step += chunk_steps
        if obs_callback is not None:
            obs_callback(ichunk)
        if (ichunk + 1) % swap_every == 0:
            E = eval_energies(mmff, nSys)
            Esamp.append(E.copy()); Tsamp.append(temp_of.copy())
            nacc, natt = attempt_swaps(mmff, temp_of, E, nT, ichunk_swap % 2, rng)
            ichunk_swap += 1
            stats.append((step, nacc, natt))
    return stats, np.array(Esamp), np.array(Tsamp)


# ---------- validation tests ----------

def test_E1_energy_fd(mmff_module_init):
    """TEST-E1: energy must match forces by finite differences, rel err < 1e-3 — spec: validate BEFORE populations.
    NOTE: this test uses the plain tiled path (the energy accumulation being validated is the same one
    evalEnergyTiled uses). Returns (passed, max_rel_err)."""
    pass  # implemented in test_replica_exchange.py — needs subprocess singleton discipline
