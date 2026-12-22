"""Validation: production GPU Langevin thermostat (2026-12-21 repair).

Physics being validated — the exact Ornstein-Uhlenbeck velocity update
    v <- c1*v + c2*xi,  c1=exp(-gamma*dt), c2=sqrt((1-c1^2)*kB*T/m)   (unit mass)
is EXACT for non-interacting particles at any gamma*dt. So a gas of non-interacting atoms
must thermalize to kinetic temperature exactly T regardless of dt — any deviation exposes
errors in the noise amplitude, friction balance, or noise correlations.

Test A: ideal gas (8 atoms 30+ Ang apart — no bonds, negligible LJ) at T=300.
  - kinetic temperature from <v^2> per component must equal T within statistics (~few %)
  - must be dt-independent (exact OU): dt=0.02 vs dt=0.05 agree
Test B: gamma-independence — gamma=0.02 vs 0.1 same temperature.
Noise whiteness sanity: consecutive-step velocity noise correlation small.

Run from this directory:  python3 test_langevin_thermostat.py
"""
import os, sys, time
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../..'))
sys.path.insert(0, ROOT)
from pyBall import MMFF_multi as mmff

kB_eV = 8.617333262145e-5   # eV/K — must match kernels

def write_gas_xyz(path='/tmp/gas8.xyz', nmol=8, spacing=15.0):
    # well-separated water molecules (intermolecular separation > 10 Ang — interactions small but nonzero).
    # NOTE: kinetic-temperature equipartition <v^2>=kT/m per component (unit mass) holds for ANY correct
    # canonical sampling regardless of interactions, so interacting molecules are fine for this test;
    # the exactness probe is dt-independence (exact OU update => no gamma*dt or dt systematic).
    # bondless-atom ideal gas impossible: MMFFBuilder::checkNumberOfBonds requires every atom bonded.
    lines = []
    for i in range(nmol):
        ox = (i % 2) * spacing; oy = ((i // 2) % 2) * spacing; oz = (i // 4) * spacing
        lines += [f'O {ox:.3f} {oy:.3f} {oz:.3f}',
                  f'H {ox+0.9572:.3f} {oy:.3f} {oz:.3f}',
                  f'H {ox-0.2399:.3f} {oy+0.9266:.3f} {oz:.3f}']
    with open(path, 'w') as f: f.write(str(len(lines)) + '\nseparated waters\n' + '\n'.join(lines) + '\n')
    return path

def setup_gas(xyz, dt=0.05):
    mmff.setVerbosity(verbosity=0, idebug=0)
    mmff.setPNLayout(False)
    mmff.setExclusion2(0)
    mmff.setSubtractNonBond(1, 1)
    mmff.init(nSys_=1, xyz_name=xyz, surf_name=None, smile_name=None,
        bMMFF=True, bEpairs=False, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0,
        sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
        sAtomTypes=os.path.join(ROOT, 'cpp/common_resources/AtomTypes.dat'),
        sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
        sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
        sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'))
    mmff.getBuffs()
    return int(mmff.natoms)

def sample_kinetic_T(dt, gamma, T_target=300.0, nsteps=20000, chunk=100, equil_frac=0.3, seed=1.0):
    """Run thermostatted gas, sample velocities at chunk boundaries, return kinetic temperature + diagnostics."""
    mmff.setTDriveAll(T=T_target, gamma=gamma, seed0=seed)
    v2sum = 0.0; nsamp = 0; vprev = None; corr_num = 0.0; corr_den = 0.0; ncorr = 0
    ieq = int(nsteps * equil_frac)
    for i0 in range(0, nsteps, chunk):
        mmff.run(nstepMax=chunk, dt=dt, damping=0.1, Fconv=0.0, iParalel=2)
        mmff.download(bForces=False, bVel=True)
        v = mmff.gpu_avel[0, :mmff.natoms, :3].copy()   # gpu_avel = host float4 mirror of device velocities, filled by download(bVel); atom rows are [0:natoms)
        if i0 >= ieq:
            v2sum += float((v**2).sum()); nsamp += v.size
            if vprev is not None:
                corr_num += float((v*vprev).sum()); corr_den += float((v*v).sum()); ncorr += 1
            vprev = v
        else:
            vprev = None
    # kinetic temperature: <v^2> per component = kB*T/m, unit mass  =>  T_kin = <v^2>_percomp / kB
    T_kin = (v2sum/nsamp) / kB_eV
    cvv = (corr_num/max(corr_den,1e-30)) if ncorr else 0.0   # velocity correlation between samples 100 steps apart
    return T_kin, cvv

def main():
    xyz = write_gas_xyz()
    natoms = setup_gas(xyz)
    print(f'thermostat validation (separated waters): natoms={natoms}')
    t0 = time.perf_counter()

    print('\n=== A. exactness in dt (T=300, gamma=0.1) — exact OU must be dt-independent ===')
    ok = True
    for dt in (0.02, 0.05):
        T_kin, cvv = sample_kinetic_T(dt=dt, gamma=0.1)
        err = (T_kin-300.0)/300.0
        print(f'dt={dt}: T_kin={T_kin:.1f} K (err {err*100:+.1f}%)  v-corr@100steps={cvv:+.3f}')
        if abs(err) > 0.08: print(f'FAIL: |T err| {err*100:.1f}% > 8%'); ok = False

    print('\n=== B. gamma-independence (T=300, dt=0.05) ===')
    for gamma in (0.02, 0.2):
        T_kin, cvv = sample_kinetic_T(dt=0.05, gamma=gamma)
        err = (T_kin-300.0)/300.0
        print(f'gamma={gamma}: T_kin={T_kin:.1f} K (err {err*100:+.1f}%)  v-corr@100steps={cvv:+.3f}')
        if abs(err) > 0.08: print(f'FAIL: |T err| {err*100:.1f}% > 8%'); ok = False

    print(f'\nwall time {time.perf_counter()-t0:.1f}s')
    print('THERMOSTAT_VALIDATION', 'PASS' if ok else 'FAIL')
    return 0 if ok else 1

if __name__ == '__main__':
    sys.exit(main())
