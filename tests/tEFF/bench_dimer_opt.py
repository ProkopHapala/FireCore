#!/usr/bin/env python3
"""Optimizer benchmark on the H2O dimer (dimer_90.mol2, acceptor rotated 90 deg) with the smooth
opposite-spin glue (iPauliGlueModel=2). Counts force evaluations to raw total |F|<Fconv (all DOFs,
electrons included - reachable now that the rho2 pole is gone). Each case runs in a fresh process
(no optimizer/constraint state carried between cases; C++ exit(1) on NaN is recorded as FAIL).
  python3 bench_dimer_opt.py              # all cases -> artifacts/bench_dimer_opt.log
  python3 bench_dimer_opt.py CASE         # single case
Reference protocol/results for single H2O: FireCore/doc/topical_audit/eFF_optimizer_speedup.md §8.9
"""
import sys, os, subprocess, numpy as np
sys.path.append('../../')

MOL   = os.environ.get('MOL',  'EMolecules/H2O/dimer_90.mol2')
RHO2  = float(os.environ.get('RHO2', '-1.0'))
GLUE  = int(os.environ.get('GLUE', '2'))
FCONV = 1e-3
NMAX  = 20000

# name : (kind, params)
CASES = {}
for dt in [0.03, 0.05, 0.07, 0.1]:
    for d in [0.5, 0.7]: CASES[f'fire_unit_dt{dt}_d{d}'] = ('fire', dict(dt=dt, damp=d, am=0))
for dt in [0.05, 0.07, 0.1, 0.15]:
    for d in [0.5, 0.7]: CASES[f'fire_sec_dt{dt}_d{d}'] = ('fire', dict(dt=dt, damp=d, am=1))
CASES['fire_am2_dt0.07_d0.7']     = ('fire', dict(dt=0.07, damp=0.7, am=2))
CASES['fire_sec_metric_dt0.07']   = ('fire', dict(dt=0.07, damp=0.7, am=1, opt=dict(massMetric=1)))
CASES['fire_sec_modeSupp_dt0.07'] = ('fire', dict(dt=0.07, damp=0.7, am=1, opt=dict(modeSupp=1, msMu=0.2)))
CASES['fire_sec_modeSupp_dt0.1']  = ('fire', dict(dt=0.1,  damp=0.7, am=1, opt=dict(modeSupp=1, msMu=0.2)))
CASES['fire_sec_gate_dt0.07']     = ('fire', dict(dt=0.07, damp=0.7, am=1, opt=dict(gate_g=1.0, gate_cos=0.7)))
CASES['bb1']                 = ('gh',   dict(pre=0, iM=1, m=5))
CASES['anderson_m8']         = ('gh',   dict(pre=0, iM=2, m=8))
CASES['fire60sec_and_m8']    = ('gh',   dict(pre=60, iM=2, m=8))
CASES['fire60sec_and3_m8']   = ('gh',   dict(pre=60, iM=3, m=8))
CASES['fire200sec_and_m8']   = ('gh',   dict(pre=200, iM=2, m=8))
CASES['lbfgs']               = ('lbfgs', dict(m=10))
CASES['lbfgs_m30']           = ('lbfgs', dict(m=30))

def setup():
    from pyBall import eFF as eff
    eff.setVerbosity(0)
    eff.processMol2(MOL, nstepMax=0, dt=0.1, xyz_out=None, fgo_out=None, bOutputs=(0,0,0,0))
    eff.setPauliGlueModel(GLUE); eff.setRho2(RHO2)
    eff.bVel = True; eff.getBuffs()
    return eff

def Fnorms(eff):
    eff.getBuffs(); na3 = 3*eff.na
    return float(np.linalg.norm(eff.fDOFs)), float(np.linalg.norm(eff.fDOFs[:na3]))

def run_case(name):
    kind, p = CASES[name]
    eff = setup()
    E0 = eff.eval()
    if kind == 'fire':
        nev, E, F, _, _ = eff.relax_fire(nstepMax=NMAX, Fconv=FCONV, dt=p['dt'], damping=p['damp'], autoMass=p['am'], opt=p.get('opt'))
    elif kind == 'gh':
        nev = 0
        if p['pre'] > 0: nev += eff.relax_fire(nstepMax=p['pre'], Fconv=FCONV, dt=0.07, damping=0.7, autoMass=1)[0]
        else: eff.initOpt(dt=0.07, damping=0.7, f_limit=100.0); eff.setAutoMass(1 if p['iM']==3 else 0, 100.0)
        n, oE, oF = eff.run_GH(nstepMax=NMAX, Fconv=FCONV, iMethod=p['iM'], mHist=p['m'], eta=1e-3, a_init=1e-3)
        nev += n
    elif kind == 'lbfgs':
        nev, E, F, _, _ = eff.relax_lbfgs(nstepMax=NMAX, Fconv=FCONV, m=p['m'], smin=p.get('smin', 0.05))   # smin=0.05 = original benchmark protocol (driver default is eFF::min_esize=0.0)
    E = eff.eval(); F, Fa = Fnorms(eff)
    ok = F < FCONV
    print(f"RESULT {name:24s} evals={nev:6d} conv={int(ok)} E0={E0:10.3f} E={E:12.5f} |F|={F:.2e} |Fa|={Fa:.2e}", flush=True)

if __name__ == '__main__':
    if len(sys.argv) > 1: run_case(sys.argv[1]); sys.exit(0)
    os.makedirs('artifacts', exist_ok=True)
    print(f"MOL={MOL} GLUE={GLUE} RHO2={RHO2} Fconv(total |F|)={FCONV} NMAX={NMAX}")
    for name in CASES:
        r = subprocess.run([sys.executable, __file__, name], capture_output=True, text=True)
        lines = [l for l in r.stdout.splitlines() if l.startswith('RESULT')]
        print(lines[0] if lines else f"RESULT {name:24s} FAIL (exit {r.returncode}) {r.stdout.strip().splitlines()[-1:] }", flush=True)
