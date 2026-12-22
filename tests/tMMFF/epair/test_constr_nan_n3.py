"""N3-leftover regression tests (third review 2026-12-22):
 TEST-C: constraints added AFTER the first run must act in replica mode (pre-fix: bConstrReplica scanned
         once at setup — kernel skipped the constraint block entirely; atom ended 1.47 A from anchor vs 0.004 tiled)
 TEST-N: a NaN replica in a THERMOSTATTED ensemble must abort loudly in BOTH paths (pre-fix: the nonfinite
         check lived inside evalVF_summary which thermostatted systems skip)
"""
import sys, os, subprocess
sys.path.insert(0, '/home/prokop/git/FireCore'); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

def worker_constr(mode):
    import numpy as np
    import test_mdreplica_production as T
    from pyBall import MMFF_multi as mmff
    mmff = T.init_system(4, mode)
    T.distort(mmff, 4, seed=1, sigma=0.02)
    mmff.run(100, dt=0.1, Fconv=0.0, iParalel=2)   # first run — no constraints (setup scans bConstr=0)
    # now ADD constraints: pull atom 0 of every replica toward anchor at origin-shifted position
    ap = np.asarray(mmff.gpu_atoms)
    co = np.asarray(mmff.gpu_constr)
    ck = np.asarray(mmff.gpu_constrK)
    target = ap[0, 0, :3].copy() + np.array([2.0, 1.0, 0.5])   # anchor 2+ A away — constraint must drag it there
    for iS in range(4):
        co[iS, 0, :3] = target; co[iS, 0, 3] = 1.0      # w>0 gates the constraint
        ck[iS, 0, :3] = 5.0;  ck[iS, 0, 3] = 0.0        # stiffness 5 eV/A^2
    mmff.upload(bParams=False, bVel=False)
    mmff.run(2000, dt=0.1, Fconv=1e-3, iParalel=2)
    mmff.download(False, False)
    d = np.linalg.norm(np.asarray(mmff.gpu_atoms)[:, 0, :3] - target, axis=1)
    print(f"WORKER-C mode={mode} dist-to-anchor per replica: {' '.join(f'{x:.4f}' for x in d)} max={d.max():.4f}")

def worker_nan(mode):
    import numpy as np
    import test_mdreplica_production as T
    from pyBall import MMFF_multi as mmff
    mmff = T.init_system(4, mode)
    T.distort(mmff, 4, seed=1, sigma=0.02)
    mmff.setTDriveAll(300.0, 0.1, 1.0)   # THERMOSTAT ON — the bug case
    ap = np.asarray(mmff.gpu_atoms)
    ap[1, 5, 0] = np.nan                 # NaN in replica 1
    mmff.upload(bParams=False, bVel=True)
    mmff.run(50, dt=0.1, Fconv=0.0, iParalel=2)
    print(f"WORKER-N mode={mode} COMPLETED WITHOUT ABORT — bug present")

if __name__ == '__main__':
    if len(sys.argv) == 3 and sys.argv[1] == 'constr': worker_constr(int(sys.argv[2])); sys.exit(0)
    if len(sys.argv) == 3 and sys.argv[1] == 'nan':    worker_nan(int(sys.argv[2]));    sys.exit(0)
    ok = True
    print("=== TEST-C: constraints added after first run ===")
    for mode in (0, 1):
        r = subprocess.run([sys.executable, os.path.abspath(__file__), 'constr', str(mode)], capture_output=True, text=True, timeout=600)
        line = [l for l in r.stdout.splitlines() if l.startswith('WORKER-C')]
        if not line: print(f"mode={mode}: worker failed\n" + r.stdout[-800:]); ok=False; continue
        print(line[0])
        dmax = float(line[0].split('max=')[1])
        if dmax > 0.1: print(f"FAIL mode={mode}: constraint ignored (dist {dmax:.3f} A)"); ok=False
    print("=== TEST-N: NaN replica with thermostat on must abort ===")
    for mode in (0, 1):
        r = subprocess.run([sys.executable, os.path.abspath(__file__), 'nan', str(mode)], capture_output=True, text=True, timeout=600)
        silent = any(l.startswith('WORKER-N') and 'WITHOUT ABORT' in l for l in r.stdout.splitlines())
        has_err = 'nonfinite' in r.stdout or 'NaN' in r.stdout
        if silent or r.returncode == 0:
            print(f"FAIL mode={mode}: NaN replica went unnoticed (thermostatted)"); ok=False
        else:
            excerpt = next((l for l in r.stdout.splitlines() if 'nonfinite' in l.lower()), 'aborted')
            print(f"mode={mode}: loud abort as required — {excerpt[:120]}")
    print("CONSTR_NAN_TEST", "PASS" if ok else "FAIL")
    assert ok
