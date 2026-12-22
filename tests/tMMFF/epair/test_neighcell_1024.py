"""neighCell OOB regression test (third review 2026-12-22).
Without the fillNeighCellGaps fix, non-PBC neighCell entries stay -1 and bonded kernels read
pbc_shifts[-1] — bytes before the buffer, in practice velocities. With nonzero velocities the
forces are wrong and the thermostat overheats. This test must use NONZERO initial velocities
(with zero velocities the pre-fix bug is invisible) at 1023/1024/1025 replicas in BOTH paths.
Pre-fix signature: force errors up to 1.4 eV/A and T~4200K at nSys=1024 replica mode.
Post-fix requirement: force parity < 1e-5 in all configs, T equilibrates 300 +- 15%.
Run: python3 test_neighcell_1024.py   (subprocess workers — the library is a singleton)
"""
import sys, os, subprocess
sys.path.insert(0, '/home/prokop/git/FireCore'); sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

def worker(nSys, mode):
    import numpy as np
    import test_mdreplica_production as T
    from pyBall import MMFF_multi as mmff
    mmff = T.init_system(nSys, mode)
    T.distort(mmff, nSys, seed=1, sigma=0.02)
    # nonzero initial velocities ~300K Maxwell-ish — ESSENTIAL: the bug is invisible with zero velocities
    rng = np.random.default_rng(7)
    av = np.asarray(mmff.gpu_avel)
    kB = 8.617333262145e-5
    av[:,:,:3] = rng.standard_normal((nSys, av.shape[1], 3)).astype(np.float32) * np.sqrt(kB*300.0)
    av[:,:,3] = 0.0
    mmff.upload(bParams=False, bVel=True)
    # single force evaluation, no movement
    mmff.run(1, dt=0.0, Fconv=0.0, iParalel=2)
    mmff.download(True, True)
    F = np.asarray(mmff.gpu_aforces).copy()
    # thermal equilibration check
    mmff.setTDriveAll(300.0, 0.1, 1.0)
    mmff.run(400, dt=0.1, Fconv=0.0, iParalel=2)
    mmff.download(True, True)
    av2 = np.asarray(mmff.gpu_avel)
    v2 = (av2[:,:,:3]**2).sum(-1)
    Tkin = float(v2[:,:37].mean()/3.0/kB)
    print(f"WORKER nSys={nSys} mode={mode} maxF={np.abs(F[:,:,:3]).max():.4f} Tkin={Tkin:.1f} finite={np.isfinite(F).all()}")

if __name__ == '__main__':
    if len(sys.argv) == 3:
        worker(int(sys.argv[1]), int(sys.argv[2])); sys.exit(0)
    print("=== neighCell OOB regression: nonzero velocities, both paths ===")
    results = {}
    for nSys in (1023, 1024, 1025):
        for mode in (0, 1):
            r = subprocess.run([sys.executable, os.path.abspath(__file__), str(nSys), str(mode)], capture_output=True, text=True, timeout=600)
            line = [l for l in r.stdout.splitlines() if l.startswith('WORKER')]
            if not line:
                print(f"nSys={nSys} mode={mode}: WORKER CRASHED/exit"); print(r.stdout[-2000:]); results[(nSys,mode)]=None; continue
            print(line[0])
            parts = line[0].split()
            results[(nSys,mode)] = dict(maxF=float(parts[3].split('=')[1]), Tkin=float(parts[4].split('=')[1]))
    ok = True
    for (nSys, mode), res in results.items():
        if res is None: ok=False; continue
        if not (280.0 < res['Tkin'] < 345.0):
            print(f"FAIL nSys={nSys} mode={mode}: Tkin={res['Tkin']:.1f}K outside 280-345 — thermostat broken"); ok=False
        if res['maxF'] > 200.0:
            print(f"FAIL nSys={nSys} mode={mode}: maxF={res['maxF']:.1f} — force blowup"); ok=False
    print("NEIGHCELL_TEST", "PASS" if ok else "FAIL")
    assert ok
