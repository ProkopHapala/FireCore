#!/usr/bin/env python3
"""Minimal MMFF ASAN/opt bisect — numpy only, no matplotlib.

Each step can run in a fresh process (--step N) to avoid re-init side effects.
Step 7 deliberately runs two inits in one process.
"""
import os, sys, tempfile, argparse, traceback
import numpy as np

sys.path.insert(0, os.path.join(os.path.dirname(__file__), "../.."))
from pyBall import MMFF

ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), "../.."))
PRIM_XYZ = os.path.join(ROOT, "cpp/common_resources/crystals/diamond_primitive.xyz")
SUPER_N, NC, DX = 3, 1, 1e-4
SC_XYZ = os.path.join(tempfile.gettempdir(), "firecore_asan_test_supercell.xyz")


def read_primitive(path):
    with open(path) as f:
        n_prim = int(f.readline().strip())
        parts = f.readline().split()
        prim_lvec = np.array(list(map(float, parts[1:]))).reshape(3, 3)
        prim_pos, prim_sym = [], []
        for _ in range(n_prim):
            tok = f.readline().split()
            prim_sym.append(tok[0])
            prim_pos.append(list(map(float, tok[1:4])))
    return np.array(prim_pos), prim_lvec, prim_sym


def write_supercell_xyz(path):
    prim_pos, prim_lvec, prim_sym = read_primitive(PRIM_XYZ)
    sc_pos, sc_cell, sc_ia = [], [], []
    for iz in range(SUPER_N):
        for iy in range(SUPER_N):
            for ix in range(SUPER_N):
                R = ix * prim_lvec[0] + iy * prim_lvec[1] + iz * prim_lvec[2]
                for ia, p in enumerate(prim_pos):
                    sc_pos.append(p + R)
                    sc_cell.append((ix - NC, iy - NC, iz - NC))
                    sc_ia.append(ia)
    sc_pos = np.array(sc_pos)
    sc_lvec = SUPER_N * prim_lvec
    n_sc = len(sc_pos)
    with open(path, "w") as f:
        f.write(f"{n_sc}\n")
        f.write(
            f"lvs  {sc_lvec[0,0]:.6f} {sc_lvec[0,1]:.6f} {sc_lvec[0,2]:.6f}  "
            f"{sc_lvec[1,0]:.6f} {sc_lvec[1,1]:.6f} {sc_lvec[1,2]:.6f}  "
            f"{sc_lvec[2,0]:.6f} {sc_lvec[2,1]:.6f} {sc_lvec[2,2]:.6f}\n"
        )
        for i, p in enumerate(sc_pos):
            f.write(f"{prim_sym[sc_ia[i]]}  {p[0]:.6f}  {p[1]:.6f}  {p[2]:.6f}\n")
    central = np.array([i for i, c in enumerate(sc_cell) if c == (0, 0, 0)], dtype=np.int32)
    return n_sc, central


def step1():
    MMFF.init(xyz_name=PRIM_XYZ, nPBC=(0, 0, 0), bEpairs=False, bMMFF=True)
    print("prim init OK")


def step2():
    MMFF.init(xyz_name=PRIM_XYZ, nPBC=(0, 0, 0), bEpairs=False, bMMFF=True)
    e = MMFF.eval()
    print(f"E = {e}")


def step3():
    MMFF.init(xyz_name=PRIM_XYZ, nPBC=(0, 0, 0), bEpairs=False, bMMFF=True)
    H = MMFF.getHessian3Nx3N(np.array([0, 1], dtype=np.int32), dx=DX)
    assert H.shape == (6, 6) and not np.isnan(H).any()
    print(f"||H6|| = {np.linalg.norm(H):.6e}")


def step4():
    write_supercell_xyz(SC_XYZ)
    MMFF.init(xyz_name=SC_XYZ, nPBC=(0, 0, 0), bEpairs=False, bMMFF=True)
    print("supercell init OK")


def step5():
    n_sc, central = write_supercell_xyz(SC_XYZ)
    MMFF.init(xyz_name=SC_XYZ, nPBC=(0, 0, 0), bEpairs=False, bMMFF=True)
    inds_total = np.arange(n_sc, dtype=np.int32)
    phi = MMFF.getPhononPhiBlocks(inds_total, central, dx=DX)
    assert phi.shape == (3 * n_sc, 3 * len(central)) and not np.isnan(phi).any()
    print(f"Phi blocks ||phi|| = {np.linalg.norm(phi):.6e}")


def step6():
    n_sc, _ = write_supercell_xyz(SC_XYZ)
    MMFF.init(xyz_name=SC_XYZ, nPBC=(0, 0, 0), bEpairs=False, bMMFF=True)
    inds = np.arange(n_sc, dtype=np.int32)
    H = MMFF.getHessian3Nx3N(inds, dx=DX)
    assert H.shape == (3 * n_sc, 3 * n_sc)
    print(f"full ||H|| = {np.linalg.norm(H):.6e}")


def step7():
    MMFF.init(xyz_name=PRIM_XYZ, nPBC=(0, 0, 0), bEpairs=False, bMMFF=True)
    print("first init OK")
    MMFF.init(xyz_name=PRIM_XYZ, nPBC=(0, 0, 0), bEpairs=False, bMMFF=True)
    print("second init OK")


STEPS = {
    1: ("prim_init", step1),
    2: ("prim_eval", step2),
    3: ("prim_hessian_6x6", step3),
    4: ("supercell_init", step4),
    5: ("central_hessian", step5),
    6: ("full_hessian_162x162", step6),
    7: ("double_init", step7),
}


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--step", type=int, choices=sorted(STEPS), help="run single step (fresh process)")
    parser.add_argument("--all", action="store_true", help="run steps 1-6 each in subprocess; step7 separate")
    parser.add_argument("--skip-full", action="store_true")
    parser.add_argument("--skip-double-init", action="store_true")
    parser.add_argument("--no-fast-exit", action="store_true", help="exit normally to test .so teardown")
    args = parser.parse_args()

    if args.step:
        name, fn = STEPS[args.step]
        print(f"STEP {args.step}: {name}")
        fn()
        print(f"PASS: {name}")
        # Avoid ctypes .so unload double-free on global MolWorld_sp3 W (known teardown bug).
        if not args.no_fast_exit:
            os._exit(0)
        return

    if args.all:
        import subprocess
        py = sys.executable
        script = os.path.abspath(__file__)
        results = {}
        max_step = 5 if args.skip_full else 6
        for n in range(1, max_step + 1):
            label = STEPS[n][0]
            print(f"\n{'='*60}\nSUBPROCESS STEP {n}: {label}\n{'='*60}")
            r = subprocess.run([py, script, "--step", str(n)], cwd=os.path.dirname(script))
            results[label] = r.returncode == 0
            print(f"{'PASS' if results[label] else 'FAIL'}: {label} (exit {r.returncode})")
        if not args.skip_double_init:
            print(f"\n{'='*60}\nSUBPROCESS STEP 7: double_init\n{'='*60}")
            r = subprocess.run([py, script, "--step", "7"], cwd=os.path.dirname(script))
            results["double_init"] = r.returncode == 0
            print(f"{'PASS' if results['double_init'] else 'FAIL'}: double_init (exit {r.returncode})")
        print(f"\n{'='*60}\nSUMMARY\n{'='*60}")
        for k, v in results.items():
            print(f"  {k}: {'PASS' if v else 'FAIL'}")
        failed = [k for k, v in results.items() if not v]
        if failed:
            print(f"FAILED: {failed}")
            sys.exit(1)
        print("ALL PASSED")
        return

    parser.error("use --step N or --all")


if __name__ == "__main__":
    try:
        main()
    except Exception:
        traceback.print_exc()
        sys.exit(1)
