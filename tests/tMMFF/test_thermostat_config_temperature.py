#!/usr/bin/env python3
"""Configurational-temperature test of the GPU Langevin movers (T1, 2026-12-22).

Independent harmonic springs driven by the PRODUCTION mover kernels — the spring is the kernel's
own constraint force (constr=(0,0,0,1), constrK=(K,K,K,K)), so no force kernel is needed.
Exact results for a harmonic mode: <x^2> = kT/K (configurational), <v^2> = kT (kinetic, m=1).

Why this test exists: the BAOA mover originally applied only a HALF force kick. Kinetic temperature
is blind to it (OU noise sets the velocity scale), but the configurational distribution samples
exp(-U/(2kT)) — i.e. temperature 2T. Before the fix this test shows T_conf ~600 K at a 300 K target
while T_kin reads a perfect 300 K. Any future regression of the kick strength is caught here.

Covers: updateAtomsMMFFf4 (relax_multi.cl), updateAtomsMMFFf4 (UFF.cl), finishForcesPN (relax_multi.cl).
Pass: |T_conf/T - 1| < 3% and |T_kin/T - 1| < 3% for all omega*dt in {0.1, 0.5, 1.0, 1.3}, dt in {0.1, 0.15}.
Run: python3 test_thermostat_config_temperature.py     (seconds)
"""
import os, sys
import numpy as np
import pyopencl as cl

R = os.path.join(os.path.dirname(os.path.abspath(__file__)), '../../cpp/common_resources/cl') + '/'
kB = 8.617333262145e-5
T = 300.0
kT = kB * T
W = np.array([0.1, 0.5, 1.0, 1.3])
TOL = 0.03

ctx = cl.Context([cl.get_platforms()[0].get_devices(cl.device_type.GPU)[0]])
q = cl.CommandQueue(ctx)
mf = cl.mem_flags


def make_springs(dt, gam=0.1, na=64, ns=256):
    Ks = (W / dt) ** 2
    k = np.tile(np.repeat(Ks, na // 4), ns).astype('f4')
    z4 = lambda n: np.zeros((n, 4), 'f4')
    N = na * ns
    pos, vel, con = z4(N), z4(N), z4(N)
    con[:, 3] = 1
    cK = np.repeat(k[:, None], 4, 1).copy()
    c1 = np.exp(-gam * dt)
    TD = np.tile(np.array([c1, np.sqrt((1 - c1 * c1) * kT), 1, 1.234], 'f4'), (ns, 1))
    return dict(N=N, na=na, ns=ns, Ks=Ks, pos=pos, vel=vel, con=con, cK=cK, TD=TD, z4=z4)


def sample(K, ist, N, ns, Ks, dt, ap, av, af, nstep=6000, nwarm=2000, label=''):
    x2 = 0; v2 = 0; n = 0
    for s in range(nstep):
        K.set_arg(ist, np.int32(s))
        cl.enqueue_fill_buffer(q, af, np.float32(0), 0, N * 16)
        cl.enqueue_nd_range_kernel(q, K, (N // ns, ns), None)
        if s >= nwarm and s % 40 == 0:
            pos = np.empty((N, 4), 'f4'); vel = np.empty((N, 4), 'f4')
            cl.enqueue_copy(q, pos, ap); cl.enqueue_copy(q, vel, av)
            x2 = x2 + (pos[:, :3] ** 2).reshape(ns, 4, -1).mean((0, 2))
            v2 = v2 + (vel[:, :3] ** 2).reshape(ns, 4, -1).mean((0, 2))
            n += 1
    T_conf = x2 / n * Ks / kB
    T_kin = v2 / n / kB
    return T_conf, T_kin


def run_updateAtoms(src, uff, dt, spr):
    prg = cl.Program(ctx, src).build('-I%s -cl-std=CL2.0 -DDBG_UFF=0' % R)
    K = cl.Kernel(prg, 'updateAtomsMMFFf4')
    B = lambda a: cl.Buffer(ctx, mf.READ_WRITE | mf.COPY_HOST_PTR, hostbuf=a)
    N, ns, z4 = spr['N'], spr['ns'], spr['z4']
    MD = np.tile(np.array([dt, 1e6, 1, 0], 'f4'), (ns, 1))
    ap, av, af, cv, fn = B(spr['pos']), B(spr['vel']), B(z4(N)), B(z4(N)), B(z4(16))
    bk = B(np.full((N, 4), -1, 'i4'))
    a = [np.array([spr['na'], 0, 0, 0], 'i4'), ap, av, af, cv] + ([] if uff else [fn, bk]) + [B(spr['con']), B(spr['cK']), B(MD), B(spr['TD'])]
    if not uff: a += [B(np.zeros((ns, 12), 'f4')), B(np.zeros((ns * 4), 'i4')), B(z4(ns * 4))]
    a += [np.int32(0)]
    K.set_args(*a)
    return sample(K, len(a) - 1, N, ns, spr['Ks'], dt, ap, av, af)


def run_finishForcesPN(src, dt, spr):
    prg = cl.Program(ctx, src).build('-I%s -cl-std=CL2.0' % R)
    K = cl.Kernel(prg, 'finishForcesPN')
    B = lambda a: cl.Buffer(ctx, mf.READ_WRITE | mf.COPY_HOST_PTR, hostbuf=a)
    N, ns, z4 = spr['N'], spr['ns'], spr['z4']
    # finishForcesPN MDparams layout (harness mover): (dt, damp, Flimit, brake retention) — see design doc T4.4
    MD = np.tile(np.array([dt, 1.0, 1e6, 0], 'f4'), (ns, 1))
    ap, av, af = B(spr['pos']), B(spr['vel']), B(z4(N))
    fn = B(z4(16)); bk = B(np.full((N, 4), -1, 'i4'))
    bbox = B(np.zeros((ns, 12), 'f4'))
    a = [np.array([spr['na'], 0, 0, 0], 'i4'), ap, av, af, fn, bk, B(spr['con']), B(spr['cK']), bbox, B(MD), B(spr['TD']), np.int32(0), np.int32(1)]  # step, movePN=1 (0 = force-only pass, no motion)
    K.set_args(*a)
    return sample(K, len(a) - 2, N, ns, spr['Ks'], dt, ap, av, af)


def main():
    rm = open(R + 'relax_multi.cl').read()
    uf = open(R + 'UFF.cl').read()
    fails = []
    for dt in (0.1, 0.15):
        spr = make_springs(dt)
        for label, fn in (('MMFF updateAtomsMMFFf4', lambda dt=dt, spr=spr: run_updateAtoms(rm, 0, dt, spr)),
                          ('UFF  updateAtomsMMFFf4', lambda dt=dt, spr=spr: run_updateAtoms(uf, 1, dt, spr)),
                          ('MMFF finishForcesPN   ', lambda dt=dt, spr=spr: run_finishForcesPN(rm, dt, spr))):
            T_conf, T_kin = fn()
            err_c = np.abs(T_conf / T - 1).max()
            err_k = np.abs(T_kin / T - 1).max()
            ok = err_c < TOL and err_k < TOL
            print(f'{label} dt={dt}: T_conf={np.round(T_conf,1)} T_kin={np.round(T_kin,1)}  {"OK" if ok else "FAIL"}', flush=True)
            if not ok:
                fails.append(f'{label} dt={dt}: T_conf={np.round(T_conf,1)} T_kin={np.round(T_kin,1)} (target {T}, tol {TOL*100:.0f}%)')
    if fails:
        for f in fails: print('FAIL:', f)
        print('THERMOSTAT_CONFIG_TEMPERATURE FAIL')
        return 1
    print('THERMOSTAT_CONFIG_TEMPERATURE PASS')
    return 0


if __name__ == '__main__':
    sys.exit(main())
