#!/usr/bin/env python3
"""Compare padded legacy GPU nonbonded kernels with explicit periodic LJ sums."""
from itertools import product
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

import numpy as np
import pyopencl as cl
from pyopencl.cltypes import make_float4, make_int4
from test_gpu_fused import select_gpu

CL_DIR = Path(__file__).resolve().parents[3] / 'cpp/common_resources/cl'


def check_kernels():
    _, device = select_gpu()
    ctx = cl.Context([device])
    queue = cl.CommandQueue(ctx)
    replicas, natoms = 2, 33
    lattice = np.zeros((replicas, 3, 4), dtype=np.float32)
    lattice[0, :, :3] = [[17, 0, 0], [.2, 19, 0], [.3, .2, 10]]
    lattice[1, :, :3] = [[16, 0, 0], [.1, 18, 0], [.2, .4, 11]]
    images = [(x, y, z) for z, y, x in product(range(-1, 2), (0,), range(-1, 2))]
    center = images.index((0, 0, 0))
    left = images.index((0, 0, -1))
    right = images.index((0, 0, 1))
    direct = {(0, 1, left), (1, 0, right), (1, 2, center), (2, 1, center)}
    second = direct | {(0, 2, left), (2, 0, right)}
    pos = np.zeros((replicas, natoms, 4), dtype=np.float32)
    pos[:, :3, 2] = [[.4, 8.6, 9.5], [.5, 9.5, 10.4]]
    pos[:, 3:, 0] = np.arange(3, natoms)
    pos[:, 3:, 1] = 3 + .025*np.arange(3, natoms)**2
    req = np.zeros_like(pos)
    req[:, :3, :2] = [.7, .2]
    neigh = np.full((replicas, natoms, 4), -1, dtype=np.int32)
    cells = neigh.copy()
    excl = np.full((replicas, natoms, 16), -1, dtype=np.int32)
    for i in range(3):
        for slot, (_, j, ipbc) in enumerate(sorted(p for p in direct if p[0] == i)):
            neigh[:, i, slot] = j
            cells[:, i, slot] = ipbc
        keys = [((ipbc+1) << 24) | j for _, j, ipbc in sorted(p for p in second if p[0] == i)]
        excl[:, i, :len(keys)] = keys

    def buffer(data):
        return cl.Buffer(ctx, cl.mem_flags.READ_WRITE | cl.mem_flags.COPY_HOST_PTR, hostbuf=data)

    zero_grid = buffer(np.zeros((8, 8, 8, 4), dtype=np.float32))
    zero_tex = cl.Image(ctx, cl.mem_flags.READ_ONLY | cl.mem_flags.COPY_HOST_PTR,
                               cl.ImageFormat(cl.channel_order.RGBA, cl.channel_type.FLOAT),
                               shape=(8, 8, 8), hostbuf=np.zeros((8, 8, 8, 4), dtype=np.float32))
    for filename in ('UFF.cl', 'relax_multi.cl'):
        program = cl.Program(ctx, (CL_DIR / filename).read_text()).build(options=['-DDBG_UFF=0'])
        nnode = 0 if filename == 'UFF.cl' else 4
        atoms = np.pad(pos, ((0, 0), (0, nnode), (0, 0)), constant_values=np.nan)
        out = np.zeros_like(atoms)
        names = ['getNonBond', 'getNonBond_ex2', 'getNonBond_GridFF_Bspline', 'getNonBond_GridFF_Bspline_ex2']
        if nnode:
            names.append('getNonBond_GridFF_Bspline_tex')
        for name in names:
            ex2 = name.endswith('_ex2')
            grid = 'GridFF' in name
            expected = np.zeros((replicas, natoms, 3))
            for s, i, j in product(range(replicas), range(3), range(3)):
                for ipbc, ijk in enumerate(images):
                    excluded = second if ex2 else direct
                    if (i == j and ipbc == center) or (i, j, ipbc) in excluded:
                        continue
                    d = pos[s, j, :3].astype(float) - pos[s, i, :3] + np.array(ijk) @ lattice[s, :, :3]
                    r2 = d @ d
                    u = (1.4**2/r2)**3
                    fij = -12*(u-1)*u*.04*d/r2
                    if ex2 and not nnode and not grid:
                        fij *= min(1., 10./np.linalg.norm(fij))
                    expected[s, i] += fij
            out[:, :natoms] = 0
            out[:, natoms:] = np.nan
            output = buffer(out)
            exclusion_args = [buffer(excl)] if ex2 else [buffer(neigh), buffer(cells)]
            args = [make_int4(natoms, nnode, 0, 0), buffer(atoms), output, buffer(req),
                    *exclusion_args, buffer(lattice), make_int4(1, 0, 1, 0), make_float4(0, 0, 10, 0)]
            if grid:
                args.extend([zero_tex if name.endswith('_tex') else zero_grid, make_int4(8, 8, 8, 0),
                             make_float4(1, 1, 1, 0), make_float4(0, 0, 0, 0)])
            cl.Kernel(program, name)(queue, (64, replicas), (32, 1), *args)
            cl.enqueue_copy(queue, out, output, is_blocking=True)
            actual = out[:, :natoms, :3]
            np.testing.assert_allclose(actual, expected, atol=2e-6, rtol=2e-5, err_msg=f'{filename} {name}')
            assert np.isnan(out[:, natoms:]).all()
            print(f'{filename} {name}: max |ΔF| = {np.max(np.abs(actual-expected)):.3e} eV/Å')
    print('LEGACY_GPU_EXCLUSIONS PASS')


def check_host(engine):
    root = CL_DIR.parents[2]
    sys.path.insert(0, str(root))
    from pyBall import MMFF_multi as mm

    uff = engine == 'uff'
    with TemporaryDirectory() as tmp:
        path = Path(tmp) / 'wrapped_water.xyz'
        path.write_text('3\nlvs 8 0 0 0 9 0 0 0 10\nO 0.1 0 0\nH 7.2 0 0\nH .4 .9 0\n')
        resources = root / 'cpp/common_resources'
        mm.setVerbosity(0, 0)
        mm.setExclusion2(1)
        mm.setSubtractNonBond(0, 0)
        mm.init(nSys_=2, xyz_name=str(path), bMMFF=True, bEpairs=False, bUFF=uff, nPBC=(1, 0, 0),
                gridStep=-1.0, sElementTypes=str(resources / 'ElementTypes.dat'),
                sAtomTypes=str(resources / 'AtomTypes.dat'), sBondTypes=str(resources / 'BondTypes.dat'),
                sAngleTypes=str(resources / 'AngleTypes.dat'), sDihedralTypes=str(resources / 'DihedralTypes.dat'))
        (mm.getBuffs_UFF if uff else mm.getBuffs)()
        assert mm.natoms == 3
        xs = mm.gpu_atoms[0, :3, 0]
        oxygen, wrapped, near = [int(np.argmin(abs(xs-x))) for x in (.1, 7.2, .4)]
        assert len({oxygen, wrapped, near}) == 3
        rows = mm.getIBuff('gpu_excl', (2, 3, 16))
        expected = {
            oxygen: {(1 << 24) | wrapped, (2 << 24) | near},
            wrapped: {(3 << 24) | oxygen, (3 << 24) | near},
            near: {(2 << 24) | oxygen, (1 << 24) | wrapped},
        }
        for replica in rows:
            for i, row in enumerate(replica):
                assert set(row[row >= 0]) == expected[i], (i, row, expected[i])
        assert mm.run(4, iParalel=3 if uff else 2, Fconv=0) == 4
        assert np.isfinite(mm.gpu_aforces).all()
        print(f'{engine} LEGACY HOST PACKING PASS')


if __name__ == '__main__':
    if len(sys.argv) == 2:
        assert sys.argv[1] in ('mmff', 'uff')
        check_host(sys.argv[1])
    else:
        check_kernels()
        for engine in ('mmff', 'uff'):
            # Each library initialization owns process-global types and OpenCL state.
            result = subprocess.run([sys.executable, '-u', __file__, engine], check=False,
                                    text=True, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            print(result.stdout, end='')
            assert result.returncode == 0 and f'{engine} LEGACY HOST PACKING PASS' in result.stdout
