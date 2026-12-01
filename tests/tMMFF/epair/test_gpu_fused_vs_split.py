#!/usr/bin/env python3
"""Compare the actual isolated PN kernels on identical inputs before host integration."""

import numpy as np
import pyopencl as cl

import test_gpu_fused as fused
import test_gpu_split as split


def compare_case(name, systems, queue, fused_program, split_program, scale):
    batch = fused.pack_systems(systems)
    buffers = fused.upload_batch(queue.context, batch)
    natoms, idum0, replicas = (batch[key] for key in ("natoms", "idum0", "ns"))
    local = (fused.NLOC, 1)
    global_atoms = (fused.round_up(natoms, local[0]), replicas)
    mapping = split.split_mapping(natoms, idum0, local[0])
    assert mapping["exactly_once"] and mapping["uniform"]
    common = fused.base_kernel_args(batch, buffers) + [np.int32(idum0)]
    pn_args = common + [buffers["sr"], np.float32(fused.ISRcut2), np.float32(scale)]

    fused_program.getNonBondPN_ex2(queue, global_atoms, local, *pn_args)
    fused_out = np.empty_like(batch["aforce"])
    cl.enqueue_copy(queue, fused_out, buffers["aforce"], is_blocking=True)

    cl.enqueue_copy(queue, buffers["aforce"], batch["aforce"], is_blocking=True)
    ready = fused_program.getNonBondReal_ex2(queue, global_atoms, local, *common)
    split_program.addEpairPN_ex2(
        queue, (mapping["gx"], replicas), local, *pn_args, wait_for=[ready]
    )
    split_out = np.empty_like(fused_out)
    cl.enqueue_copy(queue, split_out, buffers["aforce"], is_blocking=True)

    assert np.isnan(fused_out[:, natoms:]).all()
    assert np.isnan(split_out[:, natoms:]).all()
    for replica in range(replicas):
        fa, sa = fused_out[replica, :natoms], split_out[replica, :natoms]
        for name_a, a, b in (("fused/split", fa, sa), ("split/fused", sa, fa)):
            result = fused.compare_outputs(a, b)
            print(f"{name} scale={scale} replica={replica} {name_a} {result}", flush=True)
            if not (result["force_pass"] and result["energy_pass"]):
                raise AssertionError(f"{name} replica={replica}: {name_a} parity failed")


def main():
    _, device = fused.select_gpu()
    ctx = cl.Context([device])
    queue = cl.CommandQueue(ctx)
    radial = fused.SR_PATH.read_text().rstrip() + "\n"
    fused_program = cl.Program(ctx, radial + fused.KERNEL_PATH.read_text()).build(
        options=fused.BUILD_OPTIONS
    )
    split_program = cl.Program(ctx, radial + split.SPLIT_PATH.read_text()).build(
        options=fused.BUILD_OPTIONS
    )
    cases = {
        "mixed-boundary-batch": [split.make_mixed_system(65, 33, seed) for seed in (11, 12)],
        "exclusion-seek": [split.make_exclusion_trap_system()],
        "zero-dummies": [split.make_mixed_system(33, 33, 13)],
    }
    for name, systems in cases.items():
        for scale in (0.0, fused.SEPAIRS):
            compare_case(name, systems, queue, fused_program, split_program, scale)
    print("FUSED/SPLIT PARITY PASS", flush=True)


if __name__ == "__main__":
    main()
