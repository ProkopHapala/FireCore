"""Common fixed-coordinate GPU evaluator and geometry tools for G3 probes."""
from copy import copy
from pathlib import Path
import numpy as np

from epair_system import assemble, build_system, load_fragment
from paolo_sr import DATA

CHANNELS = ('base', 'SR', 'H2', 'full')


def build_monomer(filename, atom_types, rotation=0.0, angle_scale=1.0):
    fragment = load_fragment(Path(DATA) / 'mol_xyzs' / filename, atom_types)
    types, pos, qs, bonds, fragments = assemble([fragment])
    if rotation:
        carbon, oxygen, hydrogen = (types.index(t) for t in ('C_2', 'O2', 'H8'))
        axis = pos[carbon] - pos[oxygen]
        axis /= np.linalg.norm(axis)
        r = pos[hydrogen] - pos[oxygen]
        parallel = (r @ axis) * axis
        transverse = r - parallel
        pos[hydrogen] = pos[oxygen] + parallel + np.cos(rotation)*transverse + np.sin(rotation)*np.cross(axis, transverse)
    mm, info = build_system(types, pos, qs, bonds, atom_types, frag_of=fragments)
    mm.apars[:, 2] *= angle_scale
    return mm, info


class ChannelEvaluator:
    """Four replicas share exactly one topology. Only H2 and SR amplitudes differ.
    Works for monomers or dimers — formerly MonomerEvaluator (alias kept below)."""

    def __init__(self, mm, info, channels=CHANNELS):   # optional extra channel 'vdW' = base without charges
        from pyBall.OCL.MolecularDynamics import MolecularDynamics

        self.mm = mm
        self.nvec = mm.nvecs
        self.natom = mm.natoms
        self.positions = np.empty((len(channels), self.nvec, 4), dtype=np.float32)
        self.forces = np.empty_like(self.positions)
        self.md = MolecularDynamics(nloc=32, enable_nonbond=True)
        self.md.realloc(mm, nSystems=len(channels))
        self.md.setup_kernels()
        bc = info['bconfig']
        self.md.init_PN(sr_model=int(bc['sr_model']), SRcut=bc['SRcut'], sEpairs=bc['sEpairs'],
                        mode='split', idum0=mm.idum0, ndum=mm.ndum, alphaMorse=bc['kMorse'], Rdamp=bc['Rdamp'])
        for i, channel in enumerate(channels):
            replica = copy(mm)
            replica.REQs = mm.REQs.copy()
            replica.srParams = mm.srParams.copy()
            if channel == 'vdW':
                replica.REQs[:, 2] = 0.0
            if channel in ('base', 'SR', 'vdW'):
                replica.REQs[:, 3] = 0.0
            if channel in ('base', 'H2', 'vdW'):
                replica.srParams[:, 1:3] = 0.0
            self.md.pack_system(i, replica)

    def evaluate(self, xyz, *, nonbonded_only=False):
        self.positions[..., :3] = xyz
        self.positions[..., 3] = 0
        self.md.toGPU('apos', self.positions)
        if nonbonded_only:
            self.md.run_cleanForceMMFFf4()
            self.md.run_nonbondPN()
        else:
            self.md.evaluate_forces_PN()
        self.md.fromGPU('aforce', self.forces)
        if not np.isfinite(self.forces).all():
            raise FloatingPointError('Nonfinite PN energy or force')
        return self.forces[..., 3].sum(axis=1, dtype=np.float64), self.forces[..., :3].astype(np.float64)

    def channel_differences(self, xyz, *, nonbonded_only=False):
        energy, force = self.evaluate(xyz, nonbonded_only=nonbonded_only)
        de, df = energy[1:] - energy[0], force[1:] - force[0]
        np.testing.assert_allclose(de[2], de[0]+de[1], atol=2e-6)
        np.testing.assert_allclose(df[2], df[0]+df[1], atol=2e-5)
        return de, df


# Backward-compatible alias (G3 probes import MonomerEvaluator)
MonomerEvaluator = ChannelEvaluator


def angle(p, a, b, c):
    u, v = p[a]-p[b], p[c]-p[b]
    return np.degrees(np.arctan2(np.linalg.norm(np.cross(u, v)), u @ v))


def dihedral(p, a, b, c, d):
    u = p[c]-p[b]
    u /= np.linalg.norm(u)
    v, w = p[a]-p[b], p[d]-p[c]
    v -= (v @ u)*u
    w -= (w @ u)*u
    return np.degrees(np.arctan2(np.cross(u, v) @ w, v @ w))


def align_to(reference, xyz, selection):
    """Rigid proper-rotation least-squares fit, applied also to the dummy sites."""
    src, dst = xyz[selection], reference[selection]
    a, b = src.mean(axis=0), dst.mean(axis=0)
    u, _, vt = np.linalg.svd((src-a).T @ (dst-b))
    u[:, -1] *= np.linalg.det(u @ vt)
    return (xyz-a) @ u @ vt + b
