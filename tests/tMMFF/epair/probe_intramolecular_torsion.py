#!/usr/bin/env python3
"""Frozen HCOOH O–H rotation with matched-coordinate SR and H2 force differences."""
import argparse
from pathlib import Path
import sys
import numpy as np

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))

from intramolecular_probe import MonomerEvaluator, build_monomer
from paolo_sr import load_paolo_atom_types


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--out', type=Path, default=HERE/'out_relax')
    args = parser.parse_args()
    at = load_paolo_atom_types(REPO)
    mm, info = build_monomer('HCOOH.xyz', at)
    gpu = MonomerEvaluator(mm, info)
    names = info['types']
    h = int(mm.orig2atom[names.index('H8')])
    carbonyl = int(mm.orig2atom[names.index('O4')])
    sites = mm.idum0 + np.flatnonzero(mm.epairHost == carbonyl)
    assert len(sites) == 2 and not np.isin(sites, mm.excl[h]).any()

    def evaluate(model):
        np.testing.assert_array_equal(model.atom2orig, mm.atom2orig)
        np.testing.assert_array_equal(model.epairHost, mm.epairHost)
        xyz = model.apos[:, :3].astype(np.float64)
        de, df = gpu.channel_differences(xyz, nonbonded_only=True)
        return xyz, de, df, float(np.linalg.norm(xyz[sites]-xyz[h], axis=1).min())

    # These are points on a frozen angular path. No bonded torsion term is introduced.
    rows = []
    coordinates = []
    forces = []
    for deg in np.arange(0., 361., 5.):
        rotated, _ = build_monomer('HCOOH.xyz', at, np.deg2rad(deg))
        xyz, de, df, r = evaluate(rotated)
        f = np.linalg.norm(df[:, h], axis=1)
        coordinates.append(xyz)
        forces.append(df)
        rows.append((deg, *de, *f, r))
    rows = np.array(rows)
    np.testing.assert_allclose(rows[0,1:], rows[-1,1:], atol=2e-6)
    step = np.deg2rad(5)
    path = np.asarray(coordinates[:-1])
    dx = (np.roll(path, -1, axis=0)-np.roll(path, 1, axis=0))/(2*step)
    total = rows[:-1, 1:4]
    fd = -(np.roll(total, -1, axis=0)-np.roll(total, 1, axis=0))/(2*step)
    torque = np.einsum('tijk,tjk->ti', np.asarray(forces[:-1]), dx)
    np.testing.assert_allclose(torque, fd, atol=3e-4)
    torque = np.vstack((torque, torque[0]))
    print(f'H8 builder row {h}, carbonyl sites {sites.tolist()}')
    print(f'Maximum combined force on H8: {rows[:,6].max():.6f} eV/Å')
    print(f'Closest carbonyl-site/H8 distance: {rows[:,7].min():.6f} Å')
    print(f'Combined correction range: {1000*rows[:,3].min():+.4f} to {1000*rows[:,3].max():+.4f} meV')
    print(f'Maximum combined torque on the rebuilt path: {1000*np.max(abs(torque[:,2])):.4f} meV/rad')
    for deg in (0,90,180):
        row = rows[deg//5]
        print(f'{deg:3d}°: SR {1000*row[1]:+.4f}, H2 {1000*row[2]:+.4f} meV; combined |ΔF(H8)| {row[6]:.6f} eV/Å')

    args.out.mkdir(parents=True, exist_ok=True)
    np.savetxt(args.out/'HCOOH_frozen_rotation.dat', np.column_stack((rows, torque)),
               header='deg SR_eV H2_eV both_eV F_SR_H8 F_H2_H8 F_both_H8 min_O4_site_H8_A torque_SR torque_H2 torque_both')
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt
    fig, axes = plt.subplots(2, 1, figsize=(7,6), sharex=True, layout='constrained')
    for i, label in enumerate(('SR', 'H2', 'Combined')):
        axes[0].plot(rows[:,0], 1000*rows[:,i+1], label=label)
        axes[1].plot(rows[:,0], rows[:,i+4], label=label)
    axes[0].set_ylabel('Intramolecular correction (meV)')
    axes[0].legend()
    axes[1].set_ylabel('Force on hydroxyl H (eV/Å)')
    axes[1].set_xlabel('O–H rotation from input (°)')
    path = args.out/'HCOOH_frozen_rotation.png'
    fig.savefig(path, dpi=160)
    print(f'REVIEW: {path}', flush=True)


if __name__ == '__main__':
    main()
