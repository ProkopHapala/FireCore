#!/usr/bin/env python3
"""Measure converged monomer deformation due to intramolecular H2 and SR in PN."""
import argparse
from itertools import permutations
from pathlib import Path
import sys
import numpy as np
from scipy.optimize import minimize

HERE = Path(__file__).resolve().parent
REPO = HERE.parents[2]
sys.path.insert(0, str(REPO))

from intramolecular_probe import CHANNELS, MonomerEvaluator, align_to, angle, build_monomer, dihedral
from paolo_sr import load_paolo_atom_types

ATOM_TOL = 0.001  # eV/Å
PI_TOL = 0.001    # eV/rad
HEAVY_BUDGET = 0.05  # Å
H_BUDGET = 0.15      # Å


def polish_minima(evaluate, x, atom):
    """Resolve float32 energy plateaus with force-based local Newton steps."""
    for iteration in range(60):
        _, grad = evaluate(x)
        norms = np.linalg.norm(grad.reshape(len(x), -1, 3), axis=2)
        if np.all(norms[:, :atom] <= ATOM_TOL) and np.all(norms[:, atom:] <= PI_TOL):
            break
        hessian = np.empty((len(x), x.shape[1], x.shape[1]))
        for i in range(x.shape[1]):
            delta = np.zeros_like(x)
            delta[:, i] = 3e-4
            hessian[:, :, i] = (evaluate(x+delta)[1]-evaluate(x-delta)[1])/(6e-4)
        eig, axes = np.linalg.eigh(0.5 * (hessian + hessian.swapaxes(1,2)))
        # Drop rigid-body and redundant π radial directions.
        coeff = np.einsum('bij,bi->bj', axes, grad)
        coeff = np.divide(coeff, eig, out=np.zeros_like(coeff), where=eig > 0.002)
        step = -np.einsum('bij,bj->bi', axes, coeff)
        step *= np.minimum(1, 0.02/np.maximum(np.abs(step).max(axis=1), 1e-20))[:,None]
        best = x.copy()
        merit = np.linalg.norm(grad, axis=1)
        for fac in (1, 0.5, 0.25):
            trial = x + fac*step
            trial_merit = np.linalg.norm(evaluate(trial)[1], axis=1)
            accept = trial_merit < merit
            best[accept] = trial[accept]
            merit[accept] = trial_merit[accept]
        print(f'polish {iteration+1}: |g| {np.linalg.norm(grad, axis=1)} -> {merit}', flush=True)
        if np.array_equal(x, best):
            break
        x = best
    return x


def minimize_replicas(evaluator, initial, maxiter, carbonyl_axes=(), planar=False):
    """L-BFGS evaluates the production GPU objective, with normalized π variables."""
    shape = (len(CHANNELS), *initial.shape)
    atom = evaluator.natom
    pi_active = np.linalg.norm(initial[atom:], axis=1) > 0.5

    def unpack(x):
        coordinates = x.reshape(shape).copy()
        if planar:
            coordinates[:, :evaluator.mm.idum0, 2] = 0
        pi = coordinates[:, atom:, :]
        lengths = np.linalg.norm(pi[:, pi_active], axis=-1, keepdims=True)
        pi[:, pi_active] /= lengths
        return coordinates, lengths

    def evaluate(x):
        pos, lengths = unpack(x)
        energies, forces = evaluator.evaluate(pos)
        if planar:
            forces[:, :evaluator.mm.idum0, 2] = 0
        pi_forces = forces[:, atom:]
        pi_forces[:, pi_active] /= lengths
        pi_forces[:, ~pi_active] = 0
        return energies, -forces.reshape(len(CHANNELS), -1)

    def objective(x):
        energies, gradients = evaluate(x)
        return energies.sum(), gradients.ravel()

    x0 = np.broadcast_to(initial, shape).copy().ravel()
    rng = np.random.default_rng(108)
    direction = rng.normal(size=shape)
    direction[:, atom:, :][:, ~pi_active, :] = 0
    direction = direction.reshape(len(CHANNELS), -1)
    direction /= np.linalg.norm(direction, axis=1, keepdims=True)
    # Verify the actual GPU objective and its tangent gradient before minimizing.
    analytic = np.sum(evaluate(x0)[1]*direction, axis=1)
    direction = direction.ravel()
    errors = []
    for h in (4.e-3, 2.e-3, 1.e-3, 5.e-4):
        fd = (evaluate(x0+h*direction)[0] - evaluate(x0-h*direction)[0])/(2*h)
        print(f'directional FD error at h={h:g}: {fd-analytic}', flush=True)
        errors.append(abs(fd-analytic))
    if np.any(np.min(errors, axis=0) > 1e-3 + 2e-3*np.abs(analytic)):
        raise AssertionError(f'GPU objective/force mismatch ({errors})')

    def choose_azimuth(x):
        start, _ = unpack(x)
        changed = False
        for oxygen, carbon, sites in carbonyl_axes:
            u = start[:,carbon]-start[:,oxygen]
            u /= np.linalg.norm(u, axis=1, keepdims=True)
            pivot = start[:,oxygen,None]
            d = start[:,sites]-pivot
            along = np.sum(d*u[:,None], axis=-1, keepdims=True)*u[:,None]
            across = d-along
            normal = np.cross(u[:,None], across)
            seed = start.copy()
            best_e = evaluator.evaluate(seed)[0]
            best_deg = np.zeros(len(CHANNELS))
            for deg in range(10, 360, 10):
                trial = seed.copy()
                t = np.deg2rad(deg)
                trial[:,sites] = pivot+along+across*np.cos(t)+normal*np.sin(t)
                e = evaluator.evaluate(trial)[0]
                use = e < best_e-2e-6
                start[use] = trial[use]
                best_e[use] = e[use]
                best_deg[use] = deg
            changed |= bool(np.any(best_deg))
            print(f'carbonyl site azimuth changes (deg, base/SR/H2/full): {best_deg}', flush=True)
        return start.ravel(), changed

    # Compare azimuths both before and after the stiffer coordinates have settled.
    seed, _ = choose_azimuth(x0)
    options = {'maxiter': maxiter, 'gtol': 1.e-6, 'ftol': 1.e-14, 'maxls': 40}
    for _ in range(3):
        result = minimize(objective, seed, jac=True, method='L-BFGS-B', options=options)
        seed, changed = choose_azimuth(result.x)
        if not changed:
            break
    else:
        raise RuntimeError('G3 inconclusive: carbonyl site azimuth search did not settle')
    polished = polish_minima(evaluate, result.x.reshape(len(CHANNELS), -1), atom)
    coordinates, _ = unpack(polished)
    energies, forces = evaluator.evaluate(coordinates)
    if planar:
        forces[:, :evaluator.mm.idum0, 2] = 0
    norms = np.linalg.norm(forces, axis=-1)
    atom_max = norms[:, :atom].max(axis=1)
    pi_max = norms[:, atom:].max(axis=1, initial=0)
    print(f'optimizer iterations {result.nit}, {result.message}', flush=True)
    for channel, e, f, p in zip(CHANNELS, energies, atom_max, pi_max):
        print(f'{channel:4s}: E={e:+.8f} eV, atom={f:.6f} eV/Å, pi={p:.6f} eV/rad', flush=True)
    converged = np.all(atom_max <= ATOM_TOL) and np.all(pi_max <= PI_TOL)
    if not converged:
        for channel, nrm in zip(CHANNELS, norms):
            worst = np.argsort(nrm)[::-1][:6]
            detail = ', '.join(f'{i}({nrm[i]:.4f})' for i in worst if nrm[i] > 5e-4)
            print(f'{channel}: worst force indices [atom<{atom}, rest=pi] {detail}', flush=True)
        raise RuntimeError(f'G3 inconclusive: residuals exceed gates {ATOM_TOL}/{PI_TOL}')
    return coordinates, energies, atom_max, pi_max


def report_geometry(positions, mm, info, atom_types):
    labels = info['types']
    ids = mm.orig2atom[:mm.idum0]
    heavy = np.array([ids[i] for i,t in enumerate(labels) if atom_types[t].element_name != 'H'])
    hydrogen = np.setdiff1d(ids, heavy)
    ref = positions[0, :mm.natoms]
    aligned = np.array([align_to(ref, p[:mm.natoms], heavy) for p in positions])
    for host in np.unique(mm.epairHost):
        indices = mm.idum0 + np.flatnonzero(mm.epairHost == host)
        for p in aligned[1:]:
            order = min(permutations(indices), key=lambda order: np.sum((ref[indices]-p[list(order)])**2))
            p[indices] = p[list(order)]
    displacement = np.linalg.norm(aligned-ref, axis=2)
    for channel, dist in zip(CHANNELS[1:], displacement[1:]):
        print(f'{channel:4s} vs base: heavy {dist[heavy].max():.6f} Å; H {dist[hydrogen].max(initial=0):.6f} Å; site {dist[mm.idum0:].max(initial=0):.6f} Å', flush=True)
    if all(t in labels for t in ('O4', 'C_2', 'O2', 'H8')):
        a, c, o, h = (int(ids[labels.index(t)]) for t in ('O4','C_2','O2','H8'))
        sites = mm.idum0 + np.flatnonzero(mm.epairHost == a)
        for channel, p in zip(CHANNELS, aligned):
            near = np.linalg.norm(p[sites]-p[h], axis=1).min()
            print(f'{channel:4s}: O=C–O {angle(p,a,c,o):.5f}°, C–O–H {angle(p,c,o,h):.5f}°, O=C–O–H {dihedral(p,a,c,o,h):+.5f}°, carbonyl-site···H8 {near:.6f} Å', flush=True)
    return aligned, float(displacement[-1, heavy].max()), float(displacement[-1, hydrogen].max(initial=0))


def plot_overlay(positions, mm, info, path):
    import matplotlib
    matplotlib.use('Agg')
    import matplotlib.pyplot as plt

    labels = info['types']
    a, b = positions[[0,-1]]
    sites = np.arange(mm.idum0, mm.natoms)
    real = mm.orig2atom[:mm.idum0]
    center = a[real].mean(axis=0)
    _, _, axes = np.linalg.svd(a[real]-center)
    pa, pb = (a-center)@axes.T, (b-center)@axes.T
    fig, panels = plt.subplots(1,2,figsize=(10,5), layout='constrained')
    for ax, y in zip(panels, (1,2)):
        for p, color, name in ((pa, '#2563a6', 'H2 and SR off'), (pb, '#d24836', 'Full PN')):
            for i, row in enumerate(mm.neighs):
                for j in row[row > i]:
                    ax.plot(p[[i,j],0], p[[i,j],y], color=color, alpha=0.35,
                            linestyle='-' if j < mm.idum0 else ':')
            ax.scatter(p[real,0], p[real,y], s=45, facecolors='none', edgecolors=color, label=name)
            ax.scatter(p[sites,0], p[sites,y], s=20, marker='x', color=color)
        for i, label in zip(real, labels):
            ax.annotate(label, (pa[i,0],pa[i,y]), xytext=(3,5), textcoords='offset points')
        ax.set_aspect('equal')
        ax.set_xlabel('Principal axis 1 (Å)')
        ax.set_ylabel(f'Principal axis {y+1} (Å)')
    panels[0].legend()
    fig.savefig(path, dpi=160)
    plt.close(fig)
    print(f'REVIEW: {path}', flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('xyzname', nargs='?', default='HCOOH.xyz')
    parser.add_argument('--rotation', type=float, default=0, help='Initial O–H rotation in degrees, HCOOH only')
    parser.add_argument('--angle-scale', type=float, default=1, help='Scale the existing sigma angular stiffness')
    parser.add_argument('--planar-nuclei', action='store_true', help='Constrain the real atoms to the input molecular plane')
    parser.add_argument('--maxiter', type=int, default=1600)
    parser.add_argument('--out', type=Path, default=HERE/'out_relax')
    args = parser.parse_args()
    if args.angle_scale <= 0 or args.maxiter < 1:
        parser.error('positive angle scale and iteration limit are required')
    if args.rotation and args.xyzname != 'HCOOH.xyz':
        parser.error('--rotation is defined for HCOOH only')
    at = load_paolo_atom_types(REPO)
    mm, info = build_monomer(args.xyzname, at, np.deg2rad(args.rotation), args.angle_scale)
    gpu = MonomerEvaluator(mm, info)
    start = mm.apos[:, :3].astype(np.float64)
    if args.planar_nuclei:
        real = start[:mm.idum0]
        center = real.mean(axis=0)
        _, _, axes = np.linalg.svd(real-center)
        if np.max(np.abs((real-center) @ axes[-1])) > 1e-4:
            parser.error('--planar-nuclei requires a planar input')
        axes[-1] *= np.linalg.det(axes)
        start[:mm.natoms] -= center
        start = start @ axes.T
    carbonyl_axes = []
    if args.xyzname == 'HCOOH.xyz':
        ox, c = (int(mm.orig2atom[info['types'].index(t)]) for t in ('O4','C_2'))
        carbonyl_axes.append((ox, c, mm.idum0 + np.flatnonzero(mm.epairHost == ox)))
    positions, energy, fmax, pmax = minimize_replicas(gpu, start, args.maxiter, carbonyl_axes, args.planar_nuclei)
    for tag, pos in (('input', start), ('ablated minimum', positions[0]), ('full minimum', positions[-1])):
        de, df = gpu.channel_differences(pos, nonbonded_only=True)
        f = np.linalg.norm(df, axis=2)
        print(f'{tag}: ΔE SR/H2/combined (meV) {1000*de}; max atom ΔF (eV/Å) {f[:,:mm.idum0].max(axis=1)}; max dummy ΔF {f[:,mm.idum0:mm.natoms].max(axis=1, initial=0)}')
    aligned, heavy, h = report_geometry(positions, mm, info, at)
    args.out.mkdir(parents=True, exist_ok=True)
    stem = f'{Path(args.xyzname).stem}_rot{args.rotation:g}_k{args.angle_scale:g}'
    if args.planar_nuclei:
        stem += '_planar'
    plot_overlay(aligned, mm, info, args.out/f'intramol_distortion_{stem}.png')
    np.savez(args.out/f'intramol_distortion_{stem}.npz', positions=positions, aligned=aligned,
             energy=energy, atom_fmax=fmax, pi_fmax=pmax, labels=info['types'], orig2atom=mm.orig2atom,
             epair_host=mm.epairHost, channels=CHANNELS)
    if heavy > HEAVY_BUDGET or h > H_BUDGET:
        raise SystemExit(f'G3 deformation exceeds budget: heavy {heavy:.6f} Å, H {h:.6f} Å')
    print(f'G3 PASS: converged within deformation budget, heavy {heavy:.6f} Å, H {h:.6f} Å', flush=True)


if __name__ == '__main__':
    main()
