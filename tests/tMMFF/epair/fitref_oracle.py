#!/usr/bin/env python3
"""Evaluate frozen production-typed scan frames through the independent FitREQH builder."""
import json
from pathlib import Path
import subprocess
import sys
import tempfile

import numpy as np

from epair_scan import load_species_mapping, parse_pair_name, parse_scan_frames
from paolo_sr import DATA, check_type_eligibility, load_epair_bundle

REPO = Path(__file__).resolve().parents[3]
FITREQH = REPO.parent / 'FireCore-fitREQH'


def write_reference_inputs(directory, frames, labels, bundle_types):
    """Prepare a private typed copy, with explicit zero-charge dummy DOFs."""
    real = set(labels)
    site_coefficients = {}
    atom_table = Path(DATA) / 'AtomTypes.dat'
    original = atom_table.read_text().splitlines()
    for line in original:
        fields = line.split('#', 1)[0].split()
        if fields and fields[0] in real and fields[0] in bundle_types:
            name, site = fields[0], fields[3]
            if site == '*': continue   # N5/N6/N7 (bundle v2): real-atom H only, no site
            coefficients = bundle_types[name]
            pair = coefficients['R_epair'], coefficients['H_epair']
            if site in site_coefficients and site_coefficients[site] != pair:
                raise ValueError(f'Fitted types share site {site} with different coefficients')
            site_coefficients[site] = pair

    entries = []
    written = set()
    for line in original:
        fields = line.split('#', 1)[0].split()
        if not fields or (fields[0] not in real and fields[0] not in site_coefficients):
            entries.append(line)
            continue
        name = fields[0]
        if name in written:
            raise ValueError(f'Duplicate reference type record {name}')
        written.add(name)
        if name in real:
            fields[12] = repr(bundle_types[name]['H_real']) if name in bundle_types else '0'
        else:
            r, h = site_coefficients[name]
            fields[9], fields[11], fields[12] = repr(r), '0', repr(h)
        entries.append(' '.join(fields))
    if written != real | site_coefficients.keys():
        raise ValueError(f'Missing fitted atom or site types: {(real | site_coefficients.keys())-written}')
    (directory/'types.dat').write_text('\n'.join(entries)+'\n')
    (directory/'dummy_charge_dofs.dat').write_text(''.join(f'{name} 2 -1 1 -1 1 0 0 0 0 1\n' for name in sorted(site_coefficients)))
    with (directory/'typed_scan.xyz').open('w') as stream:
        for fr in frames:
            stream.write(f"{len(labels)}\n# n0 {fr['n0']} Etot {fr['etot']:.17g}\n")
            for name, pos, q in zip(labels, fr['pos'], fr['qs']):
                stream.write(f"{name} {pos[0]:.17g} {pos[1]:.17g} {pos[2]:.17g} {q:.17g}\n")
    np.savez(directory/'expected_frames.npz', coordinates=np.stack([f['pos'] for f in frames]),
             charges=np.stack([f['qs'] for f in frames]), split=frames[0]['n0'])


def evaluate_reference_frames(labels, frames, outdir):
    """Reference (float64) evaluation of arbitrary typed dimer frames [{'pos','qs','n0','etot'}].
    Returns dict: channels[nframe,4] = inter-molecular (vdW, Coulomb, H2, SR) in eV; pos[nframe,nsite,3] and host[nsite] incl. the
    sites the reference builder constructs (host = sample index of the host atom, -1 for real atoms)."""
    cfg, bundle_types = load_epair_bundle()
    Path(outdir).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='fitref-', dir=Path(outdir).resolve()) as tmp:
        run = Path(tmp)
        write_reference_inputs(run, frames, labels, bundle_types)
        (run/'config.json').write_text(json.dumps(cfg))
        runner = Path(__file__).with_name('fitref_eval_subprocess.py')
        p = subprocess.run([sys.executable, '-u', str(runner), str(FITREQH), str(run), 'channels'], text=True, capture_output=True)
        if p.returncode != 0 or not (run/'channels.npz').exists():
            raise RuntimeError(f'FitREQH reference failed:\n{p.stdout[-2000:]}\n{p.stderr[-2000:]}')
        out = dict(np.load(run/'channels.npz'))
    if not all(np.isfinite(out[k]).all() for k in ('channels', 'pos', 'total')): raise FloatingPointError('Nonfinite FitREQH channel data')
    np.testing.assert_allclose(out['channels'].sum(axis=1), out['total'], atol=1e-9)   # pair export must sum to the energy used in the fit
    return out


def evaluate_reference(scanfile, slice_tag, atom_types, outdir, verbose=True):
    """Return (x0, reference-model energy, DFT energy) in the selected frame order."""
    frames = parse_scan_frames(scanfile, slice_tag)
    first = frames[0]
    n0, nat = first['n0'], len(first['labels'])
    for fr in frames:
        if fr['n0'] != n0 or fr['labels'] != first['labels'] or not np.array_equal(fr['qs'], first['qs']):
            raise ValueError(f'Reference scan atom identity changed within slice {slice_tag}')
        if not np.isfinite(fr['pos']).all() or not np.isfinite([fr['x0'], fr['etot']]).all():
            raise ValueError(f'Nonfinite reference scan frame in {scanfile}')
    if not 0 < n0 < nat or np.any(np.diff([fr['x0'] for fr in frames]) <= 0):
        raise ValueError(f'Invalid fragment split or duplicate separations in {scanfile}')

    labels = []
    acc, don = parse_pair_name(scanfile)
    for species, i0, i1 in ((acc, 0, n0), (don, n0, nat)):
        types, _ = load_species_mapping(species, first['labels'], first['pos'], first['qs'], i0, i1, atom_types, verbose)
        labels.extend(types)
    cfg, bundle_types = load_epair_bundle()
    check_type_eligibility(labels, atom_types, bundle_types)
    Path(outdir).mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory(prefix='fitref-', dir=Path(outdir).resolve()) as tmp:
        run = Path(tmp)
        write_reference_inputs(run, frames, labels, bundle_types)
        (run/'config.json').write_text(json.dumps(cfg))
        runner = Path(__file__).with_name('fitref_eval_subprocess.py')
        p = subprocess.run([sys.executable, '-u', str(runner), str(FITREQH), str(run)],
                           text=True, capture_output=True)
        if p.returncode != 0 or not (run/'energies.npy').exists():
            raise RuntimeError(f'FitREQH reference failed for {scanfile}:\n{p.stdout[-2000:]}\n{p.stderr}')
        energies = np.load(run/'energies.npy')
    if energies.shape != (len(frames),) or not np.isfinite(energies).all():
        raise ValueError(f'Malformed FitREQH result for {scanfile}')
    return [(fr['x0'], float(e), fr['etot']) for fr, e in zip(frames, energies)]
