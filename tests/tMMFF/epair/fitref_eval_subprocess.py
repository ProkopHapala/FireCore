#!/usr/bin/env python3
"""FitREQH process boundary for an evaluation-only typed bundle and frozen scan."""
import json
from pathlib import Path
import sys
import numpy as np


def main():
    ref, work = map(Path, sys.argv[1:])
    sys.path.insert(0, str(ref))
    from pyBall import FitREQ_PN as fit

    cfg = json.loads((work/'config.json').read_text())
    expected = np.load(work/'expected_frames.npz')
    split = int(expected['split'])
    fit.setVerbosity(verbosity=0, idebug=0, PrintDOFs=0, PrintfDOFs=0, PrintBeforReg=0,
                     PrintAfterReg=0, PrintOverRepulsive=0)
    fit.setModel(ivdW=4, iCoul=1, iHbond=int(cfg['ihbond']), Epairs=1, iEpairs=int(cfg['sr_model']),
                 kMorse=cfg['kMorse'], Lepairs=cfg['Lepairs'], bPN=True, svdW=1, sCoul=1,
                 sHcorr=1, sEpairs=cfg['sEpairs'], SRcut=cfg['SRcut'], SR4m=2, SR4n=2)
    elements = ref.parent/'FireCore/cpp/common_resources/ElementTypes.dat'
    fit.loadTypes(fEtypes=str(elements), fAtypes=str(work/'types.dat'))
    fit.loadDOFSelection(str(work/'dummy_charge_dofs.dat'))
    nsamp = fit.loadXYZ(str(work/'typed_scan.xyz'), bAddEpairs=True, bAppend=False)
    if nsamp != len(expected['coordinates']):
        raise RuntimeError(f'FitREQH returned {nsamp} samples for {len(expected["coordinates"])} input frames')

    for i, (xyz, q) in enumerate(zip(expected['coordinates'], expected['charges'])):
        pos, _, qs, host, n0 = fit.getSampleGeom(i)
        np.testing.assert_array_equal(qs[host >= 0], 0)
        np.testing.assert_allclose(qs[host < 0], q, atol=1e-12, rtol=0)
        np.testing.assert_allclose(pos[host < 0], xyz, atol=1e-12, rtol=0)
        if np.count_nonzero(host[:n0] < 0) != split:
            raise RuntimeError(f'FitREQH changed the fragment split at frame {i}')

    fit.getBuffs()
    _, energies, _ = fit.getEs(bDOFtoTypes=False, bEs=True)
    if not np.isfinite(energies).all():
        raise FloatingPointError('Nonfinite FitREQH energy')
    np.save(work/'energies.npy', energies)


if __name__ == '__main__':
    main()
