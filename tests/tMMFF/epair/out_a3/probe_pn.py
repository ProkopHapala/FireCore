import sys
sys.path.append('../../')
import numpy as np
from pyBall import MMFF as mmff

print('probe_pn start', flush=True)
molpath = sys.argv[1] if len(sys.argv)>1 else 'common_resources/mol/methanol.mol2'
mmff.init(xyz_name=molpath, bEpairs=True, bPNLayout=True, nPBC=(0,0,0), gridStep=-1.0)
mmff.getBuffs()
pn = mmff.getPNTopology(mmff.natoms)
print('PN', {k:v for k,v in pn.items() if k in ('idum0','ndum')}, flush=True)
print('epairHost', pn['epairHost'], flush=True)
print('srParams', pn['srParams'], flush=True)
print('atom2orig', pn['atom2orig'], flush=True)
print('neighs', mmff.neighs, flush=True)
print('excl', pn['excl'], flush=True)
print('DOFs atoms', mmff.DOFs[:mmff.natoms], flush=True)
print('probe_pn done', flush=True)
