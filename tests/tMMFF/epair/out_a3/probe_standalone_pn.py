import os, sys
sys.path.append('../../')
import numpy as np
from pyBall.AtomicSystem import AtomicSystem
from pyBall.OCL.MMFF import MMFF

print('probe_standalone_pn start', flush=True)
path='common_resources/mol/methanol.mol2'
mol=AtomicSystem(fname=path)
if getattr(mol,'ngs',None) is None: mol.neighs()
mm=MMFF(bTorsion=False, verbosity=0)
mm.toMMFFsp3_loc_PN(mol, mm.atom_types)
print('shape', mm.natoms, mm.nnode, mm.ncap, mm.idum0, mm.ndum, flush=True)
print('atypes', mm.atypes, flush=True)
print('epairHost', mm.epairHost, flush=True)
print('apos atoms', mm.apos[:mm.natoms], flush=True)
print('neighs', mm.neighs, flush=True)
print('excl', mm.excl, flush=True)
print('srParams', mm.srParams, flush=True)
print('atom2orig', mm.atom2orig, flush=True)
print('probe_standalone_pn done', flush=True)
