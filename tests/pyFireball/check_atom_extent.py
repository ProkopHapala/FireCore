#!/usr/bin/env python3
import sys, os
sys.path.append(os.path.join(os.path.dirname(__file__), '..', '..'))
from pyBall.atomicUtils import load_xyz

apos, atypes, enames, qs, comment = load_xyz('../../cpp/common_resources/xyz/PTCDA.xyz')
print(f'Atom extent X: {apos[:,0].min():.2f} to {apos[:,0].max():.2f}')
print(f'Atom extent Y: {apos[:,1].min():.2f} to {apos[:,1].max():.2f}')
print(f'Atom center: {apos.mean(axis=0)}')
print(f'Grid size 20x20 centered at {apos.mean(axis=0)[:2]} spans from [{apos.mean(axis=0)[0]-10:.2f}, {apos.mean(axis=0)[0]+10:.2f}]')
