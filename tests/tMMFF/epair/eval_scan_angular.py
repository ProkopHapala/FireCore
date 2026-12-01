import sys, os
import numpy as np
sys.path.insert(0, os.path.abspath('.'))
sys.path.insert(0, os.path.abspath('../../..'))
print("angular sweep: parsing slices...", flush=True)
from epair_scan import parse_scan_frames

scanfile = sys.argv[1] if len(sys.argv) > 1 else '/home/prokophapala/git/FireCore-fitREQH/tests/tFitREQ_PN/wb97m-split/H2O-A1_H2O-D1-y.xyz'
tagbase = os.path.basename(scanfile).replace('.xyz','')
# enumerate slice tags
lines = open(scanfile).read().splitlines()
tags = []
i = 0
while i < len(lines):
    n = int(lines[i].split()[0])
    tk = lines[i+1].split()
    ix = tk.index('x0')
    tag = ' '.join(tk[ix+2:])
    if tag not in tags: tags.append(tag)
    i += 2 + n
def keyf(t):
    p = t.split()
    return (p[0], float(p[1]))
tags.sort(key=keyf)
print(f"{len(tags)} slices: {tags}", flush=True)

from eval_scan_pairs import evaluate_pair
results = {}
for tag in tags:
    rows, pairname, _, st = evaluate_pair(scanfile, tag, verbose=False)
    results[tag] = rows
    # quick verdict
    x0max = max(r[0] for r in rows)
    ref = [r for r in rows if r[0] == x0max][0]
    d = np.array([(r[1]-ref[1]) - (r[2]-ref[2]) for r in rows])
    xs = np.array([r[0] for r in rows])
    sel = xs < 5.0
    rms = float(np.sqrt((d[sel]**2).mean())*1000)
    imin = int(np.argmin([r[1] for r in rows])); jmin = int(np.argmin([r[2] for r in rows]))
    print(f"slice {tag:6s}: model min {rows[imin][1]-ref[1]:+.4f} eV @{rows[imin][0]:.2f}  wb97m {rows[jmin][2]-ref[2]:+.4f} @{rows[jmin][0]:.2f}  RMS(implementation+fit) {rms:.1f} meV", flush=True)

# plot grid
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
n = len(tags); ncol = 5; nrow = int(np.ceil(n/ncol))
fig, axes = plt.subplots(nrow, ncol, figsize=(20, 3.2*nrow))
for k, tag in enumerate(tags):
    ax = axes.flat[k]
    rows = results[tag]
    x0max = max(r[0] for r in rows)
    ref = [r for r in rows if r[0] == x0max][0]
    xs = [r[0] for r in rows]
    Em = [r[1]-ref[1] for r in rows]
    Er = [r[2]-ref[2] for r in rows]
    ax.plot(xs, Er, 'o-', color='gray', ms=3, lw=1, label='wb97m')
    ax.plot(xs, Em, 's-', color='red', ms=3, lw=1, label='PN model')
    ax.set_title(tag, fontsize=10)
    ax.set_xlim(1.3, 6); ax.grid(alpha=0.3)
    if k == 0: ax.legend(fontsize=8)
for k in range(n, nrow*ncol): axes.flat[k].axis('off')
plt.tight_layout()
out = f'out_scan/angular_{tagbase}.png'
plt.savefig(out, dpi=110)
print(f"plot written: {out}", flush=True)
