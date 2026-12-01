"""Plot the final three-way z00 scan comparison: production GPU vs Paolo's fitref evaluator vs wb97m."""
import os
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

outdir = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out_scan')
prod = np.loadtxt(os.path.join(outdir, 'scan_z00_comparison.dat'))   # x0, E_prod(shifted), E_wb97m(shifted)
fitr = np.loadtxt(os.path.join(outdir, 'scan_z00_fitref.dat'))       # x0, E_fitref(raw), E_wb97m(raw)

# shift correction: production dat is zeroed at x0=20, fitref is raw; align by the x0=20 raw fitref value
e20 = fitr[-1, 1]
prodE = prod[:, 1] - e20   # unshift production to raw scale

fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
ax[0].plot(fitr[:, 0], fitr[:, 2], 'k.-', label='wb97m reference', ms=4)
ax[0].plot(fitr[:, 0], fitr[:, 1], 'r.-', label='fitref evaluator (Paolo params)', ms=4)
ax[0].plot(prod[:, 0], prodE, 'b.--', label='production GPU', ms=4, alpha=0.75)
ax[0].set_xlabel('x0 = H...O distance [A]'); ax[0].set_ylabel('E [eV]'); ax[0].set_xlim(1.4, 6)
ax[0].legend(); ax[0].grid(alpha=0.3); ax[0].set_title('H2O dimer scan z00 slice')

# residual production vs fitref
xs = []; ds = []
for k in range(len(prod)):
    i = np.argmin(np.abs(fitr[:, 0] - prod[k, 0]))
    if abs(fitr[i, 0] - prod[k, 0]) < 0.01:
        xs.append(prod[k, 0]); ds.append(prodE[k] - fitr[i, 1])
ax[1].plot(xs, np.array(ds) * 1000, 'b.-', ms=4)
ax[1].set_xlabel('x0 [A]'); ax[1].set_ylabel('E_prod - E_fitref [meV]')
ax[1].set_xlim(1.4, 8); ax[1].grid(alpha=0.3); ax[1].set_title('production vs reference evaluator residual')
png = os.path.join(outdir, 'scan_z00_final.png')
plt.tight_layout(); plt.savefig(png, dpi=120)
print(f"wrote {png}", flush=True)
print(f"residual x0<5A: RMS {np.sqrt((np.array(ds)[np.array(xs)<5]**2).mean())*1000:.3f} meV", flush=True)
