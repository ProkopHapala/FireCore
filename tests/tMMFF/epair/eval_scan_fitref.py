"""Evaluation-only run of Paolo's original FitREQ_PN harness on the H2O scan,
with the production SR3 configuration and Paolo's fitted parameters injected
into the type table. Purpose: isolate fit quality vs implementation difference
by comparing against (a) wb97m reference and (b) our production GPU evaluator.

Cross-repo: uses pyBall.FitREQ_PN from the FireCore-fitREQH checkout.
Run:  python3 eval_scan_fitref.py    (anywhere; paths are absolute)
"""
import sys, os
import numpy as np

FITREQH = '/home/prokophapala/git/FireCore-fitREQH'
TDIR    = os.path.join(FITREQH, 'tests/tFitREQ_PN')
SCANXYZ = os.path.join(TDIR, 'wb97m-split/H2O-A1_H2O-D1-y.xyz')
OUTDIR  = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'out_scan')
os.makedirs(OUTDIR, exist_ok=True)

# ---- Paolo's fitted parameters (email_2), water types: O1->O_3, H7->H_O ----
INJ = {  # type:   (RvdW_col9, Hb_col12)  -- only Hb for real types; R+H for epair types
    'O_3':   {'Hb': -0.9504},
    'H_O':   {'Hb': +0.1751},
    'E_O_3': {'R': 0.595195513569, 'Hb': -1.47201916372},
    'E_H_O': {'R': 0.91880454975,  'Hb': +0.10173302848},
}

def write_injected_types(dst):
    """Copy AtomTypes.dat with Paolo's fitted values injected.
    columns: 0=name 1=el 2=el2 3=epairType 4..7=counts 8=? 9=R 10=E 11=Q 12=Hb
    """
    src = os.path.join(TDIR, 'data/AtomTypes.dat')
    ninjected = 0
    with open(src) as f, open(dst, 'w') as g:
        for line in f:
            tk = line.split()
            if len(tk) > 12 and tk[0] in INJ:
                inj = INJ[tk[0]]
                if 'R' in inj:
                    print(f"  inject {tk[0]:8s} R  col9: {tk[9]} -> {inj['R']}", flush=True)
                    tk[9] = f"{inj['R']:.10g}"
                if 'Hb' in inj:
                    print(f"  inject {tk[0]:8s} Hb col12: {tk[12]} -> {inj['Hb']}", flush=True)
                    tk[12] = f"{inj['Hb']:.10g}"
                line = '  '.join(tk) + '\n'
                ninjected += 1
            g.write(line)
    print(f"write_injected_types: {ninjected} type lines injected -> {dst}", flush=True)
    assert ninjected == 4, f"expected 4 injected type lines, got {ninjected}"

def parse_scan_frames(fname):
    """Parse the scan xyz. Comment format: 'Etot <val> x0 <val> z 00' - trailing tokens after
    the x0 value are the angular-slice tag. Mirrors the proven parser in eval_scan_H2O.py
    including Fortran-ish '.123'/'-.123' float formatting."""
    lines = open(fname).read().splitlines()
    frames = []
    i = 0
    while i < len(lines):
        n = int(lines[i].split()[0])
        tk = lines[i + 1].split()
        iE = tk.index('Etot'); ix = tk.index('x0')
        s = tk[iE + 1]
        etot = float('0' + s) if s.startswith('.') else (float('-0' + s[1:]) if s.startswith('-.') else float(s))
        frames.append(dict(Etot=etot, x0=float(tk[ix + 1]), tag=' '.join(tk[ix + 2:])))
        i += 2 + n
    return frames

print("=" * 70, flush=True)
print("eval_scan_fitref: Paolo's FitREQ_PN evaluator, production params, no fit", flush=True)
print("=" * 70, flush=True)

# ---- 1. injected type table ----
injfile = os.path.join(OUTDIR, 'AtomTypes_injected.dat')
write_injected_types(injfile)

# ---- 2. reference evaluator ----
sys.path.insert(0, FITREQH)
os.chdir(TDIR)   # harness resolves relative resource paths from here
from pyBall import FitREQ_PN as fit

fit.setVerbosity(verbosity=1, idebug=0, PrintDOFs=0, PrintfDOFs=0, PrintBeforReg=0, PrintAfterReg=0, PrintOverRepulsive=0)
fit.setModel(ivdW=4, iCoul=1, iHbond=2, Epairs=1, iEpairs=3, kMorse=1.6, Lepairs=1.2, bPN=True,
             svdW=1.0, sCoul=1.0, sHcorr=1.0, sEpairs=1.0, SRcut=4.0, SR4m=2, SR4n=2)
print("model configured: ivdW=4(Morse) iCoul=1 iHbond=2 iEpairs=3(SR3) Lepairs=1.2 kMorse=1.6 SRcut=4.0 scales=1.0", flush=True)
fit.loadTypes(fEtypes='data/ElementTypes.dat', fAtypes=injfile)
ndof = fit.loadDOFSelection('data/dofSelection_run.dat')
print(f"nDOFs={ndof} (not used - evaluation only)", flush=True)
n = fit.loadXYZ(SCANXYZ, bAddEpairs=True, bAppend=False)
print(f"loaded {n} scan samples", flush=True)
fit.getBuffs()
Eerr, Es, Fs = fit.getEs(bDOFtoTypes=False, bEs=True)
Es = np.array(Es, dtype=float)
print(f"evaluated Es: shape {Es.shape}, min {Es.min():.4f} max {Es.max():.4f}, Eerr={Eerr}", flush=True)
if not np.all(np.isfinite(Es)):
    raise RuntimeError(f"NaN/inf in model energies! nbad={np.sum(~np.isfinite(Es))}")

# ---- 3. match frames, extract z00 slice ----
frames = parse_scan_frames(SCANXYZ)
assert len(frames) == len(Es), f"frame count {len(frames)} != energy count {len(Es)}"
tags = np.array([fr['tag'] for fr in frames])
x0s  = np.array([fr['x0'] for fr in frames])
Eref = np.array([fr['Etot'] for fr in frames])
utags = sorted(set(tags))
print(f"slice tags ({len(utags)}): {utags[:6]} ... x0 range {x0s.min():.2f}..{x0s.max():.2f}", flush=True)

z00 = tags == 'z 00'
print(f"z00 slice: {z00.sum()} frames", flush=True)
if z00.sum() == 0: raise RuntimeError(f"no 'z 00' slice found; available tags: {utags}")
o = np.argsort(x0s[z00])
x  = x0s[z00][o]; em = Es[z00][o]; er = Eref[z00][o]

dat = os.path.join(OUTDIR, 'scan_z00_fitref.dat')
with open(dat, 'w') as f:
    f.write("# x0  E_fitref_eV  E_wb97m_eV\n")
    for a, b, c in zip(x, em, er): f.write(f"{a:.3f} {b:.6f} {c:.6f}\n")
print(f"wrote {dat}", flush=True)

# ---- 4. quantitative verdict ----
mask = x < 5.0
imax_m = np.argmin(em); imax_r = np.argmin(er)
print("\n--- z00 slice comparison ---", flush=True)
print(f"fitref model : min {em[imax_m]:.4f} eV at x0={x[imax_m]:.2f}", flush=True)
print(f"wb97m ref    : min {er[imax_r]:.4f} eV at x0={x[imax_r]:.2f}", flush=True)
ratio = em[mask & (er < -0.01)] / er[mask & (er < -0.01)]
print(f"E_model/E_ref in attractive region: mean {ratio.mean():.3f} +- {ratio.std():.3f}", flush=True)
rms = np.sqrt(np.mean((em[mask] - er[mask])**2))
print(f"RMS deviation x0<5A: {rms:.4f} eV", flush=True)

# ---- 5. compare with production GPU curve if present ----
prod = os.path.join(OUTDIR, 'scan_z00_comparison.dat')
if os.path.exists(prod):
    d = np.loadtxt(prod)
    print(f"\nproduction GPU curve loaded: {prod} ({d.shape[0]} pts)", flush=True)
    # interpolate fitref onto production x-grid
    emi = np.interp(d[:,0], x, em)
    diff = emi - d[:,1]
    print(f"fitref-vs-production: max|dE| {np.abs(diff).max():.4f} eV, RMS {np.sqrt((diff**2).mean()):.4f} eV over overlap", flush=True)

# ---- 6. plot ----
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
fig, ax = plt.subplots(1, 2, figsize=(11, 4.5))
ax[0].plot(x, er, 'k.-', label='wb97m reference', ms=4)
ax[0].plot(x, em, 'r.-', label='fitref evaluator (Paolo params)', ms=4)
if os.path.exists(prod):
    ax[0].plot(d[:,0], d[:,1], 'b.--', label='production GPU', ms=4, alpha=0.7)
ax[0].set_xlabel('x0 [A]'); ax[0].set_ylabel('E [eV]'); ax[0].set_xlim(1.4, 6); ax[0].legend(); ax[0].grid(alpha=0.3)
ax[0].set_title('H2O dimer scan z00 slice')
sel = er < -0.01
ax[1].plot(x[sel], em[sel]/er[sel], 'r.-', label='fitref/ref', ms=4)
if os.path.exists(prod):
    dp = d[:,1]; rp = np.interp(d[:,0], x, er)
    selp = rp < -0.01
    ax[1].plot(d[selp,0], dp[selp]/rp[selp], 'b.--', label='production/ref', ms=4, alpha=0.7)
ax[1].axhline(1.0, color='k', lw=0.5)
ax[1].set_xlabel('x0 [A]'); ax[1].set_ylabel('E_model / E_ref'); ax[1].set_xlim(1.4, 6); ax[1].legend(); ax[1].grid(alpha=0.3)
png = os.path.join(OUTDIR, 'scan_z00_fitref.png')
plt.tight_layout(); plt.savefig(png, dpi=120)
print(f"wrote {png}", flush=True)
print("DONE", flush=True)
