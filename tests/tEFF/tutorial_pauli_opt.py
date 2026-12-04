#!/usr/bin/env python3
"""
Reproducible tutorial experiments: eFF Pauli potential shapes + optimizer convergence.

Run from tests/tEFF/ (needs pyBall on the path and cpp/common_resources/*.dat):

    python3 tutorial_pauli_opt.py pauli      # opposite/same-spin Pauli shapes: models 0,1,2 + singularities
    python3 tutorial_pauli_opt.py opt        # model 1 (production): |Fa| vs eval budget on both dimers
    python3 tutorial_pauli_opt.py opt2       # model 2 (smooth glue): opt benchmark - smooth landscape, broken water
    python3 tutorial_pauli_opt.py rho2       # rho2 strength scan: pair separation / esize / O...O
    python3 tutorial_pauli_opt.py collapse   # electron-pair collapse: smooth glue merges lone pairs at S22=1
    python3 tutorial_pauli_opt.py spike      # anatomy of the model-1 sj=si spike (S22=1 pole regularization)
    python3 tutorial_pauli_opt.py e2         # e2 paired-orbital representation vs spin-pair model
    python3 tutorial_pauli_opt.py glue_diag  # which glue breaks water: (iPauliGlueModel x iGlueCore) grid on e2 + pairs
    python3 tutorial_pauli_opt.py pairs_design  # Goal A: candidate glue selection (triangle + pairs-vs-e2 benchmarks)
    python3 tutorial_pauli_opt.py ortho      # orthographic xy/xz/yz projections of relaxed dimers + .xyz files
    python3 tutorial_pauli_opt.py angles     # lone-pair angle scan: glue width n vs size hierarchy -> tetrahedrality
    python3 tutorial_pauli_opt.py all        # everything

Figures go to artifacts/. Numbers printed are quoted in the tutorial .md.
Es[] buffer layout (eFF_lib.cpp:136 &ff.Etot, order in eFF.h): [0]=Etot [1]=Ek [2]=Eee
[3]=EeePaul (e-e Pauli) [4]=EeeExch [5]=Eae [6]=EaePaul [7]=Eaa -- Pauli plots use Es[3].
"""
import sys, os, subprocess
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

sys.path.append('../../')
from pyBall import eFF as eff
import tutorial_H2O_relax as T

FIG = T.FIG
os.makedirs(FIG, exist_ok=True)

MODELS = [(1, -0.15, 'm1 Tomas rho2=-0.15', 'C0'), (0, -0.15, 'm0 paper rho2=-0.15', 'C1'), (2, -1.0, 'm2 smooth rho2=-1.0', 'C2')]  # fixed colors: m1 blue, m0 orange, m2 green


def oh_geo():
    """O-H distances (each H to nearest O) and H-O-H angle per O."""
    iO = np.where(eff.aPars[:, 0] > 4)[0]; iH = np.where(eff.aPars[:, 0] < 4)[0]
    dOH = [min(np.linalg.norm(eff.apos[h] - eff.apos[o]) for o in iO) for h in iH]
    ang = []
    for o in iO:
        hs = sorted(iH, key=lambda h: np.linalg.norm(eff.apos[h] - eff.apos[o]))[:2]
        v1 = eff.apos[hs[0]] - eff.apos[o]; v2 = eff.apos[hs[1]] - eff.apos[o]
        ang.append(np.degrees(np.arccos(np.clip(v1 @ v2 / np.linalg.norm(v1) / np.linalg.norm(v2), -1, 1))))
    return np.array(dOH), np.array(ang)


def init2e():
    """2-electron system (no atoms); reuse across all evals of a subcommand."""
    eff.setVerbosity(0); eff.bVel = False
    eff.init(0, 2); eff.getBuffs()


def Epauli(r, si, sj, spin):
    eff.epos[:] = [[0, 0, 0], [r, 0, 0]]
    eff.esize[:] = [si, sj]
    eff.espin[:] = spin
    eff.eval()
    return eff.Es[3]


def curve(model, rho2, spin, rs, sis, sjs):
    eff.setPauliGlueModel(model); eff.setRho2(rho2)
    return np.array([Epauli(r, si, sj, spin) for r, si, sj in zip(rs, sis, sjs)])


def cmd_pauli():
    init2e()
    opp = [1, -1]; same = [1, 1]
    fig, axs = plt.subplots(2, 3, figsize=(15, 8))

    # (a) E_paul vs r, opposite spin, si=sj=0.5
    ax = axs[0, 0]; rs = np.linspace(0, 1.5, 400)
    for m, r2, lb, c in MODELS:
        ax.plot(rs, curve(m, r2, opp, rs, np.full_like(rs, 0.5), np.full_like(rs, 0.5)), c=c, label=lb)
    ax.set(xlabel='r [A]', ylabel='E_pauli [eV]', title='(a) opp-spin E_paul(r), si=sj=0.5'); ax.legend(fontsize=7)

    # (b) E_paul vs sj at r=0 (model1 discontinuity at sj=si)
    ax = axs[0, 1]; sjs = np.linspace(0.2, 0.9, 600)
    for m, r2, lb, c in MODELS:
        ax.plot(sjs, curve(m, r2, opp, np.zeros_like(sjs), np.full_like(sjs, 0.5), sjs), c=c, label=lb)
        ax.plot(0.5, Epauli(0, 0.5, 0.5, opp), 'o', c=c, ms=5)   # exact sj=si point per model
        print(f"  (b) {lb}: E_paul(sj=si=0.5)={Epauli(0,0.5,0.5,opp):8.3f} eV")
    ax.set(xlabel='sj [A]', title='(b) opp-spin E_paul(sj), r=0 si=0.5'); ax.legend(fontsize=7)

    # (c) E_paul vs common size s=si=sj at r=0 (size-independent glue)
    ax = axs[0, 2]; ss = np.linspace(0.2, 1.2, 400)
    for m, r2, lb, c in MODELS:
        ax.plot(ss, curve(m, r2, opp, np.zeros_like(ss), ss, ss), c=c, label=lb)
    ax.set(xlabel='s=si=sj [A]', title='(c) opp-spin E_paul(s), r=0 coincidence'); ax.legend(fontsize=7)

    # (d) same-spin E_paul vs r for several s -- identical in all models (assert)
    ax = axs[1, 0]
    rs3 = np.array([0.0, 0.3, 0.7]); ref = [curve(mm, r2, same, rs3, np.full(3, 0.5), np.full(3, 0.5)) for mm, r2, _, _ in MODELS]
    assert np.allclose(ref[0], ref[1]) and np.allclose(ref[0], ref[2]), "same-spin Pauli differs between models!"
    eff.setPauliGlueModel(1); eff.setRho2(-0.15)
    for s in (0.5, 1.0, 1.06):
        E = curve(1, -0.15, same, rs, np.full_like(rs, s), np.full_like(rs, s))
        ax.plot(rs, E, label=f's={s}')
        print(f"  same-spin s={s}: E_paul(r=0)={E[0]:8.3f}  E_paul(r=0.3)={curve(1,-0.15,same,[0.3],[s],[s])[0]:8.3f} eV")
    ax.set(xlabel='r [A]', ylabel='E_pauli [eV]', title='(d) same-spin E_paul(r)'); ax.legend(fontsize=7)

    # (e) same-spin E_paul vs sj at r=0, si=1.06 -> discontinuity at sj=si
    ax = axs[1, 1]; sjs = np.linspace(0.6, 1.6, 600)
    E = curve(1, -0.15, same, np.zeros_like(sjs), np.full_like(sjs, 1.06), sjs)
    ax.plot(sjs, E, label='m1 (same for all)')
    ax.plot(1.06, Epauli(0, 1.06, 1.06, same), 'ro', ms=6, label=f'sj=si: {Epauli(0,1.06,1.06,same):.2f} eV')
    ax.set(xlabel='sj [A]', title='(e) same-spin E_paul(sj), r=0 si=1.06'); ax.legend(fontsize=7)

    # (f) analytic limits of DT/(S22-1) along two approach paths (pure numpy, unscaled sizes)
    ax = axs[1, 2]
    def DTM1(si, sj, r):
        s2 = si**2 + sj**2
        DT  = 1.5*s2/(si**2*sj**2) - (6*s2 - 4*r**2)/s2**2
        S22 = 8*(si*sj/s2)**3*np.exp(-2*r**2/s2)
        return DT/(S22 - 1)
    rA = np.logspace(-4, -1, 300); ax.plot(rA, DTM1(0.5, 0.5, rA),  label='path A: r->0, si=sj=0.5')
    eB = np.logspace(-4, -1, 300); ax.plot(eB, DTM1(0.5, 0.5*(1 + eB), 0.0), label='path B: sj=si(1+e), r=0')
    ax.axhline(-1/0.5**2, ls='--', c='k', lw=1); ax.axhline(-2/0.5**2, ls='--', c='gray', lw=1)
    ax.text(1e-4, -4.3, '-1/s^2=-4', fontsize=8); ax.text(1e-4, -8.6, '-2/s^2=-8', fontsize=8)
    ax.set_xscale('log'); ax.set(xlabel='r or eps (log)', title='(f) DT/(S22-1) path-dependent limits'); ax.legend(fontsize=7)

    fig.tight_layout(); fig.savefig(f'{FIG}/pauli_shapes.png', dpi=110, bbox_inches='tight')
    print(f"saved {FIG}/pauli_shapes.png")

    # zoom of (b) around the sj=si pole
    fig2, ax = plt.subplots(figsize=(5, 4)); sjs = np.linspace(0.45, 0.55, 600)
    for m, r2, lb, c in MODELS:
        ax.plot(sjs, curve(m, r2, opp, np.zeros_like(sjs), np.full_like(sjs, 0.5), sjs), c=c, label=lb)
        ax.plot(0.5, Epauli(0, 0.5, 0.5, opp), 'o', c=c, ms=5)
    ax.set(xlabel='sj [A]', ylabel='E_pauli [eV]', title='opp-spin E_paul(sj) near sj=si=0.5, r=0'); ax.legend(fontsize=7)
    fig2.savefig(f'{FIG}/pauli_mismatch_zoom.png', dpi=110, bbox_inches='tight')
    print(f"saved {FIG}/pauli_mismatch_zoom.png")


def cmd_opt2():   # model 2 (smooth glue): smooth landscape, but chemically broken water
    MOL = 'EMolecules/H2O/dimer_90.mol2'; Fconv = 1e-3; NMAX = 20000
    def fresh():
        T.load_mol2(MOL); eff.setPauliGlueModel(2); eff.setRho2(-1.0); eff.bVel = True; eff.getBuffs()
    runs = []
    def add(name, nev, E, F, hE, hF): runs.append((name, nev, E, F, hE[:nev], hF[:nev]))
    fresh(); add('FIRE unit dt0.03',      *eff.relax_fire(nstepMax=NMAX, Fconv=Fconv, dt=0.03, autoMass=0))
    fresh(); add('FIRE+autoMass dt0.07',  *eff.relax_fire(nstepMax=NMAX, Fconv=Fconv, dt=0.07, autoMass=1))
    fresh(); add('FIRE+autoMass2',        *eff.relax_fire(nstepMax=NMAX, Fconv=Fconv, dt=0.07, autoMass=2))
    fresh(); add('FIRE+autoMass dt0.1',   *eff.relax_fire(nstepMax=NMAX, Fconv=Fconv, dt=0.1,  autoMass=1))
    fresh()
    nev, E, F, hE, hF = eff.relax_fire(nstepMax=60, Fconv=Fconv, dt=0.07, autoMass=1)   # 60-step pre-FIRE
    n, oE, oF = eff.run_GH(nstepMax=NMAX, Fconv=Fconv, iMethod=3, mHist=8, eta=1e-3, a_init=1e-3)
    eff.getBuffs()
    add('FIRE60->Anderson', nev + n, float(eff.Es[0]), float(np.linalg.norm(eff.fDOFs)),
        np.concatenate([hE, oE[:n]]), np.concatenate([hF, oF[:n]]))
    fresh(); add('L-BFGS m30',            *eff.relax_lbfgs(nstepMax=NMAX, Fconv=Fconv, m=30, smin=0.05))
    dOH, ang = oh_geo(); print(f"  L-BFGS final: O-H={np.array2string(dOH, precision=3)}  HOH={np.array2string(ang, precision=1)}")

    Emin = min(r[2] for r in runs)
    fig, axs = plt.subplots(1, 2, figsize=(12, 4.5))
    print(f"{'method':<22} {'evals':>6} {'E_final':>12} {'|F|':>10} {'O-H [A]':>24} {'HOH [deg]':>14}")
    for name, nev, E, F, hE, hF in runs:
        print(f"{name:<22} {nev:6d} {E:12.5f} {F:10.2e}")
        axs[0].plot(hF, label=name)
        axs[1].plot(np.clip(np.abs(hE - Emin), 1e-6, None), label=name)
    axs[0].set(yscale='log', xlabel='eval', ylabel='|F| (all DOFs)', title='force convergence', ylim=(5e-4, None)); axs[0].axhline(Fconv, ls=':', c='k', lw=1)
    axs[1].set(yscale='log', xlabel='eval', ylabel='E - Emin [eV]', title='energy convergence')
    for ax in axs: ax.legend(fontsize=7)
    axs[0].set_title('model 2 (smooth glue) - smooth landscape, but chemically broken water', fontsize=9)
    fig.tight_layout(); fig.savefig(f'{FIG}/opt2_convergence.png', dpi=110, bbox_inches='tight')
    print(f"saved {FIG}/opt2_convergence.png")


def cmd_opt():
    """Model 1 (production): |Fa| convergence vs eval budget. For each (method, N) a fresh
    run with nstepMax=N, Fconv=1e-9 samples the deterministic trajectory at budget N."""
    METHODS = [('FIRE unit dt0.03',     dict(dt=0.03, autoMass=0)),
               ('FIRE+autoMass dt0.03', dict(dt=0.03, autoMass=1)),
               ('FIRE+autoMass dt0.07', dict(dt=0.07, autoMass=1)),
               ('FIRE+autoMass2 dt0.03',dict(dt=0.03, autoMass=2)),
               ('L-BFGS m30',           None)]
    Ns = np.unique(np.geomspace(100, 8000, 14).astype(int))
    mols = ['EMolecules/H2O/dimer_90.mol2', 'EMolecules/H2O/dimer_good.mol2']
    fig, axs = plt.subplots(2, 3, figsize=(15, 8))
    print(f"{'mol':<11}{'method':<22}{'N':>6} {'nev':>6} {'|Fa|':>10} {'E [eV]':>11} {'maxOH':>6} {'O..O':>6}")
    for i, MOL in enumerate(mols):
        tag = MOL.split('/')[-1].replace('.mol2', '')
        rows = {lb: [] for lb, _ in METHODS}
        for lb, kw in METHODS:
            for N in Ns:
                T.load_mol2(MOL); eff.setPauliGlueModel(1); eff.setRho2(-0.15); eff.bVel = True; eff.getBuffs()
                if kw is None: nev, E, F, _, _ = eff.relax_lbfgs(nstepMax=N, Fconv=1e-9)
                else:          nev, E, F, _, _ = eff.relax_fire(nstepMax=N, Fconv=1e-9, **kw)
                Fa = float(np.linalg.norm(eff.fDOFs[:3 * eff.na])); dOH, _ = oh_geo()
                iO = np.where(eff.aPars[:, 0] > 4)[0]; dOO = np.linalg.norm(eff.apos[iO[0]] - eff.apos[iO[1]])
                rows[lb].append((nev, E, Fa, dOH.max(), dOO))
                print(f"{tag:<11}{lb:<22}{N:>6} {nev:6d} {Fa:10.3e} {E:11.5f} {dOH.max():6.3f} {dOO:6.3f}")
        Emin = min(r[1] for rr in rows.values() for r in rr)
        for lb, _ in METHODS:
            r = np.array(rows[lb])
            axs[i, 0].plot(r[:, 0], r[:, 2], 'o-', ms=3, label=lb)
            axs[i, 1].plot(r[:, 0], np.clip(r[:, 1] - Emin, 1e-4, None), 'o-', ms=3, label=lb)
            axs[i, 2].plot(r[:, 0], r[:, 3], 'o-', ms=3, label=lb)
        axs[i, 0].set(xscale='log', yscale='log', xlabel='evals', ylabel='|Fa|', title=f'{tag}'); axs[i, 0].axhline(1e-3, ls=':', c='k', lw=1)
        axs[i, 1].set(xscale='log', yscale='log', xlabel='evals', ylabel='E - Emin [eV]')
        axs[i, 2].set(xscale='log', xlabel='evals', ylabel='max O-H [A]'); axs[i, 2].axhline(0.96, ls=':', c='k', lw=1)
        for ax in axs[i]: ax.legend(fontsize=6)
    fig.tight_layout(); fig.savefig(f'{FIG}/opt_convergence_m1.png', dpi=110, bbox_inches='tight')
    print(f"saved {FIG}/opt_convergence_m1.png")


def pair_metrics():
    ne = eff.ne; spins = eff.espin
    assert all(spins[2*k] * spins[2*k + 1] == -1 for k in range(ne // 2)), "espin does not alternate +1/-1 in pairs"
    d = np.linalg.norm(eff.epos[0::2] - eff.epos[1::2], axis=1)
    iO = np.where(eff.aPars[:, 0] > 4)[0]
    dOO = np.linalg.norm(eff.apos[iO[0]] - eff.apos[iO[1]])
    return d.max(), d.mean(), eff.esize.mean(), dOO


def cmd_rho2():
    """Hypothesis test after iGlue fix (ECP calls pass iGlue=1): does model-2 water keep
    O-H~0.96 A and HOH~104 deg for rho2 in [-0.15..-1.0]? Per mol: relax_lbfgs at each rho2
    + a model-1 reference row."""
    fig, axs = plt.subplots(1, 5, figsize=(21, 4))
    for ls, MOL in (('-', 'EMolecules/H2O/dimer_90.mol2'), ('--', 'EMolecules/H2O/dimer_good.mol2')):
        tag = MOL.split('/')[-1].replace('.mol2', '')
        rows = []
        for r2 in (-0.15, -0.3, -0.5, -0.8, -1.0):
            T.load_mol2(MOL); eff.setPauliGlueModel(2); eff.setRho2(r2); eff.bVel = True
            nev, E, F, _, _ = eff.relax_lbfgs()
            dOH, ang = oh_geo()
            rows.append((r2, nev, E, F) + pair_metrics() + (dOH.max(), ang.mean()))
            print(f"{tag:10s} m2 rho2={r2:5.2f} nev={nev:5d} E={E:11.5f} |F|={F:.2e} dOH={np.array2string(dOH, precision=3)} HOH={np.array2string(ang, precision=1)} "
                  f"dmax={rows[-1][4]:.3f} O..O={rows[-1][7]:.3f} <s>={rows[-1][6]:.3f}")
        T.load_mol2(MOL); eff.setPauliGlueModel(1); eff.setRho2(-0.15); eff.bVel = True   # production reference
        nev, E, F, _, _ = eff.relax_fire(nstepMax=20000, Fconv=1e-3)
        dOH, ang = oh_geo(); ref = (-0.15, nev, E, F) + pair_metrics() + (dOH.max(), ang.mean())
        print(f"{tag:10s} m1 rho2=-0.15 nev={nev:5d} E={E:11.5f} |F|={F:.2e} dOH={np.array2string(dOH, precision=3)} HOH={np.array2string(ang, precision=1)} "
              f"dmax={ref[4]:.3f} O..O={ref[7]:.3f} <s>={ref[6]:.3f}")
        r2s = [r[0] for r in rows]
        for ax, i, lb in zip(axs, (4, 6, 7, 8, 9), ('max pair |r_i-r_j| [A]', 'mean esize [A]', 'O...O [A]', 'max O-H [A]', 'mean HOH [deg]')):
            ax.plot(r2s, [r[i] for r in rows], 'o' + ls, label=f'm2 {tag}')
            ax.axhline(ref[i], ls=ls, c='r', label=f'm1 {tag}' if ls == '-' else None)
        axs[3].axhline(0.96, ls=':', c='k', lw=1); axs[4].axhline(104.5, ls=':', c='k', lw=1)
    for ax, lb in zip(axs, ('max pair |r_i-r_j| [A]', 'mean esize [A]', 'O...O [A]', 'max O-H [A]', 'mean HOH [deg]')):
        ax.set(xlabel='rho2', ylabel=lb); ax.legend(fontsize=6)
    fig.tight_layout(); fig.savefig(f'{FIG}/rho2_scan.png', dpi=110, bbox_inches='tight')
    print(f"saved {FIG}/rho2_scan.png")


def same_spin_S22(KR=1.125, KS=0.9):
    """All same-spin electron pairs [(S22,i,j,r,si,sj)] sorted by S22 desc."""
    rows = []
    for i in range(eff.ne):
        for j in range(i + 1, eff.ne):
            if eff.espin[i] != eff.espin[j]: continue
            si, sj = eff.esize[i], eff.esize[j]; s2 = si*si + sj*sj
            r = np.linalg.norm(eff.epos[i] - eff.epos[j])
            S22 = 8*(si*sj/s2)**3*np.exp(-2*r*r*KR*KR/(s2*KS*KS))
            rows.append((S22, i, j, r, si, sj))
    rows.sort(key=lambda t: -t[0])
    return rows


def cmd_collapse():
    fig = plt.figure(figsize=(11, 4.5))
    for ip, (m, r2, tag) in enumerate([(2, -1.0, 'm2 rho2=-1.0'), (1, -0.15, 'm1 rho2=-0.15')]):
        T.load_mol2('EMolecules/H2O/dimer_good.mol2'); eff.setPauliGlueModel(m); eff.setRho2(r2); eff.bVel = True
        nev, E, F, _, _ = eff.relax_fire(nstepMax=20000, Fconv=1e-3)
        dOH, ang = oh_geo()
        print(f"{tag}: O-H={np.array2string(dOH, precision=3)}  HOH={np.array2string(ang, precision=1)}")
        # top-4 same-spin pairs by S22
        rows = same_spin_S22()
        print(f"{tag}: E={E:.5f} eV  |F|={F:.3e}  top same-spin S22:")
        for S22, i, j, r, si, sj in rows[:4]:
            print(f"   e{i}-e{j}: S22={S22:.4f} r={r:.4f} A  si={si:.3f} sj={sj:.3f}")
        ax = fig.add_subplot(1, 2, ip + 1, projection='3d')
        T.plot_mol(ax, f'{tag}  E={E:.2f} eV  maxS22={rows[0][0]:.3f}')
    fig.savefig(f'{FIG}/collapse_dimer_good.png', dpi=110, bbox_inches='tight')
    print(f"saved {FIG}/collapse_dimer_good.png")


def cmd_glue():
    """Model 3 = rho2*S22^n : n>1 switches off the glue for neighbour pairs (S22~0.05)
    while keeping bonded-pair attraction (S22~1). (a) shapes, (b) n x rho2 scan on dimers."""
    # (a) shapes: two-electron opposite spin
    init2e(); opp = [1, -1]; rs = np.linspace(0, 1.5, 400)
    fig, axs = plt.subplots(1, 2, figsize=(11, 4.5))
    print(f"{'model':<16} {'E(r=0)':>9} {'E(r=0.8)':>9}")
    Eref = curve(1, -0.15, opp, rs, np.full_like(rs, 0.5), np.full_like(rs, 0.5))
    for ax in axs: ax.plot(rs, Eref, 'b--', lw=1, label='m1 rho2=-0.15')
    print(f"{'m1 rho2=-0.15':<16} {Eref[0]:9.3f} {np.interp(0.8,rs,Eref):9.3f}")
    for n in (1, 2, 4, 8):
        eff.setGlueN(float(n))
        E = curve(3, -0.3, opp, rs, np.full_like(rs, 0.5), np.full_like(rs, 0.5))
        axs[0].plot(rs, E, label=f'm3 n={n} rho2=-0.3')
        axs[1].plot(rs, np.clip(np.abs(E), 1e-4, None), label=f'm3 n={n}')
        print(f"{'m3 n=%d rho2=-0.3'%n:<16} {E[0]:9.3f} {np.interp(0.8,rs,E):9.3f}")
    for ax in axs:
        ax.axvspan(0.7, 0.9, color='gray', alpha=0.2, label='typical neighbour pair r')
        ax.set(xlabel='r [A]', title='opp-spin E_paul(r), si=sj=0.5'); ax.legend(fontsize=6)
    axs[0].set_ylabel('E_pauli [eV]'); axs[1].set(yscale='log', ylim=(1e-4, 20), ylabel='|E_pauli| [eV]')
    fig.tight_layout(); fig.savefig(f'{FIG}/glue_shapes.png', dpi=110, bbox_inches='tight')
    print(f"saved {FIG}/glue_shapes.png")

    # (b) scan n x rho2 on both dimers
    mols = ['EMolecules/H2O/dimer_90.mol2', 'EMolecules/H2O/dimer_good.mol2']
    print(f"{'mol':<11}{'n':>3} {'rho2':>6} {'nev':>6} {'conv':>4} {'E [eV]':>11} {'|F|':>9} {'|Fa|':>9} {'maxOH':>6} {'HOH':>12} {'O..O':>6} {'dmax':>6} {'<s>':>6} {'maxS22':>7}")
    data = {m: {n: [] for n in (1, 2, 4, 8)} for m in mols}; refs = {}
    for MOL in mols:
        tag = MOL.split('/')[-1].replace('.mol2', '')
        for n in (1, 2, 4, 8):
            for r2 in (-0.15, -0.3, -0.5, -1.0):
                T.load_mol2(MOL); eff.setPauliGlueModel(3); eff.setGlueN(float(n)); eff.setRho2(r2); eff.bVel = True
                nev, E, F, _, _ = eff.relax_fire(nstepMax=8000, Fconv=1e-3)
                Fa = float(np.linalg.norm(eff.fDOFs[:3 * eff.na])); dOH, ang = oh_geo()
                dmax, dmn, smn, dOO = pair_metrics(); s22 = same_spin_S22()[0][0]
                data[MOL][n].append((r2, nev, int(F < 1e-3), E, F, Fa, dOH.max(), ang.mean(), dOO, dmax, smn, s22))
                print(f"{tag:<11}{n:>3} {r2:6.2f} {nev:6d} {int(F<1e-3):>4} {E:11.5f} {F:9.2e} {Fa:9.2e} {dOH.max():6.3f} {np.array2string(ang, precision=1):>12} {dOO:6.3f} {dmax:6.3f} {smn:6.3f} {s22:7.4f}")
        T.load_mol2(MOL); eff.setPauliGlueModel(1); eff.setRho2(-0.15); eff.bVel = True
        eff.relax_fire(nstepMax=2000, Fconv=1e-9)
        dOH, ang = oh_geo(); dmax, dmn, smn, dOO = pair_metrics()
        refs[MOL] = (dOH.max(), ang.mean(), dOO, smn, same_spin_S22()[0][0])
        print(f"{tag:<11} m1 ref(2000): maxOH={dOH.max():.3f} HOH={np.array2string(ang, precision=1)} O..O={dOO:.3f} <s>={smn:.3f} maxS22={refs[MOL][4]:.4f}")
    r2s = (-0.15, -0.3, -0.5, -1.0)
    mets = [(6, 'max O-H [A]', 0.96, 0), (7, 'mean HOH [deg]', 104.5, 1), (8, 'O...O [A]', 2.9, 2), (10, 'mean esize [A]', None, 3), (11, 'max same-spin S22', 0.2, 4)]
    fig, axs = plt.subplots(5, 1, figsize=(7, 15), sharex=True)
    for ax, (i, lb, ref, k) in zip(axs, mets):
        for n in (1, 2, 4, 8):
            for MOL, ls in ((mols[0], '-'), (mols[1], '--')):
                ax.plot(r2s, [r[i] for r in data[MOL][n]], 'o' + ls, ms=4, label=f'n={n} {MOL.split("/")[-1][:-5]}')
        if ref is not None: ax.axhline(ref, ls=':', c='k', lw=1)
        for MOL, ls in ((mols[0], '-'), (mols[1], '--')):
            ax.axhline(refs[MOL][k], ls=ls, c='r', lw=1, alpha=0.6)
        ax.set_ylabel(lb); ax.legend(fontsize=5, ncol=4)
    axs[-1].set_yscale('log'); axs[-1].set_xlabel('rho2')
    fig.tight_layout(); fig.savefig(f'{FIG}/glue_scan.png', dpi=110, bbox_inches='tight')
    print(f"saved {FIG}/glue_scan.png")


# ---- Tomas glue (model 1) cancellation-free evaluation, mirrors addPauliGauss_New ----
A2bohr = 1/0.5291772105638411; Ha = 27.211386245988
_KS = 0.9 * A2bohr; _KR = 1.125 * A2bohr   # scaled sizes: si*KS, sj*KS, r2*KR^2 (+1e-8 A^2 added BEFORE scaling)

def E1_forms(r, si, sj, rho2=-0.15, eps=1e-8):
    """(naive, stable) Tomas glue energy [eV]; eps=None -> exact r=0 (no regularization)."""
    si = si*_KS; sj = sj*_KS; r2 = (r*r + (eps or 0))*_KR*_KR
    si2, sj2, s2 = si*si, sj*sj, si*si + sj*sj
    DTn  = 1.5*s2/(si2*sj2) - (6*s2 - 4*r2)/s2**2                # naive DT form
    S22n = 8*(si*sj/s2)**3*np.exp(-2*r2/s2)
    En   = -rho2*Ha*DTn*S22n/(S22n - 1)*s2                        # naive: 0/0 at coincidence
    q    = (si - sj)**2/s2; A = (1 - q)**3; x = 2*r2/s2
    S22  = A*np.exp(-x); den = q*(3 - 3*q + q*q) - A*np.expm1(-x)  # 1-S22, both terms >=0
    DT   = 1.5*(si2 - sj2)**2/(si2*sj2*s2) + 4*r2/s2**2            # cancellation-free DT
    Es   = rho2*Ha*S22*s2*DT/den
    return En, Es


def cmd_spike():
    """Anatomy of the model-1 glue 'spike' at sj=si, r=0 (S22=1 pole): library vs naive vs
    cancellation-free formulas; the spike is an artifact of the +1e-8 regularization."""
    init2e()
    si, rho2 = 0.5, -0.15
    # verify DT forms agree for generic (non-degenerate) values
    rng = np.random.default_rng(1); bad = 0
    for _ in range(1000):
        a, b, rr = rng.uniform(0.2, 1.5), rng.uniform(0.2, 1.5), rng.uniform(0.01, 1.5)
        a_, b_ = a*_KS, b*_KS; r2 = (rr*rr + 1e-8)*_KR*_KR; s2 = a_*a_ + b_*b_
        d1 = 1.5*s2/(a_*a_*b_*b_) - (6*s2 - 4*r2)/s2**2
        d2 = 1.5*(a_*a_ - b_*b_)**2/(a_*a_*b_*b_*s2) + 4*r2/s2**2
        bad = max(bad, abs(d1/d2 - 1))
    print(f"DT naive vs stable: max rel diff = {bad:.2e} (must be <1e-12)")

    # (a) r=0, sj = si + d
    d = np.concatenate([-np.logspace(-1, -9, 200)[::-1], np.logspace(-9, -1, 200)])
    eff.setPauliGlueModel(1); eff.setRho2(rho2)
    Elib  = np.array([Epauli(0, si, si + dd, [1, -1]) for dd in d])
    Ena, Esa = np.array([E1_forms(0, si, si + dd, rho2) for dd in d]).T
    Es0   = np.array([E1_forms(0, si, si + dd, rho2, eps=None)[1] for dd in d])
    fig, axs = plt.subplots(1, 3, figsize=(15, 4.5))
    ax = axs[0]
    ax.semilogx(np.abs(d), Elib, 'o-', ms=3, label='library Es[3]')
    ax.semilogx(np.abs(d), Ena, '--', label='naive (+1e-8)')
    ax.semilogx(np.abs(d), Esa, ':', lw=2, label='stable (+1e-8)')
    ax.semilogx(np.abs(d), Es0, '-.', label='stable r=0 exact')
    ax.set(xlabel='|d| = |sj-si| [A] (log)', ylabel='E1 [eV]', title='(a) spike at sj=si, r=0'); ax.legend(fontsize=7)
    # FWHM of the lib spike above midpoint between plateau (-16.33) and equality value
    half = 0.5*(np.median(Elib[np.abs(d) > 0.05]) + Elib[np.argmin(np.abs(d))])
    w = np.abs(d)[Elib > half]; print(f"(a) E(sj=si) lib={Elib[np.argmin(np.abs(d))]:.3f} plateau={np.median(Elib[np.abs(d)>0.05]):.3f}; spike FWHM ~ [{w.min():.2e},{w.max():.2e}] A")

    # (b) 2D map near coincidence, stable formula, r=0 exact base
    R = np.linspace(0, 3e-3, 120); D = np.linspace(-3e-3, 3e-3, 120)
    Z = np.array([[E1_forms(rr, si, si + dd, rho2, eps=None)[1] for dd in D] for rr in R])
    im = axs[1].imshow(Z.T, origin='lower', extent=[0, 3e-3, -3e-3, 3e-3], aspect='auto'); axs[1].figure.colorbar(im, ax=axs[1])
    axs[1].set(xlabel='r [A]', ylabel='d=sj-si [A]', title='(b) E1(r,d) - direction-dependent limit')

    # (c) rays at radius rho=1e-6 A, angle theta from d-axis
    th = np.linspace(0, np.pi/2, 200); rho = 1e-6
    Ec = np.array([E1_forms(rho*np.sin(t), si, si + rho*np.cos(t), rho2, eps=None)[1] for t in th])
    axs[2].plot(np.degrees(th), Ec)
    axs[2].set(xlabel='theta [deg] (0=d-axis, 90=r-axis)', ylabel='E1 [eV]', title='(c) E1 on rho=1e-6 A rays')
    print(f"(c) E1(theta=0)={Ec[0]:.3f}  E1(theta=90)={Ec[-1]:.3f} eV")
    fig.tight_layout(); fig.savefig(f'{FIG}/spike_analysis.png', dpi=110, bbox_inches='tight')
    print(f"saved {FIG}/spike_analysis.png")


def build_e2():
    """Collapse spin-pair partners (2k,2k+1) into e2 orbitals: mean pos/size, espin=0, echarge=2.
    Must be called right after T.load_mol2 (+model/rho2 set)."""
    eff.getBuffs(); na, ne = eff.na, eff.ne   # getBuffs first: ne is stale until buffers refresh
    apos_, aPars_ = eff.apos.copy(), eff.aPars.copy()
    ep_ = 0.5*(eff.epos[0::2] + eff.epos[1::2]); es_ = 0.5*(eff.esize[0::2] + eff.esize[1::2])
    eff.init(na, ne//2); eff.bVel = True; eff.getBuffs()
    eff.apos[:] = apos_; eff.aPars[:] = aPars_
    eff.epos[:] = ep_; eff.esize[:] = es_; eff.espin[:] = 0; eff.echarge[:] = 2.0


def coincident_pairs():
    """In the loaded spin-pair system, snap partners to coincident mean pos/size (parity input)."""
    eff.getBuffs()
    eff.epos[0::2] = eff.epos[1::2] = 0.5*(eff.epos[0::2] + eff.epos[1::2])
    eff.esize[0::2] = eff.esize[1::2] = 0.5*(eff.esize[0::2] + eff.esize[1::2])


def cmd_e2():
    """e2 representation (paired orbital, espin=0, echarge=2) vs spin-pair model on the H2O dimers."""
    mols = ['EMolecules/H2O/dimer_90.mol2', 'EMolecules/H2O/dimer_good.mol2']
    # ---- parity: coincident spin-pair vs e2, energy components ----
    for MOL in mols:
        tag = MOL.split('/')[-1][:-5]
        for gm, r2 in ((1, -0.15), (2, -1.0)):
            T.load_mol2(MOL); eff.setPauliGlueModel(gm); eff.setRho2(r2); eff.bVel = True
            coincident_pairs(); eff.eval(); eff.getBuffs(); Ep = eff.Es.copy()
            # per-pair intra glue (what e2 drops): evaluate each pair alone would be costly - instead
            # compare totals and report the implied intra-pair sum
            T.load_mol2(MOL); coincident_pairs()
            nap, nep, apos_, aPars_ = eff.na, eff.ne, eff.apos.copy(), eff.aPars.copy()
            ep_ = eff.epos[0::2].copy(); es_ = eff.esize[0::2].copy()
            eff.init(nap, nep//2); eff.bVel = True; eff.getBuffs()
            eff.apos[:] = apos_; eff.aPars[:] = aPars_
            eff.epos[:] = ep_; eff.esize[:] = es_; eff.espin[:] = 0; eff.echarge[:] = 2.0
            eff.eval(); eff.getBuffs(); Ee = eff.Es.copy()
            print(f"parity {tag} model{gm} rho2={r2}:")
            print(f"   Es     [Etot,Ek,Eee,EeePaul,EeeExch,Eae,EaePaul,Eaa]")
            print(f"   pairs  {np.array2string(Ep, precision=4)}")
            print(f"   e2     {np.array2string(Ee, precision=4)}")
            print(f"   diff   {np.array2string(Ee - Ep, precision=4)}  (EeePaul diff = -intra-pair glue sum)")
    # ---- benchmark ----
    fig = plt.figure(figsize=(13, 8))
    for i, MOL in enumerate(mols):
        tag = MOL.split('/')[-1][:-5]
        ax = fig.add_subplot(2, 2, i + 1)
        print(f"--- {tag}: e2 vs spin-pair (Fconv total |F|=1e-3, nstepMax=20000) ---")
        print(f"{'sys':<10}{'method':<24}{'nev':>6} {'conv':>4} {'E':>11} {'|F|':>9} {'|Fa|':>9} {'maxOH':>6} {'HOH':>12} {'O..O':>6} {'<s>':>6}")
        for is_e2, lb in ((True, 'e2'), (False, 'pairs')):
            for mname, runner in (('fire def', lambda: eff.relax_fire(nstepMax=20000, Fconv=1e-3)),
                                  ('fire dt0.07 am1', lambda: eff.relax_fire(nstepMax=20000, Fconv=1e-3, dt=0.07, autoMass=1)),
                                  ('lbfgs m30', lambda: eff.relax_lbfgs(nstepMax=20000, Fconv=1e-3, m=30))):
                T.load_mol2(MOL); eff.setPauliGlueModel(1); eff.setRho2(-0.15); eff.bVel = True
                if is_e2: build_e2()
                else: coincident_pairs()
                nev, E, F, hE, hF = runner()
                Fa = float(np.linalg.norm(eff.fDOFs[:3 * eff.na])); dOH, ang = oh_geo()
                iO = np.where(eff.aPars[:, 0] > 4)[0]; dOO = np.linalg.norm(eff.apos[iO[0]] - eff.apos[iO[1]])
                print(f"{lb:<10}{mname:<24}{nev:6d} {int(F<1e-3):>4} {E:11.5f} {F:9.2e} {Fa:9.2e} {dOH.max():6.3f} {np.array2string(ang, precision=1):>12} {dOO:6.3f} {eff.esize.mean():6.3f}")
                ax.plot(hF[:nev], label=f'{lb} {mname}')
        ax.set(yscale='log', xlabel='eval', ylabel='|F|', title=tag); ax.axhline(1e-3, ls=':', c='k', lw=1); ax.legend(fontsize=6)
        # 3D final geometries (dimer_good only)
        if i == 1:
            T.load_mol2(MOL); eff.setPauliGlueModel(1); eff.setRho2(-0.15); coincident_pairs()
            nev, E, F, _, _ = eff.relax_fire(nstepMax=20000, Fconv=1e-3)
            ax3 = fig.add_subplot(2, 2, 3, projection='3d'); T.plot_mol(ax3, f'pairs m1 final E={E:.1f}')
            T.load_mol2(MOL); eff.setPauliGlueModel(1); eff.setRho2(-0.15); build_e2()
            nev, E, F, _, _ = eff.relax_fire(nstepMax=20000, Fconv=1e-3)
            ax3 = fig.add_subplot(2, 2, 4, projection='3d'); T.plot_mol(ax3, f'e2 final E={E:.1f}')
            print(f"dimer_good 3D panels: e2 final E={E:.5f} |F|={F:.2e}")
    fig.tight_layout(); fig.savefig(f'{FIG}/e2_vs_pairs.png', dpi=110, bbox_inches='tight')
    print(f"saved {FIG}/e2_vs_pairs.png")


GLUE_SETS = [  # (label, iPauliGlueModel, iGlueCore, rho2)
    ('m1 g1 r-0.15', 1, 1, -0.15),  # current e2 default
    ('m1 g4 r-0.15', 1, 4, -0.15),  # no glue to frozen core
    ('m4 g1 r-0.15', 4, 1, -0.15),  # no inter-pair glue
    ('m4 g4 r-0.15', 4, 4, -0.15),  # pure closed-shell same-spin repulsion only
    ('m0 g0 r-0.20', 0, 0, -0.20),  # paper model, incl. in frozen core
]


def _geo_line(mol):
    dOH, ang = oh_geo(); iO = np.where(eff.aPars[:, 0] > 4)[0]
    dOO = np.linalg.norm(eff.apos[iO[0]] - eff.apos[iO[1]]) if len(iO) > 1 else np.nan
    F = float(np.linalg.norm(eff.fDOFs)); Fa = float(np.linalg.norm(eff.fDOFs[:3 * eff.na]))
    return F, Fa, dOH.max(), ang, dOO


def cmd_glue_diag():
    """Diagnose which glue contribution breaks water: (iPauliGlueModel x iGlueCore) grid on e2 and spin-pair systems."""
    mols = ['EMolecules/H2O/dimer_90.mol2', 'EMolecules/H2O/dimer_good.mol2']
    print("=== e2 systems ===")
    print(f"{'mol':<12}{'set':<15}{'method':<7}{'nev':>6} {'conv':>4} {'E':>11} {'|F|':>9} {'|Fa|':>9} {'maxOH':>6} {'HOH':>14} {'O..O':>6} {'<s>':>6}")
    for MOL in mols:
        tag = MOL.split('/')[-1][:-5]
        for lab, m, g, r2 in GLUE_SETS:
            for mname, runner in (('lbfgs', eff.relax_lbfgs), ('fire', eff.relax_fire)):
                T.load_mol2(MOL); eff.setPauliGlueModel(m); eff.setGlueCore(g); eff.setRho2(r2); eff.bVel = True
                build_e2(); nev, E, F, _, _ = runner()
                F, Fa, mOH, ang, dOO = _geo_line(MOL)
                print(f"{tag:<12}{lab:<15}{mname:<7}{nev:6d} {int(F < 1e-3):>4} {E:11.5f} {F:9.2e} {Fa:9.2e} {mOH:6.3f} {np.array2string(ang, precision=1):>14} {dOO:6.3f} {eff.esize.mean():6.3f}")
    print("=== spin-pair systems (relax_fire defaults, nstepMax=8000) ===")
    print(f"{'mol':<12}{'set':<15}{'nev':>6} {'E':>11} {'|F|':>9} {'|Fa|':>9} {'maxOH':>6} {'HOH':>14} {'O..O':>6} {'<s>':>6}")
    for MOL in mols:
        tag = MOL.split('/')[-1][:-5]
        for lab, m, g, r2 in GLUE_SETS:
            T.load_mol2(MOL); eff.setPauliGlueModel(m); eff.setGlueCore(g); eff.setRho2(r2); eff.bVel = True
            nev, E, F, _, _ = eff.relax_fire(nstepMax=8000)
            F, Fa, mOH, ang, dOO = _geo_line(MOL)
            print(f"{tag:<12}{lab:<15}{nev:6d} {E:11.5f} {F:9.2e} {Fa:9.2e} {mOH:6.3f} {np.array2string(ang, precision=1):>14} {dOO:6.3f} {eff.esize.mean():6.3f}")


ALLEL_SETS = [  # (label, iPauliGlueModel, iGlueCore, rho2)
    ('m0 r-0.20', 0, 0, -0.20),   # pure Su-Goddard
    ('m4 no-glue', 4, 4, -0.15),  # no glue anywhere
    ('m1 r-0.15', 1, 1, -0.15),   # Tomas production
    ('m2 r-1.00', 2, 1, -1.00),   # smooth glue
]


def load_allel(fname):
    """All-electron load: explicit O 1s core pairs (bCoreElectrons=True); aPars=(Z,0,0,0) -> no frozen-core Pauli."""
    eff.setVerbosity(0)
    eff.processMol2(fname, nstepMax=0, dt=0.1, xyz_out=None, fgo_out=None, bCoreElectrons=True)
    eff.initOpt(dt=0.1, damping=0.1, f_limit=100.0)
    eff.getBuffs()
    iO = np.where(eff.aPars[:, 0] > 4)[0]
    is_core = np.array([min(np.linalg.norm(eff.epos[i] - eff.apos[o]) for o in iO) < 1e-9 for i in range(eff.ne)])
    return is_core


def _allel_row(tag, lab, meth, nev, conv, E, is_core):
    F, Fa, mOH, ang, dOO = _geo_line(tag)
    s2 = same_spin_S22()[0][0]
    print(f"{tag:<12}{lab:<12}{meth:<7}{nev:6d} {int(conv):>4} {E:11.5f} {F:9.2e} {Fa:9.2e} {mOH:6.3f} {np.array2string(ang, precision=1):>14} {dOO:6.3f} {eff.esize[is_core].mean():6.3f} {eff.esize[~is_core].mean():6.3f} {s2:6.3f}")


def cmd_allel():
    """All-electron water dimer (explicit O 1s pairs, no fitted frozen-core params) under 4 glue settings."""
    mols = ['EMolecules/H2O/dimer_90.mol2', 'EMolecules/H2O/dimer_good.mol2']
    for MOL in mols:  # task 1: report what bCoreElectrons builds
        tag = MOL.split('/')[-1][:-5]; load_allel(MOL)
        iO = np.where(eff.aPars[:, 0] > 4)[0]
        print(f"{tag}: na={eff.na} ne={eff.ne} ; O aPars rows={eff.aPars[iO]} ; core epos==Opos, espin near O: {[(i, tuple(np.round(eff.epos[i], 2)), int(eff.espin[i])) for i in range(eff.ne) if min(np.linalg.norm(eff.epos[i] - eff.apos[o]) for o in iO) < 1e-9][:4]}")
        print(f"   aPars.y,w max={np.abs(eff.aPars[:, 1:3]).max():.2e} -> frozen-core Pauli OFF (needs aPar.y>1e-8); O core charge = full Z (aPars.x={eff.aPars[iO[0],0]:.0f})")
    hdr = f"{'mol':<12}{'set':<12}{'method':<7}{'nev':>6} {'conv':>4} {'E':>11} {'|F|':>9} {'|Fa|':>9} {'maxOH':>6} {'HOH':>14} {'O..O':>6} {'<s>core':>7} {'<s>val':>7} {'maxS22':>6}"
    print("=== all-electron spin-pair systems (fire nstepMax=20000 Fconv=1e-3 / lbfgs) ===")
    print(hdr)
    for MOL in mols:
        tag = MOL.split('/')[-1][:-5]
        for lab, m, g, r2 in ALLEL_SETS:
            for mname, runner in (('fire', lambda: eff.relax_fire(nstepMax=20000, Fconv=1e-3)), ('lbfgs', eff.relax_lbfgs)):
                is_core = load_allel(MOL); eff.setPauliGlueModel(m); eff.setGlueCore(g); eff.setRho2(r2); eff.bVel = True
                nev, E, F, _, _ = runner(); _allel_row(tag, lab, mname, nev, F < 1e-3, E, is_core)
    print("=== all-electron e2 systems (core pair merged into one e2 orbital) ===")
    print(hdr)
    for MOL in mols:
        tag = MOL.split('/')[-1][:-5]
        for lab, m, g, r2 in ALLEL_SETS:
            for mname, runner in (('fire', lambda: eff.relax_fire(nstepMax=20000, Fconv=1e-3)), ('lbfgs', eff.relax_lbfgs)):
                is_core = load_allel(MOL); eff.setPauliGlueModel(m); eff.setGlueCore(g); eff.setRho2(r2); eff.bVel = True
                build_e2(); nev, E, F, _, _ = runner(); _allel_row(tag, lab, mname, nev, F < 1e-3, E, is_core[::2])
    # task 4: pristine origZ library (no glue-model switches; its built-in physics), FIRE 20000x dt=0.005
    print("=== origZ lib (EFF_LIB=eFF_lib_origZ), all-electron, run(20000, dt=0.005, ialg=2) ===")
    code = (
        "import sys,os; sys.path.append('../../')\n"
        "from pyBall import eFF as eff\n"
        "import numpy as np\n"
        "for MOL in ['EMolecules/H2O/dimer_90.mol2','EMolecules/H2O/dimer_good.mol2']:\n"
        "    eff.setVerbosity(0); eff.processMol2(MOL, nstepMax=0, dt=0.1, xyz_out=None, fgo_out=None, bCoreElectrons=True)\n"
        "    eff.initOpt(dt=0.005, damping=0.1, f_limit=100.0)\n"
        "    eff.getBuffs()\n"
        "    iO=np.where(eff.aPars[:,0]>4)[0]; iH=np.where(eff.aPars[:,0]<4)[0]\n"
        "    eff.run(20000, dt=0.005, Fconv=1e-9, ialg=2, bOutE=False, bOutF=False)\n"
        "    eff.getBuffs(); E=eff.eval(); eff.getBuffs()\n"
        "    dOH=[min(np.linalg.norm(eff.apos[h]-eff.apos[o]) for o in iO) for h in iH]\n"
        "    dOO=np.linalg.norm(eff.apos[iO[0]]-eff.apos[iO[1]])\n"
        "    ang=[]\n"
        "    for o in iO:\n"
        "        hs=sorted(iH,key=lambda h:np.linalg.norm(eff.apos[h]-eff.apos[o]))[:2]\n"
        "        u=(eff.apos[hs[0]]-eff.apos[o]); v=(eff.apos[hs[1]]-eff.apos[o])\n"
        "        ang.append(np.degrees(np.arccos(np.dot(u,v)/np.linalg.norm(u)/np.linalg.norm(v))))\n"
        "    print('origZ %s: E=%.5f |F|=%.2e dOH=%s HOH=%s O..O=%.3f <s>=%.3f'%(MOL.split('/')[-1][:-5],E,np.linalg.norm(eff.fDOFs),np.round(dOH,3),np.round(ang,1),dOO,eff.esize.mean()))\n"
    )
    subprocess.run([sys.executable, '-c', code], env={**os.environ, 'EFF_LIB': 'eFF_lib_origZ'}, cwd=os.path.dirname(os.path.abspath(__file__)))


CANDS = [  # (label, iPauliGlueModel, glueN, rho2) - Goal A candidates (iGlueCore stays 1)
    ('m1 K-0.15',   1, 1, -0.15),  # reference (Tomas production)
    ('m2 K-0.30',   2, 1, -0.30), ('m2 K-0.60',  2, 1, -0.60),
    ('m3n1 K-0.15', 3, 1, -0.15), ('m3n1 K-0.30', 3, 1, -0.30), ('m3n1 K-0.60', 3, 1, -0.60),
    ('m3n2 K-0.15', 3, 2, -0.15), ('m3n2 K-0.30', 3, 2, -0.30), ('m3n2 K-0.60', 3, 2, -0.60),
    ('m3n4 K-0.15', 3, 4, -0.15), ('m3n4 K-0.30', 3, 4, -0.30), ('m3n4 K-0.60', 3, 4, -0.60),
]


def _set_cand(m, n, r2):
    eff.setPauliGlueModel(m); eff.setGlueN(n); eff.setRho2(r2); eff.setGlueCore(1)


def cmd_pairs_design():
    """Goal A (DESIGN_eFF_pair_potential.md): pick a smooth opposite-spin glue that holds pairs
    and converges like e2. Water chemistry is NOT a criterion here."""
    # ---------- 1) triangle scan: 2 up at +-a, down scanned through ----------
    a = 0.4; xs = np.linspace(-0.6, 0.6, 241)
    eff.setVerbosity(0); eff.bVel = False; eff.init(0, 3); eff.getBuffs()
    eff.esize[:] = 0.5; eff.espin[:] = [1, 1, -1]
    fig1, axs1 = plt.subplots(1, 3, figsize=(15, 4))
    print("--- (1) triangle scan: E(x)-E(0); pass = E(0)-E(-a) > 0 (pair favored over sharing) ---")
    tri_pass = {}
    for lab, m, n, r2 in CANDS:
        _set_cand(m, n, r2)
        E = np.empty(len(xs))
        for i, x in enumerate(xs):
            eff.epos[:] = [[-a, 0, 0], [a, 0, 0], [x, 0, 0]]
            E[i] = eff.eval()
        E -= E[np.argmin(np.abs(xs))]
        dE = E[np.argmin(np.abs(xs))] - E[np.argmin(np.abs(xs + a))]  # E(center) - E(at -a) after shift? recompute raw
        eff.epos[:] = [[-a, 0, 0], [a, 0, 0], [0, 0, 0]]; E0 = eff.eval()
        eff.epos[:] = [[-a, 0, 0], [a, 0, 0], [-a, 0, 0]]; Ea = eff.eval()
        dE = E0 - Ea
        tri_pass[lab] = dE > 0
        print(f"  {lab:12s} E(center)-E(-a) = {dE:+9.4f} eV  {'PASS' if dE > 0 else 'fail'}")
        fam = {1: 0, 2: 1, 3: 2}[m]; axs1[fam].plot(xs, E, label=lab)
    for ax, t in zip(axs1, ['m1 (Tomas)', 'm2 K*S22/(1+S22)', 'm3 K*S22^n']):
        ax.set(xlabel='x [A]', ylabel='E(x)-E(0) [eV]', title=t); ax.legend(fontsize=6); ax.axvline(-a, ls=':', c='k', lw=0.7); ax.axvline(a, ls=':', c='k', lw=0.7)
    fig1.tight_layout(); fig1.savefig(f'{FIG}/triangle_scan.png', dpi=110, bbox_inches='tight'); print(f"saved {FIG}/triangle_scan.png")

    # ---------- 2) triangle relax with bare Z=3 nucleus ----------
    print("--- (2) triangle relax: Z=3 nucleus + 2up+1down -> pair + lone up (fire, Fconv=1e-4) ---")
    print(f"  {'cand':<12}{'nev':>6} {'conv':>4} {'d(d,u1)':>8} {'d(d,u2)':>8} {'d(u1,u2)':>9} {'sizes':>22} {'S22(d,u*)':>9}  verdict")
    tri2_pass = {}
    for lab, m, n, r2 in CANDS:
        eff.init(1, 3); eff.bVel = True; eff.getBuffs()
        eff.apos[:] = [[0, 0, 0]]; eff.aPars[:] = [[3, 0, 0, 0]]  # bare Z=3 nucleus: aPar.y=z=0 -> no frozen-core Pauli, point Coulomb
        eff.epos[:] = [[0.3, 0, 0], [-0.3, 0, 0], [0.02, 0.01, 0]]; eff.esize[:] = 0.5; eff.espin[:] = [1, 1, -1]
        _set_cand(m, n, r2)
        nev, E, F, _, _ = eff.relax_fire(nstepMax=20000, Fconv=1e-4)
        d1 = np.linalg.norm(eff.epos[2] - eff.epos[0]); d2 = np.linalg.norm(eff.epos[2] - eff.epos[1]); duu = np.linalg.norm(eff.epos[0] - eff.epos[1])
        s22 = same_spin_S22()  # same-spin only; for down-up overlap use formula directly
        def s22ij(i, j):
            si, sj = eff.esize[i], eff.esize[j]; s2 = si*si + sj*sj
            r = np.linalg.norm(eff.epos[i] - eff.epos[j]); return 8*(si*sj/s2)**3*np.exp(-2*r*r*1.125**2/(s2*0.9**2))
        sd = max(s22ij(2, 0), s22ij(2, 1)); smin = min(s22ij(2, 0), s22ij(2, 1))
        ok = min(d1, d2) < 0.01 and smin < 0.1
        tri2_pass[lab] = ok
        print(f"  {lab:12s}{nev:6d} {int(F < 1e-4):>4} {d1:8.4f} {d2:8.4f} {duu:9.4f} {np.array2string(eff.esize, precision=3):>22} {smin:9.4f}  {'PASS' if ok else 'fail'}")

    # ---------- 3) H2O dimers: spin-pair vs e2, fire + lbfgs ----------
    mols = ['EMolecules/H2O/dimer_90.mol2', 'EMolecules/H2O/dimer_good.mol2']
    runners = (('fire', lambda: eff.relax_fire(nstepMax=20000, Fconv=1e-3)), ('lbfgs', eff.relax_lbfgs))
    res = {}   # (mol,cand,meth) -> dict
    print("--- (3) spin-pair vs e2 (Fconv total |F|=1e-3, nstepMax=20000; iGlueCore=1) ---")
    print(f"{'mol':<11}{'cand':<12}{'meth':<6}{'sys':<6}{'nev':>6} {'conv':>4} {'E':>11} {'dmax':>7} {'d|si-sj|':>9} {'maxS22':>7} {'RMSD':>7} {'dE chk':>8} {'nevP/e2':>7}  PASS")
    for MOL in mols:
        tag = MOL.split('/')[-1][:-5]
        for lab, m, n, r2 in CANDS:
            # E_glue at coincidence for dE check
            init2e(); _set_cand(m, n, r2); Eg = Epauli(0.0, 0.5, 0.5, [1, -1])
            for mname, runner in runners:
                T.load_mol2(MOL); _set_cand(m, n, r2); eff.bVel = True; coincident_pairs()
                nev_p, E_p, F_p, hE_p, hF_p = runner(); apos_p = eff.apos.copy(); npair = eff.ne // 2
                dmax = np.linalg.norm(eff.epos[0::2] - eff.epos[1::2], axis=1).max()
                dsmax = np.abs(eff.esize[0::2] - eff.esize[1::2]).max(); s22 = same_spin_S22()[0][0]
                T.load_mol2(MOL); _set_cand(m, n, r2); eff.bVel = True; build_e2()
                nev_e, E_e, F_e, hE_e, hF_e = runner(); apos_e = eff.apos.copy()
                rmsd = np.sqrt(((apos_p - apos_e)**2).sum(1).mean())
                dEchk = E_p - E_e - npair*Eg
                ratio = nev_p / max(nev_e, 1)
                ok = F_p < 1e-3 and ratio <= 1.5 and dmax < 1e-3 and rmsd < 0.01 and s22 < 0.2
                res[(tag, lab, mname)] = dict(nev_p=nev_p, nev_e=nev_e, E_p=E_p, E_e=E_e, F_p=F_p, conv=F_p < 1e-3, dmax=dmax, s22=s22, rmsd=rmsd, ratio=ratio, ok=ok, hF_p=hF_p, hF_e=hF_e)
                na6 = 'n/a' if m == 1 else f'{dEchk:8.3f}'
                print(f"{tag:<11}{lab:<12}{mname:<6}{'p/e2':<6}{nev_p:6d} {int(F_p < 1e-3):>4} {E_p:11.5f} {dmax:7.4f} {dsmax:9.4f} {s22:7.4f} {rmsd:7.4f} {na6:>8} {ratio:7.2f}  {'PASS' if ok else 'fail'}")
    passers = sorted({lab for (tg, lab, me), r in res.items() if r['ok'] and tri_pass.get(lab) and tri2_pass.get(lab)})
    full = [lab for lab, *_ in CANDS if all(res.get((tg, lab, me), {}).get('ok') for tg in ('dimer_90', 'dimer_good') for me in ('fire', 'lbfgs')) and tri_pass.get(lab) and tri2_pass.get(lab)]
    print("=== SUMMARY: candidates passing 1,2,3 ===", full if full else 'NONE', '| partial:', passers)
    # figure: |F| vs eval pairs vs e2 (fire) for passing-or-best candidates
    show = full or sorted({lab for (tg, lab, me), r in res.items() if me == 'fire'}, key=lambda l: np.mean([res.get((tg, l, 'fire'), {}).get('ratio', 9) for tg in ('dimer_90', 'dimer_good')]))[:4]
    fig, axs = plt.subplots(len(show), 2, figsize=(11, 3 * len(show)), squeeze=False)
    for i, lab in enumerate(show):
        for j, tg in enumerate(('dimer_90', 'dimer_good')):
            r = res.get((tg, lab, 'fire')); ax = axs[i, j]
            if r: ax.plot(r['hF_p'], label='pairs'); ax.plot(r['hF_e'], '--', label='e2')
            ax.set(yscale='log', title=f'{lab} {tg}', ylabel='|F|'); ax.axhline(1e-3, ls=':', c='k', lw=1); ax.legend(fontsize=7)
    fig.tight_layout(); fig.savefig(f'{FIG}/pairs_design.png', dpi=110, bbox_inches='tight'); print(f"saved {FIG}/pairs_design.png")


def write_xyz(fname, comment):
    """Atoms (O/H) + electrons: 'e'=spin up, 'q'=spin down; per-electron esize in trailing comment."""
    na, ne = eff.na, eff.ne
    with open(fname, 'w') as f:
        f.write(f"{na+ne}\n{comment}\n")
        for i in range(na):
            el = 'O' if eff.aPars[i, 0] > 4 else 'H'
            f.write(f"{el:2s} {eff.apos[i,0]:12.6f} {eff.apos[i,1]:12.6f} {eff.apos[i,2]:12.6f}\n")
        for i in range(ne):
            f.write(f"{'e' if eff.espin[i] > 0 else 'q':2s} {eff.epos[i,0]:12.6f} {eff.epos[i,1]:12.6f} {eff.epos[i,2]:12.6f}   # s={eff.esize[i]:.4f} spin={int(eff.espin[i]):+d}\n")


def ortho_plot(fname, title):
    """Orthographic xy/xz/yz projections; circle radius = esize (magenta=up solid, cyan=down dashed)."""
    from matplotlib.patches import Circle
    na, ne = eff.na, eff.ne
    fig, axs = plt.subplots(1, 3, figsize=(13.5, 5.2))
    for ax, (ix, iy, lab) in zip(axs, [(0, 1, 'xy'), (0, 2, 'xz'), (1, 2, 'yz')]):
        ax.set_aspect('equal'); ax.set_title(lab); ax.set_xlabel('xyz'[ix] + ' [A]'); ax.set_ylabel('xyz'[iy] + ' [A]')
        for i in range(ne):
            ax.add_patch(Circle((eff.epos[i, ix], eff.epos[i, iy]), eff.esize[i], facecolor='magenta' if eff.espin[i] > 0 else 'cyan', alpha=0.18, edgecolor='m' if eff.espin[i] > 0 else 'c', lw=1.2, ls='-' if eff.espin[i] > 0 else '--'))
            ax.plot(eff.epos[i, ix], eff.epos[i, iy], 'x', ms=3, c='m' if eff.espin[i] > 0 else 'teal', mew=1)
        iO = [i for i in range(na) if eff.aPars[i, 0] > 4]; iH = [i for i in range(na) if eff.aPars[i, 0] < 4]
        for h in iH:
            o = min(iO, key=lambda o: np.linalg.norm(eff.apos[h] - eff.apos[o]))
            ax.plot([eff.apos[o, ix], eff.apos[h, ix]], [eff.apos[o, iy], eff.apos[h, iy]], 'gray', lw=1.5, zorder=1)
        for i in iO: ax.add_patch(Circle((eff.apos[i, ix], eff.apos[i, iy]), 0.3, color='r', alpha=0.9, zorder=3))
        for i in iH: ax.add_patch(Circle((eff.apos[i, ix], eff.apos[i, iy]), 0.15, color='#7fbfff', zorder=4))
        ax.autoscale_view(); ax.relim()
    fig.suptitle(title, fontsize=9); fig.tight_layout(); fig.savefig(fname, dpi=130, bbox_inches='tight'); print(f"saved {fname}")


def cmd_ortho():
    """Relaxed water-dimer geometry (spin-pairs m3 n=2 K=-0.3 + e2): ortho projections + .xyz files.
    NOTE: electron radius = esize; chemistry (O-H length, H bridging) is Goal B, not a Goal-A criterion."""
    for MOL, syslab in [('EMolecules/H2O/dimer_good.mol2', 'pairs'), ('EMolecules/H2O/dimer_90.mol2', 'pairs'), ('EMolecules/H2O/dimer_good.mol2', 'e2')]:
        tag = MOL.split('/')[-1][:-5]
        T.load_mol2(MOL); eff.setPauliGlueModel(3); eff.setGlueN(2.0); eff.setRho2(-0.3); eff.setGlueCore(1); eff.bVel = True
        if syslab == 'e2': build_e2()
        nev, E, F, _, _ = eff.relax_fire(nstepMax=20000, Fconv=1e-3); eff.getBuffs()
        dOH, ang = oh_geo()
        iO = [i for i in range(eff.na) if eff.aPars[i, 0] > 4]
        dOO = np.linalg.norm(eff.apos[iO[0]] - eff.apos[iO[1]])
        if syslab == 'pairs':
            write_xyz(f'{FIG}/xyz_{tag}_m3n2_relaxed.xyz', f'{tag} spin-pairs m3 n2 K-0.3 relaxed, E={E:.4f} eV, nev={nev}; e=spin+1 q=spin-1, s=esize[A]')
        ortho_plot(f'{FIG}/ortho_{tag}_{syslab}.png', f'{tag} {syslab} m3 n=2 K=-0.3  nev={nev} E={E:.2f} eV (radius=esize)')
        print(f"  {tag} {syslab}: nev={nev} E={E:.4f} |F|={F:.2e} O-H={np.round(sorted(dOH),3)} HOH={np.round(ang,1)} O..O={dOO:.3f} esize={np.round(eff.esize,3)}")


def cmd_angles():
    """Lone-pair angle scan on fixed ideal water skeleton (aPars MUST be set: O=[8,0.1,2,25.080199], H=[1,0,0,0]).
    Shows: correct size hierarchy (lone big/far, bond small) + narrow glue (n=4) -> tetrahedral ~100-110 deg;
    inverted sizes (broken chemistry) -> ~140 deg regardless of glue; wide glue (n=1,2) -> collapsed 60 deg."""
    def setup(theta, sL, sB, fl, n, glue=3, fb=0.5):
        ah = np.radians(104.5/2); h1 = np.array([np.sin(ah), 0, np.cos(ah)])*0.96; h2 = np.array([-np.sin(ah), 0, np.cos(ah)])*0.96
        eff.init(3, 8); eff.getBuffs()
        eff.apos[:] = [[0, 0, 0], h1, h2]; eff.aPars[:] = [[8, 0.1, 2, 25.080199], [1, 0, 0, 0], [1, 0, 0, 0]]
        th = np.radians(theta/2)
        l1 = np.array([0, np.sin(th), -np.cos(th)])*fl; l2 = np.array([0, -np.sin(th), -np.cos(th)])*fl
        for k, p in enumerate([h1*fb, h1*fb, l1, l1, h2*fb, h2*fb, l2, l2]): eff.epos[k] = p
        eff.esize[:] = [sB, sB, sL, sL, sB, sB, sL, sL]; eff.espin[:] = [1, -1]*4
        eff.setPauliGlueModel(glue); eff.setGlueN(n); eff.setRho2(-0.3); eff.setGlueCore(1)
        return eff.eval()
    eff.setVerbosity(0)
    thetas = np.linspace(60, 180, 13)
    print("lone-lone angle scan, fixed electron positions/sizes, E shifted to min=0 [eV]; minima per scenario:")
    print(f"{'scenario':<44}" + " ".join(f"{t:.0f}" for t in thetas))
    cases = []
    for n in [1, 2, 4, 8]:
        for sL, sB, fl, tag in [(1.0, 0.7, 0.60, 'paper-like'), (0.53, 1.0, 0.41, 'broken-like')]:
            E = np.array([setup(t, sL, sB, fl, n) for t in thetas]); assert np.isfinite(E).all(); E -= E.min()
            cases.append((n, tag, sL, sB, fl, thetas, E))
            print(f"n={n} {tag} (sL={sL},rL={fl},sB={sB}): min@{thetas[np.argmin(E)]:.0f}deg | " + " ".join(f"{e:.1f}" for e in E))
    # glue OFF reference
    for sL, sB, fl, tag in [(1.0, 0.7, 0.60, 'paper-like'), (0.53, 1.0, 0.41, 'broken-like')]:
        E = np.array([setup(t, sL, sB, fl, 2, glue=4) for t in thetas]); E -= E.min()
        print(f"glue OFF {tag}: min@{thetas[np.argmin(E)]:.0f}deg | " + " ".join(f"{e:.1f}" for e in E))
    # figure: paper-like scenarios, n dependence
    fig, ax = plt.subplots(figsize=(7, 4.5))
    for n, tag, sL, sB, fl, th_, E in cases:
        if tag == 'paper-like': ax.plot(th_, E, 'o-', ms=3, label=f'glue n={n}')
    E = np.array([setup(t, 1.0, 0.7, 0.60, 2, glue=4) for t in thetas]); E -= E.min()
    ax.plot(thetas, E, 'k--', label='glue OFF')
    ax.axvline(109.5, ls=':', c='r', lw=1); ax.text(110, ax.get_ylim()[1]*0.9, 'tetrahedral 109.5', color='r', fontsize=8, rotation=90)
    ax.set(xlabel='lone-pair - O - lone-pair angle [deg]', ylabel='E - Emin [eV]', title='paper-like sizes (sL=1.0,rL=0.6,sB=0.7): narrow glue restores tetrahedrality'); ax.legend()
    fig.tight_layout(); fig.savefig(f'{FIG}/lonepair_angle_scan.png', dpi=110, bbox_inches='tight'); print(f"saved {FIG}/lonepair_angle_scan.png")


if __name__ == '__main__':
    cmds = {'pauli': cmd_pauli, 'opt': cmd_opt, 'opt2': cmd_opt2, 'rho2': cmd_rho2, 'collapse': cmd_collapse, 'glue': cmd_glue, 'spike': cmd_spike, 'e2': cmd_e2, 'glue_diag': cmd_glue_diag, 'allel': cmd_allel, 'pairs_design': cmd_pairs_design, 'ortho': cmd_ortho, 'angles': cmd_angles}
    args = sys.argv[1:]
    if not args or any(c not in cmds and c != 'all' for c in args):
        print(__doc__); sys.exit(1)
    for c in (cmds if args == ['all'] else args):
        cmds[c]()
