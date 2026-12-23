"""Pull two atoms of a molecule apart on the GPU (pyBall.MMFF_multi; UFF or MMFFsp3 bonded terms) with Paolo's H-bond correction (PN: H2 + SR3 on e-pair sites).

Two protocols, same constraints:
  relaxed_scan()  T=0: step the end-to-end distance, relax everything else -> E(L), force(L)
  thermal_scan()  T>0: all windows run in parallel, thermostatted -> mean force dF/dL, and F(L) by thermodynamic integration

Conventions
  * constraints file = Milan's format (examples/tFreeEnergy_multi/configs/constraints_*.txt): "iatom x0 y0 z0 x1 y1 z1", target(lam)=(1-lam)*p0+lam*p1. iatom is the 0-based index in the XYZ FILE.
  * the library REORDERS atoms (nodes first, then capping H, then e-pair sites). Everything here takes/returns FILE order; `Pull.idx[ifile]` is the library row.
  * both ends are held by springs, U=K/2|x-target|^2; dU/dL = mean over the two ends of K*(target-x) along the pulling axis. <dU/dL> is exactly dF/dL of the spring-restrained system.
Units: eV, Angstrom, K. Time unit 10.18 fs (dt=0.05 -> 0.51 fs), all masses 1 amu: thermodynamics is right, kinetics is not.
"""
import os
import numpy as np

kB   = 8.617333262e-5   # eV/K
ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..'))
EPAIR_DATA = os.path.join(ROOT, 'tests/tMMFF/epair/Paolos_Data')   # AtomTypes.dat + EpairTypes.dat (Paolo's bundle v2)

def load_xyz_types(fname):
    """'type x y z q' -> (types, pos(n,3), q(n))"""
    ls = open(fname).read().splitlines(); n = int(ls[0]); rows = [l.split() for l in ls[2:2+n]]
    if len(rows) != n or min(len(r) for r in rows) < 5: raise ValueError(f"{fname}: expected {n} rows 'type x y z q'")
    return [r[0] for r in rows], np.array([[float(x) for x in r[1:4]] for r in rows]), np.array([float(r[4]) for r in rows])

def load_constraints(fname):
    """Milan's format with explicit atom index -> (ia(2), p0(2,3), p1(2,3)). Exactly two atoms (the pulled pair)."""
    a = np.loadtxt(fname, ndmin=2)
    if a.shape != (2, 7): raise ValueError(f"{fname}: need 2 rows of 7 numbers 'iatom x0 y0 z0 x1 y1 z1', got {a.shape}")
    return a[:, 0].astype(int), a[:, 1:4], a[:, 4:7]

def hbond_pairs(types, pos):
    """All donor-H...O=C pairs with their H-bond ring size (7: gamma turn, 10: 3-10 helix, 13: alpha helix); pairs closer than 6 bonds are geometry, not H-bonds."""
    n = len(types); isH = np.array([t[0] == 'H' for t in types]); d = np.linalg.norm(pos[:, None]-pos[None], axis=2)
    bond = (d < np.where(isH[:, None] | isH[None], 1.25, 1.75)) & ~np.eye(n, dtype=bool) & ~(isH[:, None] & isH[None])
    out = []
    donors = [i for i in range(n) if isH[i] and any(types[j][0] in 'NO' for j in np.nonzero(bond[i])[0])]
    for o in [i for i in range(n) if types[i][0] == 'O']:
        dist = np.full(n, -1); dist[o] = 0; front = [o]
        while front:   # breadth-first search for bond distance
            nxt = []
            for i in front:
                for j in np.nonzero(bond[i])[0]:
                    if dist[j] < 0: dist[j] = dist[i]+1; nxt.append(j)
            front = nxt
        out += [(h, o, dist[h]+1) for h in donors if dist[h] >= 6]
    return np.array(out, dtype=int)

class Pull:
    """One process = one Pull (the C++ library is a singleton)."""
    def __init__(self, xyz, constraints, nSys=1, K=10.0, hbond_corr=True, hb_cut=2.5, ff='UFF'):
        from pyBall import MMFF_multi as mmff
        xyz, constraints = os.path.abspath(xyz), os.path.abspath(constraints); os.chdir(os.path.join(ROOT, 'cpp'))   # library opens common_resources/cl/*.cl relative to the working directory
        if ff not in ('UFF', 'MMFF'): raise ValueError(f"ff must be UFF or MMFF, got {ff}")
        self.m, self.nSys, self.K, self.hb_cut, self.bUFF, self.iPar = mmff, nSys, K, hb_cut, ff == 'UFF', 3 if ff == 'UFF' else 2   # iParalel: 3 = run_uff_ocl, 2 = run_ocl_opt (MMFFsp3)
        self.types, self.pos0, q = load_xyz_types(xyz); self.nat = len(self.types)
        cr = os.path.join(ROOT, 'cpp/common_resources')
        mmff.setVerbosity(verbosity=0, idebug=0); mmff.setReplicaMode(0)   # tiled kernels: replicaMode=1 is faster but limited to ~50 atoms (8 kB local memory)
        mmff.setPNLayout(True); mmff.loadEpairTypes(EPAIR_DATA+'/EpairTypes.dat')
        if not hbond_corr: mmff.setPNConfig(sEpairs=0.0)   # short-range site term off
        mmff.setPnGpuMode(2); mmff.setExclusion2(1)
        mmff.init(nSys_=nSys, xyz_name=xyz, surf_name=None, smile_name=None, bMMFF=True, bEpairs=True, bUFF=self.bUFF, nPBC=(0, 0, 0), gridStep=-1.0, sElementTypes=cr+'/ElementTypes.dat',
            sAtomTypes=EPAIR_DATA+'/AtomTypes.dat', sBondTypes=cr+'/BondTypes.dat', sAngleTypes=cr+'/AngleTypes.dat', sDihedralTypes=cr+'/DihedralTypes.dat')
        (mmff.getBuffs_UFF if self.bUFF else mmff.getBuffs)(); mmff.setSubtractNonBond(0, 0)
        self.constrK = mmff.getfBuff('gpu_constrK', (nSys, int(mmff.natoms), 4)) if self.bUFF else np.asarray(mmff.gpu_constrK)   # getBuffs_UFF does not bind it
        self.na = int(mmff.natoms)   # atoms + e-pair sites
        if not hbond_corr: np.asarray(mmff.gpu_REQs)[:, :, 3] = 0; mmff.upload(True, False, False)   # isotropic H2 term off
        P = np.asarray(mmff.gpu_atoms)[0, :self.na, :3]
        d = np.linalg.norm(self.pos0[:, None]-P[None], axis=2); self.idx = d.argmin(1)
        if d.min(1).max() > 1e-3 or len(set(self.idx)) != self.nat: raise RuntimeError("cannot map xyz atoms to library atoms")
        dq = np.abs(np.asarray(mmff.gpu_REQs)[0, self.idx, 2]-q).max()
        if dq > 1e-4: raise RuntimeError(f"library charges differ from xyz by {dq} e")
        self.sites = np.setdiff1d(np.arange(self.na), self.idx); ng = np.asarray(mmff.neighs); self.hosts = np.array([np.nonzero((ng == i).any(1))[0][0] for i in self.sites])   # host from topology, not by distance: inside a helix a site can be nearer to its H-bond partner
        self.ends, self.p0, self.p1 = load_constraints(constraints)
        self.hb = hbond_pairs(self.types, self.pos0)
        self.lam = np.zeros(nSys)

    def L(self, lam):    return np.linalg.norm(self._targets(lam)[..., 1, :]-self._targets(lam)[..., 0, :], axis=-1)
    def _targets(self, lam): lam = np.asarray(lam, dtype=float)[..., None, None]; return (1-lam)*self.p0+lam*self.p1   # (...,2,3)

    def set_lambda(self, lam, stretch=True):
        """Move the two spring targets of every replica to lam (scalar or (nSys,)). stretch=True also deforms the molecule affinely along the axis, so the step is not concentrated at the pulled bond."""
        lam = np.broadcast_to(np.asarray(lam, dtype=float), (self.nSys,)).copy(); T = self._targets(lam); T0 = self._targets(self.lam)
        c = np.asarray(self.m.gpu_constr); k = self.constrK; A = np.asarray(self.m.gpu_atoms)
        for e in (0, 1): c[:, self.idx[self.ends[e]], :3] = T[:, e]; c[:, self.idx[self.ends[e]], 3] = self.K; k[:, self.idx[self.ends[e]]] = self.K
        if stretch:
            ax = T0[:, 1]-T0[:, 0]; s = np.einsum('sai,si->sa', A[:, :self.na, :3]-T0[:, None, 0], ax)/(ax**2).sum(1)[:, None]; s = np.clip(s, 0, 1)[..., None]
            A[:, :self.na, :3] += (1-s)*(T[:, 0]-T0[:, 0])[:, None]+s*(T[:, 1]-T0[:, 1])[:, None]
        np.asarray(self.m.gpu_avel)[:] = 0; self.m.upload(False, False, True); self.lam = lam

    def set_positions(self, A, lam):
        """Load full library-row arrays (nSys,nvec,4) saved by get_positions(); lam must be the window each was made at."""
        np.asarray(self.m.gpu_atoms)[:] = A; self.lam = np.asarray(lam, dtype=float).copy(); self.set_lambda(self.lam, stretch=False)
    def get_positions(self): return np.asarray(self.m.gpu_atoms).copy()

    def energy(self):   # force-field energy without the springs
        if self.bUFF: self.m.run(1, iParalel=2)   # eval_UFF_ocl: evaluation only, per-atom energies in .w
        else: self.m.evalEnergyTiled(); self.m.download(True, False)
        return np.asarray(self.m.gpu_aforces)[:, :, 3].sum(1).astype(float)

    def observe(self):
        """From the positions/forces last downloaded by run(): dict of (nSys,) arrays."""
        A = np.asarray(self.m.gpu_atoms)[:, :self.na, :3].astype(float); F = np.asarray(self.m.gpu_aforces)[:, :, :3].astype(float)
        if not np.isfinite(A).all(): raise FloatingPointError("NaN/inf in positions")
        T = self._targets(self.lam); X = A[:, self.idx]; e = T[:, 1]-T[:, 0]; e /= np.linalg.norm(e, axis=1)[:, None]; ie = self.idx[self.ends]
        dX = T-A[:, ie]; d = np.linalg.norm(X[:, self.hb[:, 0]]-X[:, self.hb[:, 1]], axis=2) < self.hb_cut; ring = self.hb[:, 2]
        ff = -F[:, ie]
        return dict(L=np.linalg.norm(A[:, ie[1]]-A[:, ie[0]], axis=1), f=0.5*self.K*((dX[:, 1]-dX[:, 0])*e).sum(1), f_ff=0.5*((ff[:, 1]-ff[:, 0])*e).sum(1), Espring=0.5*self.K*(dX**2).sum((1, 2)),
            hb7=d[:, ring == 7].sum(1), hb10=d[:, ring == 10].sum(1), hb13=d[:, ring == 13].sum(1), hball=d.sum(1), lsite=np.linalg.norm(A[:, self.sites]-A[:, self.hosts], axis=2).mean(1))

    def relax(self, nmax=60000, Fconv=1e-3):
        self.m.setTDriveAll(0.0, 0.0, 1.0); n = self.m.run(nmax, dt=0.05 if self.bUFF else -1, Fconv=Fconv, iParalel=self.iPar)
        A = np.asarray(self.m.gpu_aforces)[:, :, :3].astype(float).copy(); P = np.asarray(self.m.gpu_atoms)[:, :, :3]; ie = self.idx[self.ends]
        A[:, ie] += self.K*(self._targets(self.lam)-P[:, ie]); A[:, self.na:] = 0   # residual incl. springs; pi rows are normalized vectors
        return n, float(np.linalg.norm(A, axis=2).max())

def relaxed_scan(p, lams, Fconv=1e-3, nmax=60000, log=print):
    """T=0 pulling, each step starts from the previous relaxed geometry. Returns (list of dict per step for replica 0, positions[(nvec,4)])."""
    rows, geoms = [], []
    for lam in lams:
        p.set_lambda(lam); n, res = p.relax(nmax, Fconv); o = {k: float(v[0]) for k, v in p.observe().items()}; geoms.append(p.get_positions()[0]); E = float(p.energy()[0])
        o.update(lam=float(lam), L0=float(p.L(lam)), E=E, nstep=int(n), Fres=res); rows.append(o)
        log(f"  L0 {o['L0']:6.2f}  L {o['L']:6.2f} A  E {E:9.4f} eV  force {o['f']:8.4f} eV/A  H-bonds(ring 7/10/13) {o['hb7']:.0f}/{o['hb10']:.0f}/{o['hb13']:.0f}  steps {n:6d}  |F|res {res:.1e}{'' if res < 2.1*Fconv else '  <-- NOT CONVERGED'}")
    return rows, geoms

def thermal_scan(p, T=300.0, gamma=0.1, dt=0.05, nEq=20000, nProd=100000, nPer=100, seed=1.0, log=print):
    """Constant-T sampling at the windows already loaded in p (one lambda per replica). Returns {observable: (nSample, nSys)}, incl. kinetic temperature."""
    p.m.setTDriveAll(T, gamma, seed); p.m.run(nEq, dt=dt, Fconv=0.0, iParalel=p.iPar); S = {}; ns = nProd//nPer
    for i in range(ns):
        p.m.run(nPer, dt=dt, Fconv=0.0, iParalel=p.iPar); o = p.observe()
        if i % 10 == 0: p.m.download(True, True); o_T = (np.asarray(p.m.gpu_avel)[:, :p.na, :3].astype(float)**2).sum((1, 2))/(3*p.na*kB)
        o['Tkin'] = o_T
        for k, v in o.items(): S.setdefault(k, np.zeros((ns, p.nSys)))[i] = v
        if (i+1) % max(1, ns//5) == 0: log(f"  sample {i+1}/{ns}  <T> {S['Tkin'][:i+1].mean():.1f} K")
    return S

def integrate(L, f, f_err):
    """Trapezoid TI with error propagation, F(L[0])=0. Returns (F, F_err)."""
    dL = np.diff(L); F = np.concatenate([[0], np.cumsum(0.5*(f[1:]+f[:-1])*dL)]); w = np.zeros((len(L), len(L)))
    for i in range(1, len(L)): w[i] = w[i-1]; w[i, i-1] += 0.5*dL[i-1]; w[i, i] += 0.5*dL[i-1]
    return F, np.sqrt((w**2) @ (f_err**2))
