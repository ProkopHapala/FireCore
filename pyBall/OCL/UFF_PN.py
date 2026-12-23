"""UFF bonded terms + Paolo's H-bond correction (PN: real-real Morse/Coulomb/H2 + SR3 on e-pair sites) + exact Langevin, in pyOpenCL.

Same kernels as the C++ path (MolWorld_sp3_multi.h::enqueueUFFForces, run_uff_ocl): relax_nonbond_pn.cl::getNonBondReal_ex2, relax_epair.cl::addEpairPN_ex2,
UFF.cl::eval*_UFF + assembleForces_UFF, UFF.cl::updateAtomsMMFFf4 (BAOA, langevin_noise3).
Limits: topology with e-pair sites is taken from the C++ builder (export_uff_pn), pyBall/OCL/UFFbuilder.py has no sites; no PBC; no FIRE (relax = plain damped MD).
"""
import numpy as np
import pyopencl as cl
from .UFF import UFF_CL
from .MolecularDynamics import MolecularDynamics

kB = 8.617333262145e-5   # eV/K, same as uploadTDrives() in MolWorld_sp3_multi.h

def export_uff_pn(mmff):
    """Copy the UFF+PN topology of replica 0 from an initialized pyBall.MMFF_multi (init(bUFF=True,bEpairs=True) + getBuffs_UFF())."""
    pad = lambda a: np.concatenate([a, np.full((len(a), 4-a.shape[1]), -1, dtype=a.dtype)], axis=1)
    d = {k: np.array(getattr(mmff, k)) for k in ('bonAtoms', 'dihAtoms', 'invAtoms', 'neighs', 'neighBs', 'bonParams', 'angParams', 'dihParams', 'invParams', 'angNgs', 'invNgs', 'a2f_offsets', 'a2f_counts', 'a2f_indices')}
    d['angAtoms'] = pad(np.array(mmff.angAtoms)); d['dihNgs'] = pad(np.array(mmff.dihNgs))
    for k in ('REQs', 'srParams', 'excl'): d[k] = np.array(getattr(mmff, 'gpu_'+k)[0])
    d['lvecs'] = np.array(mmff.getfBuff('gpu_lvecs', (int(mmff.nSys), 12))[0])
    return d

class UFF_PN(UFF_CL):
    nnode = 0; nPBC = (0, 0, 0)   # no pi-orbital rows: vector stride == atom stride
    init_PN = MolecularDynamics.init_PN; _pn_args_common = MolecularDynamics._pn_args_common; run_getNonBondPN_split = MolecularDynamics.run_getNonBondPN_split   # shared implementation, no copy

    def __init__(self, d, nSys, sites, sEpairs=1.0, **kw):
        """d = export_uff_pn(); sites = library rows of the e-pair sites (must be the contiguous tail)."""
        super().__init__(nloc=32, debug_build_options='-DDBG_UFF=0'); na = len(d['REQs']); sites = np.asarray(sites)
        if not np.array_equal(sites, np.arange(na-len(sites), na)): raise ValueError("UFF_PN: e-pair sites must be the last rows")
        self.realloc_buffers(na, len(d['bonAtoms']), len(d['angAtoms']), len(d['dihAtoms']), len(d['invAtoms']), 0, nSystems=nSys)
        self._i0dih = 0; self._i0inv = 4*self.ndihedrals; self._i0ang = self._i0inv+4*self.ninversions; self._i0bon = self._i0ang+3*self.nangles
        self.set_a2f_map_size(int(d['a2f_counts'].sum()))
        for i in range(nSys): self.upload_topology_params(d, iSys=i)
        for k, w, t in (('srParams', 4, np.float32), ('excl', 16, np.int32)): self.set_buf(k, np.broadcast_to(d[k], (nSys, na, w)).astype(t))
        self.set_buf('lvecs', np.broadcast_to(d['lvecs'], (nSys, 12)).astype(np.float32))
        for k in ('avel', 'cvfs', 'constr', 'constrK'): self.set_buf(k, np.zeros((nSys, na, 4), np.float32))
        self.buffer_dict['aforce'] = self.buffer_dict['fapos']; self._pn_incompatible_uploads = set()
        self.sz_loc = (32, 1); self.sz_na = (((na+31)//32)*32, nSys); self.step = 0
        self.init_PN(sr_model=3, sEpairs=sEpairs, mode='split', idum0=na-len(sites), ndum=len(sites), **kw); self.set_md(); self.prepare_kernel_args()
        self.kerns = [(cl.Kernel(self.prg, k), (n, nSys), self.kernel_args[k]) for k, n in (('evalBondsAndHNeigh_UFF', na), ('evalAngles_UFF', self.nangles), ('evalDihedrals_UFF', self.ndihedrals), ('evalInversions_UFF', self.ninversions), ('assembleForces_UFF', na)) if n > 0]
        for k, _, a in self.kerns: k.set_args(*a)
        self.kmove = cl.Kernel(self.prg, 'updateAtomsMMFFf4')

    def set_buf(self, name, a):
        a = np.ascontiguousarray(a); self.check_buf(name, a.nbytes); cl.enqueue_copy(self.queue, self.buffer_dict[name], a)

    def get(self, name):
        a = np.empty((self.nSystems, self.natoms, 4), np.float32); cl.enqueue_copy(self.queue, a, self.buffer_dict[name]); return a

    def set_md(self, dt=0.05, damp=0.1, T=0.0, gamma=0.0, Flim=10.0, seeds=None):
        """gamma>0: exact Langevin at T [K]; gamma=0: damped MD, v*=(1-damp). seeds: one uint32 per replica."""
        n = self.nSystems; c1 = np.exp(-gamma*dt); seeds = np.arange(1, n+1) if seeds is None else seeds; td = np.zeros((n, 4), np.float32)
        td[:, 0] = c1; td[:, 1] = np.sqrt((1-c1*c1)*kB*T); td[:, 2] = gamma > 0; td[:, 3] = np.asarray(seeds, dtype=np.uint32).view(np.float32)
        self.set_buf('MDparams', np.tile(np.array([dt, Flim, 1-damp, 0], np.float32), (n, 1))); self.set_buf('TDrives', td)

    def eval(self):
        """Forces and per-atom energies into fapos: PN overwrites, bonded terms add (order as in enqueueUFFForces)."""
        self.run_getNonBondPN_split()
        for k, sz, _ in self.kerns: cl.enqueue_nd_range_kernel(self.queue, k, sz, None)

    def forces(self, apos):
        """apos (nSys,natoms,4) -> force-field forces (nSys,natoms,3), energies (nSys)"""
        self.set_buf('apos', np.asarray(apos, dtype=np.float32)); self.eval(); f = self.get('fapos'); return f[:, :, :3], f[:, :, 3].astype(float).sum(1)

    def run_MD(self, nstep):
        b = self.buffer_dict; self.kmove.set_args(np.array([self.natoms, 0, 0, 0], np.int32), *[b[k] for k in ('apos', 'avel', 'fapos', 'cvfs', 'constr', 'constrK', 'MDparams', 'TDrives')], np.int32(0))
        for _ in range(nstep):
            self.eval(); self.kmove.set_arg(9, np.int32(self.step)); self.step += 1; cl.enqueue_nd_range_kernel(self.queue, self.kmove, (self.natoms, self.nSystems), None)
        self.queue.finish()
        if not np.isfinite(self.get('fapos')).all(): raise FloatingPointError("UFF_PN.run_MD(): non-finite forces")
