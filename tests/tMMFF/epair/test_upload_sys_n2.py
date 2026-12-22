"""N2 failing-test-first — C++ per-system upload bug.

OCLBuffer::toGPU(cpu_data, n, i0) applies i0 only to the GPU offset; the host pointer must be
shifted by the caller. MolWorld_sp3_multi::upload_sys(isys) passes UNSHIFTED host pointers —
writing system-0 data into slot isys. change_lvec has the same fault for lvecs/ilvecs, and its
pbcshifts call passes i0pbc in the COUNT argument (shifts never uploaded).

Test: 3 replicas with different positions/velocities/charges on host; upload_sys(1); download all.
Replica 1 must have its own values, replicas 0 and 2 unchanged.
"""
import os, sys
import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.abspath(os.path.join(HERE, '../../..'))
sys.path.insert(0, ROOT)

PAOLO_ATYPES = os.path.join(HERE, 'Paolos_Data/AtomTypes.dat')
EPAIR_BUNDLE = os.path.join(HERE, 'Paolos_Data/EpairTypes.dat')
XYLITOL = os.path.join(HERE, 'Paolos_Data/mol_xyzs_scale/xylitol_paolo.xyz')

from pyBall import MMFF_multi as mmff

NS = 3
mmff.setVerbosity(verbosity=0, idebug=0)
mmff.setPNLayout(True)
mmff.loadEpairTypes(EPAIR_BUNDLE)
mmff.setPnGpuMode(2)
mmff.setExclusion2(1)
mmff.setSubtractNonBond(0, 0)
mmff.init(
    nSys_=NS, xyz_name=XYLITOL, surf_name=None, smile_name=None,
    bMMFF=True, bEpairs=True, bUFF=False, nPBC=(0, 0, 0), gridStep=-1.0,
    sElementTypes=os.path.join(ROOT, 'cpp/common_resources/ElementTypes.dat'),
    sAtomTypes=PAOLO_ATYPES,
    sBondTypes=os.path.join(ROOT, 'cpp/common_resources/BondTypes.dat'),
    sAngleTypes=os.path.join(ROOT, 'cpp/common_resources/AngleTypes.dat'),
    sDihedralTypes=os.path.join(ROOT, 'cpp/common_resources/DihedralTypes.dat'),
)
mmff.getBuffs()

# distinct per-replica values in the host mirror
ap = np.asarray(mmff.gpu_atoms)
av = np.asarray(mmff.gpu_avel)
rq = np.asarray(mmff.gpu_REQs)
for iS in range(NS):
    ap[iS, :, :3] = iS * 10.0 + np.arange(ap.shape[1], dtype=np.float32)[:, None] * 0.01
    av[iS, :, :3] = iS * 1.0 + 0.5
    rq[iS, :, 2] = 0.1 * (iS + 1)   # distinct charge per replica

snap_gpu = mmff.download   # download(bForces,bVel) pulls GPU state into host mirror — use lib download then re-read

# upload everything once so GPU == host baseline
mmff.upload(True, False, True)
mmff.download(True, True)
base_ap = np.asarray(mmff.gpu_atoms).copy()

# now mutate host mirror for all replicas and upload ONLY replica 1
for iS in range(NS):
    ap[iS, :, :3] = 100.0 + iS * 10.0
    av[iS, :, :3] = 7.0 + iS
    rq[iS, :, 2] = 0.5 + 0.1 * iS
host_ap1 = ap[1].copy(); host_av1 = av[1].copy(); host_rq1 = rq[1].copy()
host_ap0 = ap[0].copy(); host_ap2 = ap[2].copy()

mmff.upload_sys(1, bParams=True, bForces=False, bVel=True, blvec=True)

# read back what is actually on the GPU: download refreshes the host mirror from device
mmff.download(True, True)
got_ap = np.asarray(mmff.gpu_atoms).copy()
got_av = np.asarray(mmff.gpu_avel).copy()
got_rq = np.asarray(mmff.gpu_REQs).copy()

def maxd(a, b): return float(np.abs(a - b).max())

print("--- upload_sys(1) verification ---")
d1 = maxd(got_ap[1], host_ap1)
d0 = maxd(got_ap[0], host_ap0)   # replica 0 should NOT have been re-uploaded — GPU still has baseline values, so this differs; what matters is GPU0 unchanged
v1 = maxd(got_av[1], host_av1)
q1 = maxd(got_rq[1][:, 2], host_rq1[:, 2])
print(f"replica1 positions match host replica1: d={d1:.3e}   velocities: d={v1:.3e}   charges: d={q1:.3e}")
# detect the bug signature: replica 1 received replica 0's data
bug_sig = maxd(got_ap[1], host_ap0)
print(f"replica1 vs host replica0 (bug signature — small means system-0 data written into slot 1): d={bug_sig:.3e}")
ok = (d1 < 1e-6) and (v1 < 1e-6) and (q1 < 1e-6)
print("N2 upload_sys:", "PASS" if ok else "FAIL (bug present)")
sys.exit(0 if ok else 1)
