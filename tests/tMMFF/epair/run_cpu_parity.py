#!/usr/bin/env python3
import hashlib
import json
import os
import subprocess
import sys
from pathlib import Path

import numpy as np

ROOT = Path('/home/prokophapala/git/FireCore')
EPAIR = ROOT/'tests/tMMFF/epair'
TMMFF = ROOT/'tests/tMMFF'
OUT = EPAIR/'out_a6'
OUT.mkdir(parents=True, exist_ok=True)
os.chdir(TMMFF)


def log(msg):
    print(msg, flush=True)


def run_stream(cmd, logpath, cwd=None):
    log('RUN ' + ' '.join(str(c) for c in cmd))
    lines=[]
    with open(logpath,'w') as f:
        p=subprocess.Popen([str(c) for c in cmd], cwd=cwd, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True, bufsize=1)
        assert p.stdout is not None
        for line in p.stdout:
            print(line,end='',flush=True)
            f.write(line)
            lines.append(line)
        rc=p.wait()
    if rc!=0:
        raise RuntimeError(f'command failed rc={rc}: {cmd}; see {logpath}')
    return ''.join(lines)


def sha(a):
    return hashlib.sha256(np.ascontiguousarray(a).tobytes()).hexdigest()


def export_fixture(npz_path):
    z=np.load(npz_path,allow_pickle=True)
    name=str(z['fixture_name'])
    n=len(z['positions'])
    n0=int(z['n0'])
    ids=[int(x) for x in z['type_table_ids']]
    table=z['type_table_REQH']
    id2row={tid:i for i,tid in enumerate(ids)}
    # Goldens interleave fragment-local real/dummy blocks. Production PN uses one contiguous dummy tail, so permute all arrays consistently.
    isd0=z['is_dummy'].astype(bool)
    order=np.concatenate([np.flatnonzero(~isd0),np.flatnonzero(isd0)])
    inv=np.empty(n,dtype=int); inv[order]=np.arange(n)
    frag0=(np.arange(n)>=n0).astype(int)
    pos=z['positions'].astype(float)[order]
    qs=z['charges_effective'].astype(float)[order]
    host0=z['host'].astype(int)[order]
    host=np.array([-1 if h<0 else int(inv[h]) for h in host0],dtype=int)
    isd=isd0[order]
    types=z['types'].astype(int)[order]
    gf=z['force_sr'].astype(float)[order]
    frag=frag0[order]
    req=np.zeros((n,4))
    srp=np.zeros((n,4))
    for i,t in enumerate(types):
        row=table[id2row[t]]
        req[i]=[row[0],row[1],qs[i],0.0]
        if isd[i]:
            srp[i]=[row[0],row[3],0.0,0.0]
        else:
            srp[i]=[0.0,0.0,row[3],0.0]
    excl=np.full((n,16),-1,dtype=np.int32)
    for i in range(n):
        js=sorted(j for j in range(n) if j!=i and frag[j]==frag[i])
        if len(js)>16: raise RuntimeError(f'{name}: synthetic all-intrafragment exclusion overflow')
        excl[i,:len(js)]=js
    idum0=int(np.argmax(isd)) if np.any(isd) else n
    if np.any(~isd[idum0:]): raise RuntimeError(f'{name}: dummy tail is not contiguous')
    out=OUT/f'fixture_{name}.dat'
    with open(out,'w') as f:
        f.write(f'FIXTURE {name} {n} {idum0} {n0} {float(z["SRcut"]):.17g} {float(z["scales_vdW_Coul_Hcorr_Epairs"][3]):.17g} {float(z["kMorse"]):.17g} 1.0 {float(z["E_Epairs_sr_only"]):.17g}\n')
        for i in range(n): f.write(f'POS {pos[i,0]:.17g} {pos[i,1]:.17g} {pos[i,2]:.17g}\n')
        for i in range(n): f.write(f'REQ {req[i,0]:.17g} {req[i,1]:.17g} {req[i,2]:.17g} {req[i,3]:.17g}\n')
        for i in range(n): f.write(f'SRP {srp[i,0]:.17g} {srp[i,1]:.17g} {srp[i,2]:.17g} {srp[i,3]:.17g}\n')
        for i in range(n): f.write(f'HOST {int(host[i])}\n')
        for i in range(n): f.write('EXCL '+' '.join(str(int(x)) for x in excl[i])+'\n')
        for i in range(n): f.write(f'GFORCE {gf[i,0]:.17g} {gf[i,1]:.17g} {gf[i,2]:.17g}\n')
        f.write('END\n')
    log(f'WROTE {out}')
    return out


def compile_and_run_goldens():
    files=[export_fixture(p) for p in sorted((EPAIR/'goldens').glob('F*.npz'))]
    cxx=os.environ.get('CXX','g++')
    exe=OUT/'test_cpu_parity'
    cmd=[cxx,'-std=c++20','-O2','-w',str(EPAIR/'test_cpu_parity.cpp'),'-o',str(exe),'-I'+str(ROOT/'cpp/common/molecular'),'-I'+str(ROOT/'cpp/common/math'),'-I'+str(ROOT/'cpp/common/dataStructures'),'-I'+str(ROOT/'cpp/common')]
    run_stream(cmd,OUT/'compile_cpu_parity.log',cwd=EPAIR)
    return run_stream([exe]+files,OUT/'cpp_cpu_parity.log',cwd=EPAIR)


def sr4_energy_pair(dp,A,B,SRcut):
    q=np.dot(dp,dp)/(SRcut*SRcut)
    if q>=1.0: return 0.0
    if q==0.0: return A
    v=1.0-q
    return (A+B*q)*v*v


def production_nonbond_oracle(pos,req,srp,excl,idum0,SRcut,sEpairs,alpha,Rdamp):
    n=len(pos); E=0.0; sr=0.0; rr=0.0; ndd=0; nmix=0; nrr=0
    R2=Rdamp*Rdamp
    for i in range(n):
        for j in range(i+1,n):
            if j in excl[i][excl[i]>=0]: continue
            idum=i>=idum0; jdum=j>=idum0
            dp=pos[j]-pos[i]
            if idum and jdum:
                ndd+=1; continue
            if idum!=jdum:
                ie=i if idum else j; ir=j if idum else i
                A=sEpairs*srp[ie,0]*srp[ir,2]; B=sEpairs*srp[ie,1]*srp[ir,2]
                e=sr4_energy_pair(dp,A,B,SRcut); sr+=e; E+=e; nmix+=1
            else:
                r2=np.dot(dp,dp); r=np.sqrt(r2)
                u=np.exp(-alpha*(r-(req[i,0]+req[j,0])))
                eps=req[i,1]*req[j,1]
                e=eps*u*(u-2.0)+14.3996448915*req[i,2]*req[j,2]/np.sqrt(r2+R2)
                rr+=e; E+=e; nrr+=1
    return E,sr,rr,nrr,nmix,ndd


def read_mol2_charges(path):
    lines=open(path).read().splitlines()
    try: i0=lines.index('@<TRIPOS>ATOM')+1; i1=lines.index('@<TRIPOS>BOND')
    except ValueError as e: raise RuntimeError(f'mol2 sections missing in {path}') from e
    qs=[]
    for line in lines[i0:i1]:
        if line.strip(): qs.append(float(line.split()[-1]))
    return np.array(qs)


def expect_child_error(label, code, needle):
    log(f'START expected-failure child check {label}')
    p=subprocess.run([sys.executable,'-u','-c',code],cwd=TMMFF,env=os.environ.copy(),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    out=p.stdout
    (OUT/f'expected_fail_{label}.log').write_text(out)
    print(out,end='' if out.endswith('\n') else '\n',flush=True)
    print(f'EXPECTED_FAILURE {label} rc={p.returncode} needle={needle!r}',flush=True)
    if p.returncode != 1: raise RuntimeError(f'expected failure {label} returned {p.returncode}, expected 1')
    if needle not in out: raise RuntimeError(f'expected failure {label} did not contain {needle!r}')
    if 'CHILD_UNEXPECTED_COMPLETE' in out: raise RuntimeError(f'expected failure {label} unexpectedly completed evaluation')
    print(f'EXPECTED_FAILURE {label} PASS',flush=True)


def fd_force_check(mmff,label,afloor=1e-6):
    print(f'FD_FORCE START {label}',flush=True)
    Ebase=mmff.eval_no_omp()
    Fbase=np.array(mmff.fDOFs[:mmff.natoms],copy=True)
    X0=np.array(mmff.DOFs,copy=True)
    fdrows=[]
    okfd=True
    for h in (1e-4,1e-5):
        maxabs=0.0; maxrel=0.0; worst=None
        for ia in range(mmff.natoms):
            for k in range(3):
                x=float(X0[ia,k])
                mmff.DOFs[ia,k]=x+h; Ep=mmff.eval_no_omp()
                mmff.DOFs[ia,k]=x-h; Em=mmff.eval_no_omp()
                mmff.DOFs[ia,k]=x
                fd=-(Ep-Em)/(2*h)
                fan=float(Fbase[ia,k])
                da=abs(fd-fan); rel=da/max(abs(fan),1e-300)
                if da>maxabs: maxabs=da
                if da>afloor and rel>maxrel: maxrel=rel
                if worst is None or da>worst[0]: worst=(da,rel,ia,k,fd,fan,Ep,Em)
        passh=(maxabs<afloor) or (maxrel<1e-5)
        okfd = okfd and passh
        print(f'FD_FORCE {label} h={h:.1e} maxabs={maxabs:.6e} maxrel_above_floor={maxrel:.6e} absfloor={afloor:.1e} worst(abs,rel,ia,k,fd,an,Ep,Em)={worst} pass={passh}',flush=True)
        fdrows.append((h,maxabs,maxrel,passh))
    mmff.DOFs[:]=X0
    Erestore=mmff.eval_no_omp()
    print(f'FD_FORCE {label} Ebase={Ebase:.15e} Erestore={Erestore:.15e} restore_diff={Erestore-Ebase:.3e}',flush=True)
    if not okfd: raise RuntimeError(f'production finite-difference force validation failed for {label}')
    print(f'FD_FORCE {label} PASS production total energy vs analytic forces',flush=True)
    return fdrows


def production_tests():
    log('START production ctypes tests')
    sys.path.append(str(ROOT))
    from pyBall import MMFF as mmff

    mol='common_resources/mol/methanol.mol2'
    log('PRODUCTION disabled regression init/eval')
    mmff.init(xyz_name=mol,bEpairs=True,bPNLayout=True,sr_model=0,nPBC=(0,0,0),gridStep=-1.0)
    mmff.getBuffs()
    E0=mmff.eval_no_omp()
    pos0=np.array(mmff.DOFs,copy=True); f0=np.array(mmff.fDOFs,copy=True); req0=np.array(mmff.REQs,copy=True)
    base=json.load(open(OUT/'baseline_disabled.json'))
    got=dict(energy=float(E0),sha_pos=sha(pos0),sha_f=sha(f0),sha_req=sha(req0))
    print('DISABLED_REGRESSION got '+json.dumps(got,sort_keys=True),flush=True)
    print('DISABLED_REGRESSION ref '+json.dumps({k:base[k] for k in got},sort_keys=True),flush=True)
    if abs(got['energy']-base['energy'])!=0.0 or got['sha_pos']!=base['sha_pos'] or got['sha_f']!=base['sha_f'] or got['sha_req']!=base['sha_req']:
        raise RuntimeError('disabled regression is not bit-identical')
    print('DISABLED_REGRESSION PASS bit-identical',flush=True)

    print('PRODUCTION active init charge verification pass 1',flush=True)
    mmff.init(xyz_name=mol,bEpairs=True,bPNLayout=True,sr_model=4,SRcut=1.5,sEpairs=1.0,nPBC=(0,0,0),gridStep=-1.0)
    mmff.getBuffs(); mmff.setExclusion2(1)
    pn=mmff.getPNTopology()
    req1=np.array(mmff.REQs,copy=True)
    idum0=pn['idum0']; ndum=pn['ndum']
    if ndum<=0: raise RuntimeError('methanol PN fixture has no dummies')
    if not np.all(mmff.REQs[idum0:,2]==0.0): raise RuntimeError('active PN dummy charges are not exactly zero')
    qmol=read_mol2_charges(ROOT/'tests/tMMFF'/mol)
    qerr=0.0
    for ia in range(idum0):
        io=int(pn['atom2orig'][ia])
        qerr=max(qerr,abs(mmff.REQs[ia,2]-qmol[io]))
    print(f'CHARGE_VERIFICATION pass1 dummy_z_exact_zero=True host_q_maxerr_vs_mol2={qerr:.3e}',flush=True)
    if qerr!=0.0: raise RuntimeError('active PN host charges differ bitwise from mol2 input')

    print('PRODUCTION active init charge verification pass 2 (reinitialization)',flush=True)
    mmff.init(xyz_name=mol,bEpairs=True,bPNLayout=True,sr_model=4,SRcut=1.5,sEpairs=1.0,nPBC=(0,0,0),gridStep=-1.0)
    mmff.getBuffs(); mmff.setExclusion2(1)
    pn=mmff.getPNTopology()
    req2=np.array(mmff.REQs,copy=True)
    same=np.array_equal(req1,req2)
    print(f'CHARGE_VERIFICATION repeated_init_REQ_bitwise_equal={same} sha1={sha(req1)} sha2={sha(req2)}',flush=True)
    if not same: raise RuntimeError('repeated active initialization modified charges')
    if not np.all(mmff.REQs[pn['idum0']:,2]==0.0): raise RuntimeError('reinit dummy charges nonzero')
    print('CHARGE_VERIFICATION PASS chargeToEpairs inactive in PN path',flush=True)

    E_eval=mmff.eval(); E_noomp=mmff.eval_no_omp()
    print(f'DISPATCH_EVAL eval={E_eval:.15e} eval_no_omp={E_noomp:.15e} diff={E_eval-E_noomp:.3e}',flush=True)

    pos=np.array(mmff.apos,copy=True)
    req=np.array(mmff.REQs,copy=True)
    srp=np.array(pn['srParams'],copy=True)
    excl=np.array(pn['excl'],copy=True)
    Enb,Esr,Err,nrr,nmix,ndd=production_nonbond_oracle(pos,req,srp,excl,idum0,1.5,1.0,1.5,1.0)
    print(f'PN_ORACLE_ACTIVE nonbond={Enb:.15e} realreal={Err:.15e} mixedSR={Esr:.15e} counts(rr={nrr},mixed={nmix},dummy={ndd})',flush=True)

    print('PRODUCTION zero-scale switching check',flush=True)
    E_scale1=mmff.eval_no_omp()
    mmff.setPNConfig(4,1.5,0.0)
    E_scale0=mmff.eval_no_omp()
    dE=E_scale1-E_scale0
    print(f'ZERO_SCALE E1={E_scale1:.15e} E0={E_scale0:.15e} diff={dE:.15e} oracle_mixedSR={Esr:.15e} err={abs(dE-Esr):.3e}',flush=True)
    if abs(dE-Esr)>2e-10: raise RuntimeError('zero-scale SR energy difference does not match independent oracle')
    print('ZERO_SCALE PASS; C++ pair-mask test separately proves dummy LJ/Coulomb remains masked',flush=True)
    mmff.setPNConfig(4,1.5,1.0)

    print('PRODUCTION relaxation entry smoke run_no_omp nstepMax=2',flush=True)
    nrun=mmff.run(nstepMax=2,dt=0.01,Fconv=0.0,omp=False)
    print(f'RELAXATION_ENTRY run_no_omp returned {nrun}; PASS (routing reached)',flush=True)

    print('PRODUCTION reinit for fixed-state finite-difference force validation',flush=True)
    mmff.init(xyz_name=mol,bEpairs=True,bPNLayout=True,sr_model=4,SRcut=1.5,sEpairs=1.0,nPBC=(0,0,0),gridStep=-1.0)
    mmff.getBuffs(); mmff.setExclusion2(1)
    fd_force_check(mmff,'methanol_intramolecular')

    print('PRODUCTION relaxation entry smoke run_omp nstepMax=2',flush=True)
    Xfix=np.array(mmff.DOFs,copy=True)
    nrunomp=mmff.run(nstepMax=2,dt=0.01,Fconv=0.0,omp=True)
    mmff.DOFs[:]=Xfix
    print(f'RELAXATION_ENTRY run_omp returned {nrunomp}; PASS (routing reached)',flush=True)

    Efinal=mmff.eval_no_omp()
    F=np.array(mmff.fapos[:mmff.natoms],copy=True)
    net=F.sum(axis=0)
    tq=np.cross(mmff.apos[:mmff.natoms],F).sum(axis=0)
    print(f'PRODUCTION_NET_FORCE net={net} norm={np.linalg.norm(net):.3e} torque={tq} norm={np.linalg.norm(tq):.3e}',flush=True)

    print('PRODUCTION close water dimer active mixed-SR coverage',flush=True)
    moldim='epair/out_a6/water_dimer_close.mol2'
    mmff.init(xyz_name=moldim,bEpairs=True,bPNLayout=True,sr_model=4,SRcut=1.5,sEpairs=1.0,nPBC=(0,0,0),gridStep=-1.0)
    mmff.getBuffs(); mmff.setExclusion2(1)
    pn=mmff.getPNTopology()
    pos=np.array(mmff.apos,copy=True)
    req=np.array(mmff.REQs,copy=True)
    srp=np.array(pn['srParams'],copy=True)
    excl=np.array(pn['excl'],copy=True)
    Enb,Esr,Err,nrr,nmix,ndd=production_nonbond_oracle(pos,req,srp,excl,pn['idum0'],1.5,1.0,1.5,1.0)
    print(f'PN_ORACLE_ACTIVE_DIMER nonbond={Enb:.15e} realreal={Err:.15e} mixedSR={Esr:.15e} counts(rr={nrr},mixed={nmix},dummy={ndd})',flush=True)
    if abs(Esr)<1e-3: raise RuntimeError('close water dimer does not exercise nonzero mixed SR in the production path')
    E_eval=mmff.eval(); E_noomp=mmff.eval_no_omp()
    print(f'DISPATCH_EVAL_DIMER eval={E_eval:.15e} eval_no_omp={E_noomp:.15e} diff={E_eval-E_noomp:.3e}',flush=True)
    if not np.isclose(E_eval,E_noomp,rtol=0.0,atol=1e-12): raise RuntimeError('eval() and eval_no_omp() differ on active PN dimer')
    print('PRODUCTION_DIMER zero-scale switching check with nonzero SR',flush=True)
    E_scale1=mmff.eval_no_omp()
    mmff.setPNConfig(4,1.5,0.0)
    E_scale0=mmff.eval_no_omp()
    dE=E_scale1-E_scale0
    print(f'ZERO_SCALE_DIMER E1={E_scale1:.15e} E0={E_scale0:.15e} diff={dE:.15e} oracle_mixedSR={Esr:.15e} err={abs(dE-Esr):.3e}',flush=True)
    if abs(dE-Esr)>2e-10: raise RuntimeError('dimer zero-scale SR energy difference does not match independent oracle')
    print('ZERO_SCALE_DIMER PASS nonzero SR isolated exactly; pair-mask zero-scale case is in C++ harness',flush=True)
    mmff.setPNConfig(4,1.5,1.0)
    fd_force_check(mmff,'water_dimer_close_activeSR')
    Efinal=mmff.eval_no_omp()
    F=np.array(mmff.fapos[:mmff.natoms],copy=True)
    net=F.sum(axis=0)
    tq=np.cross(mmff.apos[:mmff.natoms],F).sum(axis=0)
    print(f'PRODUCTION_NET_FORCE_DIMER net={net} norm={np.linalg.norm(net):.3e} torque={tq} norm={np.linalg.norm(tq):.3e}',flush=True)
    if np.linalg.norm(net)>=1e-10 or np.linalg.norm(tq)>=1e-10: raise RuntimeError('active PN dimer net force/torque above roundoff gate')

    mmff.setExclusion2(-1)
    mmff.init(xyz_name=mol,bEpairs=True,bPNLayout=True,nPBC=(0,0,0),gridStep=-1.0)
    mmff.getBuffs()
    E_disabled=mmff.eval_no_omp()
    if E_disabled!=E0 or not np.array_equal(mmff.REQs,req0) or not np.array_equal(mmff.fDOFs,f0):
        raise RuntimeError('default initialization after an active PN run must restore the disabled result')
    print('DEFAULT_REINIT PASS active PN returned to bit-identical disabled energy and forces',flush=True)

    child_common="import sys; sys.path.append('/home/prokophapala/git/FireCore'); from pyBall import MMFF as mmff; mmff.setVerbosity(0,0); mmff.init(xyz_name='common_resources/mol/methanol.mol2',bEpairs=True,bPNLayout=True,sr_model=4,SRcut=1.5,sEpairs=1.0,nPBC=(0,0,0),gridStep=-1.0); mmff.getBuffs(); "
    expect_child_error('missing_exclusion2',child_common+"print('READY'); mmff.eval_no_omp(); print('CHILD_UNEXPECTED_COMPLETE')",'PN requires direct 1-2/1-3 exclusions')
    expect_child_error('pnlayout_rejected',"import sys; sys.path.append('/home/prokophapala/git/FireCore'); from pyBall import MMFF as mmff; mmff.setVerbosity(0,0); mmff.init(xyz_name='common_resources/mol/methanol.mol2',bEpairs=True,bPNLayout=False,sr_model=4,SRcut=1.5,sEpairs=1.0,nPBC=(0,0,0),gridStep=-1.0); mmff.getBuffs(); print('READY'); mmff.eval_no_omp(); print('CHILD_UNEXPECTED_COMPLETE')",'requires bPNLayout=1')
    expect_child_error('pbc_rejected',child_common+"mmff.setExclusion2(1); mmff.setSwitches(PBC=1); print('READY'); mmff.eval_no_omp(); print('CHILD_UNEXPECTED_COMPLETE')",'periodic PN evaluation is unsupported')
    expect_child_error('surface_rejected',child_common+"mmff.setExclusion2(1); mmff.setSwitches(SurfAtoms=1,GridFF=1); print('READY'); mmff.eval_no_omp(); print('CHILD_UNEXPECTED_COMPLETE')",'surface/GridFF PN evaluation is unsupported')
    expect_child_error('model_rejected',"import sys; sys.path.append('/home/prokophapala/git/FireCore'); from pyBall import MMFF as mmff; mmff.setPNConfig(1,1.5,1.0); print('CHILD_UNEXPECTED_COMPLETE')",'unsupported sr_model=1')
    print('UNSUPPORTED_MODE_REJECTIONS PASS',flush=True)
    print('PRODUCTION_TESTS PASS',flush=True)


def main():
    log('Agent_6 CPU parity driver START')
    compile_and_run_goldens()
    production_tests()
    log('run_cpu_parity RESULT PASS')
    log(f'ARTIFACTS {OUT}')


if __name__=='__main__':
    main()
