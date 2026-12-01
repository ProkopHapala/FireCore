#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cmath>
#include <fstream>
#include <iostream>
#include <string>
#include <vector>

#include "MMFFsp3_loc.h"
#include "EpairSR.h"

struct Fixture{
    std::string name;
    int n=0,idum0=0,n0=0;
    double SRcut=0,sEpairs=0,alpha=0,Rdamp=0,Egold=0;
    std::vector<Vec3d> pos,gforce;
    std::vector<Quat4d> req,srp;
    std::vector<int> host,excl;
};

static void fail(const char* msg){ printf("ERROR test_cpu_parity: %s => Exit()\n",msg); exit(1); }

static Fixture loadFixture(const char* path){
    std::ifstream in(path);
    if(!in){ printf("ERROR test_cpu_parity: cannot open fixture %s => Exit()\n",path); exit(1); }
    Fixture x;
    std::string tag;
    in>>tag; if(tag!="FIXTURE") fail("missing FIXTURE header");
    in>>x.name>>x.n>>x.idum0>>x.n0>>x.SRcut>>x.sEpairs>>x.alpha>>x.Rdamp>>x.Egold;
    x.pos.resize(x.n); x.gforce.resize(x.n); x.req.resize(x.n); x.srp.resize(x.n); x.host.resize(x.n); x.excl.resize(x.n*EXCL_MAX);
    for(int i=0;i<x.n;i++){ in>>tag; if(tag!="POS")fail("missing POS");   in>>x.pos[i].x>>x.pos[i].y>>x.pos[i].z; }
    for(int i=0;i<x.n;i++){ in>>tag; if(tag!="REQ")fail("missing REQ");   in>>x.req[i].x>>x.req[i].y>>x.req[i].z>>x.req[i].w; }
    for(int i=0;i<x.n;i++){ in>>tag; if(tag!="SRP")fail("missing SRP");   in>>x.srp[i].x>>x.srp[i].y>>x.srp[i].z>>x.srp[i].w; }
    for(int i=0;i<x.n;i++){ in>>tag; if(tag!="HOST")fail("missing HOST"); in>>x.host[i]; }
    for(int i=0;i<x.n;i++){ in>>tag; if(tag!="EXCL")fail("missing EXCL"); for(int k=0;k<EXCL_MAX;k++)in>>x.excl[i*EXCL_MAX+k]; }
    for(int i=0;i<x.n;i++){ in>>tag; if(tag!="GFORCE")fail("missing GFORCE"); in>>x.gforce[i].x>>x.gforce[i].y>>x.gforce[i].z; }
    in>>tag; if(tag!="END")fail("missing END");
    if(!in){ printf("ERROR test_cpu_parity: parse failure in %s => Exit()\n",path); exit(1); }
    return x;
}

static inline bool isExcluded(const std::vector<int>& excl,int ia,int ja){
    const int* row=excl.data()+ia*EXCL_MAX;
    for(int k=0;k<EXCL_MAX;k++){ int jx=row[k]; if(jx<0||jx>ja)break; if(jx==ja)return true; }
    return false;
}

/// Independent transcription of the frozen D5 formula used only to subtract the real-real part before comparison with A4's SR golden.
static inline double morseD5_oracle(const Vec3d& dp, Vec3d& f, const Quat4d& REQi, const Quat4d& REQj, double alpha, double R2damp){
    const double r2=dp.norm2();
    if(r2==0.0)fail("exact overlap in oracle");
    const double r=sqrt(r2);
    const double u=exp(-alpha*(r-(REQi.x+REQj.x)));
    const double eps=REQi.y*REQj.y;
    const double Ec=COULOMB_CONST*REQi.z*REQj.z/sqrt(r2+R2damp);
    f.set_mul(dp, -2.0*alpha*eps*u*(u-1.0)/r - Ec/(r2+R2damp));
    return eps*u*(u-2.0)+Ec;
}

static void buildFF(const Fixture& x, MMFFsp3_loc& ff){
    ff.realloc(0,x.n,0);
    ff.idum0=x.idum0;
    ff.ndum=x.n-x.idum0;
    ff.sr_model=4;
    ff.SRcut=x.SRcut;
    ff.sEpairs=x.sEpairs;
    ff.alphaMorse=x.alpha;
    ff.Rdamp=x.Rdamp;
    _realloc(ff.REQs,x.n); ff.bOwnREQs=true;
    _realloc(ff.excl,x.n*EXCL_MAX);
    for(int i=0;i<x.n;i++){
        ff.apos[i]=x.pos[i];
        ff.fapos[i]=Vec3dZero;
        ff.REQs[i]=x.req[i];
        ff.srParams[i]=x.srp[i];
        ff.atypes[i]=0;
        if(i>=x.idum0)ff.epairHost[i-x.idum0]=x.host[i];
    }
    for(int i=0;i<x.n*EXCL_MAX;i++)ff.excl[i]=x.excl[i];
    ff.validatePNConfig();
}

static bool checkFixture(const char* path,double& maxEerr,double& maxFerr,double& maxNet,double& maxTorque){
    Fixture x=loadFixture(path);
    MMFFsp3_loc ff;
    buildFF(x,ff);
    double Eeval=0;
    for(int ia=0;ia<x.n;ia++)Eeval+=ff.evalPNNonBond_ex2_atom(ia);

    double Ereal=0,Esr_oracle=0;
    std::vector<Vec3d> freal(x.n,Vec3dZero);
    for(int ia=0;ia<x.n;ia++){
        for(int ja=ia+1;ja<x.n;ja++){
            if(isExcluded(x.excl,ia,ja)||isExcluded(x.excl,ja,ia))continue;
            const bool idum=ia>=x.idum0, jdum=ja>=x.idum0;
            if(idum&&jdum)continue;
            const Vec3d dp=x.pos[ja]-x.pos[ia];
            if(idum!=jdum){
                const int ie=idum?ia:ja, ir=idum?ja:ia;
                const double A=x.sEpairs*x.srp[ie].x*x.srp[ir].z;
                const double B=x.sEpairs*x.srp[ie].y*x.srp[ir].z;
                const double q=dp.norm2()/(x.SRcut*x.SRcut);
                if(q<1.0){ const double v=1.0-q; Esr_oracle+=(A+B*q)*v*v; }
                continue;
            }
            Vec3d fij=Vec3dZero;
            const double e=morseD5_oracle(dp,fij,x.req[ia],x.req[ja],x.alpha,x.Rdamp*x.Rdamp);
            Ereal+=e;
            freal[ia].add(fij);
            freal[ja].sub(fij);
        }
    }
    const double Ecomb_oracle=Ereal+Esr_oracle;
    const double Ecomb_err=fabs(Eeval-Ecomb_oracle);

    std::vector<Vec3d> fsr(x.n,Vec3dZero);
    for(int i=0;i<x.n;i++){ fsr[i]=ff.fapos[i]-freal[i]; }
    const double Esr=Eeval-Ereal;
    maxEerr=fabs(Esr-x.Egold);
    maxFerr=0;
    for(int i=0;i<x.n;i++){
        const Vec3d df=fsr[i]-x.gforce[i];
        maxFerr=fmax(maxFerr,sqrt(df.norm2()));
    }
    Vec3d net=Vec3dZero,tq=Vec3dZero;
    for(int i=0;i<x.n;i++){ net.add(fsr[i]); tq.add_cross(x.pos[i],fsr[i]); }
    maxNet=sqrt(net.norm2()); maxTorque=sqrt(tq.norm2());
    printf("FIXTURE %-32s n=%2i idum0=%2i Eeval=% .15e Ereal_D5=% .15e Esr_oracle=% .15e Ecomb_err=% .3e Esr=% .15e Egold=% .15e Eerr=% .3e maxFerr=% .3e net=% .3e torque=% .3e\n",
        x.name.c_str(),x.n,x.idum0,Eeval,Ereal,Esr_oracle,Ecomb_err,Esr,x.Egold,maxEerr,maxFerr,maxNet,maxTorque);
    bool ok=(maxEerr<1e-9)&&(Ecomb_err<1e-10)&&(maxFerr<2e-8)&&(maxNet<1e-10)&&(maxTorque<1e-10);
    printf("FIXTURE %-32s %s\n",x.name.c_str(),ok?"PASS":"FAIL");
    ff.dealloc();
    return ok;
}

static void checkPairMasks(){
    MMFFsp3_loc ff;
    ff.realloc(0,2,0);
    ff.idum0=1; ff.ndum=1; ff.sr_model=4; ff.SRcut=1.5; ff.sEpairs=1.0; ff.alphaMorse=1.7; ff.Rdamp=1.0;
    _realloc(ff.REQs,2); ff.bOwnREQs=true;
    _realloc(ff.excl,2*EXCL_MAX);
    for(int i=0;i<2*EXCL_MAX;i++)ff.excl[i]=-1;
    ff.apos[0]=Vec3dZero; ff.apos[1]=Vec3dX*1.0;
    ff.fapos[0]=ff.fapos[1]=Vec3dZero;
    ff.REQs[0]=Quat4d{1.5,0.05,-0.2,0.0}; ff.REQs[1]=Quat4d{1.5,0.05,0.0,0.0};
    ff.srParams[0]=Quat4d{0.0,0.0,1.0,0.0}; ff.srParams[1]=Quat4d{0.8,0.15,0.0,0.0};
    ff.epairHost[0]=0;
    ff.validatePNConfig();
    double E=0; for(int ia=0;ia<2;ia++)E+=ff.evalPNNonBond_ex2_atom(ia);
    Vec3d f0=ff.fapos[0],f1=ff.fapos[1];
    if(!(fabs(E)>1e-12))fail("mixed SR pair unexpectedly zero inside cutoff");
    if((f0+f1).norm2()>1e-24)fail("two-body net force not zero");
    printf("PAIRMASK mixed_inside E=% .15e f0=(% .12e,% .12e,% .12e) f1=(% .12e,% .12e,% .12e) PASS\n",E,f0.x,f0.y,f0.z,f1.x,f1.y,f1.z);

    ff.apos[1]=Vec3dX*1.5;
    ff.fapos[0]=ff.fapos[1]=Vec3dZero;
    E=0; for(int ia=0;ia<2;ia++)E+=ff.evalPNNonBond_ex2_atom(ia);
    printf("PAIRMASK mixed_at_cutoff E=% .15e f0norm=% .3e\n",E,sqrt(ff.fapos[0].norm2()));
    if(E!=0.0||ff.fapos[0].norm2()!=0.0||ff.fapos[1].norm2()!=0.0)fail("cutoff exactness at r=SRcut");
    ff.apos[1]=Vec3dX*(1.5+1e-9);
    ff.fapos[0]=ff.fapos[1]=Vec3dZero;
    E=0; for(int ia=0;ia<2;ia++)E+=ff.evalPNNonBond_ex2_atom(ia);
    printf("PAIRMASK mixed_beyond_cutoff E=% .15e\n",E);
    if(E!=0.0)fail("cutoff exactness beyond SRcut");

    ff.apos[1]=Vec3dX*1.0;
    ff.sEpairs=0.0;
    ff.fapos[0]=ff.fapos[1]=Vec3dZero;
    E=0; for(int ia=0;ia<2;ia++)E+=ff.evalPNNonBond_ex2_atom(ia);
    printf("PAIRMASK zero_scale_mixed E=% .15e f0norm=% .3e\n",E,sqrt(ff.fapos[0].norm2()));
    if(E!=0.0||ff.fapos[0].norm2()!=0.0||ff.fapos[1].norm2()!=0.0)fail("zero-scale PN pair mask inactive");
    ff.dealloc();

    MMFFsp3_loc dd;
    dd.realloc(0,2,0);
    dd.idum0=0; dd.ndum=2; dd.sr_model=4; dd.SRcut=1.5; dd.sEpairs=1.0; dd.alphaMorse=1.7; dd.Rdamp=1.0;
    _realloc(dd.REQs,2); dd.bOwnREQs=true;
    _realloc(dd.excl,2*EXCL_MAX);
    for(int i=0;i<2*EXCL_MAX;i++)dd.excl[i]=-1;
    dd.apos[0]=Vec3dZero; dd.apos[1]=Vec3dX*1.0;
    dd.REQs[0]=dd.REQs[1]=Quat4d{1.5,0.05,0.0,0.0};
    dd.srParams[0]=dd.srParams[1]=Quat4d{0.8,0.15,0.0,0.0};
    dd.epairHost[0]=0; dd.epairHost[1]=0;
    // idum0=0 means no real host exists, so direct host validation cannot pass; this is not a valid production tail case.
    // Construct instead one real host plus two dummies in the production-layout test fixtures. Here check the loop class directly by marking first dummy host valid through a 3-atom layout.
    dd.dealloc();

    MMFFsp3_loc d3;
    d3.realloc(0,3,0);
    d3.idum0=1; d3.ndum=2; d3.sr_model=4; d3.SRcut=1.5; d3.sEpairs=1.0; d3.alphaMorse=1.7; d3.Rdamp=1.0;
    _realloc(d3.REQs,3); d3.bOwnREQs=true;
    _realloc(d3.excl,3*EXCL_MAX);
    for(int i=0;i<3*EXCL_MAX;i++)d3.excl[i]=-1;
    d3.apos[0]=Vec3dX*10.0; d3.apos[1]=Vec3dZero; d3.apos[2]=Vec3dX*1.0;
    d3.fapos[0]=d3.fapos[1]=d3.fapos[2]=Vec3dZero;
    d3.REQs[0]=Quat4d{1.5,0.0,0.0,0.0}; d3.REQs[1]=d3.REQs[2]=Quat4d{1.5,0.05,0.0,0.0};
    d3.srParams[0]=Quat4d{0.0,0.0,0.0,0.0}; d3.srParams[1]=d3.srParams[2]=Quat4d{0.8,0.15,0.0,0.0};
    d3.epairHost[0]=0; d3.epairHost[1]=0;
    d3.validatePNConfig();
    E=0; for(int ia=0;ia<3;ia++)E+=d3.evalPNNonBond_ex2_atom(ia);
    printf("PAIRMASK dummy_dummy_exact E=% .15e\n",E);
    if(E!=0.0)fail("dummy-dummy contribution is not exactly zero");
    d3.dealloc();
}

static void checkD5StoredWellDepth(){
    const Quat4d reqi{1.0,0.2,0.0,0.0};
    const Quat4d reqj{1.0,0.3,0.0,0.0};
    const double alpha=log(2.0);
    Vec3d f;
    const double emin=MMFFsp3_loc::getMorseQ_PN(Vec3dX*2.0,f,reqi,reqj,alpha,0.25);
    if(fabs(emin+0.06)>1e-14 || f.norm2()!=0.0) fail("D5 Morse minimum with stored root well depths");
    const double e=MMFFsp3_loc::getMorseQ_PN(Vec3dX,f,reqi,reqj,alpha,0.25);
    if(fabs(e)>1e-14 || fabs(f.x+0.24*alpha)>1e-14 || f.y!=0.0 || f.z!=0.0) fail("D5 Morse force at compressed separation");
    printf("D5_STORED_WELL_DEPTH PASS E_min=%.12f Fx_compressed=%.12f\n",emin,f.x);
}

int main(int argc,char** argv){
    if(argc<2)fail("usage: test_cpu_parity fixture1.dat [fixture2.dat ...]");
    bool ok=true;
    double worstE=0,worstF=0,worstNet=0,worstTq=0;
    for(int i=1;i<argc;i++){
        double e=0,f=0,net=0,tq=0;
        bool oki=checkFixture(argv[i],e,f,net,tq);
        ok=ok&&oki;
        worstE=fmax(worstE,e); worstF=fmax(worstF,f); worstNet=fmax(worstNet,net); worstTq=fmax(worstTq,tq);
    }
    checkPairMasks();
    checkD5StoredWellDepth();
    printf("SUMMARY worstEerr=% .15e worstFerr=% .15e worstNet=% .15e worstTorque=% .15e\n",worstE,worstF,worstNet,worstTq);
    if(!ok){ printf("test_cpu_parity RESULT FAIL\n"); return 1; }
    printf("test_cpu_parity RESULT PASS\n");
    return 0;
}
