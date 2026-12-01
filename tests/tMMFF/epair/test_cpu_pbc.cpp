// CPU-side PBC validation harness (PBC follow-up acceptance item: CPU/OpenCL parity).
// Loads fixture F1, places it in a periodic cubic cell exactly like test_pbc_oracle.py kernel_pbc,
// evaluates per-atom energies/forces through the production CPU evaluator evalPNNonBond_ex2_atom,
// and prints them with full precision for comparison against the explicit-image oracle.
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

static Fixture loadFixture(const char* path){
    std::ifstream in(path);
    if(!in){ printf("ERROR cannot open %s\n",path); exit(1); }
    Fixture x;
    std::string tag;
    in>>tag;
    if(tag!="FIXTURE"){ printf("ERROR bad fixture header in %s\n",path); exit(1); }
    in>>x.name>>x.n>>x.idum0>>x.n0>>x.SRcut>>x.sEpairs>>x.alpha>>x.Rdamp>>x.Egold;
    x.pos.resize(x.n); x.req.resize(x.n); x.srp.resize(x.n); x.host.resize(x.n); x.excl.resize(x.n*EXCL_MAX); x.gforce.resize(x.n);
    for(int i=0;i<x.n;i++){ in>>tag>>x.pos[i].x>>x.pos[i].y>>x.pos[i].z; }
    for(int i=0;i<x.n;i++){ in>>tag>>x.req[i].x>>x.req[i].y>>x.req[i].z>>x.req[i].w; }
    for(int i=0;i<x.n;i++){ in>>tag>>x.srp[i].x>>x.srp[i].y>>x.srp[i].z>>x.srp[i].w; }
    for(int i=0;i<x.n;i++){ in>>tag>>x.host[i]; }
    for(int i=0;i<x.n;i++){ in>>tag; for(int k=0;k<EXCL_MAX;k++) in>>x.excl[i*EXCL_MAX+k]; }
    for(int i=0;i<x.n;i++){ in>>tag>>x.gforce[i].x>>x.gforce[i].y>>x.gforce[i].z; }
    return x;
}

int main(int argc,char**argv){
    const char* fpath = (argc>1)? argv[1] : "out_a6/fixture_F1_water_dimer.dat";
    double L = (argc>2)? atof(argv[2]) : 12.0;
    Fixture x = loadFixture(fpath);

    MMFFsp3_loc ff;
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
    // positions shifted identically to the python oracle test: pos - min + 4.0
    Vec3d pmin{1e300,1e300,1e300};
    for(int i=0;i<x.n;i++){ pmin.x=fmin(pmin.x,x.pos[i].x); pmin.y=fmin(pmin.y,x.pos[i].y); pmin.z=fmin(pmin.z,x.pos[i].z); }
    for(int i=0;i<x.n;i++){
        ff.apos[i]=Vec3d{ x.pos[i].x-pmin.x+4.0, x.pos[i].y-pmin.y+4.0, x.pos[i].z-pmin.z+4.0 };
        ff.fapos[i]=Vec3dZero;
        ff.REQs[i]=x.req[i];
        ff.srParams[i]=x.srp[i];
        ff.atypes[i]=0;
        if(i>=x.idum0)ff.epairHost[i-x.idum0]=x.host[i];
    }
    for(int i=0;i<x.n*EXCL_MAX;i++)ff.excl[i]=x.excl[i];
    // periodic cell: nPBC=(1,1,1), cubic lvec L — mirrors kernel_pbc exactly
    ff.nPBC=Vec3i{1,1,1};
    Mat3d lv; lv.a=Vec3d{L,0,0}; lv.b=Vec3d{0,L,0}; lv.c=Vec3d{0,0,L};
    ff.setLvec(lv);
    ff.validatePNConfig();

    double E=0.0;
    for(int ia=0;ia<x.n;ia++) E+=ff.evalPNNonBond_ex2_atom(ia);
    printf("CPU_PBC Etot %.12e\n", E);
    for(int ia=0;ia<x.n;ia++){
        printf("CPU_PBC F %i %.12e %.12e %.12e\n", ia, ff.fapos[ia].x, ff.fapos[ia].y, ff.fapos[ia].z);
    }
    return 0;
}
