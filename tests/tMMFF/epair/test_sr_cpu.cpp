#include <cmath>
#include <cstdio>
#include <cstdlib>
#include <cstring>
#include <cfloat>
#include <vector>
#include <chrono>

#include "../../../cpp/common/math/Vec3.h"
#include "EpairSR.h"

// Pinned physics oracle: FitREQH revision 34bc2664ac547926759403f627cc0b829b711adb, included directly.
#include "FitREQ_PN.h"

#define REQUIRE(cond,msg) do{ if(!(cond)){ printf("FAIL %s:%i: %s\n",__FILE__,__LINE__,msg); exit(1); } }while(0)

struct Stats{
    double metric=-1.0, absdiff=0.0, ref=0.0, got=0.0, r=0.0;
    int dir=-1, dim=-1, ipoint=-1;
    void update(double metric_,double absdiff_,double ref_,double got_,double r_,int dir_,int dim_,int ipoint_){
        if(metric_>metric){ metric=metric_; absdiff=absdiff_; ref=ref_; got=got_; r=r_; dir=dir_; dim=dim_; ipoint=ipoint_; }
    }
};

static Vec3d dirs[8];
static const int npoints=400;
static const double rmin_scan=0.05, rmax_scan=2.0, SRcut=1.5;
static const double HR0s[3][2]={{0.5,0.6},{-0.3,1.0},{0.0,0.8}};
static const double ABs[3][2]={{1.0,0.5},{0.7,-0.4},{0.0,0.0}};

void make_dirs(){
    Vec3d raw[8]={{1,0,0},{0,1,0},{0,0,1},{1,1,1},{1,-1,1},{-1,1,1},{1,1,-1},{0.23,-0.71,0.47}};
    for(int i=0;i<8;i++){ dirs[i]=raw[i]; dirs[i].normalize(); }
}

void get_case(int model,int icase,double& H,double& R0,double& A,double& B){
    H=HR0s[icase][0]; R0=HR0s[icase][1]; A=ABs[icase][0]; B=ABs[icase][1];
}

double folded_amplitude(int model,double H,double R0,double cut){
    if(model==5) return H/getSR5_Mnorm(R0,cut);
    if(model==8) return H/getSR8_Mnorm(R0,cut);
    return H;
}

double evalOwn(int model,const Vec3d& dp,Vec3d& f,double H,double R0,double A,double B,double cut){
    switch(model){
        case 1: return getSR1_EF(dp,f,H,R0,cut);
        case 2: return getSR2_EF(dp,f,H,R0,cut);
        case 3: return getSR3_EF(dp,f,H,R0,cut);
        case 4: return getSR4_EF(dp,f,A,B,cut);
        case 5: return getSR5_EF(dp,f,H,R0,cut);
        case 6: return getSR6_EF(dp,f,H,R0,cut);
        case 7: return getSR7_EF(dp,f,H,R0,cut);
        case 8: return getSR8_EF(dp,f,H,R0,cut);
        case 9: return getSR9_EF(dp,f,H,R0,cut);
    }
    printf("FAIL evalOwn: unsupported model=%i\n",model); exit(1);
}

double energyOwn(int model,const Vec3d& dp,double H,double R0,double A,double B,double cut){
    Vec3d f; return evalOwn(model,dp,f,H,R0,A,B,cut);
}

double refEnergy(int model,double r,double H,double R0,double A,double B,double cut){
    double dEdH,dEdR,f1,f2;
    switch(model){
        case 1: return getSR1sr_PN(r,H,R0,cut,dEdH,dEdR);
        case 2: return getSR2sr_PN(r,H,R0,cut,dEdH,dEdR);
        case 3: return getSR3sr_PN(r,H,R0,cut,dEdH,dEdR);
        case 4: return getSR4_PN(r,A,B,f1,f2,cut,2,2);
        case 5: return getSR5_PN(r,H,R0,cut,dEdH,dEdR);
        case 6: return getSR6_PN(r,H,R0,cut,dEdH,dEdR);
        case 7: return getSR7_PN(r,H,R0,cut,dEdH,dEdR);
        case 8: return getSR8_PN(r,H,R0,cut,dEdH,dEdR);
        case 9: return getSR9_PN(r,H,R0,cut,dEdH,dEdR);
    }
    printf("FAIL refEnergy: unsupported model=%i\n",model); exit(1);
}

double refEnergyVec(int model,const Vec3d& dp,double H,double R0,double A,double B,double cut){ return refEnergy(model,dp.norm(),H,R0,A,B,cut); }

double fdOwn(int model,Vec3d dp,int dim,double h,double H,double R0,double A,double B,double cut){
    Vec3d dpp=dp,dpm=dp; dpp.array[dim]+=h; dpm.array[dim]-=h;
    return (energyOwn(model,dpp,H,R0,A,B,cut)-energyOwn(model,dpm,H,R0,A,B,cut))/(2.0*h);
}

double fdRef(int model,Vec3d dp,int dim,double h,double H,double R0,double A,double B,double cut){
    Vec3d dpp=dp,dpm=dp; dpp.array[dim]+=h; dpm.array[dim]-=h;
    return (refEnergyVec(model,dpp,H,R0,A,B,cut)-refEnergyVec(model,dpm,H,R0,A,B,cut))/(2.0*h);
}

void validate_params(){
    for(int model=1;model<=9;model++) for(int icase=0;icase<3;icase++){
        double H,R0,A,B; get_case(model,icase,H,R0,A,B);
        if(model==4) checkSRparams(4,A,B,SRcut); // for SR4 the generic R0 slot carries B only for finiteness validation; SR4 has no radial scale
        else         checkSRparams(model,H,R0,SRcut);
    }
}

void scan_energy_parity(int nfail[]){
    printf("\n===== ENERGY PARITY SCAN: reference=FitREQ_PN.h@34bc2664 direct include; r in [%g,%g], %i points, 8 directions =====\n",rmin_scan,rmax_scan,npoints);
    for(int model=1;model<=9;model++){
        Stats worstModel;
        for(int icase=0;icase<3;icase++){
            double H0,R0,A,B; get_case(model,icase,H0,R0,A,B);
            const double H=folded_amplitude(model,H0,R0,SRcut);
            Stats worst;
            for(int idir=0;idir<8;idir++) for(int ip=0;ip<npoints;ip++){
                const double rn=rmin_scan+(rmax_scan-rmin_scan)*ip/(npoints-1.0);
                Vec3d dp=dirs[idir]*rn;
                Vec3d f;
                const double Eown=evalOwn(model,dp,f,H,R0,A,B,SRcut);
                const double Eref=refEnergyVec(model,dp,H0,R0,A,B,SRcut);
                const double ad=fabs(Eown-Eref);
                const double rel=ad/(fabs(Eref)+1e-300);
                worst.update(ad,ad,Eref,Eown,rn,idir,-1,ip);
                if(ad>worstModel.absdiff||worstModel.absdiff==0.0) worstModel.update(ad,ad,Eref,Eown,rn,idir,-1,ip);
                (void)rel;
            }
            printf("ENERGY_PARITY model=%i case=%i maxAbs=%.17e maxRel=%.17e worst r=%.17e dir=%i Eref=%.17e Eown=%.17e\n",model,icase,worst.absdiff,worst.absdiff/(fabs(worst.ref)+1e-300),worst.r,worst.dir,worst.ref,worst.got);
            if(worst.absdiff>=1e-12){ printf("ERROR energy parity above target: model=%i case=%i maxAbs=%.17e target=1e-12\n",model,icase,worst.absdiff); nfail[0]++; }
        }
        printf("SUMMARY_ENERGY_PARITY model=%i maxAbs=%.17e\n",model,worstModel.absdiff);
    }
}

void scan_force_fd(int nfail[]){
    const double hs[3]={1e-4,1e-5,1e-6};
    printf("\n===== FORCE FINITE-DIFFERENCE SCAN: pass metric max |Ffd-Fan|/(|Fan|+1e-9), best h target < 1e-5 =====\n");
    for(int model=1;model<=9;model++) for(int icase=0;icase<3;icase++){
        double H0,R0,A,B; get_case(model,icase,H0,R0,A,B);
        const double H=folded_amplitude(model,H0,R0,SRcut);
        double best[2]={1e300,1e300};
        for(int ichk=0;ichk<2;ichk++){
            const char* chkname=ichk==0?"ownE":"refE";
            for(int ih=0;ih<3;ih++){
                const double h=hs[ih];
                Stats worst;
                for(int idir=0;idir<8;idir++) for(int ip=0;ip<npoints;ip++){
                    const double rn=rmin_scan+(rmax_scan-rmin_scan)*ip/(npoints-1.0);
                    Vec3d dp=dirs[idir]*rn;
                    Vec3d f;
                    evalOwn(model,dp,f,H,R0,A,B,SRcut);
                    for(int dim=0;dim<3;dim++){
                        const double ff=ichk==0?fdOwn(model,dp,dim,h,H,R0,A,B,SRcut):fdRef(model,dp,dim,h,H0,R0,A,B,SRcut);
                        const double fa=f.array[dim];
                        const double ad=fabs(ff-fa);
                        const double metric=ad/(fabs(fa)+1e-9);
                        worst.update(metric,ad,fa,ff,rn,idir,dim,ip);
                    }
                }
                printf("FD_TABLE model=%i case=%i check=%s h=%.1e maxMetric=%.17e maxAbs=%.17e worst r=%.17e dir=%i dim=%i Fan=%.17e Ffd=%.17e\n",model,icase,chkname,h,worst.metric,worst.absdiff,worst.r,worst.dir,worst.dim,worst.ref,worst.got);
                if(worst.metric<best[ichk]) best[ichk]=worst.metric;
            }
            printf("FD_BEST model=%i case=%i check=%s bestMetric=%.17e target=1e-5\n",model,icase,chkname,best[ichk]);
            if(best[ichk]>=1e-5){ printf("ERROR FD check above target: model=%i case=%i check=%s bestMetric=%.17e\n",model,icase,chkname,best[ichk]); nfail[0]++; }
        }
    }
}

void edge_cutoff(){
    printf("\n===== EDGE: cutoff =====\n");
    const double H0=0.5,R0=0.8,A=1.0,B=0.5;
    for(int model=1;model<=9;model++){
        const double H=folded_amplitude(model,H0,R0,SRcut);
        for(int ipass=0;ipass<3;ipass++){
            const double r=ipass==0?SRcut:(ipass==1?SRcut+1e-9:SRcut-1e-9);
            Vec3d dp{r,0,0},f;
            const double E=evalOwn(model,dp,f,H,R0,A,B,SRcut);
            const char* tag=ipass==0?"at":(ipass==1?"beyond":"inside");
            printf("CUTOFF model=%i %s r=%.17g E=%.17e F=(%.17e,%.17e,%.17e)\n",model,tag,r,E,f.x,f.y,f.z);
            REQUIRE(std::isfinite(E)&&std::isfinite(f.x)&&std::isfinite(f.y)&&std::isfinite(f.z),"cutoff result is not finite");
            if(ipass<2) REQUIRE(E==0.0&&f.x==0.0&&f.y==0.0&&f.z==0.0,"cutoff/at-cutoff result is not exactly zero");
            if(ipass==2) REQUIRE(fabs(E)<1e-12,"energy just inside cutoff is not small");
        }
    }
}

void edge_origin(){
    printf("\n===== EDGE: origin =====\n");
    Vec3d zero{0,0,0},f;
    double E=getSR4_EF(zero,f,1.0,0.5,SRcut);
    printf("ORIGIN SR4 E=%.17e F=(%.17e,%.17e,%.17e) expected E=A=1 F=0\n",E,f.x,f.y,f.z);
    REQUIRE(E==1.0&&f.x==0.0&&f.y==0.0&&f.z==0.0,"SR4 exact overlap is not finite E=A with exactly zero force");
    const double H0=0.5,R0=0.8,A=1.0,B=0.5;
    for(int model=1;model<=9;model++){
        const double H=folded_amplitude(model,H0,R0,SRcut);
        Vec3d dp{1e-12,0,0},f0,fp;
        const double Ep=evalOwn(model,dp,fp,H,R0,A,B,SRcut);
        printf("ORIGIN_APPROACH model=%i r=1e-12 E=%.17e Fx=%.17e\n",model,Ep,fp.x);
        Vec3d zf;
        const double Hzero=0.0*H;
        const double Ez=evalOwn(model,zero,zf,Hzero,R0,(model==4?0.0:A),(model==4?0.0:B),SRcut);
        printf("ORIGIN_ZERO_AMPLITUDE model=%i E=%.17e F=(%.17e,%.17e,%.17e)\n",model,Ez,zf.x,zf.y,zf.z);
        REQUIRE(Ez==0.0&&zf.x==0.0&&zf.y==0.0&&zf.z==0.0,"zero-amplitude exact overlap did not return exact zeros");
    }
    for(int model=1;model<=9;model+=1){
        if(model!=1&&model!=5&&model!=8) continue;
        const double H=folded_amplitude(model,H0,R0,SRcut);
        Vec3d dp1{1e-12,0,0},dp2{2e-12,0,0},ftmp;
        const double E1=evalOwn(model,dp1,ftmp,H,R0,A,B,SRcut);
        const double E2=evalOwn(model,dp2,ftmp,H,R0,A,B,SRcut);
        printf("ORIGIN_CUSP_SLOPE model=%i one-sided numeric slope[1e-12,2e-12]=%.17e eV/Å\n",model,(E2-E1)/1e-12);
    }
}

void edge_sr6_join(){
    printf("\n===== EDGE: SR6 piecewise join =====\n");
    const double H=0.5,R0=0.8,A=0,B=0;
    Vec3d dm{R0-1e-9,0,0},dp{R0+1e-9,0,0},fm,fp;
    const double Em=getSR6_EF(dm,fm,H,R0,SRcut);
    const double Ep=getSR6_EF(dp,fp,H,R0,SRcut);
    printf("SR6_JOIN Eminus=%.17e Eplus=%.17e diff=%.17e Fminus=%.17e Fplus=%.17e diffF=%.17e\n",Em,Ep,fabs(Ep-Em),fm.x,fp.x,fabs(fp.x-fm.x));
    REQUIRE(fabs(Ep-Em)<1e-12,"SR6 energy discontinuity at join");
    REQUIRE(fabs(fp.x-fm.x)<1e-12,"SR6 force discontinuity at join");
}

void edge_normals(){
    printf("\n===== EDGE: SR5/SR8 normalization branches =====\n");
    const double c5=1.0/(40.0*sqrt(5.0)-87.0), c8=sqrt(2.0)-1.0;
    for(double R0: {0.6,1.0}){
        const double a=R0/SRcut;
        printf("MNORM SR5 R0=%g a=%.17g branch=%s M=%.17g\n",R0,a,a<c5?"low-a":"high-a",getSR5_Mnorm(R0,SRcut));
        printf("MNORM SR8 R0=%g a=%.17g branch=%s M=%.17g\n",R0,a,a<c8?"low-a":"high-a",getSR8_Mnorm(R0,SRcut));
        REQUIRE(std::isfinite(getSR5_Mnorm(R0,SRcut))&&getSR5_Mnorm(R0,SRcut)>0.0,"invalid SR5 normalization");
        REQUIRE(std::isfinite(getSR8_Mnorm(R0,SRcut))&&getSR8_Mnorm(R0,SRcut)>0.0,"invalid SR8 normalization");
    }
}

void sat_derivative_check(int model,double R0,double u){
    const double H0=0.5,H=folded_amplitude(model,H0,R0,SRcut),A=0,B=0;
    const double r=u*R0,h=1e-7;
    Vec3d dp{r,0,0},f;
    evalOwn(model,dp,f,H,R0,A,B,SRcut);
    const double fd=(refEnergy(model,r+h,H0,R0,A,B,SRcut)-refEnergy(model,r-h,H0,R0,A,B,SRcut))/(2*h);
    const double rel=fabs(fd-f.x)/(fabs(f.x)+1e-300);
    printf("SAT_DERIVATIVE SR%i u=%.17g r=%.17g Fan=%.17e FfdRef=%.17e relDiff=%.17e\n",model,u,r,f.x,fd,rel);
}

void edge_saturation(){
    printf("\n===== EDGE: saturated exponential branches =====\n");
    printf("SAT_CONSTANTS exp(233)=%.17g UPEXP3_LIMIT=%.17g difference=%.17e ratio=%.17g\n",exp(233.0),UPEXP3_LIMIT,UPEXP3_LIMIT-exp(233.0),UPEXP3_LIMIT/exp(233.0));
    struct SatCase{int model; double R0; double u;};
    const SatCase cases[]={{1,1e-3,699.999},{1,1e-3,700.0},{1,1e-3,700.001},{2,1e-2,26.4575131106459},{2,1e-2,26.4575131106461},{3,5e-3,232.999999999},{3,5e-3,233.0},{3,5e-3,233.000000001},{9,5e-3,232.999999999},{9,5e-3,233.0},{9,5e-3,233.000000001}};
    for(const SatCase& sc: cases){
        const double r=sc.u*sc.R0,H0=0.5,H=folded_amplitude(sc.model,H0,sc.R0,SRcut);
        Vec3d dp{r,0,0},f;
        const double Eown=evalOwn(sc.model,dp,f,H,sc.R0,0,0,SRcut);
        const double Eref=refEnergy(sc.model,r,H0,sc.R0,0,0,SRcut);
        printf("SAT_CASE SR%i u=%.17g r=%.17g Eref=%.17e Eown=%.17e absDiff=%.17e Fx=%.17e\n",sc.model,sc.u,r,Eref,Eown,fabs(Eown-Eref),f.x);
    }
    sat_derivative_check(3,5e-3,232.9);
    sat_derivative_check(3,5e-3,233.1);
    sat_derivative_check(9,5e-3,232.9);
    sat_derivative_check(9,5e-3,233.1);
}

void write_radial_scan(){
    printf("\n===== ARTIFACT: radial scan =====\n");
    FILE* file=fopen("out_a1/sr_radial_scan.dat","w");
    REQUIRE(file!=0,"cannot open out_a1/sr_radial_scan.dat for writing");
    fprintf(file,"# model r E Fx Fy Fz\n");
    const int n=500;
    for(int model=1;model<=9;model++){
        const double H0=0.5,R0=0.6,A=1.0,B=0.5;
        const double H=folded_amplitude(model,H0,R0,SRcut);
        for(int i=0;i<n;i++){
            const double r=1e-4+(2.0-1e-4)*i/(n-1.0);
            Vec3d dp{r,0,0},f;
            const double E=evalOwn(model,dp,f,H,R0,A,B,SRcut);
            fprintf(file,"%i %.12e %.12e %.12e %.12e %.12e\n",model,r,E,f.x,f.y,f.z);
        }
    }
    fclose(file);
    printf("WROTE out_a1/sr_radial_scan.dat rows=%i columns=model,r,E,Fx,Fy,Fz base H=0.5 R0=0.6 SR4 A=1.0 B=0.5 SRcut=1.5 direction=+x\n",n*9);
}

template<typename F>
double bench_eval(const std::vector<Vec3d>& dps,int nrep,F eval,double& checksum){
    double acc=0.0;
    for(const Vec3d& dp: dps){ Vec3d f; acc+=eval(dp,f); } // cache warmup
    acc=0.0;
    const auto t0=std::chrono::steady_clock::now();
    for(int irep=0;irep<nrep;irep++){
        for(const Vec3d& dp: dps){
            Vec3d f;
            const double E=eval(dp,f);
            acc+=E+1e-30*f.x+1e-60*f.y+1e-90*f.z;
        }
    }
    const auto t1=std::chrono::steady_clock::now();
    checksum=acc;
    return std::chrono::duration<double>(t1-t0).count();
}

void benchmark_evaluators(){
    printf("\n===== BENCHMARK: scalar CPU energy+force evaluators =====\n");
    const int n=200000,nrep=20;
    std::vector<Vec3d> dps(n);
    for(int i=0;i<n;i++){
        const double z=-1.0+2.0*(i%1999)/1998.0;
        const double phi=0.37*i;
        const double s=sqrt(1.0-z*z);
        const double r=0.02+1.47*((i*37)%1000)/999.0;
        dps[i].set(r*s*cos(phi),r*s*sin(phi),r*z);
    }
    const double H0=0.5,R0=0.6,A=1.0,B=0.5;
    const double H5=folded_amplitude(5,H0,R0,SRcut),H8=folded_amplitude(8,H0,R0,SRcut);
    FILE* file=fopen("out_a1/sr_benchmark.dat","w");
    REQUIRE(file!=0,"cannot open out_a1/sr_benchmark.dat for writing");
    fprintf(file,"# model neval seconds ns_per_eval Meval_per_s checksum\n");
    const long long neval=(long long)n*nrep;
    for(int model=1;model<=9;model++){
        double checksum=0.0,sec=0.0;
        switch(model){
            case 1: sec=bench_eval(dps,nrep,[&](const Vec3d& dp,Vec3d& f){return getSR1_EF(dp,f,H0,R0,SRcut);},checksum); break;
            case 2: sec=bench_eval(dps,nrep,[&](const Vec3d& dp,Vec3d& f){return getSR2_EF(dp,f,H0,R0,SRcut);},checksum); break;
            case 3: sec=bench_eval(dps,nrep,[&](const Vec3d& dp,Vec3d& f){return getSR3_EF(dp,f,H0,R0,SRcut);},checksum); break;
            case 4: sec=bench_eval(dps,nrep,[&](const Vec3d& dp,Vec3d& f){return getSR4_EF(dp,f,A,B,SRcut);},checksum); break;
            case 5: sec=bench_eval(dps,nrep,[&](const Vec3d& dp,Vec3d& f){return getSR5_EF(dp,f,H5,R0,SRcut);},checksum); break;
            case 6: sec=bench_eval(dps,nrep,[&](const Vec3d& dp,Vec3d& f){return getSR6_EF(dp,f,H0,R0,SRcut);},checksum); break;
            case 7: sec=bench_eval(dps,nrep,[&](const Vec3d& dp,Vec3d& f){return getSR7_EF(dp,f,H0,R0,SRcut);},checksum); break;
            case 8: sec=bench_eval(dps,nrep,[&](const Vec3d& dp,Vec3d& f){return getSR8_EF(dp,f,H8,R0,SRcut);},checksum); break;
            case 9: sec=bench_eval(dps,nrep,[&](const Vec3d& dp,Vec3d& f){return getSR9_EF(dp,f,H0,R0,SRcut);},checksum); break;
        }
        const double ns=sec*1e9/neval,mups=neval/sec/1e6;
        printf("BENCHMARK model=%i neval=%lld seconds=%.6f ns_per_eval=%.3f Meval_per_s=%.3f checksum=%.17e\n",model,neval,sec,ns,mups,checksum);
        fprintf(file,"%i %lld %.9e %.9e %.9e %.17e\n",model,neval,sec,ns,mups,checksum);
    }
    fclose(file);
    printf("WROTE out_a1/sr_benchmark.dat rows=9 note=single-thread scalar double throughput including loop and checksum consumption\n");
}

void edge_tests(){
    edge_cutoff();
    edge_origin();
    edge_sr6_join();
    edge_normals();
    edge_saturation();
}

int overlap_fail_mode(int model){
    if(model!=1&&model!=5&&model!=8){ printf("ERROR --overlap-fail supports cusp models 1,5,8; got %i\n",model); return 2; }
    const double H0=0.5,R0=0.8,H=folded_amplitude(model,H0,R0,SRcut);
    Vec3d dp{0,0,0},f;
    printf("OVERLAP_FAIL_TEST model=%i calling evaluator at exact overlap with nonzero amplitude; loud failure expected\n",model);
    evalOwn(model,dp,f,H,R0,0,0,SRcut);
    printf("ERROR overlap failure did not trigger for model=%i\n",model);
    return 2;
}

int main(int argc,char** argv){
    setvbuf(stdout,NULL,_IONBF,0);
    if(argc>1){
        if(strcmp(argv[1],"--overlap-fail")==0&&argc>2) return overlap_fail_mode(atoi(argv[2]));
        if(strcmp(argv[1],"--check-params")==0){ printf("CHECKSRPARAMS_TEST calling checkSRparams(5,H=0.5,R0=1.6,SRcut=1.5); loud failure expected\n"); checkSRparams(5,0.5,1.6,1.5); printf("ERROR checkSRparams rejection did not trigger\n"); return 2; }
    }
    printf("test_sr_cpu START revision: FitREQH oracle 34bc2664ac547926759403f627cc0b829b711adb; reference path: direct pinned FitREQ_PN.h include\n");
    make_dirs();
    validate_params();
    int nfail[1]={0};
    scan_energy_parity(nfail);
    scan_force_fd(nfail);
    edge_tests();
    write_radial_scan();
    benchmark_evaluators();
    if(nfail[0]){ printf("test_sr_cpu RESULT FAIL nfail=%i\n",nfail[0]); return 1; }
    printf("test_sr_cpu RESULT PASS all acceptance gates satisfied\n");
    return 0;
}
