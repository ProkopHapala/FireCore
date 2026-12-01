#ifndef EpairSR_h
#define EpairSR_h

#include <cmath>
#include <cstdio>
#include <cstdlib>
#include "Vec3.h"

// FitREQ_PN short-range epair radial laws, energy in eV and Cartesian force on endpoint i in eV/Å.
// Convention: dp=rj-ri and f = dp*(dE/dr)/r. H/A/B amplitudes must already contain sEpairs and all mixing factors.
// SR5/SR8 additionally expect H with the inverse normalization already folded in: H_eff = H_mixed/getSR5_Mnorm(R0,SRcut) (respectively SR8).
// Exact overlap in cusp models SR1/SR5/SR8 exits loudly for any nonzero amplitude; zero amplitude returns exact zeros. Other models accept overlap only when the radial slope vanishes.
// checkSRparams has generic slots; for SR4 pass A in H and B in R0. SR4 has no radial scale, so R0 is then used only for finiteness validation.

constexpr double EPAIRSR_ARGEXP_LIMIT  = 700.0;
constexpr double EPAIRSR_UPEXP_LIMIT   = 1.0142320547350045e304;
constexpr double EPAIRSR_DOWNEXP_LIMIT = 9.85967654375977e-305;
constexpr double EPAIRSR_ARGEXP3_LIMIT  = 233.0;
constexpr double EPAIRSR_UPEXP3_LIMIT   = 1.531774938317012e101;
constexpr double EPAIRSR_DOWNEXP3_LIMIT = 6.52879859425664e-102;

inline double epairSR_safe_exp(double x){
    if(x> EPAIRSR_ARGEXP_LIMIT) return EPAIRSR_UPEXP_LIMIT;
    if(x< -EPAIRSR_ARGEXP_LIMIT) return EPAIRSR_DOWNEXP_LIMIT;
    return exp(x);
}
inline double epairSR_safe_exp3(double x){
    if(x> EPAIRSR_ARGEXP3_LIMIT) return EPAIRSR_UPEXP3_LIMIT;
    if(x< -EPAIRSR_ARGEXP3_LIMIT) return EPAIRSR_DOWNEXP3_LIMIT;
    return exp(x);
}

inline double epairSR_finish_EF(const Vec3d& dp, Vec3d& f, double E, double dEdr, double r, const char* name){
    if(r==0.0){
        if(dEdr!=0.0){ printf("ERROR EpairSR: %s exact overlap has undefined Cartesian force: nonzero radial slope dE/dr=%g\n", name, dEdr); exit(1); }
        f.set(0.0); return E;
    }
    const double c=dEdr/r;
    f.set(dp.x*c,dp.y*c,dp.z*c);
    return E;
}

inline double getSR5_Mnorm(double R0, double SRcut){
    const double a=R0/SRcut;
    const double crossover=1.0/(40.0*sqrt(5.0)-87.0);
    if(a<crossover) return 1.0-a;
    const double z=0.25+sqrt(6.0*a*a-2.0*a)/(8.0*a);
    const double v=1.0-z;
    return v*v*(1.0-a+16.0*a*z*z);
}

inline double getSR8_Mnorm(double R0, double SRcut){
    const double a=R0/SRcut;
    if(a<sqrt(2.0)-1.0){ const double a2=a*a; return (1.0-a2)*(1.0-a2); }
    const double z=(1.0+2.0*a-sqrt(a*a-2.0*a+4.0))/3.0;
    const double v=z-a;
    const double P=1.0-v*v;
    const double D=1.0-z;
    return P*P*D*D;
}

inline void checkSRparams(int model, double H, double R0, double SRcut){
    bool bad=false;
    if(model<1||model>9){ printf("ERROR checkSRparams: unsupported model=%i (expected 1..9)\n",model); bad=true; }
    if(!std::isfinite(H)||!std::isfinite(R0)||!std::isfinite(SRcut)){ printf("ERROR checkSRparams: non-finite parameter model=%i H=%g R0=%g SRcut=%g\n",model,H,R0,SRcut); bad=true; }
    if(SRcut<=0.0){ printf("ERROR checkSRparams: non-positive SRcut=%g model=%i\n",SRcut,model); bad=true; }
    if(model!=4 && R0<=0.0){ printf("ERROR checkSRparams: non-positive R0=%g for radial-scale model=%i\n",R0,model); bad=true; }
    if((model==5||model==6||model==8) && R0>=SRcut){ printf("ERROR checkSRparams: R0=%g must be below SRcut=%g for model=%i\n",R0,SRcut,model); bad=true; }
    if(bad) exit(1);
}

inline double getSR1_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut){
    if(H==0.0){ f.set(0.0); return 0.0; }
    const double r=dp.norm();
    if(r==0.0){ printf("ERROR EpairSR: SR1 exact overlap has undefined Cartesian force for nonzero amplitude\n"); exit(1); }
    if(r>=SRcut){ f.set(0.0); return 0.0; }
    const double x=r/SRcut;
    const double xm=1.0-x;
    const double S=xm*xm*(1.0+2.0*x);
    const double Sx=-6.0*x*(1.0-x);
    const double u=r/R0, z=-u;
    const double C=epairSR_safe_exp(z);
    const double I=(z>-EPAIRSR_ARGEXP_LIMIT&&z<EPAIRSR_ARGEXP_LIMIT)?1.0:0.0;
    const double E=H*C*S;
    const double dEdr=H*C*(Sx/SRcut-S*I/R0);
    return epairSR_finish_EF(dp,f,E,dEdr,r,"SR1");
}

inline double getSR2_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut){
    if(H==0.0){ f.set(0.0); return 0.0; }
    const double r=dp.norm();
    if(r>=SRcut){ f.set(0.0); return 0.0; }
    const double x=r/SRcut;
    const double xm=1.0-x;
    const double S=xm*xm*(1.0+2.0*x);
    const double Sx=-6.0*x*(1.0-x);
    const double u=r/R0, z=-u*u;
    const double C=epairSR_safe_exp(z);
    const double I=(z>-EPAIRSR_ARGEXP_LIMIT&&z<EPAIRSR_ARGEXP_LIMIT)?1.0:0.0;
    const double E=H*C*S;
    const double dEdr=H*C*(Sx/SRcut-2.0*u*S*I/R0);
    return epairSR_finish_EF(dp,f,E,dEdr,r,"SR2");
}

inline double getSR3_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut){
    if(H==0.0){ f.set(0.0); return 0.0; }
    const double r=dp.norm();
    if(r>=SRcut){ f.set(0.0); return 0.0; }
    const double x=r/SRcut;
    const double xm=1.0-x;
    const double S=xm*xm*(1.0+2.0*x);
    const double Sx=-6.0*x*(1.0-x);
    const double u=r/R0;
    const double p=epairSR_safe_exp3(u);
    const double ip=1.0/p;
    const double P=2.0/(p+ip);
    const double T=(p-ip)/(p+ip);
    const double I=(u>-EPAIRSR_ARGEXP3_LIMIT&&u<EPAIRSR_ARGEXP3_LIMIT)?1.0:0.0;
    const double E=H*P*S;
    const double dEdr=H*P*(Sx/SRcut-S*T*I/R0);
    return epairSR_finish_EF(dp,f,E,dEdr,r,"SR3");
}

inline double getSR4_EF(const Vec3d& dp, Vec3d& f, double A, double B, double SRcut){
    if(A==0.0&&B==0.0){ f.set(0.0); return 0.0; }
    const double c2=SRcut*SRcut;
    const double q=dp.norm2()/c2;
    if(q>=1.0){ f.set(0.0); return 0.0; }
    if(q==0.0){ f.set(0.0); return A; }
    const double v=1.0-q;
    const double E=(A+B*q)*v*v;
    const double fc=(2.0/c2)*v*(B*v-2.0*(A+B*q));
    f.set(dp.x*fc,dp.y*fc,dp.z*fc);
    return E;
}

inline double getSR5_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut){
    if(H==0.0){ f.set(0.0); return 0.0; }
    const double r=dp.norm();
    if(r==0.0){ printf("ERROR EpairSR: SR5 exact overlap has undefined Cartesian force for nonzero amplitude\n"); exit(1); }
    if(r>=SRcut){ f.set(0.0); return 0.0; }
    const double x=r/SRcut;
    const double a=R0/SRcut;
    const double xm=1.0-x;
    const double W=1.0-a+16.0*a*x*x;
    const double E=H*xm*xm*W;
    const double dEdr=H*xm*(32.0*a*x*xm-2.0*W)/SRcut;
    return epairSR_finish_EF(dp,f,E,dEdr,r,"SR5");
}

inline double getSR6_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut){
    if(H==0.0){ f.set(0.0); return 0.0; }
    const double r=dp.norm();
    if(r>=SRcut){ f.set(0.0); return 0.0; }
    double t,dt;
    if(r<R0){ t=1.0-r/R0;             dt=-1.0/R0; }
    else    { t=(r-R0)/(SRcut-R0);    dt= 1.0/(SRcut-R0); }
    const double t2=t*t, tm=1.0-t;
    const double E=H*(1.0-10.0*t*t2+15.0*t2*t2-6.0*t2*t2*t);
    const double dEdr=-30.0*H*t2*tm*tm*dt;
    return epairSR_finish_EF(dp,f,E,dEdr,r,"SR6");
}

inline double getSR7_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut){
    if(H==0.0){ f.set(0.0); return 0.0; }
    const double r=dp.norm();
    if(r>=SRcut){ f.set(0.0); return 0.0; }
    const double x=r/SRcut;
    const double xm=1.0-x;
    const double S=xm*xm*(1.0+2.0*x);
    const double Sx=-6.0*x*(1.0-x);
    const double u=r/R0;
    const double L=1.0+u*u;
    const double E=H*S/L;
    const double dEdr=H*(Sx/(SRcut*L)-2.0*u*S/(R0*L*L));
    return epairSR_finish_EF(dp,f,E,dEdr,r,"SR7");
}

inline double getSR8_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut){
    if(H==0.0){ f.set(0.0); return 0.0; }
    const double r=dp.norm();
    if(r==0.0){ printf("ERROR EpairSR: SR8 exact overlap has undefined Cartesian force for nonzero amplitude\n"); exit(1); }
    if(r>=SRcut){ f.set(0.0); return 0.0; }
    const double x=r/SRcut;
    const double a=R0/SRcut;
    const double v=x-a;
    const double P=1.0-v*v;
    const double D=1.0-x;
    const double E=H*P*P*D*D;
    const double dEdr=-2.0*H*P*D*(2.0*v*D+P)/SRcut;
    return epairSR_finish_EF(dp,f,E,dEdr,r,"SR8");
}

inline double getSR9_EF(const Vec3d& dp, Vec3d& f, double H, double R0, double SRcut){ return getSR3_EF(dp,f,H,R0,SRcut); }

#endif // EpairSR_h
