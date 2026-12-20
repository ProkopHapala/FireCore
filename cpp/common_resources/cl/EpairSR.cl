// EpairSR.cl — FitREQ_PN short-range radial evaluators SR1..SR9, OpenCL float32.
// Provenance: formulas transcribed from doc/DevNotes/Hbond_epair_implementation_review.md §1.3
// (FitREQH reference 34bc2664ac547926759403f627cc0b829b711adb).
//
// Composition contract for PN consumers (A7/A8/A9):
//   1) concatenate this file BEFORE the consumer kernel source, byte-for-byte;
//   2) compile with -DSR_EVAL=getSR<k>_EF (production v1: -DSR_EVAL=getSR4_EF);
//   3) call exactly `SR_EVAL( dp, A, B, iSRcut2 )` for SR4, or `SR_EVAL( dp, H, R0, iSRcut2 )` for SR1..SR9 except SR4.
// Here dp=rj-ri, iSRcut2=1/SRcut^2, and the return value is `(F_i.xyz,E)` with F_i=dp*(dE/dr)/r.
// The operational cutoff is x=r*sqrt(iSRcut2); evaluators return exact zeros at x>=1 (SR4: q=dot(dp,dp)*iSRcut2>=1).
// SR4 is the m=n=2 polynomial specialization: no sqrt, pow, damping, or model switch.
//
// SR5/SR8 normalization is NOT computed here: pass H already folded as H/M5 or H/M8, with M computed once in float64 by the host.
// Host setup must reject non-finite parameters, SRcut<=0, R0<=0, and R0>=SRcut for SR5/SR6/SR8. Device invalid-domain results are NaN evidence.
// Cusp policy at exact overlap: SR1/SR5/SR8 return NaN Cartesian force and the finite radial energy for nonzero H; H==0 returns exact zeros.
// SR2/SR3/SR4/SR6/SR7/SR9 have zero Cartesian force at exact overlap. This is the only device-side domain error channel because OpenCL cannot raise host exceptions.

inline float4 sr_zero_EF(){ return (float4)(0.0f, 0.0f, 0.0f, 0.0f); }

inline float4 sr_make_EF( float3 f, float E ){ return (float4)(f.x, f.y, f.z, E); }

inline float4 sr_nan_EF(){
    const float qnan = nan(0u);
    return (float4)(qnan, qnan, qnan, qnan);
}

inline float4 sr_cusp_origin_EF( float H, float E ){
    if( H == 0.0f ) return sr_zero_EF();
    const float qnan = nan(0u);
    return (float4)(qnan, qnan, qnan, E);
}

inline float4 getSR1_EF( float3 dp, float H, float R0, float iSRcut2 ){
    if( !(iSRcut2 > 0.0f) || !(R0 > 0.0f) ) return sr_nan_EF();
    const float r2   = dot(dp,dp);
    const float r    = sqrt(r2);
    const float irc  = sqrt(iSRcut2);
    const float x    = r*irc;
    if( x >= 1.0f ) return sr_zero_EF();
    if( H == 0.0f ) return sr_zero_EF();
    const float u    = r/R0;
    const float ex   = exp(-u);              // float32 underflow documents the saturated branch; see validation report
    const float iact = (u <= 700.0f) ? 1.0f : 0.0f;  // reference clipping is strict outside +-700, interior derivative at equality
    const float omx  = 1.0f - x;
    const float S    = omx*omx*(1.0f + 2.0f*x);
    const float E    = H*ex*S;
    if( r == 0.0f ) return sr_cusp_origin_EF(H,E);
    const float cof  = H*ex*( -6.0f*omx*iSRcut2 - S*iact/(R0*R0*u) );
    return sr_make_EF( dp*cof, E );
}

inline float4 getSR2_EF( float3 dp, float H, float R0, float iSRcut2 ){
    if( !(iSRcut2 > 0.0f) || !(R0 > 0.0f) ) return sr_nan_EF();
    const float r2   = dot(dp,dp);
    const float r    = sqrt(r2);
    const float irc  = sqrt(iSRcut2);
    const float x    = r*irc;
    if( x >= 1.0f ) return sr_zero_EF();
    const float u    = r/R0;
    const float u2   = u*u;
    const float ex   = exp(-u2);             // float32 underflow documents the saturated branch; see validation report
    const float iact = (u2 <= 700.0f) ? 1.0f : 0.0f;
    const float omx  = 1.0f - x;
    const float S    = omx*omx*(1.0f + 2.0f*x);
    const float E    = H*ex*S;
    const float cof  = H*ex*( -6.0f*omx*iSRcut2 - 2.0f*S*iact/(R0*R0) );
    return sr_make_EF( dp*cof, E );
}

inline float4 getSR3_EF( float3 dp, float H, float R0, float iSRcut2 ){
    if( !(iSRcut2 > 0.0f) || !(R0 > 0.0f) ) return sr_nan_EF();
    const float r2   = dot(dp,dp);
    if( r2*iSRcut2 >= 1.0f ) return sr_zero_EF();
    const float r    = sqrt(r2);             // exact 0.5-ULP sqrt preserves exact cutoff boundary x>=1.0f for all SRcut
    const float irc  = sqrt(iSRcut2);
    const float x    = r*irc;
    if( x >= 1.0f ) return sr_zero_EF();
    const float ir   = (r2 > 0.0f) ? rsqrt(r2) : 0.0f;
    const float iR0  = 1.0f/R0;
    const float u    = r*iR0;
    // IEEE float32 exp(-u) underflows to exact 0.0f by u~89 (no dead u<=233 branch needed).
    const float v    = exp(-u);
    const float v2   = v*v;
    const float inv1 = 1.0f/(1.0f + v2);
    const float P    = 2.0f*v*inv1;
    const float T    = (1.0f - v2)*inv1;
    const float omx  = 1.0f - x;
    const float S    = omx*omx*(1.0f + 2.0f*x);
    const float E    = H*P*S;
    // (T/u)/(R0*R0) = T*iR0/r = T*iR0*ir for u>=1e-4; eliminates both /u and /(R0*R0) divisions
    const float tu_iR02 = (u < 1.0e-4f) ? ((1.0f - u*u*(1.0f/3.0f))*(iR0*iR0)) : (T*iR0*ir);
    const float cof  = H*P*( -6.0f*omx*iSRcut2 - S*tu_iR02 );
    return sr_make_EF( dp*cof, E );
}

inline float4 getSR4_EF( float3 dp, float A, float B, float iSRcut2 ){
    if( !(iSRcut2 > 0.0f) ) return sr_nan_EF();
    const float q = dot(dp,dp)*iSRcut2;
    if( q >= 1.0f ) return sr_zero_EF();
    const float V   = 1.0f - q;
    const float G   = A + B*q;
    const float E   = G*V*V;
    const float cof = 2.0f*iSRcut2*V*( B*V - 2.0f*G );
    return sr_make_EF( dp*cof, E );
}

inline float4 getSR5_EF( float3 dp, float H, float R0, float iSRcut2 ){
    if( !(iSRcut2 > 0.0f) || !(R0 > 0.0f) ) return sr_nan_EF();
    const float r2   = dot(dp,dp);
    const float r    = sqrt(r2);
    const float irc  = sqrt(iSRcut2);
    const float x    = r*irc;
    const float a    = R0*irc;
    if( a >= 1.0f ) return sr_nan_EF();
    if( x >= 1.0f ) return sr_zero_EF();
    if( H == 0.0f ) return sr_zero_EF();
    const float D    = 1.0f - x;
    const float W    = 1.0f - a + 16.0f*a*x*x;
    const float E    = H*D*D*W;              // H is already divided by host-computed M5
    if( r == 0.0f ) return sr_cusp_origin_EF(H,E);
    const float num  = 32.0f*a*x*D - 2.0f*W;
    const float cof  = H*D*num*iSRcut2/x;    // finite nonzero radial slope at r=0 => cusp, handled above
    return sr_make_EF( dp*cof, E );
}

inline float4 getSR6_EF( float3 dp, float H, float R0, float iSRcut2 ){
    if( !(iSRcut2 > 0.0f) || !(R0 > 0.0f) ) return sr_nan_EF();
    const float r2   = dot(dp,dp);
    const float r    = sqrt(r2);
    const float irc  = sqrt(iSRcut2);
    const float x    = r*irc;
    const float c    = 1.0f/irc;
    if( R0 >= c ) return sr_nan_EF();
    if( x >= 1.0f ) return sr_zero_EF();
    float s, dt;  // s=1-t; using the smootherstep symmetry 1-q(t)=q(1-t) avoids catastrophic cancellation near both zero-energy endpoints
    if( r < R0 ){ s = r/R0;             dt = -1.0f/R0;      }
    else        { s = (c - r)/(c - R0); dt =  1.0f/(c - R0); }
    const float t   = 1.0f - s;
    const float s2  = s*s;
    const float E   = H*s2*s*((6.0f*s - 15.0f)*s + 10.0f);  // H*q(s), algebraically identical to review SR6 energy
    if( r == 0.0f ) return sr_make_EF( dp*0.0f, E );
    const float dEdr = -30.0f*H*t*t*s2*dt;
    return sr_make_EF( dp*(dEdr/r), E );
}

inline float4 getSR7_EF( float3 dp, float H, float R0, float iSRcut2 ){
    if( !(iSRcut2 > 0.0f) || !(R0 > 0.0f) ) return sr_nan_EF();
    const float r2   = dot(dp,dp);
    const float r    = sqrt(r2);
    const float irc  = sqrt(iSRcut2);
    const float x    = r*irc;
    if( x >= 1.0f ) return sr_zero_EF();
    const float u    = r/R0;
    const float L    = 1.0f + u*u;
    const float omx  = 1.0f - x;
    const float S    = omx*omx*(1.0f + 2.0f*x);
    const float E    = H*S/L;
    const float cof  = H*( -6.0f*omx*iSRcut2/L - 2.0f*S/(R0*R0*L*L) );
    return sr_make_EF( dp*cof, E );
}

inline float4 getSR8_EF( float3 dp, float H, float R0, float iSRcut2 ){
    if( !(iSRcut2 > 0.0f) || !(R0 > 0.0f) ) return sr_nan_EF();
    const float r2   = dot(dp,dp);
    const float r    = sqrt(r2);
    const float irc  = sqrt(iSRcut2);
    const float x    = r*irc;
    const float a    = R0*irc;
    if( a >= 1.0f ) return sr_nan_EF();
    if( x >= 1.0f ) return sr_zero_EF();
    if( H == 0.0f ) return sr_zero_EF();
    const float v    = x - a;
    const float P    = 1.0f - v*v;
    const float D    = 1.0f - x;
    const float E    = H*P*P*D*D;            // H is already divided by host-computed M8
    if( r == 0.0f ) return sr_cusp_origin_EF(H,E);
    const float num  = 2.0f*v*D + P;
    const float cof  = -2.0f*H*P*D*num*iSRcut2/x;  // finite nonzero radial slope at r=0 => cusp, handled above
    return sr_make_EF( dp*cof, E );
}

inline float4 getSR9_EF( float3 dp, float H, float R0, float iSRcut2 ){
    return getSR3_EF( dp, H, R0, iSRcut2 );  // reference SR9 is the same radial law as SR3
}
