
## Task

I implemented Ewald Sumation to evaluate the electrostatic potential of surface (slab) both using CPU (C++, FFTW3 library ) and on GPU (pyOpenCL, clFFT library wrapped by gpyfft). The results match except it seems that GPU result is shifted by 3 voxels in z-direction.
I suspect this is because of 3 pixels which are used to project atoms (charges) to the grid. Read the implementation of `projectAtomsOnGrid_quintic_pbc()` and try to figure out why this is happening.

## C++ implementation of project_atom_on_grid_quintic_pbc()

```C++

void make_inds_pbc_5(const int n, Vec6i* iqs) {
    iqs[0] = {0, 1,   2,   3,   4,   5  };
    iqs[1] = {0, 1,   2,   3,   4,   5-n};
    iqs[2] = {0, 1,   2,   3,   4-n, 5-n};
    iqs[3] = {0, 1,   2,   3-n, 4-n, 5-n};
    iqs[4] = {0, 1,   2-n, 3-n, 4-n, 5-n};
    iqs[5] = {0, 1-n, 2-n, 3-n, 4-n, 5-n};
}

inline Vec6i choose_inds_pbc_5(const int i, const int n, const Vec6i* iqs) {
    if (i >= (n - 5)) [[unlikely]] {
        const int ii = i+6-n;
        //return iqs[i+6-n];
        const Vec6i& d = iqs[ii];
        return Vec6i{ i+d.a, i+d.b, i+d.c, i+d.d, i+d.e, i+d.f }   ; 
    }
    return Vec6i{ i, i+1, i+2, i+3, i+4, i+5 };
}

inline int modulo( const int i, const int m ){
    int result = i % m;
    if (result < 0) {
        result += m;
    }
    return result;
}

template<typename T>
constexpr Vec6T<T> basis5(T t){
    constexpr T inv6 = 1./6.;
    const T t2 = t*t;
    const T t3 = t2*t;
    const T t4 = t2*t2;
    const T t5 = t3*t2;
    return Vec6T<T>{                                                  
        -0.008333333333333333*t5  +0.041666666666666666*t4  -0.08333333333333333*t3 +0.08333333333333333*t2  -0.041666666666666666*t   +0.008333333333333333,
         0.041666666666666666*t5  -0.166666666666666666*t4  +0.16666666666666666*t3 +0.16666666666666666*t2  -0.416666666666666666*t   +0.216666666666666666,        
        -0.083333333333333333*t5  +0.250000000000000000*t4                          -0.50000000000000000*t2                            +0.550000000000000000,  
         0.083333333333333333*t5  -0.166666666666666666*t4  -0.16666666666666666*t3 +0.16666666666666666*t2  +0.416666666666666666*t   +0.216666666666666666,
        -0.041666666666666666*t5  +0.041666666666666666*t4  +0.08333333333333333*t3 +0.08333333333333333*t2  +0.041666666666666666*t   +0.008333333333333333, 
         0.008333333333333333*t5
    };
}

double project_atom_on_grid_quintic_pbc(const Vec3d pi, const double qi, double* dens) const {
    // Convert atomic position to grid position
    const Vec3d gp = diCell.dot(pi - pos0);
    int ix = (int) gp.x;    if(gp.x<0) ix--;
    int iy = (int) gp.y;    if(gp.y<0) iy--;
    int iz = (int) gp.z;    if(gp.z<0) iz--;
    const double tx = gp.x - ix;
    const double ty = gp.y - iy;
    const double tz = gp.z - iz;

    // Calculate the quintic B-spline weights
    const Vec6d bx = Bspline::basis5(tx);
    const Vec6d by = Bspline::basis5(ty);
    const Vec6d bz = Bspline::basis5(tz);

    // Retrieve the number of grid points in each direction
    const int nxy = n.x * n.y;

    // Pre-calculate periodic boundary condition indices for each dimension
    ix=modulo(ix-2,n.x); const Vec6i xqs = choose_inds_pbc_5(ix, n.x, xqs_o5 );  // Assuming you pre-calculate xqs, yqs, zqs
    iy=modulo(iy-2,n.y); const Vec6i yqs = choose_inds_pbc_5(iy, n.y, yqs_o5 );
    iz=modulo(iz-2,n.z); const Vec6i zqs = choose_inds_pbc_5(iz, n.z, zqs_o5 );

    // Loop over the B-spline grid contributions
    double Qsum=0;
    for (int dz = 0; dz < 6; dz++) {
        const int gz = zqs.array[dz];
        const int iiz = gz * nxy;
        for (int dy = 0; dy < 6; dy++) {
            const int gy = yqs.array[dy];
            const int iiy = iiz + gy * n.x;
            const double qbyz = qi * by.array[dy] * bz.array[dz];
            for (int dx = 0; dx < 6; dx++) {
                const int gx = xqs.array[dx];
                const int ig = gx + iiy;
                double qi = qbyz * bx.array[dx];
                dens[ig] += qi;
                Qsum += qi;
            }
        }
    }
    return Qsum;
}
```

## OpenCL implementation of project_atom_on_grid_quintic_pbc()

```C (OpenCL)

// inline int modulo(int i, int m) {
//     int result = i % m;
//     return (result < 0) ? (result + m) : result;
// }

inline int modulo(const int i, const int m) {
    int result = i % m;
    if (result < 0) {
        result += m;
    }
    return result;
}

void Bspline_basis5(const float t, float * ws){
    const float inv6 = 1.f/6.f;
    const float t2 = t*t;
    const float t3 = t2*t;
    const float t4 = t2*t2;
    const float t5 = t3*t2;
    //return (float8){                                                  
    ws[0]=  -0.008333333333333333*t5  +0.041666666666666666*t4  -0.08333333333333333*t3 +0.08333333333333333*t2  -0.041666666666666666*t   +0.008333333333333333;
    ws[1]=   0.041666666666666666*t5  -0.166666666666666666*t4  +0.16666666666666666*t3 +0.16666666666666666*t2  -0.416666666666666666*t   +0.216666666666666666;        
    ws[2]=  -0.083333333333333333*t5  +0.250000000000000000*t4                          -0.50000000000000000*t2                            +0.550000000000000000;  
    ws[3]=   0.083333333333333333*t5  -0.166666666666666666*t4  -0.16666666666666666*t3 +0.16666666666666666*t2  +0.416666666666666666*t   +0.216666666666666666;
    ws[4]=  -0.041666666666666666*t5  +0.041666666666666666*t4  +0.08333333333333333*t3 +0.08333333333333333*t2  +0.041666666666666666*t   +0.008333333333333333; 
    ws[5]=   0.008333333333333333*t5;
    //     0.f,0.f,
    //};
}

inline void make_inds_pbc_5(const int n, const int iG, __local int inds[6]) {
    switch (iG) {
        case 0:  inds[0]=0;    inds[1]=1;    inds[2]=2;    inds[3]=3;    inds[4]=4;    inds[5]=5;    break;
        case 1:  inds[0]=0;    inds[1]=1;    inds[2]=2;    inds[3]=3;    inds[4]=4;    inds[5]=5-n;  break;
        case 2:  inds[0]=0;    inds[1]=1;    inds[2]=2;    inds[3]=3;    inds[4]=4-n;  inds[5]=5-n;  break;
        case 3:  inds[0]=0;    inds[1]=1;    inds[2]=2;    inds[3]=3-n;  inds[4]=4-n;  inds[5]=5-n;  break;
        case 4:  inds[0]=0;    inds[1]=1;    inds[2]=2-n;  inds[3]=3-n;  inds[4]=4-n;  inds[5]=5-n;  break;
        case 5:  inds[0]=0;    inds[1]=1-n;  inds[2]=2-n;  inds[3]=3-n;  inds[4]=4-n;  inds[5]=5-n;  break;
        default: inds[0]=-100; inds[1]=-100; inds[2]=-100; inds[3]=-100; inds[4]=-100; inds[5]=-100; break;
    }
}

inline void choose_inds_pbc_5(const int i, const int n, __local const int iqs[6][6], int out[6]) {
    if (i >= (n - 5)) {
        const int ii  = i+6-n;
        const int* qi = iqs[ii];
              out[0]=i+qi[0];    out[1]=i+qi[1];    out[2]=i+qi[2];    out[3]=i+qi[3];    out[4]=i+qi[4];    out[5]=i+qi[5];
    } else {  out[0]=i;          out[1]=i+1;        out[2]=i+2;        out[3]=i+3;        out[4]=i+4;        out[5]=i+5;      }
}

__kernel void project_atoms_on_grid_quintic_pbc(
    const int na,                   // 1 number of atoms
    __global const float4* atoms,   // 2 Atom positions and charges
    __global       float2* Qgrid,   // 3 Output grid (complex, in order to be compatible with poisson)
    const int4   ng,                // 4 Grid size
    const float4 g0,                // 5 Grid origin
    const float4 dg                 // 6 Grid dimensions
) {
    int       iG = get_global_id(0);
    const int iL = get_local_id(0);
    
    // Declare and initialize shared memory for periodic boundary condition indices
    __local int xqs[6][6];
    __local int yqs[6][6];
    __local int zqs[6][6];
    if      (iL<6 ) { const int i=iL;    make_inds_pbc_5(ng.x,i,xqs[i]); }
    else if (iL<12) { const int i=iL-6;  make_inds_pbc_5(ng.y,i,yqs[i]); }
    else if (iL<18) { const int i=iL-12; make_inds_pbc_5(ng.z,i,zqs[i]); }
    barrier(CLK_LOCAL_MEM_FENCE);
    if (iG >= na) return;

    // Load atom position and charge
    float4 atom = atoms[iG];
    float3 g    = (atom.xyz - g0.xyz) / dg.xyz;
    int3   gi   = (int3  ){(int)g.x,(int)g.y,(int)g.z};
    if(g.x<0) gi.x--;
    if(g.y<0) gi.y--;
    if(g.z<0) gi.z--;
    float3 t    = (float3){g.x-gi.x, g.y-gi.y, g.z-gi.z};

    // Compute weights for quintic B-spline interpolation
    float bx[6], by[6], bz[6];
    Bspline_basis5(t.x, bx);
    Bspline_basis5(t.y, by);
    Bspline_basis5(t.z, bz);

    const int nxy = ng.x * ng.y;
    
    int xq[6];
    int yq[6];
    int zq[6];
    // Pre-calculate periodic boundary condition indices for each dimension
    gi.x = modulo( gi.x-2, ng.x ); choose_inds_pbc_5(gi.x,ng.x, xqs, xq );
    gi.y = modulo( gi.y-2, ng.y ); choose_inds_pbc_5(gi.y,ng.y, yqs, yq );
    gi.z = modulo( gi.z-2, ng.z ); choose_inds_pbc_5(gi.z,ng.z, zqs, zq );

    for (int dz = 0; dz < 6; dz++) {
        const int gz    = zq[dz];
        const int iiz   = gz * nxy;
        const float qbz = atom.w * bz[dz];
        for (int dy = 0; dy < 6; dy++) {
            const int gy  = yq[dy];
            const int iiy = iiz + gy * ng.x;
            const float qbyz =  by[dy] * qbz;
            for (int dx = 0; dx < 6; dx++) {
                const int gx = xq[dx];
                const int ig = gx + iiy;
                float qi = qbyz * bx[dx];
                //Qgrid[ig].x += qi;
                Qgrid[ig] = (float2){qi,0.0f};
            }
        }
    }
    //const int ig = gi.z*nxy + gi.y*ng.x + gi.x;
    //Qgrid[ig] = (float2){gi.y*1.0f,0.0f};
}

```
