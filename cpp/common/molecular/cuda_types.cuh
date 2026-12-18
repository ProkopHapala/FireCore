#ifndef CUDA_TYPES_CUH
#define CUDA_TYPES_CUH

#include <vector_types.h>  // CUDA vector types

// Shared types between host and device
struct Mat3 {
    float4 a;
    float4 b;
    float4 c;
};

#endif  // CUDA_TYPES_CUH
