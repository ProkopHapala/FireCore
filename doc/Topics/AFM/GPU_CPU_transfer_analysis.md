# GPU-CPU Transfer Bottleneck Analysis

## Current AFM Pipeline Data Flow

### 1. Density Projection (Grid_dftb.py:project_density_dense)
**Current:**
- Uses GPU kernel `project_density_dense` ✓
- Downloads result to CPU: `cl.enqueue_copy(self.queue, res, self.dproj_out_buff)` (line 1211)
- Returns numpy array to CPU

**Issue:** Unnecessary GPU→CPU transfer

**Optimization:** Keep density on GPU buffer, pass buffer handle to next stage

---

### 2. Poisson Equation (AFM.py:fft_poisson)
**Current:**
- Uses numpy FFT on CPU: `np.fft.fftn(rho)` (line 921)
- All computation on CPU

**Issue:** Should use GPU FFT (pyfft/gpyFFT)

**Optimization:** Port to GPU FFT, keep V_ES on GPU

---

### 3. Pauli Convolution (AFM.py:compute_pauli_overlap)
**Current:**
- Uses numpy FFT on CPU: `np.fft.fftn(rho_grid)` (line 1333)
- All computation on CPU

**Issue:** Should use GPU FFT

**Optimization:** Port to GPU FFT, keep E_pauli on GPU

---

### 4. Dispersion (AFM.py:compute_dispersion_grid_cl)
**Current:**
- Uses GPU kernel `evalDispersion_toImg` ✓
- Downloads result to CPU: `cl.enqueue_copy(self.queue, E_vdw_cl, img_disp, ...)` (line 596)
- Returns numpy array to CPU

**Issue:** Unnecessary GPU→CPU transfer

**Optimization:** Keep E_vdw on GPU buffer

---

### 5. Gradient (AFM.py:compute_gradient_cl)
**Current:**
- Takes numpy array as input (already on CPU)
- Uploads to GPU: `self.toGPU_(self.img_E_in, E_cl)` (line 646)
- Computes gradient on GPU ✓
- Downloads result: `grads = self.fft_grad_buf.get()` (line 655)
- Returns numpy array to CPU

**Issue:** CPU→GPU→CPU roundtrip

**Optimization:** Accept GPU buffer handle directly, keep gradient on GPU

---

### 6. Interpolation & Relaxation (AFM.py:pp_relax_2d)
**Current:**
- Uses scipy interpolation on CPU: `map_coordinates` (line 1279)
- Relaxation loop on CPU
- GPU kernels exist: `relaxPoints`, `relaxStrokes` in relax.cl but NOT USED

**Issue:** Entire relaxation on CPU instead of GPU

**Optimization:** Use GPU kernels for interpolation and relaxation

---

## GPU Kernels Available But Not Used

### relax.cl Kernels

**relaxPoints (line 305):**
```c
__kernel void relaxPoints(
    __read_only image3d_t  imgIn,
    __global  float4*      points,
    __global  float4*      FEs,
    float4 stiffness,
    float4 dpos0,
    float4 relax_params
)
```
- Interpolates forces from 3D image using `read_imagef` with sampler
- Performs relaxation loop on GPU
- Returns relaxed forces at probe positions

**relaxStrokes (line 342):**
```c
__kernel void relaxStrokes(
    __read_only image3d_t  imgIn,
    __global  float4*      points,
    __global  float4*      FEs,
    float4 dinvA,
    float4 dinvB,
    float4 dinvC,
    float4 dTip,
    float4 stiffness,
    float4 dpos0,
    float4 relax_params,
    int nz
)
```
- Similar to relaxPoints but with grid interpolation
- Handles multiple heights (nz)
- Uses custom trilinear interpolation `interpFE`

**interpFE (line 100):**
```c
float4 interpFE(float3 pos, float3 dinvA, float3 dinvB, float3 dinvC, __read_only image3d_t imgIn)
```
- Trilinear interpolation using OpenCL image sampler
- Much faster than scipy interpolation

---

## Key Bottlenecks Summary

### GPU→CPU Transfers (Unnecessary Downloads)
1. **Density projection result** (Grid_dftb.py:1211)
2. **Dispersion result** (AFM.py:596)
3. **Gradient result** (AFM.py:655)

### CPU→GPU Transfers (Unnecessary Uploads)
1. **Gradient input** (AFM.py:646) - data already on GPU from previous step

### CPU Computations (Should Be GPU)
1. **Poisson FFT** (AFM.py:918-928)
2. **Pauli convolution FFT** (AFM.py:1332-1334)
3. **Interpolation** (AFM.py:1279) - scipy.map_coordinates
4. **Relaxation loop** (AFM.py:1295-1299) - entirely on CPU

---

## Proposed GPU-Only Pipeline

### Data Flow (No CPU Transfers)

```
1. Density projection (GPU)
   → Keep on GPU buffer

2. Poisson equation (GPU FFT)
   → Keep V_ES on GPU buffer

3. Pauli convolution (GPU FFT)
   → Keep E_pauli on GPU buffer

4. Dispersion (GPU kernel)
   → Keep E_vdw on GPU buffer

5. Sum energies (GPU kernel or simple buffer op)
   → Keep E_total on GPU buffer

6. Gradient (GPU kernel)
   → Keep gradient on GPU buffer

7. Convert gradient to 3D image (GPU kernel)
   → Keep force field as GPU image

8. Interpolation & relaxation (GPU kernel: relaxStrokes)
   → Keep results on GPU

9. Download final results (only for output/diagnostics)
```

---

## Implementation Strategy

### Phase 1: Keep Intermediate Results on GPU

**File: AFM.py**

1. Modify `compute_gradient_cl` to accept GPU buffer handle instead of numpy array
2. Add option to keep gradient on GPU (return buffer handle instead of .get())
3. Modify `compute_dispersion_grid_cl` to return GPU buffer handle option

**File: Grid_dftb.py**

1. Modify `project_density_dense` to return GPU buffer handle option
2. Add method to get density as GPU image (for interpolation)

---

### Phase 2: Port FFT Operations to GPU

**File: AFM.py**

1. Replace `fft_poisson` with GPU FFT (pyfft/gpyFFT)
2. Replace `compute_pauli_overlap` with GPU FFT
3. Keep results on GPU buffers

---

### Phase 3: Use GPU Relaxation Kernels

**File: AFM.py**

1. Add wrapper for `relaxPoints` kernel
2. Add wrapper for `relaxStrokes` kernel
3. Replace `pp_relax_2d` with GPU relaxation
4. Pass gradient as GPU image to relaxation kernel

**File: AFM_utils.py**

1. Modify `compose_and_relax_total` to use GPU relaxation
2. Remove scipy interpolation

---

## Buffer Management

### Persistent GPU Buffers Needed

1. **Density buffer** (rho_grid)
2. **Electrostatic potential buffer** (V_ES)
3. **Pauli energy buffer** (E_pauli)
4. **Dispersion energy buffer** (E_vdw)
5. **Total energy buffer** (E_total)
6. **Gradient buffer** (grads_total)
7. **Force field image** (F_total as 3D image)
8. **Probe positions buffer** (scan_xs, scan_ys, heights)
9. **Relaxed forces buffer** (FEs_relax)
10. **Tip displacement buffer** (tip_disp)

### Buffer Handle Passing Pattern

Instead of:
```python
E_vdw = afm.compute_dispersion_grid(...)  # Returns numpy array (GPU→CPU)
grads = afm.compute_gradient_cl(E_vdw)   # Uploads to GPU (CPU→GPU)
```

Use:
```python
buf_E_vdw = afm.compute_dispersion_grid(..., return_buffer=True)  # Returns GPU buffer handle
buf_grads = afm.compute_gradient_cl(buf_E_vdw)  # Accepts GPU buffer, returns GPU buffer
```

---

## Expected Performance Gains

### Eliminated Transfers
- 3 GPU→CPU downloads (density, dispersion, gradient)
- 1 CPU→GPU upload (gradient input)
- **Estimated savings:** ~50-100ms per transfer (depends on grid size)

### GPU vs CPU FFT
- CPU FFT: ~100-200ms for 176×168×144 grid
- GPU FFT: ~10-20ms
- **Speedup:** 10-20x
- **Estimated savings:** ~100-200ms

### GPU vs CPU Interpolation
- CPU scipy interpolation: ~50-100ms per relaxation step
- GPU image sampler: ~5-10ms per relaxation step
- **Speedup:** 10-20x
- **Estimated savings:** ~200-500ms (for 50 relaxation steps)

### Total Estimated Savings
- **Before:** ~8.7s (large system)
- **After GPU-only pipeline:** ~1-2s
- **Speedup:** 4-8x

---

## Files to Modify

1. **AFM.py**
   - Add GPU buffer handle variants of functions
   - Add GPU relaxation wrappers
   - Port FFT to GPU

2. **Grid_dftb.py**
   - Add GPU buffer handle return option
   - Add GPU image conversion

3. **AFM_utils.py**
   - Modify pipeline to use GPU buffer handles
   - Replace CPU relaxation with GPU relaxation

4. **relax.cl** (no changes needed, kernels already exist)
