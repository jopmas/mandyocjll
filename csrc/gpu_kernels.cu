// CUDA kernels of mandyocjll (optional): built by csrc/build.jl when nvcc is found and PETSc has CUDA, used with
// -dm_vec_type cuda. Plain CUDA runtime, no PETSc headers: Julia passes the pointers (device memory allocated here)
// and hands the device arrays to PETSc (MatSetValuesCOO accepts device pointers).
#include <cuda_runtime.h>

extern "C" {

int mandyoc_gpu_alloc(void **p, size_t bytes) { return (int)cudaMalloc(p, bytes); }
int mandyoc_gpu_free(void *p) { return (int)cudaFree(p); }
int mandyoc_gpu_to_device(void *dst, const void *src, size_t bytes) {
    return (int)cudaMemcpy(dst, src, bytes, cudaMemcpyHostToDevice);
}
int mandyoc_gpu_to_host(void *dst, const void *src, size_t bytes) {
    return (int)cudaMemcpy(dst, src, bytes, cudaMemcpyDeviceToHost);
}

}

// Values of the 24 x 24 element blocks of the 3D velocity matrix, in the order of set_coo_pattern3! (element q,
// row a, column b at 576q + 24a + b): visc[q] * Ke[size[q]][a][b] on the free rows (bit a of free[q]), 0 on the
// fixed ones, plus, on the diagonal of the vertical components (a % 3 == 2), the FSSA term and, on the four lower nodes
// (a < 12), the spring of the Winkler foundation (0 above the first layer of elements).
__global__ void coo_values3_kernel(const double *__restrict__ ke, const int *__restrict__ size,
    const unsigned *__restrict__ free, const double *__restrict__ visc, const double *__restrict__ fssa,
    const double *__restrict__ spring, double *__restrict__ vals, long long nel)
{
    long long t = blockIdx.x * (long long)blockDim.x + threadIdx.x;
    if (t >= 576 * nel) return;
    long long q = t / 576;
    int r = (int)(t - 576 * q), a = r / 24, b = r - 24 * a;
    double v = 0.0;
    if ((free[q] >> a) & 1u) {
        v = visc[q] * ke[576 * (long long)size[q] + r];
        if (a == b && a % 3 == 2) v += fssa[q] + (a < 12 ? spring[q] : 0.0);
    }
    vals[t] = v;
}

// The name changed with the arguments: a library built before the spring stops with an error instead of ignoring it.
extern "C" int mandyoc_gpu_coo_values3_spring(const double *ke, const int *size, const unsigned *free, const double *visc,
    const double *fssa, const double *spring, double *vals, long long nel)
{
    if (nel <= 0) return 0;
    const int threads = 256;
    long long blocks = (576 * nel + threads - 1) / threads;
    coo_values3_kernel<<<(unsigned)blocks, threads>>>(ke, size, free, visc, fssa, spring, vals, nel);
    cudaError_t e = cudaGetLastError();
    if (e != cudaSuccess) return (int)e;
    return (int)cudaDeviceSynchronize();
}
