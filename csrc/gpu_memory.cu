// Memory of the GPU, for the Julia code (src/matrix_free.jl, src/gpu_particles.jl).
#ifdef MANDYOC_CUDA_MOCK
#include "cuda_mock.h"
#else
#include <cuda_runtime.h>
#endif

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
