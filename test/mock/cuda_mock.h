// The part of CUDA that the .cu files of csrc use, on the CPU: a kernel runs one thread after the other and "device" memory is
// host memory, but separate, so a missing copy between the two gives wrong results here too. Built by test/mock/build.jl.
#pragma once
#include <cstdlib>
#include <cstring>

typedef int cudaError_t;
enum { cudaSuccess = 0, cudaMemcpyHostToDevice, cudaMemcpyDeviceToDevice, cudaMemcpyDeviceToHost };
static inline const char *cudaGetErrorString(cudaError_t) { return "mock"; }
static inline cudaError_t cudaGetLastError() { return 0; }
static inline cudaError_t cudaDeviceSynchronize() { return 0; }
static inline cudaError_t cudaMalloc(void **p, size_t n) { *p = malloc(n); return *p == NULL; }
static inline cudaError_t cudaFree(void *p) { free(p); return 0; }
static inline cudaError_t cudaMemcpy(void *d, const void *s, size_t n, int) { memcpy(d, s, n); return 0; }

static inline cudaError_t cudaMemset(void *d, int v, size_t n) { memset(d, v, n); return 0; }
template <typename T, typename U> static inline void atomicAdd(T *p, U v) { *p += v; }
template <typename T> static inline void atomicMin(T *p, T v) { if (v < *p) *p = v; }
static inline long long __double_as_longlong(double x) { long long i; memcpy(&i, &x, 8); return i; }

#define __global__ static
#define __device__
#define __restrict__
struct MockIndex { int x; };
static MockIndex blockIdx, blockDim, threadIdx;            // the kernel runs one thread after the other
#define LAUNCH(kernel, blocks, threads, ...) \
    for (blockDim.x = threads, blockIdx.x = 0; blockIdx.x < (blocks); blockIdx.x++) \
        for (threadIdx.x = 0; threadIdx.x < (threads); threadIdx.x++) kernel(__VA_ARGS__)
