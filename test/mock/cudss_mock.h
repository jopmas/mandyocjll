// The part of CUDA and cuDSS that csrc/cudss_solver.cu uses, on the CPU (CHOLMOD for Cholesky, UMFPACK for LU), so that the
// logic of the solver can be tested without a GPU. "Device" memory is host memory. Built by test/mock/build.jl.
#pragma once
#include <petscvec.h>
#include <cholmod.h>
#include <umfpack.h>
#include <cstdlib>
#include <cstring>

typedef int cudaError_t;
enum { cudaSuccess = 0, cudaMemcpyHostToDevice, cudaMemcpyDeviceToDevice };
static inline const char *cudaGetErrorString(cudaError_t) { return "mock"; }
static inline cudaError_t cudaGetLastError() { return 0; }
static inline cudaError_t cudaDeviceSynchronize() { return 0; }
static inline cudaError_t cudaMalloc(void **p, size_t n) { *p = malloc(n); return *p == NULL; }
static inline cudaError_t cudaFree(void *p) { free(p); return 0; }
static inline cudaError_t cudaMemcpy(void *d, const void *s, size_t n, int) { memcpy(d, s, n); return 0; }
#define VecCUDAGetArrayRead VecGetArrayRead
#define VecCUDARestoreArrayRead VecRestoreArrayRead
#define VecCUDAGetArrayWrite VecGetArrayWrite
#define VecCUDARestoreArrayWrite VecRestoreArrayWrite

#define __global__ static
#define __restrict__
struct MockIndex { int x; };
static MockIndex blockIdx, blockDim, threadIdx;            // the kernel runs one thread after the other
#define LAUNCH(kernel, blocks, threads, ...) \
    for (blockDim.x = threads, blockIdx.x = 0; blockIdx.x < (blocks); blockIdx.x++) \
        for (threadIdx.x = 0; threadIdx.x < (threads); threadIdx.x++) kernel(__VA_ARGS__)

enum cudssStatus_t { CUDSS_STATUS_SUCCESS, CUDSS_STATUS_ALLOC_FAILED };
enum { CUDSS_R_32I, CUDSS_R_64F, CUDSS_MTYPE_SPD, CUDSS_MTYPE_GENERAL, CUDSS_MVIEW_UPPER, CUDSS_MVIEW_FULL, CUDSS_BASE_ZERO,
    CUDSS_LAYOUT_COL_MAJOR, CUDSS_PHASE_ANALYSIS, CUDSS_PHASE_FACTORIZATION, CUDSS_PHASE_SOLVE, CUDSS_CONFIG_MATCHING_ALG, CUDSS_DATA_INFO };
enum cudssMatchingAlg_t { CUDSS_MATCHING_ALG_NONE };
struct MockMatrix { int n; const int *row, *col; const double *val; bool spd; };
struct MockData { cholmod_common c; cholmod_factor *L = NULL; void *symbolic = NULL, *numeric = NULL; int info = 0; };
typedef int *cudssHandle_t; typedef int *cudssConfig_t; typedef MockData *cudssData_t; typedef MockMatrix *cudssMatrix_t;
static inline cudssStatus_t cudssCreate(cudssHandle_t *h) { *h = new int; return CUDSS_STATUS_SUCCESS; }
static inline cudssStatus_t cudssDestroy(cudssHandle_t h) { delete h; return CUDSS_STATUS_SUCCESS; }
static inline cudssStatus_t cudssConfigCreate(cudssConfig_t *h) { *h = new int; return CUDSS_STATUS_SUCCESS; }
static inline cudssStatus_t cudssConfigDestroy(cudssConfig_t h) { delete h; return CUDSS_STATUS_SUCCESS; }
static inline cudssStatus_t cudssConfigSet(cudssConfig_t, int, const void *, size_t) { return CUDSS_STATUS_SUCCESS; }
static inline cudssStatus_t cudssDataCreate(cudssHandle_t, cudssData_t *d) { *d = new MockData; cholmod_start(&(*d)->c); (*d)->c.print = 0; return CUDSS_STATUS_SUCCESS; }
static inline cudssStatus_t cudssDataDestroy(cudssHandle_t, cudssData_t d)
{
    if (d->L) cholmod_free_factor(&d->L, &d->c);
    if (d->numeric) umfpack_di_free_numeric(&d->numeric);
    if (d->symbolic) umfpack_di_free_symbolic(&d->symbolic);
    cholmod_finish(&d->c); delete d; return CUDSS_STATUS_SUCCESS;
}
static inline cudssStatus_t cudssDataGet(cudssHandle_t, cudssData_t d, int, void *v, size_t n, size_t *w) { memcpy(v, &d->info, n); *w = n; return CUDSS_STATUS_SUCCESS; }
static inline cudssStatus_t cudssMatrixCreateCsr(cudssMatrix_t *m, int64_t n, int64_t, int64_t, const void *r, const void *, const void *c, const void *v,
    int, int, int, int type, int, int) { *m = new MockMatrix{(int)n, (const int *)r, (const int *)c, (const double *)v, type == CUDSS_MTYPE_SPD}; return CUDSS_STATUS_SUCCESS; }
static inline cudssStatus_t cudssMatrixCreateDn(cudssMatrix_t *m, int64_t n, int64_t, int64_t, const void *v, int, int) { *m = new MockMatrix{(int)n, NULL, NULL, (const double *)v, false}; return CUDSS_STATUS_SUCCESS; }
static inline cudssStatus_t cudssMatrixDestroy(cudssMatrix_t m) { delete m; return CUDSS_STATUS_SUCCESS; }
static inline cudssStatus_t cudssMatrixSetValues(cudssMatrix_t m, const void *v) { m->val = (const double *)v; return CUDSS_STATUS_SUCCESS; }
static inline cudssStatus_t cudssExecute(cudssHandle_t, int phase, cudssConfig_t, cudssData_t d, cudssMatrix_t A, cudssMatrix_t x, cudssMatrix_t b)
{
    const int n = A->n;
    cholmod_sparse S;                                      // the rows of the upper triangle are the columns of the lower one
    memset(&S, 0, sizeof(S));
    S.nrow = S.ncol = n; S.nzmax = A->row[n]; S.p = (void *)A->row; S.i = (void *)A->col; S.x = (void *)A->val;
    S.stype = -1; S.itype = CHOLMOD_INT; S.xtype = CHOLMOD_REAL; S.dtype = CHOLMOD_DOUBLE; S.sorted = S.packed = 1;
    if (phase == CUDSS_PHASE_ANALYSIS) {
        if (A->spd) d->L = cholmod_analyze(&S, &d->c);
        else umfpack_di_symbolic(n, n, A->row, A->col, A->val, &d->symbolic, NULL, NULL);
    } else if (phase == CUDSS_PHASE_FACTORIZATION) {
        if (A->spd) {
            d->c.final_ll = 1;
            cholmod_factorize(&S, d->L, &d->c);
            d->info = (int)d->L->minor < n ? (int)d->L->minor + 1 : 0;
        } else {
            if (d->numeric) umfpack_di_free_numeric(&d->numeric);
            d->info = umfpack_di_numeric(A->row, A->col, A->val, d->symbolic, &d->numeric, NULL, NULL);
        }
    } else if (A->spd) {
        cholmod_dense B, *X;
        memset(&B, 0, sizeof(B));
        B.nrow = B.d = B.nzmax = n; B.ncol = 1; B.x = (void *)b->val; B.xtype = CHOLMOD_REAL; B.dtype = CHOLMOD_DOUBLE;
        X = cholmod_solve(CHOLMOD_A, d->L, &B, &d->c);
        memcpy((void *)x->val, X->x, n * sizeof(double));
        cholmod_free_dense(&X, &d->c);
    } else umfpack_di_solve(UMFPACK_At, A->row, A->col, A->val, (double *)x->val, b->val, d->numeric, NULL, NULL);
    return CUDSS_STATUS_SUCCESS;
}
