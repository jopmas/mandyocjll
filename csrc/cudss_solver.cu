// Direct solver of the 2D velocity (and of any sequential matrix) on the GPU with NVIDIA cuDSS, as the solver package
// "mandyoc_cudss" of PETSc: -veloc_pc_type lu -veloc_pc_factor_mat_solver_type mandyoc_cudss. PETSc has its own interface
// ("cudss") only after 3.25; this one works with 3.24 and also uses the structure of the matrices of mandyocjll.
//
// The rows of the fixed nodes are those of the identity and the periodic copies are x[copy] - x[node 0] = b, so K is not
// symmetric, but the block of the free unknowns is symmetric and positive definite. Those rows are taken out of the
// factorization, which is then a Cholesky one (half of the memory and of the operations of LU):
//     fixed rows     x = b/d
//     free rows      K_ff x_f = b_f - K_fc x_c
//     copies         x = (b - sum a x)/d
// If the free block is not symmetric (the temperature) or not positive definite, the whole matrix is factored by LU.
//
// The matrix is read in the memory of the host, where mandyocjll fills it, so it also works with the matrix-free product,
// which never copies K to the GPU. Built by csrc/build.jl in libmandyoc_cudss.so when cuDSS is found.
// With MANDYOC_CUDSS_MOCK (test/mock) the same code runs without a GPU, with CHOLMOD and UMFPACK in the place of cuDSS.
#include <petsc/private/matimpl.h>
#include <algorithm>
#include <cmath>
#include <vector>
#ifdef MANDYOC_CUDSS_MOCK
#include "cudss_mock.h"
#else
#include <cuda_runtime.h>
#include <cudss.h>
#endif

#ifndef MANDYOC_CUDSS_MOCK
#define LAUNCH(kernel, blocks, threads, ...) kernel<<<blocks, threads>>>(__VA_ARGS__)
#endif
#define SOLVER_NAME "mandyoc_cudss"

#define CallCUDA(...) \
    do { \
        cudaError_t e_ = __VA_ARGS__; \
        PetscCheck(e_ == cudaSuccess, PETSC_COMM_SELF, PETSC_ERR_GPU, "CUDA error %d (%s) in %s", (int)e_, cudaGetErrorString(e_), #__VA_ARGS__); \
    } while (0)
#define CallCUDSS(...) \
    do { \
        cudssStatus_t s_ = __VA_ARGS__; \
        PetscCheck(s_ != CUDSS_STATUS_ALLOC_FAILED, PETSC_COMM_SELF, PETSC_ERR_MEM, "the factors of the direct solver do not fit in the memory of the GPU: use -veloc_ksp_type gmres -veloc_pc_type gamg"); \
        PetscCheck(s_ == CUDSS_STATUS_SUCCESS, PETSC_COMM_SELF, PETSC_ERR_LIB, "cuDSS status %d in %s", (int)s_, #__VA_ARGS__); \
    } while (0)

// v[row[t]] = (v[row[t]] - sum_p val[p] v[col[p]]) * scale[t], for a few rows; no col is one of the rows
__global__ void eliminate_kernel(int rows, const int *__restrict__ row, const int *__restrict__ start, const int *__restrict__ col,
    const double *__restrict__ val, const double *__restrict__ scale, double *v)
{
    int t = blockIdx.x * blockDim.x + threadIdx.x;
    if (t >= rows) return;
    double s = v[row[t]];
    for (int p = start[t]; p < start[t + 1]; p++) s -= val[p] * v[col[p]];
    v[row[t]] = s * scale[t];
}

template <typename T>
struct Device {                                            // array on the GPU
    T     *p = nullptr;
    size_t n = 0;
};
template <typename T>
static PetscErrorCode release(Device<T> &d)
{
    PetscFunctionBegin;
    if (d.p) CallCUDA(cudaFree(d.p));
    d.p = nullptr; d.n = 0;
    PetscFunctionReturn(PETSC_SUCCESS);
}
template <typename T>
static PetscErrorCode upload(Device<T> &d, const std::vector<T> &h)
{
    PetscFunctionBegin;
    if (d.n != h.size() || !d.p) {
        PetscCall(release(d));
        CallCUDA(cudaMalloc((void **)&d.p, std::max<size_t>(h.size(), 1) * sizeof(T)));
        d.n = h.size();
    }
    if (h.size()) CallCUDA(cudaMemcpy(d.p, h.data(), h.size() * sizeof(T), cudaMemcpyHostToDevice));
    PetscCall(PetscLogCpuToGpu(h.size() * sizeof(T)));
    PetscFunctionReturn(PETSC_SUCCESS);
}

struct Rows {                                              // rows applied by eliminate_kernel, before or after the solve
    std::vector<int>      row, start{0}, col;
    std::vector<PetscInt> source, diagonal;                // positions of the entries and of the diagonal in the values of the matrix
    std::vector<double>   val, scale;
    Device<int>           d_row, d_start, d_col;
    Device<double>        d_val, d_scale;
};
enum Kind : char { FREE, FIXED, COPY };

struct Solver {
    cudssHandle_t handle = nullptr;
    cudssConfig_t config = nullptr;
    cudssData_t   data = nullptr;
    cudssMatrix_t A = nullptr, b = nullptr, x = nullptr;
    PetscBool     allow_cholesky = PETSC_TRUE;             // -mat_mandyoc_cudss_cholesky
    bool          cholesky = false;
    int           n = 0;
    std::vector<Kind>     kind;
    std::vector<int>      row, col;                        // matrix given to cuDSS (upper triangle with Cholesky)
    std::vector<PetscInt> source, twin;                    // its entries in the values of the matrix (-1: the 1 of an eliminated row)
    std::vector<double>   val;
    Device<int>           d_row, d_col;
    Device<double>        d_val, d_work;
    Rows                  fixed, coupling, copies;
};

static PetscErrorCode release_rows(Rows &r)
{
    PetscFunctionBegin;
    PetscCall(release(r.d_row)); PetscCall(release(r.d_start)); PetscCall(release(r.d_col));
    PetscCall(release(r.d_val)); PetscCall(release(r.d_scale));
    r = Rows();
    PetscFunctionReturn(PETSC_SUCCESS);
}
static PetscErrorCode reset(Solver *s)
{
    PetscFunctionBegin;
    if (s->A) CallCUDSS(cudssMatrixDestroy(s->A));
    if (s->b) CallCUDSS(cudssMatrixDestroy(s->b));
    if (s->x) CallCUDSS(cudssMatrixDestroy(s->x));
    if (s->data) CallCUDSS(cudssDataDestroy(s->handle, s->data));
    s->A = s->b = s->x = nullptr; s->data = nullptr;
    PetscCall(release(s->d_row)); PetscCall(release(s->d_col)); PetscCall(release(s->d_val)); PetscCall(release(s->d_work));
    PetscCall(release_rows(s->fixed)); PetscCall(release_rows(s->coupling)); PetscCall(release_rows(s->copies));
    s->kind.clear(); s->row.clear(); s->col.clear(); s->source.clear(); s->twin.clear(); s->val.clear();
    PetscFunctionReturn(PETSC_SUCCESS);
}

// Kind of each row, from the values
static void classify(int n, const PetscInt *ia, const PetscInt *ja, const PetscScalar *a, std::vector<Kind> &kind)
{
    std::vector<char> used(n, 0);                          // the column has an entry in another row
    kind.assign(n, FREE);
    for (int r = 0; r < n; r++) {
        bool alone = true;
        for (PetscInt p = ia[r]; p < ia[r + 1]; p++)
            if (ja[p] != r && a[p] != 0.0) { alone = false; used[ja[p]] = 1; }
        if (alone) kind[r] = FIXED;
    }
    for (int r = 0; r < n; r++)
        if (kind[r] == FREE && !used[r]) kind[r] = COPY;
}
static PetscInt find(const PetscInt *ia, const PetscInt *ja, PetscInt r, PetscInt c)
{
    const PetscInt *q = std::lower_bound(ja + ia[r], ja + ia[r + 1], c);
    return q != ja + ia[r + 1] && *q == c ? (PetscInt)(q - ja) : -1;
}

// Matrix of the Cholesky factorization and eliminated rows; false if the pattern of the free block is not symmetric
static bool symmetric_block(Solver *s, const PetscInt *ia, const PetscInt *ja, const PetscScalar *a)
{
    const int n = s->n;
    classify(n, ia, ja, a, s->kind);
    s->row.assign(1, 0);
    for (int r = 0; r < n; r++) {
        PetscInt d = find(ia, ja, r, r);
        if (d < 0) return false;
        if (s->kind[r] != FREE) {                          // 1 on the diagonal of the factored matrix
            s->col.push_back(r); s->source.push_back(-1); s->twin.push_back(-1);
            Rows &e = s->kind[r] == FIXED ? s->fixed : s->copies;
            for (PetscInt p = ia[r]; p < ia[r + 1]; p++)
                if (s->kind[r] == COPY && ja[p] != r) { e.col.push_back((int)ja[p]); e.source.push_back(p); }
            e.row.push_back(r); e.diagonal.push_back(d); e.start.push_back((int)e.col.size());
        } else {
            size_t before = s->coupling.col.size();
            for (PetscInt p = ia[r]; p < ia[r + 1]; p++) {
                int c = (int)ja[p];
                if (s->kind[c] == COPY) continue;          // not used by any row (checked at every factorization)
                if (s->kind[c] == FIXED) { s->coupling.col.push_back(c); s->coupling.source.push_back(p); continue; }
                PetscInt t = find(ia, ja, c, r);
                if (t < 0) return false;
                if (c >= r) { s->col.push_back(c); s->source.push_back(p); s->twin.push_back(t); }
            }
            if (s->coupling.col.size() > before) {
                s->coupling.row.push_back(r); s->coupling.diagonal.push_back(-1); s->coupling.start.push_back((int)s->coupling.col.size());
            }
        }
        s->row.push_back((int)s->col.size());
    }
    return true;
}

// Values of the matrix of the factorization; false if the matrix does not have the structure seen in the analysis
static bool fill_values(Solver *s, const PetscInt *ia, const PetscInt *ja, const PetscScalar *a)
{
    s->val.resize(s->col.size());
    if (!s->cholesky) {
        for (size_t p = 0; p < s->val.size(); p++) s->val[p] = a[p];
        return true;
    }
    for (int r = 0; r < s->n; r++) {
        for (PetscInt p = ia[r]; p < ia[r + 1]; p++) {     // the eliminated rows are still so
            if (a[p] == 0.0 || ja[p] == r) continue;
            if (s->kind[r] == FIXED || s->kind[ja[p]] == COPY) return false;
        }
        const double d = s->kind[r] == FREE ? a[s->source[s->row[r]]] : 1.0;    // the first entry is the diagonal
        if (!(d > 0.0)) return false;
        for (int p = s->row[r]; p < s->row[r + 1]; p++) {
            if (s->source[p] < 0) { s->val[p] = 1.0; continue; }
            const double u = a[s->source[p]], l = a[s->twin[p]];
            if (std::fabs(u - l) > 1e-10 * d) return false;
            s->val[p] = u;
        }
    }
    return true;
}
static PetscErrorCode upload_rows(Rows &r, const PetscScalar *a, bool pattern)
{
    PetscFunctionBegin;
    r.val.resize(r.source.size()); r.scale.resize(r.row.size());
    for (size_t p = 0; p < r.val.size(); p++) r.val[p] = a[r.source[p]];
    for (size_t t = 0; t < r.scale.size(); t++) r.scale[t] = r.diagonal[t] < 0 ? 1.0 : 1.0 / a[r.diagonal[t]];
    if (pattern) { PetscCall(upload(r.d_row, r.row)); PetscCall(upload(r.d_start, r.start)); PetscCall(upload(r.d_col, r.col)); }
    PetscCall(upload(r.d_val, r.val)); PetscCall(upload(r.d_scale, r.scale));
    PetscFunctionReturn(PETSC_SUCCESS);
}
static PetscErrorCode eliminate(const Rows &r, double *v)
{
    PetscFunctionBegin;
    int n = (int)r.row.size();
    if (n) LAUNCH(eliminate_kernel, (n + 127) / 128, 128, n, r.d_row.p, r.d_start.p, r.d_col.p, r.d_val.p, r.d_scale.p, v);
    CallCUDA(cudaGetLastError());
    PetscFunctionReturn(PETSC_SUCCESS);
}

// Analysis (ordering and symbolic factorization): once, or again when the matrix loses the structure
static PetscErrorCode analyze(Mat F, Mat A, bool try_cholesky)
{
    Solver            *s = (Solver *)F->data;
    const PetscInt    *ia, *ja;
    const PetscScalar *a;
    PetscInt           n;
    PetscBool          done;

    PetscFunctionBegin;
    PetscCall(reset(s));
    PetscCall(MatGetRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done));
    PetscCheck(done, PETSC_COMM_SELF, PETSC_ERR_SUP, SOLVER_NAME " needs a sequential AIJ matrix");
    PetscCheck(ia[n] < PETSC_INT32_MAX, PETSC_COMM_SELF, PETSC_ERR_SUP, "matrix too large for the 32-bit indices of cuDSS");
    PetscCall(MatSeqAIJGetArrayRead(A, &a));
    s->n = (int)n;
    s->cholesky = try_cholesky && symmetric_block(s, ia, ja, a) && fill_values(s, ia, ja, a);
    if (!s->cholesky) {
        PetscCall(reset(s));
        s->row.assign(ia, ia + n + 1); s->col.assign(ja, ja + ia[n]);
        fill_values(s, ia, ja, a);
    }
    PetscCall(MatSeqAIJRestoreArrayRead(A, &a));
    PetscCall(MatRestoreRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done));
    PetscCall(PetscInfo(F, "cuDSS: %s, %d rows (%d fixed, %d copies), %d entries\n", s->cholesky ? "Cholesky" : "LU", s->n,
        (int)s->fixed.row.size(), (int)s->copies.row.size(), (int)s->col.size()));

    if (!s->handle) CallCUDSS(cudssCreate(&s->handle));
    if (!s->config) CallCUDSS(cudssConfigCreate(&s->config));
    CallCUDSS(cudssDataCreate(s->handle, &s->data));
    cudssMatchingAlg_t matching = CUDSS_MATCHING_ALG_NONE;  // the diagonal is large; GMRES corrects what is left
    CallCUDSS(cudssConfigSet(s->config, CUDSS_CONFIG_MATCHING_ALG, &matching, sizeof(matching)));
    PetscCall(upload(s->d_row, s->row)); PetscCall(upload(s->d_col, s->col)); PetscCall(upload(s->d_val, s->val));
    PetscCall(upload(s->d_work, std::vector<double>(s->n, 0.0)));
    CallCUDSS(cudssMatrixCreateCsr(&s->A, s->n, s->n, (int64_t)s->col.size(), s->d_row.p, NULL, s->d_col.p, s->d_val.p, CUDSS_R_32I, CUDSS_R_32I,
        CUDSS_R_64F, s->cholesky ? CUDSS_MTYPE_SPD : CUDSS_MTYPE_GENERAL, s->cholesky ? CUDSS_MVIEW_UPPER : CUDSS_MVIEW_FULL, CUDSS_BASE_ZERO));
    CallCUDSS(cudssMatrixCreateDn(&s->b, s->n, 1, s->n, s->d_work.p, CUDSS_R_64F, CUDSS_LAYOUT_COL_MAJOR));
    CallCUDSS(cudssMatrixCreateDn(&s->x, s->n, 1, s->n, s->d_work.p, CUDSS_R_64F, CUDSS_LAYOUT_COL_MAJOR));
    CallCUDSS(cudssExecute(s->handle, CUDSS_PHASE_ANALYSIS, s->config, s->data, s->A, s->x, s->b));
    PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode factor(Mat F, Mat A, bool pattern, int *info)
{
    Solver            *s = (Solver *)F->data;
    const PetscScalar *a;
    size_t             written;

    PetscFunctionBegin;
    PetscCall(upload(s->d_val, s->val));
    PetscCall(MatSeqAIJGetArrayRead(A, &a));
    if (s->cholesky)
        for (Rows *r : {&s->fixed, &s->coupling, &s->copies}) PetscCall(upload_rows(*r, a, pattern));
    PetscCall(MatSeqAIJRestoreArrayRead(A, &a));
    CallCUDSS(cudssMatrixSetValues(s->A, s->d_val.p));
    CallCUDSS(cudssExecute(s->handle, CUDSS_PHASE_FACTORIZATION, s->config, s->data, s->A, s->x, s->b));
    CallCUDA(cudaDeviceSynchronize());                     // the info is only valid after the factorization
    CallCUDSS(cudssDataGet(s->handle, s->data, CUDSS_DATA_INFO, info, sizeof(*info), &written));
    PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode factor_numeric(Mat F, Mat A, const MatFactorInfo *)
{
    Solver            *s = (Solver *)F->data;
    const PetscInt    *ia, *ja;
    const PetscScalar *a;
    PetscInt           n;
    PetscBool          done;
    int                info = 0;
    bool               same, pattern = s->fixed.d_row.p == nullptr;

    PetscFunctionBegin;
    PetscCall(MatGetRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done));
    PetscCall(MatSeqAIJGetArrayRead(A, &a));
    same = fill_values(s, ia, ja, a);
    PetscCall(MatSeqAIJRestoreArrayRead(A, &a));
    PetscCall(MatRestoreRowIJ(A, 0, PETSC_FALSE, PETSC_FALSE, &n, &ia, &ja, &done));
    if (!same) { PetscCall(analyze(F, A, s->allow_cholesky)); pattern = true; }
    PetscCall(factor(F, A, pattern, &info));
    if (info != 0 && s->cholesky) {                        // not positive definite (e.g. a large negative FSSA term)
        PetscCall(PetscInfo(F, "cuDSS: the free block is not positive definite (row %d): LU from now on\n", info));
        s->allow_cholesky = PETSC_FALSE;
        PetscCall(analyze(F, A, false));
        PetscCall(factor(F, A, true, &info));
    }
    F->factorerrortype = info == 0 ? MAT_FACTOR_NOERROR : MAT_FACTOR_NUMERIC_ZEROPIVOT;
    F->assembled = PETSC_TRUE;
    PetscFunctionReturn(PETSC_SUCCESS);
}
static PetscErrorCode factor_symbolic(Mat F, Mat A, IS, IS, const MatFactorInfo *)
{
    Solver *s = (Solver *)F->data;

    PetscFunctionBegin;
    PetscCall(PetscOptionsGetBool(NULL, ((PetscObject)F)->prefix, "-mat_mandyoc_cudss_cholesky", &s->allow_cholesky, NULL));
    PetscCall(analyze(F, A, s->allow_cholesky));
    F->ops->lufactornumeric = factor_numeric;
    PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode solve(Mat F, Vec b, Vec x)
{
    Solver            *s = (Solver *)F->data;
    const PetscScalar *ba;
    PetscScalar       *xa;

    PetscFunctionBegin;
    PetscCall(VecCUDAGetArrayRead(b, &ba));
    PetscCall(VecCUDAGetArrayWrite(x, &xa));
    PetscCall(PetscLogGpuTimeBegin());
    CallCUDA(cudaDeviceSynchronize());                     // PETSc may use another stream
    if (s->cholesky) {
        CallCUDA(cudaMemcpy(s->d_work.p, ba, s->n * sizeof(double), cudaMemcpyDeviceToDevice));
        PetscCall(eliminate(s->fixed, s->d_work.p));       // x_c, which the identity rows keep
        PetscCall(eliminate(s->coupling, s->d_work.p));    // b_f - K_fc x_c
        CallCUDSS(cudssMatrixSetValues(s->b, s->d_work.p));
    } else CallCUDSS(cudssMatrixSetValues(s->b, ba));
    CallCUDSS(cudssMatrixSetValues(s->x, xa));
    CallCUDSS(cudssExecute(s->handle, CUDSS_PHASE_SOLVE, s->config, s->data, s->A, s->x, s->b));
    if (s->cholesky) PetscCall(eliminate(s->copies, xa));
    CallCUDA(cudaDeviceSynchronize());
    PetscCall(PetscLogGpuTimeEnd());
    PetscCall(VecCUDARestoreArrayRead(b, &ba));
    PetscCall(VecCUDARestoreArrayWrite(x, &xa));
    PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode view(Mat F, PetscViewer viewer)
{
    Solver           *s = (Solver *)F->data;
    PetscBool         ascii;
    PetscViewerFormat format;

    PetscFunctionBegin;
    PetscCall(PetscObjectTypeCompare((PetscObject)viewer, PETSCVIEWERASCII, &ascii));
    if (!ascii) PetscFunctionReturn(PETSC_SUCCESS);
    PetscCall(PetscViewerGetFormat(viewer, &format));
    if (format == PETSC_VIEWER_ASCII_INFO || format == PETSC_VIEWER_ASCII_INFO_DETAIL)
        PetscCall(PetscViewerASCIIPrintf(viewer, "cuDSS: %s, %d rows eliminated of %d\n", s->cholesky ? "Cholesky of the free unknowns" : "LU",
            (int)(s->fixed.row.size() + s->copies.row.size()), s->n));
    PetscFunctionReturn(PETSC_SUCCESS);
}
static PetscErrorCode destroy(Mat F)
{
    Solver *s = (Solver *)F->data;

    PetscFunctionBegin;
    PetscCall(reset(s));
    if (s->config) CallCUDSS(cudssConfigDestroy(s->config));
    if (s->handle) CallCUDSS(cudssDestroy(s->handle));
    delete s;
    F->data = NULL;
    PetscCall(PetscObjectComposeFunction((PetscObject)F, "MatFactorGetSolverType_C", NULL));
    PetscFunctionReturn(PETSC_SUCCESS);
}
static PetscErrorCode info(Mat, MatInfoType, MatInfo *i)   // nothing to tell, as the other external packages of PETSc
{
    PetscFunctionBegin;
    PetscCall(PetscMemzero(i, sizeof(*i)));
    PetscFunctionReturn(PETSC_SUCCESS);
}
static PetscErrorCode solver_type(Mat, MatSolverType *type)
{
    PetscFunctionBegin;
    *type = SOLVER_NAME;
    PetscFunctionReturn(PETSC_SUCCESS);
}

static PetscErrorCode get_factor(Mat A, MatFactorType ftype, Mat *F)
{
    Mat B;

    PetscFunctionBegin;
    PetscCall(MatCreate(PetscObjectComm((PetscObject)A), &B));
    PetscCall(MatSetSizes(B, A->rmap->n, A->cmap->n, A->rmap->n, A->cmap->n));
    PetscCall(PetscStrallocpy(SOLVER_NAME, &((PetscObject)B)->type_name));
    PetscCall(MatSetUp(B));
    B->trivialsymbolic = PETSC_FALSE;
    B->factortype = ftype;
    B->canuseordering = PETSC_TRUE;                        // cuDSS has its own ordering
    PetscCall(PetscStrallocpy(MATORDERINGEXTERNAL, (char **)&B->preferredordering[MAT_FACTOR_LU]));
    B->assembled = B->preallocated = PETSC_TRUE;
    B->ops->lufactorsymbolic = factor_symbolic;
    B->ops->solve = solve;
    B->ops->destroy = destroy;
    B->ops->view = view;
    B->ops->getinfo = info;
    PetscCall(PetscFree(B->solvertype));
    PetscCall(PetscStrallocpy(SOLVER_NAME, &B->solvertype));
    PetscCall(PetscObjectComposeFunction((PetscObject)B, "MatFactorGetSolverType_C", solver_type));
    B->data = new Solver();
    *F = B;
    PetscFunctionReturn(PETSC_SUCCESS);
}

extern "C" PetscErrorCode mandyoc_register_cudss(void)
{
    PetscFunctionBegin;
    PetscCall(MatInitializePackage());                     // before, or the first registration discards the packages of PETSc
    PetscCall(MatSolverTypeRegister(SOLVER_NAME, MATSEQAIJ, MAT_FACTOR_LU, get_factor));
    PetscCall(MatSolverTypeRegister(SOLVER_NAME, MATSEQAIJCUSPARSE, MAT_FACTOR_LU, get_factor));
    PetscFunctionReturn(PETSC_SUCCESS);
}
