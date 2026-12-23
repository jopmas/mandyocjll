// Matrix-free product of the velocity matrix K (-matrix_free, src/matrix_free.jl): K stays on the CPU, for the setup of
// the GAMG, and MatMult(K, x, y) runs here with the element matrices, so the GPU does not hold the entries of K. 2D (D = 2,
// 8 x 8 element matrices) and 3D (D = 3, 24 x 24), closed or periodic in x, with any number of ranks.
// Same operator as the assembled matrix: y = sum_e (visc[e] Ke[shape[e]] + FSSA and Winkler spring on the vertical diagonal) x
// on the free rows, y = x on the fixed ones and y = x - x(node 0) on the periodic copy. Each node gathers its (up to 4 or
// 8) elements, so there are no atomics nor colors.
#include <petscmat.h>
#include <petscdm.h>
#include <cuda_runtime.h>

typedef struct {                      // MatrixFreeGrid of src/matrix_free.jl
    int D, periodic;
    int N[3];                         // nodes of the mesh: x, z (2D) or x, y, z (3D)
    int s[3], n[3];                   // first owned node and owned nodes
    int g[3], gn[3];                  // the same with the ghosts
    int lo[3], ne[3];                 // elements that touch an owned node (-2: the element N-2 at the left of the node 0)
} Grid;

typedef struct {
    Grid grid;
    const double *ke;                 // element matrices of each shape, by rows
    const int *shape;                 // shape of each element
    const int *free;                  // bit c: the component c of the owned node is free
    const double *visc, *fssa;        // of each element
    const double *spring;             // Winkler foundation: on the lower nodes (0 above the first layer)
} Operator;

typedef struct {
    Operator op;
    DM       dm;
    Vec      ghosted;                 // x with the ghosts (NULL when there are none)
} MatrixFree;

template <int D>
__global__ void mf_mult_kernel(Operator m, const double *__restrict__ x, double *__restrict__ y)
{
    const Grid &q = m.grid;
    const int NC = 1 << D, NE = D * NC;
    int r = blockIdx.x * blockDim.x + threadIdx.x;         // one thread per owned node
    if (r >= q.n[0] * q.n[1] * q.n[2]) return;
    int i = q.s[0] + r % q.n[0], j = q.s[1] + (r / q.n[0]) % q.n[1], k = q.s[2] + r / (q.n[0] * q.n[1]);
    const double *xr = x + D * ((size_t)(i - q.g[0]) + q.gn[0] * ((size_t)(j - q.g[1]) + q.gn[1] * (size_t)(k - q.g[2])));
    double *yr = y + D * (size_t)r;
    if (q.periodic && i == q.N[0] - 1) {                   // copy of the node 0, which is also the node N
        for (int c = 0; c < D; c++) yr[c] = xr[c] - xr[D + c];
        return;
    }
    int free = m.free[r];
    double s[D];
    for (int c = 0; c < D; c++) s[c] = 0.0;
    for (int n = 0; n < NC; n++) {                         // the node is the corner n of the element (ei, ej, ek)
        int b0 = n & 1, b1 = (n >> 1) & 1, b2 = n >> 2;
        int ei = i - b0, ej = j - b1, ek = k - b2;
        if (ei < 0) { if (!q.periodic) continue; ei = -2; }
        if (ej < 0 || ei > q.N[0] - 2 || ej > q.N[1] - 2) continue;
        if (D == 3 && (ek < 0 || ek > q.N[2] - 2)) continue;
        int e = (ei - q.lo[0]) + q.ne[0] * ((ej - q.lo[1]) + q.ne[1] * (ek - q.lo[2]));
        int right = q.periodic && (ei == -2 || ei == q.N[0] - 2) ? 2 : 1;    // the node N instead of its copy N-1
        const double *ke = m.ke + NE * NE * (size_t)m.shape[e] + NE * D * n;
        const double *xe = x + D * ((size_t)(ei - q.g[0]) + q.gn[0] * ((size_t)(ej - q.g[1]) + q.gn[1] * (size_t)(ek - q.g[2])));
        double t[D];
        for (int c = 0; c < D; c++) t[c] = 0.0;
        for (int b = 0; b < NC; b++) {
            const double *xb = xe + D * ((size_t)((b & 1) * right) + q.gn[0] * ((size_t)((b >> 1) & 1) + q.gn[1] * (size_t)(b >> 2)));
            double u[D];
            for (int d = 0; d < D; d++) u[d] = xb[d];
            for (int c = 0; c < D; c++)
                for (int d = 0; d < D; d++) t[c] += ke[NE * c + D * b + d] * u[d];
        }
        for (int c = 0; c < D; c++) s[c] += m.visc[e] * t[c];
        s[D - 1] += (m.fssa[e] + (n < NC / 2 ? m.spring[e] : 0.0)) * xr[D - 1];
    }
    for (int c = 0; c < D; c++) yr[c] = ((free >> c) & 1) ? s[c] : xr[c];
}

static PetscErrorCode mf_mult(Mat A, Vec x, Vec y)
{
    PetscContainer     container;
    MatrixFree        *m;
    const PetscScalar *xa;
    PetscScalar       *ya;

    PetscFunctionBegin;
    PetscCall(PetscObjectQuery((PetscObject)A, "mandyoc_matrix_free", (PetscObject *)&container));
    PetscCheck(container, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONGSTATE, "matrix-free data missing");
    PetscCall(PetscContainerGetPointer(container, (void **)&m));
    Vec in = m->ghosted ? m->ghosted : x;
    if (m->ghosted) {
        PetscCall(DMGlobalToLocalBegin(m->dm, x, INSERT_VALUES, in));
        PetscCall(DMGlobalToLocalEnd(m->dm, x, INSERT_VALUES, in));
    }
    PetscCall(VecCUDAGetArrayRead(in, &xa));
    PetscCall(VecCUDAGetArrayWrite(y, &ya));
    const Grid &q     = m->op.grid;
    int         nodes = q.n[0] * q.n[1] * q.n[2];
    PetscCall(PetscLogGpuTimeBegin());
    if (q.D == 3) mf_mult_kernel<3><<<(nodes + 127) / 128, 128>>>(m->op, xa, ya);
    else mf_mult_kernel<2><<<(nodes + 127) / 128, 128>>>(m->op, xa, ya);
    PetscCheck(cudaGetLastError() == cudaSuccess, PETSC_COMM_SELF, PETSC_ERR_GPU, "matrix-free kernel failed");
    PetscCall(PetscLogGpuTimeEnd());
    PetscCall(VecCUDARestoreArrayRead(in, &xa));
    PetscCall(VecCUDARestoreArrayWrite(y, &ya));
    PetscCall(PetscLogGpuFlops((q.D == 3 ? 1220.0 : 150.0) * nodes));
    PetscFunctionReturn(PETSC_SUCCESS);
}

// Gives the data (device pointers that belong to Julia) and the product to K. Call it after every assembly of K.
extern "C" PetscErrorCode mandyoc_matrix_free_set(Mat A, DM dm, const Grid *grid, const double *ke, const int *shape,
    const int *free, const double *visc, const double *fssa, const double *spring)
{
    PetscContainer container;
    MatrixFree    *m;

    PetscFunctionBegin;
    PetscCall(PetscObjectQuery((PetscObject)A, "mandyoc_matrix_free", (PetscObject *)&container));
    if (!container) {                                      // once: the data stay until the end of the run, as the solver
        int ghosts = 0;
        PetscCall(PetscNew(&m));
        m->dm = dm;
        for (int d = 0; d < 3; d++) ghosts = ghosts || grid->n[d] != grid->gn[d];
        PetscCallMPI(MPIU_Allreduce(MPI_IN_PLACE, &ghosts, 1, MPI_INT, MPI_LOR, PetscObjectComm((PetscObject)A)));
        if (ghosts) PetscCall(DMCreateLocalVector(dm, &m->ghosted));
        PetscCall(PetscContainerCreate(PetscObjectComm((PetscObject)A), &container));
        PetscCall(PetscContainerSetPointer(container, m));
        PetscCall(PetscObjectCompose((PetscObject)A, "mandyoc_matrix_free", (PetscObject)container));
        PetscCall(PetscContainerDestroy(&container));
        PetscCall(PetscObjectQuery((PetscObject)A, "mandyoc_matrix_free", (PetscObject *)&container));
    }
    PetscCall(PetscContainerGetPointer(container, (void **)&m));
    m->op = {*grid, ke, shape, free, visc, fssa, spring};
    PetscCall(MatSetOperation(A, MATOP_MULT, (PetscErrorCodeFn *)mf_mult));
    PetscFunctionReturn(PETSC_SUCCESS);
}
