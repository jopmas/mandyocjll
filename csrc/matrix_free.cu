// Matrix-free product of the 3D velocity matrix K (-matrix_free, 1 rank): K stays on the CPU, for the setup of the
// GAMG, and MatMult(K, x, y) runs here with the element matrices, so the GPU does not hold the 81 entries per row.
// Same operator as the assembled matrix: y = sum_e (visc[e] Ke[size[e]] + FSSA and Winkler spring on the vertical diagonal) x on the free
// rows, y = x on the fixed ones. Each node gathers its (up to 8) elements, so there are no atomics nor colors.
#include <petscmat.h>
#include <cuda_runtime.h>

typedef struct {
    int nx, ny, nz;                   // nodes
    const double *ke;                 // 24 x 24 of each element size, row-major
    const int *size;                  // element size of each element (x fastest)
    const unsigned *free;             // bit a: row a of the element is free
    const double *visc, *fssa;
    const double *spring;             // Winkler foundation: on the four lower nodes (0 above the first layer)
} MatrixFree3;

__global__ void mf_mult3_kernel(MatrixFree3 m, const double *__restrict__ x, double *__restrict__ y)
{
    int row = blockIdx.x * blockDim.x + threadIdx.x;       // one thread per node
    if (row >= m.nx * m.ny * m.nz) return;
    int i = row % m.nx, j = (row / m.nx) % m.ny, k = row / (m.nx * m.ny);
    double s[3] = {0.0, 0.0, 0.0};
    unsigned is_free = 0;
    for (int n = 0; n < 8; n++) {                          // the node is the corner n of the element (ei, ej, ek)
        int ei = i - (n & 1), ej = j - ((n >> 1) & 1), ek = k - (n >> 2);
        if (ei < 0 || ej < 0 || ek < 0 || ei >= m.nx - 1 || ej >= m.ny - 1 || ek >= m.nz - 1) continue;
        int e = ei + (m.nx - 1) * (ej + (m.ny - 1) * ek);
        unsigned f = (m.free[e] >> (3 * n)) & 7u;
        is_free |= f;
        if (!f) continue;
        const double *ke = m.ke + 576 * (size_t)m.size[e] + 72 * n;
        double t0 = 0.0, t1 = 0.0, t2 = 0.0;
        for (int b = 0; b < 8; b++) {
            const double *xb = x + 3 * (size_t)((ei + (b & 1)) + m.nx * ((ej + ((b >> 1) & 1)) + m.ny * (ek + (b >> 2))));
            double u = xb[0], v = xb[1], w = xb[2];
            const double *r = ke + 3 * b;
            t0 += r[0] * u + r[1] * v + r[2] * w;
            t1 += r[24] * u + r[25] * v + r[26] * w;
            t2 += r[48] * u + r[49] * v + r[50] * w;
        }
        s[0] += m.visc[e] * t0; s[1] += m.visc[e] * t1;
        s[2] += m.visc[e] * t2 + (m.fssa[e] + (n < 4 ? m.spring[e] : 0.0)) * x[3 * (size_t)row + 2];
    }
    for (int c = 0; c < 3; c++) y[3 * (size_t)row + c] = ((is_free >> c) & 1u) ? s[c] : x[3 * (size_t)row + c];
}

static PetscErrorCode mf_mult(Mat A, Vec x, Vec y)
{
    PetscContainer     container;
    MatrixFree3       *m;
    const PetscScalar *xa;
    PetscScalar       *ya;

    PetscFunctionBegin;
    PetscCall(PetscObjectQuery((PetscObject)A, "mandyoc_matrix_free", (PetscObject *)&container));
    PetscCheck(container, PETSC_COMM_SELF, PETSC_ERR_ARG_WRONGSTATE, "matrix-free data missing");
    PetscCall(PetscContainerGetPointer(container, (void **)&m));
    PetscCall(VecCUDAGetArrayRead(x, &xa));
    PetscCall(VecCUDAGetArrayWrite(y, &ya));
    int nodes = m->nx * m->ny * m->nz;
    PetscCall(PetscLogGpuTimeBegin());
    mf_mult3_kernel<<<(nodes + 127) / 128, 128>>>(*m, xa, ya);
    PetscCheck(cudaGetLastError() == cudaSuccess, PETSC_COMM_SELF, PETSC_ERR_GPU, "matrix-free kernel failed");
    PetscCall(PetscLogGpuTimeEnd());
    PetscCall(VecCUDARestoreArrayRead(x, &xa));
    PetscCall(VecCUDARestoreArrayWrite(y, &ya));
    PetscCall(PetscLogGpuFlops(1150.0 * nodes));
    PetscFunctionReturn(PETSC_SUCCESS);
}

// Gives the data (device pointers that belong to Julia) and the product to K. Call it after every assembly of K.
extern "C" PetscErrorCode mandyoc_matrix_free_set(Mat A, int nx, int ny, int nz, const double *ke, const int *size,
    const unsigned *free, const double *visc, const double *fssa, const double *spring)
{
    static MatrixFree3 data;                               // one velocity matrix per run
    PetscContainer     container;

    PetscFunctionBegin;
    data = {nx, ny, nz, ke, size, free, visc, fssa, spring};
    PetscCall(PetscObjectQuery((PetscObject)A, "mandyoc_matrix_free", (PetscObject *)&container));
    if (!container) {
        PetscCall(PetscContainerCreate(PETSC_COMM_SELF, &container));
        PetscCall(PetscContainerSetPointer(container, &data));
        PetscCall(PetscObjectCompose((PetscObject)A, "mandyoc_matrix_free", (PetscObject)container));
        PetscCall(PetscContainerDestroy(&container));
    }
    PetscCall(MatSetOperation(A, MATOP_MULT, (PetscErrorCodeFn *)mf_mult));
    PetscFunctionReturn(PETSC_SUCCESS);
}
