// Particle loops of mandyocjll on the GPU, in 2D (box or annulus) and 3D: the update of the particles (strain rate, strain,
// healing, viscosity, melt, and the Euler or RK4 move) and the sums of the particles on the mesh. They repeat update_loop! and
// scatter_particles! of src/rheology.jl and the 3D ones of src/rheology3d.jl, which remain the reference: a change there must be
// made here too (test/test_gpu_particles.jl compares them). src/gpu_particles.jl keeps the particles in the memory of the GPU.
//
// Built by csrc/build.jl in libmandyoc_gpu.so. With MANDYOC_CUDA_MOCK (test/mock) the same code runs without a GPU.
#include <cfloat>
#include <cmath>
#ifdef MANDYOC_CUDA_MOCK
#include "cuda_mock.h"
#else
#include <cuda_runtime.h>
#define LAUNCH(kernel, blocks, threads, ...) kernel<<<blocks, threads>>>(__VA_ARGS__)
#endif

// The structs are the same in src/gpu_particles.jl (isbits, passed by value to the kernels). Directions: (x, y, z), y unused in 2D.
struct Grid {                                              // local array of a DMDA, with the ghosts
    int start[3], size[3];
};
struct Parameters {
    double L[3], depth, offset, h[3];                      // h: element of a uniform direction
    double outer_radius;
    double reference_viscosity, min_viscosity, max_viscosity, computed_min_viscosity, computed_max_viscosity;
    double constant_pressure, air_thickness, temperature_difference, weakening_min, weakening_max;
    double healing_rate, healing_factor, healing_temperature;
    double shear_heating_scale;
    double solidus, solidus_pressure, solidus_depletion, melting_entropy, heat_capacity;
    double reference_density, eclogite_pressure, eclogite_temperature, eclogite_clapeyron, eclogite_width, minimum_temperature;
    double dt;
    const double *nodes[3];                                // refined direction: coordinates of the nodes; NULL: uniform
    const double *layers;                                  // properties of the layers, [property + PROPERTIES*layer]
    const double *tables;                                  // density tables, one after the other
    Grid velocity, thermal;
    int N[3], dimensions;
    int periodic, annulus, model, nonlinear, plasticity, viscosity_factor, pressure_in_rheology;
    int healing, shear_heating, harmonic, magmatism, reactions, move, runge_kutta_4;
};
enum Property { FACTOR, DENSITY, HEAT, PRE_EXPONENTIAL, EXPONENT, ENERGY, VOLUME, COHESION_MIN, COHESION_MAX, FRICTION_MIN, FRICTION_MAX,
    DIFFUSIVITY, ECLOGITE, TABLE, TABLE_T0, TABLE_DT, TABLE_P0, TABLE_DP, TABLE_NT, TABLE_NP, PROPERTIES };   // TABLE: position in tables, -1: none
struct Arrays {                                            // on the GPU
    double *coor, *moved;                                  // position, and position after the move
    int    *layer;
    double *viscosity, *strain, *strain_rate, *depletion, *melt, *melt_increment;
    const double *V, *V0, *V1, *T, *P;                     // velocity; RK4: velocity at the start and at the end of the step
    double *sums;                                          // the 11 arrays of particles_to_mesh!
};

typedef unsigned long long Word;
static __device__ inline double low(double a, double b) { return b < a ? b : a; }          // NaN of a stays
static __device__ inline double high(double a, double b) { return b > a ? b : a; }
static __device__ inline double keep(double x, double lo, double hi) { return x < lo ? lo : (x > hi ? hi : x); }
static __device__ inline double wrap(double x, double L)
{
    double r = fmod(x, L);
    return r < 0 ? r + L : r;
}

// element of a coordinate, position r inside it and its size h (locate_x, locate_y, locate_z)
static __device__ inline int locate(const Parameters &m, int d, double x, double &r, double &h)
{
    const int n = m.N[d];
    const double *c = m.nodes[d];
    if (!c) {
        h = m.h[d];
        double s = (d == 2 ? x + m.depth : x) / h;
        int    i = (int)keep(s, 0, n - 2);                 // the same as clamp(trunc(s))
        r = s - i;
        return i;
    }
    int a = 0, b = n - 1;                                  // last node <= x, kept in 0 to n-2
    while (b - a > 1) {
        int c2 = (a + b) / 2;
        if (c[c2] <= x) a = c2;
        else b = c2;
    }
    h = c[a + 1] - c[a];
    r = (x - c[a]) / h;
    return a;
}

// periodic image of the element i that the rank has, as a ghost, in the array of g
static __device__ inline int image(const Parameters &m, const Grid &g, int i)
{
    if (!m.periodic) return i;
    return i < g.start[0] ? i + m.N[0] : (i + 1 > g.start[0] + g.size[0] - 1 ? i - m.N[0] : i);
}
static __device__ inline long long node(const Grid &g, int i, int j, int k)
{
    return (i - g.start[0]) + (long long)g.size[0] * ((j - g.start[1]) + (long long)g.size[1] * (k - g.start[2]));
}

struct Cell {                                              // element of a point: e[1] = 0 in 2D
    int    e[3];
    double r[3], h[3];
};
template <int D> static __device__ inline Cell find(const Parameters &m, const double *x)
{
    Cell c;
    c.e[1] = 0; c.r[1] = 0; c.h[1] = 1;
    for (int d = 0; d < 3; d++) if (d != 1 || D == 3) c.e[d] = locate(m, d, x[d], c.r[d], c.h[d]);
    return c;
}
// weight of the corner q (bits: x, y, z; no y in 2D) and its displacement
template <int D> static __device__ inline double weight(const Cell &c, int q)
{
    double wx = q & 1 ? c.r[0] : 1 - c.r[0], wz = q >> (D - 1) & 1 ? c.r[2] : 1 - c.r[2];
    return D == 3 ? wx * (q & 2 ? c.r[1] : 1 - c.r[1]) * wz : wx * wz;
}
template <int D> static __device__ inline long long corner(const Grid &g, int i, const Cell &c, int q)
{
    return node(g, i + (q & 1), D == 3 ? c.e[1] + (q >> 1 & 1) : 0, c.e[2] + (q >> (D - 1) & 1));
}
template <int D> static __device__ inline double interpolate(const Parameters &m, const double *a, const Cell &c)
{
    double s = 0;
    int    i = image(m, m.thermal, c.e[0]);
    for (int q = 0; q < (1 << D); q++) s += weight<D>(c, q) * a[corner<D>(m.thermal, i, c, q)];
    return s;
}

static __device__ inline double metric(const Parameters &m, double z) { return m.annulus ? m.outer_radius / (m.outer_radius + z) : 1.0; }

// velocity of the logical coordinates at x (interpolate_velocity and interpolate_velocity3), and the RK4 stages
template <int D> static __device__ inline void velocity_at(const Parameters &m, const double *V, const Cell &c, double z, double *v)
{
    int i = image(m, m.velocity, c.e[0]);
    v[0] = v[1] = v[2] = 0;
    for (int q = 0; q < (1 << D); q++) {
        const double  w = weight<D>(c, q);
        const double *a = V + D * corner<D>(m.velocity, i, c, q);
        v[0] += w * a[0];
        if (D == 3) v[1] += w * a[1];
        v[2] += w * a[D - 1];
    }
    v[0] *= metric(m, z);
}
template <int D> static __device__ inline void stage(const Parameters &m, const Arrays &a, const double *x0, const double *u, double dt, double f, double *v)
{
    double x[3], v0[3], v1[3];
    const double e = m.offset;
    x[0] = x0[0] + u[0] * dt; x[1] = x0[1] + u[1] * dt; x[2] = x0[2] + u[2] * dt;
    if (m.periodic) x[0] = wrap(x[0], m.L[0]);
    if (!m.periodic || D == 3) x[0] = keep(x[0], e, m.L[0] - e);
    if (D == 3) x[1] = keep(x[1], e, m.L[1] - e);
    x[2] = keep(x[2], e - m.depth, -e);
    Cell c = find<D>(m, x);
    velocity_at<D>(m, a.V0, c, x[2], v0);
    velocity_at<D>(m, a.V1, c, x[2], v1);
    for (int d = 0; d < 3; d++) v[d] = (1 - f) * v0[d] + f * v1[d];
}
template <int D> static __device__ inline void runge_kutta_4(const Parameters &m, const Arrays &a, const double *x, double *u)
{
    double A[3] = {0, 0, 0}, B[3], C[3], E[3], none[3] = {0, 0, 0};
    stage<D>(m, a, x, none, 0, 0.0, A);
    stage<D>(m, a, x, A, m.dt / 2, 0.5, B);
    stage<D>(m, a, x, B, m.dt / 2, 0.5, C);
    stage<D>(m, a, x, C, m.dt, 1.0, E);
    for (int d = 0; d < 3; d++) u[d] = (A[d] + 2 * B[d] + 2 * C[d] + E[d]) / 6;
}

static __device__ inline double softening(const Parameters &m, double strain, double f1, double f2)
{
    return strain < m.weakening_min ? f1 : (strain > m.weakening_max ? f2 : f1 - (f1 - f2) * (strain - m.weakening_min) / (m.weakening_max - m.weakening_min));
}
// particle_viscosity; the models that stop there never get here (gpu_particles_obstacle)
static __device__ inline double viscosity(const Parameters &m, const double *l, double T, double P, double z, double strain_rate, double strain)
{
    const double vf = l[FACTOR], A = l[PRE_EXPONENTIAL], n = l[EXPONENT], Q = l[ENERGY], V = l[VOLUME], R = 8.3144;
    const double ref = m.reference_viscosity, rate = high(strain_rate, 1.0e-36), dT = m.temperature_difference;
    const double depth = m.pressure_in_rheology ? 0.0 : high(-(z + m.air_thickness), 0.0), TK = T + 273.0, Tb = dT + 273.0;
    P = m.constant_pressure >= 0 ? m.constant_pressure : high(P, 0.0);
    const double Pe = m.pressure_in_rheology ? P : 10.0 * 3300.0 * depth;
    double eta = ref;
    switch (m.model) {
    case 1: {
        const double q = 225.0 / log(20.0) - 0.25 * log(20.0), g = 15.0 / log(20.0) - 0.5;
        return vf * ref * exp(q / (T / dT + g) - q / (0.5 + g));
    }
    case 2:
    case 4: eta = ref * exp(120000.0 * (1 / TK - 1 / Tb) / 8.31); break;
    case 3: eta = ref * exp(120000.0 * (1 / TK - 1 / 1573.0) / 8.31); break;
    case 5: eta = ref * 1.0e7 * exp(-TK * 240000.0 / (8.31 * Tb * Tb)); break;
    case 6: eta = ref * 1.0e7 * exp(-TK * 240000.0 / (R * Tb * Tb)); break;
    case 7: eta = ref * A * exp(-(Q + V * Pe) / (R * TK)); break;
    case 8: eta = ref * exp(-Q * TK + V * (-z)); break;
    case 9:
    case 19:
        if (!m.nonlinear) return m.min_viscosity;
        eta = pow(A, -1 / n) * pow(rate, (1 - n) / n) * exp((Q + V * (m.model == 9 ? Pe : P)) / (n * R * TK));
        if (m.model == 19 && 2.99 < n && n < 3.01) eta = low(eta, 5656854249492380.0 * exp((240000.0 + 5.0e-6 * P) / (R * TK)) / 66250.0);
        break;
    case 10: eta = ref * exp(-(6.907755279 * T / 1000.0)); break;
    case 70: eta = m.min_viscosity; break;
    }
    if (m.viscosity_factor) eta *= vf;
    if (m.nonlinear && m.plasticity) {
        const double c0 = softening(m, strain, l[COHESION_MAX], l[COHESION_MIN]), mu = softening(m, strain, l[FRICTION_MAX], l[FRICTION_MIN]);
        eta = low(eta, (c0 * cos(mu) + sin(mu) * Pe) / (2 * rate));
        if (m.model == 70) eta = 2 * ref * rate > 1 ? 1 / (2 * rate) : ref;
    }
    eta = keep(eta, m.min_viscosity, m.max_viscosity);
    return m.computed_min_viscosity * exp(log(m.computed_max_viscosity / m.computed_min_viscosity) * log(eta / m.min_viscosity) / log(m.max_viscosity / m.min_viscosity));
}

// melt_particle! and melt_viscosity_factor, with the same single precision
static __device__ inline double melt(const Parameters &m, const Arrays &a, int p, double T, double P)
{
    const float  Ts = (float)(m.solidus + m.solidus_pressure * P + m.solidus_depletion * (a.depletion[p] - 1));
    const float  fac = (float)(m.solidus_depletion * a.depletion[p] / (1 - a.melt[p])), latent = (float)(T * m.melting_entropy / m.heat_capacity);
    float dphi = (float)((T - (double)Ts) / (double)(latent + fac));
    if (dphi < 0) dphi = 0;
    a.melt_increment[p] = dphi;
    a.melt[p] += dphi;
    a.depletion[p] = 1.0 / (1.0 - a.melt[p]);
    const double phi = a.melt[p];
    float water = (float)(1.0 + (5.0f - 1) * phi / (double)0.02f);
    if (water > 5.0f) water = 5.0f;
    const float  kept = (float)(phi < (double)0.01f ? phi : (double)0.01f), solid = (float)exp(-45.0f * kept);
    return (double)(water * solid);
}

template <int D> __global__ void update_kernel(Parameters m, Arrays a, int n, Word *outside)
{
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= n) return;
    const double e = m.offset, dt = m.dt;
    double x[3] = {keep(a.coor[D * p], e, m.L[0] - e), D == 3 ? keep(a.coor[D * p + 1], e, m.L[1] - e) : 0.0, keep(a.coor[D * p + D - 1], e - m.depth, -e)};
    const Cell   c = find<D>(m, x);
    const double T = interpolate<D>(m, a.T, c), P = interpolate<D>(m, a.P, c);
    const double sm = metric(m, x[2]), ir = m.annulus ? 1 / (m.outer_radius + x[2]) : 0.0;
    const int    i = image(m, m.velocity, c.e[0]);
    double exx = 0, eyy = 0, ezz = 0, xy = 0, yz = 0, xz = 0;
    for (int q = 0; q < (1 << D); q++) {
        const int sx = q & 1 ? 1 : -1, sy = q & 2 ? 1 : -1, sz = q >> (D - 1) & 1 ? 1 : -1;
        const double wx = q & 1 ? c.r[0] : 1 - c.r[0], wy = D == 3 ? (q & 2 ? c.r[1] : 1 - c.r[1]) : 1.0, wz = sz > 0 ? c.r[2] : 1 - c.r[2];
        const double Nx = sx * wy * wz / c.h[0] * sm, Ny = D == 3 ? wx * sy * wz / c.h[1] : 0.0, Nz = wx * wy * sz / c.h[2], N = wx * wy * wz;
        const double *v = a.V + D * corner<D>(m.velocity, i, c, q);
        const double u = v[0], w = v[D - 1], vy = D == 3 ? v[1] : 0.0;
        exx += Nx * u + N * ir * w; eyy += Ny * vy; ezz += Nz * w;
        xy += Ny * u + Nx * vy; yz += Nz * vy + Ny * w; xz += Nx * w + Nz * u - N * ir * u;
    }
    const double mean = (exx + eyy + ezz) / 3;
    const double e2 = sqrt(((exx - mean) * (exx - mean) + (eyy - mean) * (eyy - mean) + (ezz - mean) * (ezz - mean) + (xy * xy + yz * yz + xz * xz) / 2) / 2);
    if (m.move) {
        double u[3];
        if (m.runge_kutta_4) runge_kutta_4<D>(m, a, x, u);
        else velocity_at<D>(m, a.V, c, x[2], u);
        double xn = a.coor[D * p] + dt * u[0];
        if (m.periodic) xn = wrap(xn, m.L[0]);
        const double yn = D == 3 ? a.coor[D * p + 1] + dt * u[1] : 0.0, zn = a.coor[D * p + D - 1] + dt * u[2];
        a.moved[D * p] = xn;
        if (D == 3) a.moved[D * p + 1] = yn;
        a.moved[D * p + D - 1] = zn;
        // particles that left the domain (or are lost, NaN): the swarm has to remove them
        if (!(xn >= 0 && xn <= m.L[0] && yn >= 0 && (D == 2 || yn <= m.L[1]) && zn >= -m.depth && zn <= 0)) atomicAdd(outside, (Word)1);
    }
    double strain = a.strain[p] + dt * e2;
    if (m.healing) strain = high(strain - dt * m.healing_rate * exp(-m.healing_factor * (m.healing_temperature + 273) / (T + 273)), 0.0);
    a.strain[p] = strain;
    a.strain_rate[p] = e2;
    double eta = viscosity(m, m.layers + PROPERTIES * a.layer[p], T, P, x[2], e2, strain);
    if (m.magmatism) eta *= melt(m, a, p, T, P);
    a.viscosity[p] = eta;
}

// The shallowest particle that melted, in 4 passes with the smallest value of: the depth; x of those within MELT_TIE_DEPTH of it; y
// of those with this x; the depth of the winner. The values are positive, so their order is that of their bits.
template <int D> __global__ void shallowest_kernel(Parameters m, Arrays a, int n, int pass, double depth, double xs, double ys, Word *best)
{
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= n || !(a.melt_increment[p] > 0)) return;
    const double e = m.offset, x = keep(a.coor[D * p], e, m.L[0] - e), y = D == 3 ? keep(a.coor[D * p + 1], e, m.L[1] - e) : 0.0;
    const double h = -keep(a.coor[D * p + D - 1], e - m.depth, -e);
    if (pass > 0 && h > depth) return;
    if (pass > 1 && x != xs) return;
    if (pass > 2 && y != ys) return;
    const double v = pass == 1 ? x : (pass == 2 ? y : h);
    atomicMin(best, (Word)__double_as_longlong(v));
}

// density of a particle (particle_density, reacted_density and density_difference)
static __device__ inline double density(const Parameters &m, const Arrays &a, const double *l, const Cell &c)
{
    const double rho = l[DENSITY];
    if (!m.reactions || (l[TABLE] < 0 && l[ECLOGITE] == rho)) return rho;
    const double T = interpolate<2>(m, a.T, c), P = interpolate<2>(m, a.P, c);
    if (T < m.minimum_temperature) return rho;
    if (l[TABLE] < 0) {
        const double line = m.eclogite_pressure + m.eclogite_clapeyron * (T - m.eclogite_temperature);
        return rho + (l[ECLOGITE] - rho) * keep((P - line) / m.eclogite_width + 0.5, 0.0, 1.0);
    }
    const int nT = (int)l[TABLE_NT], nP = (int)l[TABLE_NP];
    double s = keep((T - l[TABLE_T0]) / l[TABLE_DT], 0.0, nT - 1.0), t = keep((P - l[TABLE_P0]) / l[TABLE_DP], 0.0, nP - 1.0);
    const int i = s < nT - 2 ? (int)s : nT - 2, k = t < nP - 2 ? (int)t : nP - 2;
    const double *d = m.tables + (long long)l[TABLE] + i + (long long)nT * k;
    s -= i; t -= k;
    return m.reference_density + (1 - t) * ((1 - s) * d[0] + s * d[1]) + t * ((1 - s) * d[nT] + s * d[nT + 1]);
}

template <int D> __global__ void scatter_kernel(Parameters m, Arrays a, int n, long long nodes)
{
    int p = blockIdx.x * blockDim.x + threadIdx.x;
    if (p >= n) return;
    const double e = m.offset;
    double x[3] = {a.coor[D * p], D == 3 ? a.coor[D * p + 1] : 0.0, a.coor[D * p + D - 1]};
    if (D == 3) { x[0] = keep(x[0], e, m.L[0] - e); x[1] = keep(x[1], e, m.L[1] - e); x[2] = keep(x[2], e - m.depth, -e); }
    Cell c = find<D>(m, x);
    if (D == 2) { c.r[0] = keep(c.r[0], 0, 1); c.r[2] = keep(c.r[2], 0, 1); }
    const double *l = m.layers + PROPERTIES * a.layer[p];
    const double rho = D == 2 ? density(m, a, l, c) : l[DENSITY], eta = a.viscosity[p], rate = a.strain_rate[p];
    const double heat = l[HEAT] + (m.shear_heating ? m.shear_heating_scale * 4 * eta * rate * rate / rho : 0.0);
    for (int q = 0; q < (1 << D); q++) {
        const double w = weight<D>(c, q);
        double *s = a.sums + corner<D>(m.thermal, c.e[0], c, q);
        atomicAdd(s, w * rho);
        atomicAdd(s + nodes, w * heat);
        atomicAdd(s + 2 * nodes, w * rate);
        atomicAdd(s + 3 * nodes, w);
        atomicAdd(s + 7 * nodes, w * a.strain[p]);
        if (m.magmatism) {
            atomicAdd(s + 8 * nodes, w * a.depletion[p]);
            atomicAdd(s + 9 * nodes, w * a.melt[p]);
            atomicAdd(s + 10 * nodes, w * a.melt_increment[p]);
        }
    }
    double *s = a.sums + corner<D>(m.thermal, c.e[0], c, 0);
    atomicAdd(s + 4 * nodes, m.harmonic ? 1 / eta : eta);
    atomicAdd(s + 5 * nodes, m.harmonic ? 1 / l[DIFFUSIVITY] : l[DIFFUSIVITY]);
    atomicAdd(s + 6 * nodes, 1.0);
}

#define RETURN_ERROR(...) \
    do { \
        cudaError_t e_ = __VA_ARGS__; \
        if (e_ != cudaSuccess) return (int)e_; \
    } while (0)
static const int THREADS = 256;
static double *result = nullptr;                           // one value given back by the kernels

extern "C" int mandyoc_gpu_particle_sizes(int *parameters, int *arrays) { *parameters = sizeof(Parameters); *arrays = sizeof(Arrays); return PROPERTIES; }

// outside: particles out of the domain after the move. melted: position (x, y, depth) of the shallowest particle that melted, before the
// move; depth < 0 if none did
extern "C" int mandyoc_gpu_update_particles(const Parameters *m, const Arrays *a, int n, double tie, long long *outside, double *melted)
{
    *outside = 0; melted[2] = -1;
    if (n <= 0) return 0;
    const int blocks = (n - 1) / THREADS + 1;
    if (!result) RETURN_ERROR(cudaMalloc((void **)&result, sizeof(double)));
    RETURN_ERROR(cudaMemcpy(result, outside, sizeof(long long), cudaMemcpyHostToDevice));
    if (m->dimensions == 3) LAUNCH(update_kernel<3>, blocks, THREADS, *m, *a, n, (Word *)result);
    else LAUNCH(update_kernel<2>, blocks, THREADS, *m, *a, n, (Word *)result);
    RETURN_ERROR(cudaGetLastError());
    RETURN_ERROR(cudaMemcpy(outside, result, sizeof(long long), cudaMemcpyDeviceToHost));
    if (!m->magmatism) return 0;
    double best[4] = {0, 0, 0, 0};                         // smallest depth, x, y, depth of the winner
    for (int pass = 0; pass < 4; pass++) {
        double none = DBL_MAX;
        RETURN_ERROR(cudaMemcpy(result, &none, sizeof(double), cudaMemcpyHostToDevice));
        if (m->dimensions == 3) LAUNCH(shallowest_kernel<3>, blocks, THREADS, *m, *a, n, pass, best[0] + tie, best[1], best[2], (Word *)result);
        else LAUNCH(shallowest_kernel<2>, blocks, THREADS, *m, *a, n, pass, best[0] + tie, best[1], best[2], (Word *)result);
        RETURN_ERROR(cudaGetLastError());
        RETURN_ERROR(cudaMemcpy(&best[pass], result, sizeof(double), cudaMemcpyDeviceToHost));
        if (best[pass] == DBL_MAX) return 0;               // no particle melted
    }
    melted[0] = best[1]; melted[1] = best[2]; melted[2] = best[3];
    return 0;
}

extern "C" int mandyoc_gpu_scatter_particles(const Parameters *m, const Arrays *a, int n, long long nodes, double *sums)
{
    RETURN_ERROR(cudaMemset(a->sums, 0, 11 * nodes * sizeof(double)));
    if (n > 0) {
        const int blocks = (n - 1) / THREADS + 1;
        if (m->dimensions == 3) LAUNCH(scatter_kernel<3>, blocks, THREADS, *m, *a, n, nodes);
        else LAUNCH(scatter_kernel<2>, blocks, THREADS, *m, *a, n, nodes);
        RETURN_ERROR(cudaGetLastError());
    }
    return (int)cudaMemcpy(sums, a->sums, 11 * nodes * sizeof(double), cudaMemcpyDeviceToHost);
}
