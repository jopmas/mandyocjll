# mpiexec -n N julia --project=. test/test_annulus_surface.jl   (or: julia --project=. test/mpirun.jl N test_annulus_surface.jl)
# Surface tracking in the annulus with a prescribed velocity, the periodic surface diffusion of the full ring, and
# the volume of melt (r/R_outer weight).
using Mandyocjll, MPI, Printf
const M = Mandyocjll
const comm = MPI.COMM_WORLD
report(ok, s) = MPI.Comm_rank(comm) == 0 && println("RESULT ", ok ? "OK   " : "FAIL ", "np=", MPI.Comm_size(comm), " ", s)

const R, D = 6371e3, 700e3

surface(x, z; mode = "none", kappa = 0.0, fs = nothing, ppe = 2) = M.Surface(x, Float64[], z, ppe, mode != "none", mode, kappa, 0.0, true, 0.0,
    0.6, 0.0, 0, Tuple{Float64, Int}[], Tuple{Float64, Float64}[], Tuple{Float64, Float64}[], fs)

function velocity_vector(da, f)
    v = M.LibPETSc.DMCreateGlobalVector(M.P, da)
    loc = M.LibPETSc.DMCreateLocalVector(M.P, da)
    M.global_to_local(da, M.fill_field!(v, da, f, 2), loc)
    return loc
end

"""
Rigid rotation u = Omega r plus a radial velocity W(theta) (independent of r): the logical velocity is (Omega R, W).
`geometry = :cartesian` runs the same logical velocity (U = Omega R) in a box, for the comparison of the sector.
Returns the surface (x, z) and the exact height at x: h0 at the start of the path plus the integral of W along it.
The resampling of every step (linear interpolation, as in the C++ code) diffuses the relief a little: with `ppe`
points per element the error falls as the square of the spacing.
"""
function rotated_surface(ring, steps; rk4 = false, geometry = :annulus, ppe = 8)
    span = ring ? 2pi : pi / 6
    Lx = span * R; Nx = ring ? 129 : 33
    m = M.ModelParameters(; Nx, Nz = 8, Lx, domain_depth = D, geometry, outer_radius = R, periodic_boundary = ring,
        use_runge_kutta_4 = rk4)
    t = 2.0e14                                   # 6.3 Myr
    shift = (ring ? 0.4 : 0.2) * Lx              # the ring: across the seam (x = 0 = Lx)
    omega = shift / (R * t); W0 = 3e3 / t         # 3 km of radial uplift at most
    W(x) = W0 * (0.5 + 0.5sinpi(4x / Lx))
    da = M.create_advection_mesh(m, M.create_velocity_mesh(m))
    u(k) = omega * (geometry == :annulus ? R + M.node_z(m, k) : R)
    lv = velocity_vector(da, (i, k) -> (u(k), W(M.node_x(m, i))))
    h0(x) = -10e3 + 2e3cospi(6x / Lx)
    x = collect(range(0, Lx, length = (Nx - 1) * ppe + 1))
    sf = surface(copy(x), h0.(x); ppe)
    dt = t / steps
    for _ in 1:steps
        M.advect_surface!(sf, m, da, lv, dt; runge_kutta_4 = rk4 ? (lv, lv) : nothing); M.interpolate_surface!(sf, m)
    end
    n = 400
    exact(xp) = h0(xp - shift) + sum(W(xp - shift * (1 - s)) for s in (0.5:n) ./ n) * t / n
    return sf.x, sf.z, exact.(sf.x), Lx
end

"Periodic diffusion of a sine on the full ring: decay of the amplitude against exp(-kappa k^2 t), and the mean."
function diffusion_error()
    Lx = 2pi * R; Nx = 257
    m = M.ModelParameters(; Nx, Nz = 5, Lx, domain_depth = D, geometry = :annulus, outer_radius = R, periodic_boundary = true)
    x = collect(range(0, Lx, length = (Nx - 1) * 2 + 1))
    kw = 2pi * 5 / Lx; kappa = 1e-2
    sf = surface(copy(x), -5e3 .+ 1e3 .* sin.(kw .* x); mode = "diffusion", kappa)
    mean0 = sum(sf.z[1:end-1]) / (length(x) - 1)
    t = 1 / (kappa * kw^2)                       # one e-folding time
    for _ in 1:20; M.surface_processes!(sf, m, t / 20); end
    amp = 2 * sum((sf.z[1:end-1] .- mean0) .* sin.(kw .* x[1:end-1])) / (length(x) - 1)
    return abs(amp / 1e3 - exp(-1)) / exp(-1), abs(sum(sf.z[1:end-1]) / (length(x) - 1) - mean0), abs(sf.z[end] - sf.z[1])
end

"Volume of melt with Phi = 1: the rule of the 2D code (nodes times element area) with the area of each node times r/R."
function melt_volume_error()
    errs = map((true, false)) do ring
        Lx = (ring ? 2pi : pi / 4) * R; Nx, Nz = 65, 15
        m = M.ModelParameters(; Nx, Nz, Lx, domain_depth = D, geometry = :annulus, outer_radius = R, periodic_boundary = ring)
        dT = M.create_thermal_mesh(m)
        Phi = M.fill_field!(M.LibPETSc.DMCreateGlobalVector(M.P, dT), dT, (i, k) -> 1.0)
        dz = D / (Nz - 1); dx = Lx / (Nx - 1)
        columns = ring ? Nx - 1 : Nx
        expected = columns * dx * dz * sum((R - D + k * dz) / R for k in 0:Nz-1)
        abs(M.melt_volume_annulus(m, dT, Phi) / expected - 1)
    end
    return maximum(errs)
end

"""
The same with a refined mesh, whose first and last elements have different sizes: the trapezoidal rule in x and z
with the r/R weight. Phi = 1 (the whole area of the ring) and Phi only at the seam (the columns i = 0 and Nx - 1).
"""
function melt_volume_error_refined()
    errs = map(Iterators.product((true, false), (true, false))) do (ring, everywhere)
        Lx = (ring ? 2pi : pi / 4) * R; Nx, Nz = 65, 15
        x_nodes = Lx .* (range(0, 1, length = Nx) .^ 1.5); z_nodes = -D .* (range(1, 0, length = Nz) .^ 1.3)
        x_nodes[end] = Lx
        m = M.ModelParameters(; Nx, Nz, Lx, domain_depth = D, geometry = :annulus, outer_radius = R, periodic_boundary = ring,
            x_nodes, z_nodes)
        dT = M.create_thermal_mesh(m)
        Phi = M.fill_field!(M.LibPETSc.DMCreateGlobalVector(M.P, dT), dT, (i, k) -> everywhere || i == 0 || i == Nx - 1 ? 1.0 : 0.0)
        width = everywhere ? Lx : (x_nodes[2] - x_nodes[1] + x_nodes[end] - x_nodes[end-1]) / 2
        w(z) = (R + z) / R                       # linear in z: the trapezoidal rule is exact
        expected = width * D * (w(-D) + w(0.0)) / 2
        abs(M.melt_volume_annulus(m, dT, Phi) / expected - 1)
    end
    return maximum(errs)
end

mutable struct FakeModel
    m::M.ModelParameters
    shallowest_melt::Union{NTuple{2, Float64}, NTuple{3, Float64}}
end

"""
Position of the extraction: the shallowest melt of all ranks, a tie (1 cm) won by the smallest x; without melt nothing
is extracted, and the volume waits for the next extraction.
"""
function melt_position_ok()
    rank, np = MPI.Comm_rank(comm), MPI.Comm_size(comm)
    m = M.ModelParameters(; Nx = 5, Nz = 5, Lx = 1e5, domain_depth = 1e5)
    s = FakeModel(m, M.no_melt(m)); ex = M.MeltExtraction(); quiet(_) = nothing
    waits = M.new_melt!(ex, s, 10.0, "m2", quiet)[1] == 0 && ex.previous_melt_volume == 0
    # one melt in the last rank only, the others without any
    rank == np - 1 && (s.shallowest_melt = (4e4, -5e4))
    volume, position = M.new_melt!(ex, s, 15.0, "m2", quiet)
    one = volume == 15 && position == (4e4, -5e4) && ex.previous_melt_volume == 15 && s.shallowest_melt == M.no_melt(m)
    # tie between the ranks
    s.shallowest_melt = (3e4 + 1e3 * (np - 1 - rank), -5e4 + 1e-3 * rank)
    tie = M.new_melt!(ex, s, 16.0, "m2", quiet)[2][1] == 3e4
    # 3D: a tie in x is won by the smallest y
    m3 = M.ModelParameters(; dimensions = 3, Nx = 5, Ny = 5, Nz = 5, Lx = 1e5, Ly = 1e5, domain_depth = 1e5)
    s3 = FakeModel(m3, (3e4, 2e4 + 1e3 * (np - 1 - rank), -5e4))
    three = M.new_melt!(M.MeltExtraction(), s3, 1.0, "m3", quiet) == (1.0, (3e4, 2e4, -5e4)) && s3.shallowest_melt == M.no_melt(m3)
    return waits && one && tie && three
end

function main()
    M.PETSc.initialize(M.P)
    for rk4 in (false, true)
        # sector: the annulus with u = Omega r is the box with U = Omega R, point by point
        xa, za, _, _ = rotated_surface(false, 40; rk4)
        xc, zc, _, _ = rotated_surface(false, 40; rk4, geometry = :cartesian)
        d = max(maximum(abs.(xa .- xc)), maximum(abs.(za .- zc)))
        report(d < 1e-6, @sprintf("annulus sector, rotation u = Omega r and radial uplift (%s): the same as the box with U = Omega R within %.1e m", rk4 ? "RK4" : "Euler", d))
        # full ring: across the seam, against the exact solution, with 120 steps (0.43 of an element per step, within
        # the reach of the ghosts as in a run with Courant 0.5); the error is the diffusion of the resampling of each
        # step, and falls as the square of the spacing of the points
        e = map((8, 16)) do ppe
            x, z, ex, _ = rotated_surface(true, 120; rk4, ppe)
            maximum(abs.(z .- ex))
        end
        # Euler keeps its first-order error in time (W varies along the path), so it falls less
        report(e[1] < 25 && e[2] < (rk4 ? 0.35 : 0.6) * e[1], @sprintf("annulus full ring, rotation by 0.4 of the ring across the seam and radial uplift (%s, 120 steps): largest error %.1f m (8 points per element), %.1f m (16); relief 4 km, uplift 3 km",
            rk4 ? "RK4" : "Euler", e...))
    end
    r, dmean, seam = diffusion_error()
    report(r < 2e-3 && dmean < 1e-9 && seam == 0, @sprintf("full ring, periodic surface diffusion: amplitude after one e-folding time off by %.1e, mean changed by %.1e m, seam %.1e m",
        r, dmean, seam))
    e = melt_volume_error()
    report(e < 1e-12, @sprintf("annulus, volume of melt (Phi = 1): relative error %.1e", e))
    e = melt_volume_error_refined()
    report(e < 1e-12, @sprintf("annulus with a refined mesh, volume of melt (Phi = 1, and only at the seam): relative error %.1e", e))
    report(melt_position_ok(), "extraction of the melt: at the shallowest melt of all ranks since the last extraction, nothing without melt")
    M.PETSc.finalize(M.P)
end
main()
