# Coupling with FastScape (FastScapeLib, Braun & Willett, 2013; Yuan et al., 2019), sp_mode = fastscape.
# Include before surface.jl. The library (Fastscapelib_jll) keeps a single grid in global (Fortran module) variables,
# so FastScape runs only on rank 0 and the new surface is broadcast to the other ranks.
#
# In 3D the FastScape grid is the surface grid: the regular points of the surface (surface_particles_per_element per
# element in x and y). In 2D it is a regular grid in x with spacing fastscape_dx (default: the smallest element in
# x), coarser than the surface points (50 per element in the scenarios of tapIOca): the height is interpolated from
# the points to the grid, and the change made by FastScape back to the points. The profile is extended in y to a
# strip of 4 identical rows, spaced by fastscape_strip_width, with periodic boundaries in y: each row is a river of
# that width, so the drainage area of a point is the length of the profile upstream times fastscape_strip_width
# (with 3 rows the periodic boundary of FastScape mixes the rows; test/test_surface.jl checks the steady profile).
#
# At each step the tectonic change of the surface (its advection by the velocity of mandyocjll since the end of the
# last FastScape call) is given to FastScape as an uplift rate, and FastScape erodes and deposits during dt, in
# substeps of at most fastscape_dt_max years. The uplift is applied at each substep, interleaved with the erosion.
# With fastscape_marine the substep is also at most 0.25 dx^2 / max(kd_silt, kd_sand) (dx the smallest spacing of the
# grid): the marine diffusion of FastScape grows without bound above that (a rift of 2 km elements with the points of
# 40 m as the grid blew up when the basin went below the sea level; 0.6 was stable over 14 Myr, 62 was not).
using Fastscapelib_jll: libfastscapelib_fortran

# ---- FastScape API (FastScape_api.f90: arguments by reference, arrays with x varying fastest) -------------------
fs_init() = ccall((:fastscape_init_, libfastscapelib_fortran), Cvoid, ())
fs_setup() = ccall((:fastscape_setup_, libfastscapelib_fortran), Cvoid, ())
fs_execute_step() = ccall((:fastscape_execute_step_, libfastscapelib_fortran), Cvoid, ())
fs_set_nx_ny(nx, ny) = ccall((:fastscape_set_nx_ny_, libfastscapelib_fortran), Cvoid, (Ref{Cint}, Ref{Cint}), nx, ny)
fs_set_xl_yl(xl, yl) = ccall((:fastscape_set_xl_yl_, libfastscapelib_fortran), Cvoid, (Ref{Float64}, Ref{Float64}), xl, yl)
fs_set_dt(dt) = ccall((:fastscape_set_dt_, libfastscapelib_fortran), Cvoid, (Ref{Float64},), dt)
fs_set_bc(code) = ccall((:fastscape_set_bc_, libfastscapelib_fortran), Cvoid, (Ref{Cint},), code)
fs_init_h(h) = ccall((:fastscape_init_h_, libfastscapelib_fortran), Cvoid, (Ptr{Float64},), h)
fs_set_u(u) = ccall((:fastscape_set_u_, libfastscapelib_fortran), Cvoid, (Ptr{Float64},), u)
fs_copy_h!(h) = ccall((:fastscape_copy_h_, libfastscapelib_fortran), Cvoid, (Ptr{Float64},), h)
# state of FastScape for the checkpoints: basement (the sediments are h - b) and silt fraction (marine)
fs_copy_basement!(b) = ccall((:fastscape_copy_basement_, libfastscapelib_fortran), Cvoid, (Ptr{Float64},), b)
fs_set_basement(b) = ccall((:fastscape_set_basement_, libfastscapelib_fortran), Cvoid, (Ptr{Float64},), b)
fs_copy_f!(f) = ccall((:fastscape_copy_f_, libfastscapelib_fortran), Cvoid, (Ptr{Float64},), f)
fs_init_f(f) = ccall((:fastscape_init_f_, libfastscapelib_fortran), Cvoid, (Ptr{Float64},), f)
fs_set_erosional_parameters(kf, kfsed, m, n, kd, kdsed, g1, g2, p) = ccall((:fastscape_set_erosional_parameters_, libfastscapelib_fortran),
    Cvoid, (Ptr{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Ptr{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}),
    kf, kfsed, m, n, kd, kdsed, g1, g2, p)
fs_set_marine_parameters(sl, p1, p2, z1, z2, r, l, kds1, kds2) = ccall((:fastscape_set_marine_parameters_, libfastscapelib_fortran),
    Cvoid, (Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}, Ref{Float64}),
    sl, p1, p2, z1, z2, r, l, kds1, kds2)

"Parameters of FastScape read from param.txt (keys fastscape_*); units of FastScape: m and yr."
Base.@kwdef struct FastScapeParameters
    kf::Float64 = 1.0e-5                 # fastscape_kf: stream power coefficient of the bedrock (m^(1-2m)/yr)
    kfsed::Float64 = kf                  # fastscape_kfsed: the same for the sediments
    m::Float64 = 0.4                     # fastscape_m: exponent of the drainage area
    n::Float64 = 1.0                     # fastscape_n: exponent of the slope
    kd::Float64 = 1.0e-2                 # fastscape_kd: hillslope diffusivity of the bedrock (m2/yr)
    kdsed::Float64 = kd                  # fastscape_kdsed: the same for the sediments
    g::Float64 = 1.0                     # fastscape_g: deposition coefficient of the bedrock (dimensionless)
    gsed::Float64 = g                    # fastscape_gsed: the same for the sediments
    p::Float64 = -2.0                    # fastscape_p: exponent of the multiple flow direction; < -1.5: single direction
    boundary::String = "0101"            # fastscape_boundary: bottom (y = 0), right, top and left; 1 = fixed base level
    dt_max::Float64 = 5000.0             # fastscape_dt_max: longest substep (yr)
    strip_width::Float64 = 10000.0       # fastscape_strip_width (2D): width of the river of each row (m)
    dx::Float64 = 0.0                    # fastscape_dx (2D): spacing of the grid in x (m); 0: the smallest element
    marine::Bool = false                 # fastscape_marine: marine transport and deposition below the sea level
    porosity_silt::Float64 = 0.63        # fastscape_porosity_silt
    porosity_sand::Float64 = 0.49        # fastscape_porosity_sand
    porosity_depth_silt::Float64 = 1960.0 # fastscape_porosity_depth_silt: e-folding depth (m)
    porosity_depth_sand::Float64 = 3700.0 # fastscape_porosity_depth_sand (m)
    sand_ratio::Float64 = 0.5            # fastscape_sand_ratio: fraction of sand in the flux from the continent
    mixed_layer::Float64 = 100.0         # fastscape_mixed_layer: thickness of the mixed layer at the sea floor (m)
    kd_silt::Float64 = 300.0             # fastscape_kd_silt: marine diffusivity of the silt (m2/yr)
    kd_sand::Float64 = 500.0             # fastscape_kd_sand (m2/yr)
end

function FastScapeParameters(d::Dict{String, String})
    num(k, x) = parse(Float64, get(d, "fastscape_$k", string(x)))
    kf, kd, g = num("kf", 1.0e-5), num("kd", 1.0e-2), num("g", 1.0)
    boundary = strip(get(d, "fastscape_boundary", "0101"))
    occursin(r"^[01]{4}$", boundary) || error("fastscape_boundary = $boundary: use 4 digits 0 or 1 (bottom, right, top, left)")
    return FastScapeParameters(; kf, kfsed = num("kfsed", kf), m = num("m", 0.4), n = num("n", 1.0), kd, kdsed = num("kdsed", kd),
        g, gsed = num("gsed", g), p = num("p", -2.0), boundary, dt_max = num("dt_max", 5000.0), strip_width = num("strip_width", 10000.0),
        dx = num("dx", 0.0),
        marine = lowercase(get(d, "fastscape_marine", "false")) == "true",
        porosity_silt = num("porosity_silt", 0.63), porosity_sand = num("porosity_sand", 0.49),
        porosity_depth_silt = num("porosity_depth_silt", 1960.0), porosity_depth_sand = num("porosity_depth_sand", 3700.0),
        sand_ratio = num("sand_ratio", 0.5), mixed_layer = num("mixed_layer", 100.0), kd_silt = num("kd_silt", 300.0),
        kd_sand = num("kd_sand", 500.0))
end

"State of the coupling: the surface at the end of the last FastScape call (on all ranks) and the grid of FastScape."
mutable struct FastScapeCoupling
    p::FastScapeParameters
    nx::Int; ny::Int                     # grid of FastScape (ny = 4 in 2D)
    rows::Int                            # rows of the surface (1 in 2D)
    previous::Vector{Float64}            # surface of the grid after the last call, x varying fastest
    points::Vector{Float64}              # 2D: x of the surface points (empty in 3D: the grid is the surface)
    grid::Vector{Float64}                # 2D: x of the grid
    spacing::Float64                     # smallest spacing of the grid (m), for the marine diffusion
end

"Linear interpolation of the values `ya` at the increasing positions `xa` on the positions `xb` (constant beyond)."
function interpolate_linear(xa, ya, xb)
    out = similar(xb, Float64)
    for (k, x) in enumerate(xb)
        i = clamp(searchsortedlast(xa, x), 1, length(xa) - 1)
        r = clamp((x - xa[i]) / (xa[i+1] - xa[i]), 0.0, 1.0)
        out[k] = (1 - r) * ya[i] + r * ya[i+1]
    end
    return out
end

"""
Creates the grid of FastScape on rank 0 with the initial surface `z` (a vector in 2D, nx x ny in 3D), spanning
`Lx` (and `Ly` in 3D). In 2D `x` are the positions of the surface points and `dx` the spacing of the grid (0: that
of the points, as in 3D); the grid goes from 0 to Lx.
"""
function FastScapeCoupling(p::FastScapeParameters, z, Lx, Ly; x = Float64[], dx = 0.0)
    three = z isa AbstractMatrix
    if three
        nx, rows = size(z); ny = rows; points, grid, h0 = Float64[], Float64[], vec(copy(z))
        ny < 4 && error("sp_mode = fastscape needs at least 4 surface points in y (ny and surface_particles_per_element)")
        spacing = min(Lx / (nx - 1), Ly / (ny - 1))
    else
        rows, ny = 1, 4
        points = isempty(x) ? collect(range(0, Lx, length = length(z))) : collect(Float64, x)
        length(points) == length(z) || error("FastScape: $(length(points)) surface positions for $(length(z)) heights")
        nx =dx > 0 ? max(2, round(Int, Lx / dx) + 1) : length(z)
        grid = collect(range(0, Lx, length = nx)); spacing = Lx / (nx - 1)
        h0 = interpolate_linear(points, z, grid)
    end
    yl = three ? Ly : (ny - 1) * p.strip_width
    if MPI.Comm_rank(MPI.COMM_WORLD) == 0
        fs_init(); fs_set_nx_ny(nx, ny); fs_setup(); fs_set_xl_yl(Lx, yl)
        fs_init_h(three ? h0 : repeat(h0, ny))
        fs_set_erosional_parameters(fill(p.kf, nx * ny), p.kfsed, p.m, p.n, fill(p.kd, nx * ny), p.kdsed, p.g, p.gsed, p.p)
        # in 2D the strip is periodic in y, whatever the digits of y in fastscape_boundary
        fs_set_bc(parse(Int, three ? p.boundary : "0" * p.boundary[2] * "0" * p.boundary[4]))
    end
    return FastScapeCoupling(p, nx, ny, rows, h0, points, grid, spacing)
end

"Number of substeps of FastScape in `years`: at most fastscape_dt_max each, and the limit of the marine diffusion."
function fastscape_substeps(fs::FastScapeCoupling, years)
    p = fs.p
    longest = p.marine ? min(p.dt_max, 0.25 * fs.spacing^2 / max(p.kd_silt, p.kd_sand)) : p.dt_max
    return max(1, ceil(Int, years / longest - 1e-9))
end

"""
Erosion and deposition during dt (s) on the surface `z` (moved by the tectonics since the last call), with the
sea level `sea_level` (m, for fastscape_marine). Changes z in place, on all ranks.
"""
function fastscape_step!(fs::FastScapeCoupling, z, dt, sea_level)
    years = dt / SECONDS_PER_YEAR
    n = fastscape_substeps(fs, years)
    three = isempty(fs.points)
    before = three ? vec(z) : interpolate_linear(fs.points, z, fs.grid)    # the surface on the grid
    if MPI.Comm_rank(MPI.COMM_WORLD) == 0
        uplift = (before .- fs.previous) ./ years                    # tectonic change, m/yr
        fs_set_u(three ? uplift : repeat(uplift, fs.ny))
        p = fs.p
        p.marine && fs_set_marine_parameters(sea_level, p.porosity_silt, p.porosity_sand, p.porosity_depth_silt,
            p.porosity_depth_sand, p.sand_ratio, p.mixed_layer, p.kd_silt, p.kd_sand)
        fs_set_dt(years / n)
        for _ in 1:n; fs_execute_step(); end
        h = zeros(fs.nx, fs.ny); fs_copy_h!(h)
        new = three ? vec(h) : vec(sum(h; dims = 2) ./ fs.ny)         # 2D: mean of the rows of the strip
    else
        new = zeros(length(fs.previous))
    end
    MPI.Bcast!(new, 0, MPI.COMM_WORLD)
    if three
        vec(z) .= new                    # vec of a Matrix shares its memory
    else                                 # the change made by FastScape, interpolated back to the points
        z .+= interpolate_linear(fs.grid, new .- before, fs.points)
    end
    fs.previous .= new
    return z
end
