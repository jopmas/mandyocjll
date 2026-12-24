# mpiexec -n N julia --project=. test/test_magmatism.jl   (or: julia --project=. test/mpirun.jl N test_magmatism.jl)
# Where the melt is extracted: above the shallowest particle that melted since the last extraction, also when no
# particle melts in the last particle updates before the extraction. In 2D and 3D.
using Mandyocjll, MPI, Printf
const M = Mandyocjll
const comm = MPI.COMM_WORLD
report(ok, s) = MPI.Comm_rank(comm) == 0 && println("RESULT ", ok ? "OK   " : "FAIL ", "np=", MPI.Comm_size(comm), " ", s)

const LX, LY, D = 800e3, 200e3, 300e3
const SURFACE = -20e3

"Temperature (deg C): 500, and a hot anomaly centered on the fraction `fx` of the box."
hot(fx) = (x, y, z) -> 500 + 1600exp(-((x - fx * LX) / 60e3)^2 - ((y - 0.5LY) / 60e3)^2 - ((z + 150e3) / 40e3)^2)
cold(x, y, z) = 0.0

"Model at rest with rock below the surface and air above it."
function setup(three)
    dims = three ? (; dimensions = 3, Ny = 7, Ly = LY) : (;)
    m = M.ModelParameters(; Nx = 41, Nz = 16, Lx = LX, domain_depth = D, use_magmatism = true, dims...)
    two(v) = fill(v, 2)
    nodes = three ? m.Nx * m.Ny : m.Nx
    layers = M.LayerProperties(; layer_viscosity_factor = two(1.0), layer_density = [3300.0, 1.0], layer_radiogenic_heat = two(0.0),
        layer_pre_exponential_factor = two(1.0), layer_power_law_exponent = two(1.0), layer_activation_energy = two(0.0),
        layer_activation_volume = two(0.0), interface_depths = fill(SURFACE, nodes, 1))
    s = three ? M.Model3D(m, layers; temperature = (i, j, k) -> 0.0, velocity = (i, j, k) -> (0.0, 0.0, 0.0)) :
        M.Model(m, layers; temperature = (i, k) -> 0.0, velocity = (i, k) -> (0.0, 0.0))
    x = collect(range(0, LX, length = 2(m.Nx - 1) + 1)); y = three ? collect(range(0, LY, length = 2(m.Ny - 1) + 1)) : Float64[]
    z = three ? fill(SURFACE, length(x), length(y)) : fill(SURFACE, length(x))
    sf = M.Surface(x, y, z, 2, false, "none", 0.0, 0.0, true, 0.0, 0.6, 0.0, 0, Tuple{Float64, Int}[],
        Tuple{Float64, Float64}[], Tuple{Float64, Float64}[], nothing)
    return s, sf
end

"One particle update with the temperature T(x, y, z), without moving the particles, and the melt on the mesh."
function update!(s, T)
    m = s.m; x(i) = M.node_x(m, i); z(k) = M.node_z(m, k)
    if m.dimensions == 3
        M.fill_field3!(s.temperature, s.da_Thermal, (i, j, k) -> T(x(i), M.node_y(m, j), z(k)))
    else
        M.fill_field!(s.temperature, s.da_Thermal, (i, k) -> T(x(i), 0.5LY, z(k)))
    end
    M.particles!(s, 0.0)
    m.dimensions == 3 ? M.particles_to_mesh3!(m, s.layers, s.particle_swarm, s.da_Thermal, s.fields) :
        M.particles_to_mesh!(m, s.layers, s.particle_swarm, s.da_Thermal, s.fields, s.local_temperature, s.local_pressure_thermal_mesh)
end

"Coordinates of the shallowest particle of all ranks with dPhi > 0, straight from the particles."
function shallowest_melting_particle(s)
    d = s.m.dimensions
    c = M.with_field(copy, s.particle_swarm, M.PIC_COORDINATES, Float64)
    dphi = M.with_field(copy, s.particle_swarm, "dPhi", Float64)
    shallowest(points) = argmax(last, points)
    mine = [ntuple(_ -> -Inf, d); [ntuple(q -> c[d*(p-1)+q], d) for p in eachindex(dphi) if dphi[p] > 0]]
    return shallowest(MPI.Allgather([shallowest(mine)], comm))
end

"The point of the surface that rose the most."
function peak(sf)
    q = Tuple(CartesianIndices(sf.z)[argmax(sf.z)])
    return length(q) == 2 ? (sf.x[q[1]], sf.y[q[2]]) : (sf.x[q[1]],)
end

function main()
    M.PETSc.initialize(M.P)
    silent(_) = nothing
    for three in (false, true)
        s, sf = setup(three); ex = M.MeltExtraction(); name = three ? "3D" : "2D"
        spacing = LX / 40 / 2
        for fx in (0.7, 0.3)                     # the second one starts after an extraction, elsewhere
            sf.z .= SURFACE
            update!(s, hot(fx)); expected = shallowest_melting_particle(s)
            update!(s, cold); update!(s, cold)   # nothing melts in the last updates
            found = M.global_shallowest_melt(s)
            M.extract_melt!(ex, s, sf, silent)
            distance = maximum(abs.(peak(sf) .- expected[1:end-1]))
            report(all(abs.(found .- expected) .< 1e-6) && distance < spacing && abs(expected[1] - fx * LX) < 60e3,
                @sprintf("%s, anomaly at x = %.0f km: extracted at x = %.1f km, the shallowest particle that melted is at %.1f km", name, fx * LX / 1e3, found[1] / 1e3, expected[1] / 1e3))
        end
        # the volume on the mesh grows without melting (as when the particles move): it waits for new melt
        sf.z .= SURFACE; before = ex.previous_melt_volume
        M.LibPETSc.VecScale(M.P, s.fields.melt_fraction_field, 1.01)
        M.extract_melt!(ex, s, sf, silent)
        report(all(==(SURFACE), sf.z) && ex.previous_melt_volume == before, "$name: no extraction when no particle melted")
    end
    M.PETSc.finalize(M.P)
end
main()
