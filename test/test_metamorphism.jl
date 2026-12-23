# julia --project=. test/test_metamorphism.jl [folder with a density_table_1.txt]
# Metamorphic reactions: densities of the line of eclogite and of a table, reader and its error messages.
include("../src/particle_swarm.jl"); include("../src/thermal.jl"); include("../src/stokes.jl"); include("../src/rheology.jl"); include("../src/reader.jl")
using Test
folder = mktempdir()
f(T, P) = -500 + 0.1T + 2e-7P                                # bilinear: the interpolation must be exact
Ts, Ps = range(200, 800, 7), range(0, 3e9, 5)
write(joinpath(folder, "density_table_1.txt"), "# comment\n7 5 200 800 0 3e9\n" * join(("$(f(T, P)) 3 0.1\n" for P in Ps for T in Ts)))
interfaces(rows) = (p = joinpath(folder, "interfaces.txt"); write(p, "C 1 1 1\nrho 3300 3000 2700\nH 0 0 0\nA 0 0 0\nn 0 0 0\nQ 0 0 0\nV 0 0 0\n$rows" * "-20000.0 -10000.0\n"^5); p)
m = ModelParameters(Nx = 5, Nz = 5)
read_layers(rows, d = Dict{String, String}(); m = m) = read_interfaces(interfaces(rows), m, d)
density(l, n, T, P) = has_reaction(l.reactions, n, l.layer_density[n]) ? reacted_density(l.reactions, n, l.layer_density[n], T, P) : l.layer_density[n]

@testset "metamorphic reactions" begin
    @test read_layers("").reactions === nothing
    @test read_layers("rho_eclogite 0 0 0\ndensity_table 0 0 0\n").reactions === nothing
    l = read_layers("rho_eclogite 0 3500 0\n")
    @test density(l, 1, 700.0, 3e9) == 3300 && density(l, 3, 700.0, 3e9) == 2700      # layers without reaction
    @test density(l, 2, 600.0, 1.5e9) ≈ 3250                                          # on the line: half
    @test density(l, 2, 700.0, 1.65e9) ≈ 3250                                         # Clapeyron slope
    @test density(l, 2, 600.0, 1.6e9) ≈ 3350 && density(l, 2, 600.0, 2.5e9) ≈ 3500 && density(l, 2, 600.0, 1.0e9) ≈ 3000
    @test density(l, 2, 399.0, 5e9) == 3000                                           # metastable
    l = read_layers("density_table 0 1 0\n", Dict("eclogite_temperature_min" => "100", "density_table_reference" => "3378"))
    for (T, P) in ((200.0, 0.0), (800.0, 3e9), (333.0, 1.234e9), (799.9, 2.999e9)); @test density(l, 2, T, P) ≈ 3378 + f(T, P); end
    @test density(l, 2, 1200.0, 1e10) ≈ 3378 + f(800, 3e9) && density(l, 2, 150.0, -1e6) ≈ 3378 + f(200, 0)   # border
    @test density(l, 2, 99.0, 1e9) == 3000 && density(l, 1, 500.0, 1e9) == 3300
    @test read_layers("density_table 0 1 0\n").reactions.reference_density == m.mantle_density
    @test_throws "both" read_layers("rho_eclogite 0 3500 0\ndensity_table 0 1 0\n")
    @test_throws "not found" read_layers("density_table 0 7 0\n")
    @test_throws "one value per layer" read_layers("density_table 0 1\n")
    @test_throws "positive" read_layers("rho_eclogite 0 3500 0\n", Dict("eclogite_pressure_width" => "0"))
    @test_throws "only available in 2D" read_layers("rho_eclogite 0 3500 0\n"; m = ModelParameters(dimensions = 3, Nx = 5, Ny = 1, Nz = 5))
    write(joinpath(folder, "density_table_2.txt"), "2 3 300 900 0 1e9\n1\n2\n3\n")
    @test_throws "3 points" read_layers("density_table 0 2 0\n")
end
