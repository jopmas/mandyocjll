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

@testset "latent heat" begin
    on = ModelParameters(Nx = 5, Nz = 5, use_latent_heat = true)
    # line of eclogite: S = -slope * (1/rho1 - 1/rho2) * fraction
    l = read_layers("rho_eclogite 0 3500 0\n"; m = on); r = l.reactions; dV = 1 / 3000 - 1 / 3500
    @test has_latent_heat(r, 2, 3000.0) && !has_latent_heat(r, 1, 3300.0)
    dT, dP = entropy_derivatives(r, 2, 3000.0, 600.0, 1.5e9)
    @test dP ≈ -1.5e6 * dV / 0.5e9 && dT ≈ 1.5e6^2 * dV / 0.5e9
    @test entropy_derivatives(r, 2, 3000.0, 600.0, 2.5e9) == (0.0, 0.0) == entropy_derivatives(r, 2, 3000.0, 399.0, 1.5e9)
    @test !has_latent_heat(read_layers("rho_eclogite 0 3500 0\n").reactions, 2, 3000.0)          # off by default
    # table
    cp(joinpath(folder, "density_table_1.txt"), joinpath(folder, "entropy_table_1.txt"))
    l = read_layers("entropy_table 0 1 0\n"; m = on); r = l.reactions
    @test all(entropy_derivatives(r, 2, 3000.0, 555.0, 1.2e9) .≈ (0.1, 2e-7)) && density(l, 2, 555.0, 1.2e9) == 3000
    @test all(isapprox.(entropy_derivatives(r, 2, 3000.0, 900.0, 1.2e9), (0.0, 2e-7); atol = 1e-15)) && entropy_derivatives(r, 2, 3000.0, 900.0, 1e10) == (0.0, 0.0)
    @test read_layers("entropy_table 0 1 0\n").reactions === nothing                             # latent_heat = off: not read
    @test !has_latent_heat(read_layers("density_table 0 1 0\nentropy_table 1 0 0\n"; m = on).reactions, 2, 3000.0)
    @test_throws "no layer" read_layers(""; m = on)
    @test_throws "no layer" read_layers("density_table 0 1 0\n"; m = on)
    @test_throws "both rho_eclogite and entropy_table" read_layers("rho_eclogite 0 3500 0\nentropy_table 0 1 0\n"; m = on)
    @test_throws "not found" read_layers("entropy_table 0 7 0\n"; m = on)
end

# Column with a constant velocity w through a transition: DT/Dt = -(T/cp) DS/Dt gives T2 = T1 exp(-dS/cp) at the other side
PETSc.initialize(P)
@testset "latent heat in a column, w = $w" for w in (-1.5e-9, 1.5e-9)
    slope, dV, P0, width, depth, cp = 3e6, 200 / 3300^2, 6.6e9, 0.8e9, 400e3, 1250.0
    m = ModelParameters(Nx = 4, Nz = 161, Lx = 7.5e3, domain_depth = depth, use_latent_heat = true, thermal_expansion_coefficient = 0.0,
        temperature_bc_top = w < 0, temperature_bc_bottom = w > 0, solver_relative_tolerance = 1e-10)
    dS(T, p) = (x = -slope * dV / 2 / width / cosh((p - P0 - slope * (T - 1300)) / width)^2; (-slope * x, x))
    dT, dv = create_thermal_mesh(m), create_velocity_mesh(m); field(d, f, dof = 1) = fill_field!(LibPETSc.DMCreateGlobalVector(P, d), d, f, dof)
    T, v, h, kf = field(dT, (i, k) -> 1300.0), field(dv, (i, k) -> (0.0, w), 2), field(dT, (i, k) -> 0.0), field(dT, (i, k) -> 1e-6)
    s = ThermalSolver(m, dT, dv, T); LZ, LT = field(dT, (i, k) -> 0.0), field(dT, (i, k) -> 0.0)
    p(k) = 3.3e4 * depth * (1 - k / (m.Nz - 1))
    for _ in 1:600                                                   # three times the time to cross the column
        PETSc.with_local_array!(LZ, LT, T; write = (true, true, false)) do lz, lt, t
            for n in eachindex(t); (a, b) = dS(t[n], p((n - 1) ÷ m.Nx)); lt[n] = a; lz[n] = 3.3e4b; end
        end
        thermal_step!(s, T, v, v, h, kf, 1.33e12; latent_heat_fields = (LZ, LT))
    end
    out = PETSc.with_local_array!(t -> t[w < 0 ? 1 : end], T; write = false)
    exact = 1573 * exp((w < 0 ? 1 : -1) * slope * dV / cp) - 273
    println("w = $w: $out, exact $exact")
    @test abs(out - exact) < 0.02 * abs(exact - 1300)
end
