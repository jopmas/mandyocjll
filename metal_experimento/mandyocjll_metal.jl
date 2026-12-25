# mandyocjll com o pré-condicionador multigrid na GPU Metal (metal_pc.jl). Rode na pasta do cenário:
#
#   julia -t 4 --project=PASTA/metal_experimento PASTA/metal_experimento/mandyocjll_metal.jl -metal_mg [opções]
#   mpiexec -n 8 julia --project=... mandyocjll_metal.jl -metal_mg [opções]      (V-ciclo no processo 0)
#
# Opções do mandyocjll aceitas aqui: -i, -o, -seed, -strain_seed, -h_air; -metal_mg* (metal_pc.jl); o resto vai para o
# PETSc. Sem -metal_mg, roda o mandyocjll como sempre (útil para a referência com as mesmas condições).
using MPI
MPI.Init()
include(joinpath(@__DIR__, "metal_pc.jl"))
include(joinpath(@__DIR__, "metal_particles.jl"))

function main(args)
    o = Dict{String, String}(); rest = String[]; i = 1
    while i <= length(args)
        if args[i] in ("-i", "-o", "-seed", "-strain_seed", "-h_air")
            o[args[i]] = args[i+1]; i += 2
        else
            push!(rest, args[i]); i += 1
        end
    end
    rest, gp = install_metal_particles!(rest)
    petsc_options, st = install_metal_pc!(rest)
    folder = abspath(get(o, "-i", pwd())); out = abspath(get(o, "-o", folder))
    nums(T, k) = haskey(o, k) ? [parse(T, x) for x in split(o[k], ',')] : T[]
    t = @elapsed Mandyocjll.run_scenario(folder, out; seeds = nums(Int, "-seed"), strain_seeds = nums(Float64, "-strain_seed"),
        h_air = haskey(o, "-h_air") ? parse(Float64, o["-h_air"]) : nothing, petsc_options)
    st === nothing || report(st)
    gp === nothing || report_particles(gp)
    MPI.Comm_rank(MPI.COMM_WORLD) == 0 && println("mandyocjll_metal: tempo total ", round(t, digits = 1), " s")
end
main(ARGS)
