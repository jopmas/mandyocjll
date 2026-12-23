# julia --project=. test/test_options.jl
# Unknown options of param.txt and interfaces.txt, and src/options.jl against the options that src/ reads.
include("../src/options.jl")
using Test
source(f) = read(joinpath(@__DIR__, "..", "src", f), String)
names(pattern, text) = Set(m[1] for m in eachmatch(pattern, text))

@testset "options" begin
    reader = source("reader.jl")
    parameters = reader[findfirst("function ModelParameters(d", reader)[1]:findfirst("function read_interfaces", reader)[1]]
    # f("..."), b("...") and g("...") of ModelParameters; on("...") and num("...") elsewhere; d["..."], get(d, "...") and haskey(d, "...")
    in_use = names(r"(?<![\w.])[fbg]\(\"(\w+)\"", parameters)
    for f in ("reader.jl", "main.jl", "surface.jl", "fastscape.jl")
        f == "fastscape.jl" || union!(in_use, names(r"(?<![\w.])(?:on|num)\(\"(\w+)\"", source(f)))
        union!(in_use, names(r"(?:get|haskey)\(d, \"(\w+)\"", source(f)), names(r"\bd\[\"(\w+)\"\]", source(f)))
    end
    metamorphism = source("metamorphism.jl")
    union!(in_use, names(r"(?<![\w.])f\(\"(\w+)\"", metamorphism))
    union!(in_use, "fastscape_" .* names(r"num\(\"(\w+)\"", source("fastscape.jl")))
    @test length(in_use) > 100
    @test isempty(setdiff(in_use, PARAMETER_KEYS)) && isempty(setdiff(PARAMETER_KEYS, in_use))
    @test isempty(intersect(PARAMETER_KEYS, UNUSED_CPP_KEYS))
    interfaces = reader[findfirst("function read_interfaces", reader)[1]:findfirst("\"ASCII field", reader)[1]]
    @test names(r"rows\[\"(\w+)\"\]", interfaces) ∪ names(r"get_row\(\"(\w+)\"", interfaces) ∪
        names(r"(?:get|haskey)\(rows, \"(\w+)\"", metamorphism) == INTERFACE_KEYS

    said = String[]; say(a...) = push!(said, join(a))
    d = Dict("nx" => "11", "viscosity_maxx" => "1e25", "multigrid" => "1", "n_interfaces" => "2", "binary_output" => "False", "K_fluvial" => "2.0e-7", "sp_dt" => "0")
    @test report_ignored_options(d, ["C", "rho", "rho_eclogit"], say) == (["viscosity_maxx"], ["rho_eclogit"], ["K_fluvial", "multigrid"])
    @test length(said) == 3 && occursin("viscosity_maxx", said[1]) && occursin("rho_eclogit", said[2])
    empty!(said); report_ignored_options(Dict("nx" => "11"), ["C"], say)
    @test isempty(said)
    file = tempname(); write(file, "C 1 1\nrho 1 1\ndensity_table 0 1\n-1000.0 -5\n 2.0 3\n")
    @test interface_keys(file) == ["C", "rho", "density_table"]
end
