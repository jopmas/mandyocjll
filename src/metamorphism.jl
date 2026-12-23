# Metamorphic reactions: density of a layer as a function of the local temperature and pressure (density_table.cpp of the
# branch metamorphism of mandyoc_jpm). Included by rheology.jl. 2D only.

"""
Table of a phase diagram (density_table_N.txt): density of the rock minus density of the mantle at the same T and P
(kg/m3), in a regular grid of T (oC, first index) and P (Pa). It can be computed, for example, with MAGEMin.
"""
struct DensityTable
    T0::Float64
    dT::Float64
    P0::Float64
    dP::Float64
    density_difference::Matrix{Float64}
end

"""
Derivatives of a table in relation to T and P: those of the bilinear interpolation, and 0 in the direction in which the
point is outside the table (the value at the border is constant).
"""
function table_derivatives(t::DensityTable, T, P)
    d = t.density_difference; nT, nP = size(d)
    a, b = (T - t.T0) / t.dT, (P - t.P0) / t.dP
    in_T, in_P = 0 <= a <= nT - 1, 0 <= b <= nP - 1
    a = clamp(a, 0.0, nT - 1.0); b = clamp(b, 0.0, nP - 1.0)
    i = min(trunc(Int, a), nT - 2); k = min(trunc(Int, b), nP - 2); a -= i; b -= k
    dT = in_T ? ((1 - b) * (d[i+2, k+1] - d[i+1, k+1]) + b * (d[i+2, k+2] - d[i+1, k+2])) / t.dT : 0.0
    dP = in_P ? ((1 - a) * (d[i+1, k+2] - d[i+1, k+1]) + a * (d[i+2, k+2] - d[i+2, k+1])) / t.dP : 0.0
    return dT, dP
end

"Bilinear interpolation; outside the table, the value at its border."
function density_difference(t::DensityTable, T, P)
    d = t.density_difference; nT, nP = size(d)
    a = clamp((T - t.T0) / t.dT, 0.0, nT - 1.0); b = clamp((P - t.P0) / t.dP, 0.0, nP - 1.0)
    i = min(trunc(Int, a), nT - 2); k = min(trunc(Int, b), nP - 2); a -= i; b -= k
    return (1 - b) * ((1 - a) * d[i+1, k+1] + a * d[i+2, k+1]) + b * ((1 - a) * d[i+1, k+2] + a * d[i+2, k+2])
end

"Reactions of the layers. A layer has a table, or a density of eclogite different from its density, or none."
Base.@kwdef struct MetamorphicReactions
    layer_table::Vector{Union{Nothing, DensityTable}}      # density_table
    layer_eclogite_density::Vector{Float64}                # rho_eclogite (the density of the layer: no reaction)
    reference_density::Float64 = 3300.0                    # density_table_reference: mantle of the tables
    eclogite_pressure::Float64 = 1.5e9                     # Pa
    eclogite_temperature::Float64 = 600.0                  # oC
    eclogite_clapeyron::Float64 = 1.5e6                    # Pa/K
    eclogite_pressure_width::Float64 = 0.5e9               # Pa
    minimum_temperature::Float64 = 400.0                   # eclogite_temperature_min (oC): below it, no reaction
    layer_entropy::Vector{Union{Nothing, DensityTable}} = fill(nothing, length(layer_table))   # entropy_table (J/kg/K), only with latent_heat = on
    latent_heat::Bool = false                              # latent_heat
end

"""
Density of the layer (1-based) at T (oC) and P (Pa); `rho` is its density without reactions. It depends only on the
local T and P: the particles keep no memory of the reactions, which are reversible.
"""
function reacted_density(r::MetamorphicReactions, layer, rho, T, P)
    T < r.minimum_temperature && return rho
    t = r.layer_table[layer]
    t === nothing || return r.reference_density + density_difference(t, T, P)
    line = r.eclogite_pressure + r.eclogite_clapeyron * (T - r.eclogite_temperature)      # half of the rock is eclogite
    return rho + (r.layer_eclogite_density[layer] - rho) * clamp((P - line) / r.eclogite_pressure_width + 0.5, 0.0, 1.0)
end

"""
Derivatives of the entropy of the reactions of the layer (J/kg/K) in relation to T and P, for the latent heat:
(cp + T dS/dT) DT/Dt = ... - T dS/dP DP/Dt. The entropy comes from a table (entropy_table_N.txt) or, in the line of
eclogite, from the Clapeyron slope: S = -slope * (1/rho - 1/rho_eclogite) * fraction.
"""
function entropy_derivatives(r::MetamorphicReactions, layer, rho, T, P)
    T < r.minimum_temperature && return 0.0, 0.0
    t = r.layer_entropy[layer]
    t === nothing || return table_derivatives(t, T, P)
    line = r.eclogite_pressure + r.eclogite_clapeyron * (T - r.eclogite_temperature)
    0 < (P - line) / r.eclogite_pressure_width + 0.5 < 1 || return 0.0, 0.0
    dP = -r.eclogite_clapeyron * (1 / rho - 1 / r.layer_eclogite_density[layer]) / r.eclogite_pressure_width
    return -r.eclogite_clapeyron * dP, dP
end
has_latent_heat(r::MetamorphicReactions, layer, rho) = r.latent_heat && (r.layer_entropy[layer] !== nothing ||
    (r.layer_table[layer] === nothing && r.layer_eclogite_density[layer] != rho))
has_reaction(r::MetamorphicReactions, layer, rho) = r.layer_table[layer] !== nothing || r.layer_eclogite_density[layer] != rho

"density_table_N.txt: after the comments (#), nT nP Tmin Tmax Pmin Pmax, then the points (first column), T varying faster."
function read_density_table(file)
    isfile(file) || error("$(basename(file)) not found (table of interfaces.txt)")
    lines = [l for l in strip.(eachline(file)) if !isempty(l) && !startswith(l, "#")]
    h = isempty(lines) ? Float64[] : [something(tryparse(Float64, x), NaN) for x in split(lines[1])]
    length(h) >= 6 && !any(isnan, h[1:6]) || error("$(basename(file)): the first line must be nT nP Tmin Tmax Pmin Pmax")
    nT, nP = Int(h[1]), Int(h[2])
    nT >= 2 && nP >= 2 && h[4] > h[3] && h[6] > h[5] || error("$(basename(file)): wrong limits or number of points")
    length(lines) - 1 == nT * nP || error("$(basename(file)) has $(length(lines) - 1) points, but nT*nP = $(nT * nP)")
    d = [parse(Float64, first(split(l))) for l in lines[2:end]]
    return DensityTable(h[3], (h[4] - h[3]) / (nT - 1), h[5], (h[6] - h[5]) / (nP - 1), reshape(d, nT, nP))
end

"Reactions of interfaces.txt (rows rho_eclogite, density_table and entropy_table) and param.txt, or nothing."
function read_reactions(rows, d, dir, m)
    latent = m.use_latent_heat
    none() = latent ? error("latent_heat = on: no layer has rho_eclogite or entropy_table") : nothing
    haskey(rows, "rho_eclogite") || haskey(rows, "density_table") || (latent && haskey(rows, "entropy_table")) || return none()
    rho = rows["rho"]; n = length(rho)
    eclogite, number = get(rows, "rho_eclogite", zeros(n)), get(rows, "density_table", zeros(n))
    entropy = latent ? get(rows, "entropy_table", zeros(n)) : zeros(n)
    length(eclogite) == length(number) == length(entropy) == n || error("rho_eclogite, density_table and entropy_table must have one value per layer ($n)")
    any(>(0), eclogite) || any(>(0), number) || any(>(0), entropy) || return none()
    m.dimensions == 2 || error("rho_eclogite, density_table and entropy_table are only available in 2D")
    any(l -> eclogite[l] > 0 && number[l] > 0, 1:n) && error("a layer has both rho_eclogite and density_table")
    any(l -> eclogite[l] > 0 && entropy[l] > 0, 1:n) && error("a layer has both rho_eclogite and entropy_table")
    latent && !any(>(0), entropy) && !any(l -> eclogite[l] > 0 && eclogite[l] != rho[l], 1:n) && none()
    tables(prefix, numbers) = Union{Nothing, DensityTable}[k > 0 ? read_density_table(joinpath(dir, "$(prefix)_$(Int(k)).txt")) : nothing for k in numbers]
    f(k, default) = haskey(d, k) ? parse(Float64, d[k]) : default
    width, reference = f("eclogite_pressure_width", 0.5e9), f("density_table_reference", -1.0)
    width > 0 || error("eclogite_pressure_width must be positive")
    return MetamorphicReactions(; layer_table = tables("density_table", number), layer_entropy = tables("entropy_table", entropy), latent_heat = latent,
        layer_eclogite_density = [e > 0 ? e : r for (e, r) in zip(eclogite, rho)], reference_density = reference > 0 ? reference : m.mantle_density,
        eclogite_pressure = f("eclogite_pressure", 1.5e9), eclogite_temperature = f("eclogite_temperature", 600.0),
        eclogite_clapeyron = f("eclogite_clapeyron", 1.5e6), eclogite_pressure_width = width, minimum_temperature = f("eclogite_temperature_min", 400.0))
end
