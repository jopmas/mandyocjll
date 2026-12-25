module Mandyocjll
for f in ("particle_swarm", "thermal", "thermal3d", "stokes", "stokes3d", "rheology", "rheology3d", "fastscape", "surface", "magmatism", "oceanic_crust", "reader", "particle_control", "output", "checkpoint", "main")
    include("$f.jl")
end
end
