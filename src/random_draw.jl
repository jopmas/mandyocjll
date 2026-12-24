# Pseudorandom numbers of the particles: initial positions, added particles and random_initial_strain. The function is
# written here, and not taken from `hash` of Julia (which changed in Julia 1.13) or `rand_r` of the C library (which
# differs between macOS and Linux), so that the same input always starts from the same particles. Changing it changes
# the particles of every model: test/test_random_draw.jl fixes its values.

"Finalizer of SplitMix64 (Steele, Lea and Flood, 2014): spreads each bit of x over the 64 bits of the result."
function mix64(x::UInt64)
    x = (x ⊻ (x >> 30)) * 0xbf58476d1ce4e5b9
    x = (x ⊻ (x >> 27)) * 0x94d049bb133111eb
    return x ⊻ (x >> 31)
end

"64 bits that depend on all the integers and on their order."
mix_integers(values...) = foldl((h, v) -> mix64((h ⊻ (v % UInt64)) + 0x9e3779b97f4a7c15), values; init = UInt64(0))

# pseudorandom number in [-0.5, 0.5) that depends only on the particle (or on the step and the element): it does not
# change with the number of ranks (rand_r in Mandyoc depends on the rank)
unit_random(seed, id, k) = (mix_integers(seed, id, k) >> 11) * 2.0^-53 - 0.5

"Identifier of a position, for `unit_random` (+ 0.0: the same for -0.0 and 0.0)."
position_id(coordinates::Float64...) = mix_integers(map(c -> reinterpret(UInt64, c + 0.0), coordinates)...)
