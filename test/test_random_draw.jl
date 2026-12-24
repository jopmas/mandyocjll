# julia test/test_random_draw.jl        (no PETSc)
# The pseudorandom numbers of the particles are the same in any version of Julia and on any system: fixed values,
# computed with an independent implementation in Python.
include("../src/random_draw.jl")
using Test

@testset "random draw" begin
    @test mix64(0x9e3779b97f4a7c15) == 0xe220a8397b1dcdaf        # first number of the published SplitMix64 with seed 0
    @test mix_integers(1, 0, 1) == 0x6c5795e14b3b7e33 && mix_integers(1, 0, 2) == 0x1cf38a51a82265f3
    @test unit_random(1, 0, 1) == -0.07678855180417277 && unit_random(1, 0, 2) == -0.3869088698046341
    @test unit_random(UInt64(1), 123456789, 1) == 0.13707662217369743
    @test unit_random(UInt64(7), UInt64(59199), 21) == 0.08572449318453856
    @test position_id(1.5e5, -2.0e4) == 0xa7bf76e6de7eec6d && position_id(0.0, 1.0, -1.0) == 0xe5bbcf7be3389afd
    @test position_id(-0.0, 1.0, -1.0) == position_id(0.0, 1.0, -1.0) != position_id(1.0, 0.0, -1.0)

    n = 10^6; x = [unit_random(1, id, 1) for id in 0:n-1]; z = [unit_random(1, id, 2) for id in 0:n-1]
    y = [unit_random(2, id, 1) for id in 0:n-1]                  # another seed
    mean(a) = sum(a) / n
    @test all(a -> -0.5 <= a < 0.5, x) && length(unique(x)) == n
    @test abs(mean(x)) < 1.5e-3 && abs(mean(x .^ 2) - 1 / 12) < 4e-4                             # 5 standard deviations
    @test all(a -> abs(mean(a)) < 5 / 12 / sqrt(n), (x .* z, x .* y, x[1:end-1] .* x[2:end]))    # no correlation
    boxes = zeros(Int, 32, 32); foreach((a, b) -> boxes[floor(Int, 32a)+17, floor(Int, 32b)+17] += 1, x, z)
    @test 1023 - 5sqrt(2 * 1023) < sum(c -> (c - n / 1024)^2, boxes) / (n / 1024) < 1023 + 5sqrt(2 * 1023)
end
