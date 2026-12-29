# julia -t 4 --project=. test/test_checkpoint.jl
# The zlib stream compressed by several threads (output.jl) and the arrays of the checkpoints (checkpoint.jl).
using Mandyocjll, Random, Test, Zlib_jll
const M = Mandyocjll

function uncompressed(bytes, n)
    out = Vector{UInt8}(undef, n); len = Ref{Culong}(n)
    r = ccall((:uncompress, libz), Cint, (Ptr{UInt8}, Ref{Culong}, Ptr{UInt8}, Culong), out, len, bytes, length(bytes))
    return r, len[] == n ? out : nothing
end

Threads.nthreads() == 1 && @warn "1 thread: the parallel compression is not tested (use julia -t 4)"
@testset "checkpoint arrays" begin
    block = M.ZLIB_BLOCK; random = Xoshiro(1)
    @testset "$n bytes, $kind, level $level" for n in (1, block - 1, block, block + 1, 2block, 5block + 12345), kind in (:random, :zeros, :mixed), level in (1, 6)
        data = kind == :zeros ? zeros(UInt8, n) : rand(random, UInt8, n)
        kind == :mixed && (data[1:n÷2] .= 7)
        @test uncompressed(M.zlib_compress(data, level), n) == (0, data)
    end
    @testset "$format" for format in (:zarr, :netcdf)       # the checkpoints are zarr with both output formats
        M.OUTPUT_FORMAT[] = format
        mktempdir() do dir
            for (name, a) in (("f", rand(random, 400_000)), ("i", Int32.(1:700_000)), ("m", rand(random, 2, 7, 5)), ("empty", Float64[]))
                M.write_checkpoint_array(dir, "x/$name", a, 1)
                @test M.read_checkpoint_array(dir, "x/$name", eltype(a), length(a)) == vec(a)
            end
        end
        @test isempty(M.NETCDF_PENDING)
    end
    M.OUTPUT_FORMAT[] = :zarr
end
