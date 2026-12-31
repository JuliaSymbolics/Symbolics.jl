using Symbolics
using SymbolicUtils
using Test
using LinearAlgebra
using Random: rand
using StableRNGs: StableRNG
using SymbolicUtils: symtype

# Transpose and multiply

@variables A[1:2, 1:3] B[1:3, 1:1] x[1:2] y[1:3] C::(Matrix{Real}) z::(Vector{Complex})

stype(T::Type{<:Number}) = Float64
stype(T::Type{<:Complex}) = Complex{Float64}

AA = [0.25 0.5 0.75; 0.5 1.0 0.125]
BB = [0.25 0.75; 0.5 0.125; 0.875 1.0]
xx = [0.25, 0.75]
yy = [0.25, 0.5, 0.75]

adjmul_leaf_nodes = (A, B, C, x, y, z, AA, BB, xx, yy)

function adjmul_rand_leaf(rng)
    a = rand(rng, adjmul_leaf_nodes)
    return rand(rng, Bool) ? a' : a
end
function isadjvec(x)
    return iscall(x) && (operation(x) === adjoint || operation(x) === transpose) && (
        ndims(arguments(x)[1]) == 1 ||
            ndims(arguments(x)[1]) == 2 && length(axes(arguments(x)[1], 2)) == 1
    )
end
isadjvec(x::Adjoint) = ndims(parent(x)) == 1
isadjvec(x::Transpose) = ndims(parent(x)) == 1
isdot(A, b) = isadjvec(A) && ndims(b) == 1

function rand_mul_expr(
        rng,
        a = adjmul_rand_leaf(rng),
        b = adjmul_rand_leaf(rng)
    )

    try
        a * b
    catch err1
        try
            rand(rng, stype(eltype(a)), size(a)...) * rand(rng, stype(eltype(b)), size(b)...)
        catch err2
            if typeof(err1) == typeof(err2)
                @test typeof(err1) == typeof(err2)
            else
                @test_skip typeof(err1) == typeof(err2)
            end
        end
    end
    sz = try
        size(a * b)
    catch err
        nothing
    end

    return if sz !== nothing
        if size(a) isa SymbolicUtils.Unknown || size(b) isa SymbolicUtils.Unknown
            return
        end

        if (isadjvec(Symbolics.unwrap(a)) && ndims(b) == 1) || isdot(a, b)
            if size(a * b) != ()
                println("a * b is wrong:")
                @show a b
                @show symtype(a) symtype(b)
                @show typeof(a) typeof(b)
                return @test size(a * b) == ()
            else
                return @test true
            end
        end

        ab_sample = rand(rng, stype(eltype(a)), size(a)...) * rand(rng, stype(eltype(b)), size(b)...)
        if size(a * b) == size(ab_sample)
            @test true
            @test (eltype(symtype(a * b)) <: Real && eltype(ab_sample) <: Real) || (eltype(ab_sample) <: Complex && eltype(symtype(a * b)) <: Complex)
        else
            println("a * b is wrong:")
            @show a b
            @show symtype(a) symtype(b)
            @show typeof(a) typeof(b)
            @show a * b
            @show isadjvec(Symbolics.unwrap(a))
            target_size = size(rand(rng, size(a)...) * rand(rng, size(b)...))
            @show target_size
            if target_size == (1,) && isadjvec(Symbolics.unwrap(a))
                target_size = ()
            end
            @test size(a * b) == target_size
        end
    end
end


@testset "fuzz ' and *" begin
    rng = StableRNG(42)
    for i in 1:1000
        rand_mul_expr(rng)
    end
end

## Mapreduce
#

CC = reshape(collect(1.0:24.0), 2, 3, 4)

mapreduce_leaf_nodes = [A, B, x, y, AA, BB, CC, xx, yy]

function mapreduce_rand_leaf(rng)
    a = rand(rng, adjmul_leaf_nodes)
    return rand(rng, Bool) ? a' : a
end

function rand_map_reduce(x = nothing; rng = StableRNG(42))
    x === nothing && (x = mapreduce_rand_leaf(rng))
    n = ndims(x)

    reducedims = rand(rng, 1:(n + 1), rand(rng, 0:n))

    init = rand(rng, [nothing, rand(rng, stype(eltype(x)))])
    function test_run(x)
        return if init == nothing
            sum(x, dims = reducedims)
        else
            sum(x, dims = reducedims, init = init)
        end
    end

    return @test size(test_run(rand(rng, stype(eltype(x)), size(x)...))) == size(test_run(x))
end
