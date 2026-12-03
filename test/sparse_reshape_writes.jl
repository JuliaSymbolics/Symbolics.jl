function test_sparse_reshape_writes(generate_iip)
    @variables a b
    args = [a, b]
    @testset "stored zero in an offset view" begin
        storage = sparse([1, 2], [2, 2], [7.0, 0.0], 2, 3)
        rhs = transpose(view(reshape(storage, 6, 1), 3:4, :))
        for skipzeros in (false, true)
            f! = eval(generate_iip(rhs, args, skipzeros))
            out = sparse([1, 1], [1, 2], fill(NaN, 2), 1, 2)
            @invokelatest f!(out, [3.0, 5.0])
            @test isequal(findnz(out), ([1, 1], [1, 2], [7.0, skipzeros ? NaN : 0.0]))
        end
    end
    @testset "array-valued sparse reshape" begin
        rhs = reshape(sparse([1, 2], [1, 2], [[a, 2a], [b, 2b]], 2, 2), 4, 1)
        f! = eval(generate_iip(rhs, args, false))
        out = sparse([1, 4], [1, 1], [fill(NaN, 2), fill(NaN, 2)], 4, 1)
        @invokelatest f!(out, [3.0, 5.0])
        @test findnz(out) == ([1, 4], [1, 1], [[3.0, 6.0], [5.0, 10.0]])
    end
    return @testset "partial view generation allocations" begin
        function generation_bytes(m)
            storage = sparse([1, 3, 7], [1, 2, 1], [a, b, a + b], m, m)
            rhs = transpose(view(reshape(storage, 2m, m ÷ 2), 1:(2m - 1), :))
            generate_iip(rhs, args, false)
            return @allocated generate_iip(rhs, args, false)
        end
        @test generation_bytes(256) <= generation_bytes(32) + 16_384
    end
end
