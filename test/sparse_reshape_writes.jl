function test_sparse_reshape_writes(generate_iip)
    @variables a b
    args = [a, b]
    @testset "stored zero with selectors $selectors" for (m, dims, selectors) in (
            (2, (6, 1), (3:4, :)),
            (2, (6, 1), ([3, 4], :)),
            (3, (9, 1), (4:2:6, :)),
            (2, (6, 1), (3:4, 1)),
            (2, (2, 1, 3), (:, 1, 2:2)),
        )
        storage = sparse([1, m], [2, 2], [7.0, 0.0], m, 3)
        rhs = transpose(view(reshape(storage, dims), selectors...))
        for skipzeros in (false, true)
            f! = eval(generate_iip(rhs, args, skipzeros))
            out = sparse([1, 1], [1, 2], fill(NaN, 2), 1, 2)
            @invokelatest f!(out, [3.0, 5.0])
            @test isequal(findnz(out), ([1, 1], [1, 2], [7.0, skipzeros ? NaN : 0.0]))
        end
    end
    @testset "array-valued sparse reshape with size $dims" for dims in ((4, 1), (2, 1, 2))
        rhs = reshape(sparse([1, 2], [1, 2], [[a, 2a], [b, 2b]], 2, 2), dims)
        f! = eval(generate_iip(rhs, args, false))
        storage = sparse([1, 4], [1, 1], [fill(NaN, 2), fill(NaN, 2)], 4, 1)
        out = dims == size(storage) ? storage : reshape(storage, dims)
        @invokelatest f!(out, [3.0, 5.0])
        @test findnz(storage) == ([1, 4], [1, 1], [[3.0, 6.0], [5.0, 10.0]])
    end
    return @testset "partial view generation allocations" begin
        function generation_bytes(m, rows)
            storage = sparse([1, 3, 7], [1, 2, 1], [a, b, a + b], m, m)
            rhs = transpose(view(reshape(storage, 2m, m ÷ 2), rows, :))
            generate_iip(rhs, args, false)
            return @allocated generate_iip(rhs, args, false)
        end
        @test generation_bytes(256, 1:511) <= generation_bytes(32, 1:63) + 16_384
        @test generation_bytes(1024, 1:2:2048) <= generation_bytes(512, 1:2:1024) + 16_384
    end
end
