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
    test_matching_sparse_patterns(generate_iip, args)
    test_skipzeros_matching_sparse_pattern(generate_iip, args)
    test_sparse_source_roundtrip(generate_iip, args)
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

function test_matching_sparse_patterns(generate_iip, args)
    S = transpose(sparse([3, 1], [1, 3], args, 3, 3))
    nonzeros_call(ex, out) = ex isa Expr && (
        (Meta.isexpr(ex, :call, 2) && ex.args[1] === nonzeros && ex.args[2] === out) ||
            any(arg -> nonzeros_call(arg, out), ex.args)
    )
    matching_branch(ex, out) = ex isa Expr && (
        (Meta.isexpr(ex, :if, 3) && nonzeros_call(ex.args[2], out)) ||
            any(arg -> matching_branch(arg, out), ex.args)
    )

    cases = (
        (
            S, sparse([3, 1], [1, 3], [5.0, 3.0], 3, 3),
            sparse([3, 1], [2, 3], [NaN, NaN], 3, 3),
            ([3, 3, 1], [1, 2, 3], [5.0, 0.0, 3.0]),
        ),
        (
            reshape(S, 9, 1), sparse([3, 7], [1, 1], [5.0, 3.0], 9, 1),
            sparse([1, 7], [1, 1], [NaN, NaN], 9, 1),
            ([1, 3, 7], [1, 1, 1], [0.0, 5.0, 3.0]),
        ),
        (
            reshape(S, 9), sparsevec([3, 7], [5.0, 3.0], 9),
            sparsevec([1, 7], [NaN, NaN], 9),
            ([1, 3, 7], [0.0, 5.0, 3.0]),
        ),
    )
    @testset "matching sparse pattern for size $(size(rhs))" for (rhs, expected, different, different_entries) in cases
        iip = generate_iip(rhs, args, false)
        @test matching_branch(iip, first(iip.args[1].args))
        f! = eval(iip)

        out = copy(expected)
        fill!(nonzeros(out), NaN)
        @test (@invokelatest f!(out, [3.0, 5.0])) === out
        @test findnz(out) == findnz(expected)
        @invokelatest f!(out, nonzeros(out))
        @test findnz(out) == (findnz(expected)[1:(end - 1)]..., [3.0, 5.0])

        @invokelatest f!(different, [3.0, 5.0])
        @test findnz(different) == different_entries
    end
    return
end

function test_skipzeros_matching_sparse_pattern(generate_iip, args)
    a = first(args)
    @testset "skipzeros matching sparse pattern" begin
        for (rhs, matching, other, other_entries) in (
                (
                    reshape(sparse([1, 2], [1, 2], [a, 0], 2, 2), 4),
                    sparsevec([1, 4], [NaN, 99.0], 4),
                    sparsevec([2, 4], [77.0, 99.0], 4),
                    ([1, 2, 4], [3.0, 77.0, 99.0]),
                ),
                (
                    transpose(sparse([1, 2], [1, 2], [a, 0], 2, 2)),
                    sparse([1, 2], [1, 2], [NaN, 99.0], 2, 2),
                    sparse([2, 2], [1, 2], [77.0, 99.0], 2, 2),
                    ([1, 2, 2], [1, 1, 2], [3.0, 77.0, 99.0]),
                ),
            )
            iip = generate_iip(rhs, args, true)
            @test occursin("_matches_sparse_pattern", string(iip))
            f! = eval(iip)
            @invokelatest f!(matching, [3.0, 5.0])
            @test nonzeros(matching) == [3.0, 99.0]
            @invokelatest f!(other, [3.0, 5.0])
            @test findnz(other) == other_entries
        end
    end
    @testset "skipzeros with one active entry" begin
        n = 32
        rows = 1:n
        columns = [2; 2:n]
        rhs = transpose(sparse(columns, rows, [a; zeros(n - 1)], n, n))
        iip = generate_iip(rhs, args, true)
        @test !occursin("_matches_sparse_pattern", string(iip))
        f! = eval(iip)

        matching = sparse(rows, columns, fill(19.0, n), n, n)
        @test (@invokelatest f!(matching, [3.0, 5.0])) === matching
        @test findnz(matching) == (collect(rows), columns, [3.0; fill(19.0, n - 1)])

        moved = sparse(rows, rows, fill(19.0, n), n, n)
        @invokelatest f!(moved, [3.0, 5.0])
        @test findnz(moved) == ([1; rows], [1; columns], [19.0; 3.0; fill(19.0, n - 1)])
    end
    return
end

function test_sparse_source_roundtrip(generate_iip, args)
    S = sparse([2, 1], [1, 3], args, 2, 3)
    @testset "generated source round-trip for size $(size(rhs))" for (rhs, matching, expected, other, other_entries) in (
            (
                reshape(S, 6), sparsevec([2, 5], [NaN, NaN], 6),
                [0.0, 3.0, 0.0, 0.0, 5.0, 0.0],
                sparsevec([1, 5], [NaN, NaN], 6), ([1, 2, 5], [0.0, 3.0, 5.0]),
            ),
            (
                transpose(S), sparse([1, 3], [2, 1], [NaN, NaN], 3, 2),
                [0.0 3.0; 0.0 0.0; 5.0 0.0],
                sparse([2, 3], [1, 1], [NaN, NaN], 3, 2),
                ([2, 3, 1], [1, 1, 2], [0.0, 5.0, 3.0]),
            ),
        )
        iip = generate_iip(rhs, args, false)
        f! = include_string(@__MODULE__, string(iip))
        @invokelatest f!(matching, [3.0, 5.0])
        @test collect(matching) == expected
        @test nonzeros(matching) == [3.0, 5.0] || nonzeros(matching) == [5.0, 3.0]
        @invokelatest f!(other, [3.0, 5.0])
        @test findnz(other) == other_entries
    end
    return
end

function test_sparse_wrapper_writes(generate_iip)
    @variables a b
    args = [a, b]
    S = sparse([2, 1], [1, 3], [a, b], 2, 3)
    Z = sparse([2, 1], [1, 3], [(2 + 3im) * a, (7 - 11im) * b], 2, 3)
    nans(n, T = Float64) = fill(T(NaN), n)
    cases = (
        (
            "transpose", transpose(S), [0.0 3.0; 0.0 0.0; 5.0 0.0],
            () -> sparse([1, 3], [2, 1], nans(2), 3, 2),
            () -> transpose(sparse([2, 1], [1, 3], nans(2), 2, 3)),
        ),
        (
            "complex adjoint", adjoint(Z), [0 6 - 9im; 0 0; 35 + 55im 0],
            () -> sparse([1, 3], [2, 1], nans(2, ComplexF64), 3, 2),
            () -> adjoint(sparse([2, 1], [1, 3], nans(2, ComplexF64), 2, 3)),
        ),
        (
            "real adjoint", adjoint(S), [0.0 3.0; 0.0 0.0; 5.0 0.0],
            () -> sparse([1, 3], [2, 1], nans(2), 3, 2),
            () -> adjoint(sparse([2, 1], [1, 3], nans(2), 2, 3)),
        ),
        (
            "rank-one reshape", reshape(S, 6), [0.0, 3.0, 0.0, 0.0, 5.0, 0.0],
            () -> sparsevec([2, 5], nans(2), 6),
            () -> reshape(sparse([2, 1], [1, 3], nans(2), 2, 3), 6),
        ),
        (
            "rank-two reshape", reshape(sparsevec([2, 5], [a, b], 6), 3, 2),
            [0.0 0.0; 3.0 5.0; 0.0 0.0],
            () -> sparse([2, 2], [1, 2], nans(2), 3, 2),
            () -> reshape(sparsevec([2, 5], nans(2), 6), 3, 2),
        ),
        (
            "adjoint of a rank-one reshape", adjoint(reshape(Z, 6)),
            [0 6 - 9im 0 0 35 + 55im 0],
            () -> sparse([1, 1], [2, 5], nans(2, ComplexF64), 1, 6),
            () -> adjoint(sparsevec([2, 5], nans(2, ComplexF64), 6)),
        ),
    )
    @testset "$name" for (name, rhs, expected, materialized, wrapped) in cases
        f! = eval(generate_iip(rhs, args, false))
        @testset "$kind destination" for (kind, destination) in
            (("materialized", materialized), ("wrapped", wrapped))
            out = destination()
            @invokelatest f!(out, [3.0, 5.0])
            @test collect(out) == expected
            @test nnz(out isa Union{SparseMatrixCSC, SparseVector} ? out : parent(out)) == 2
        end
        @testset "dense destination" begin
            out = fill(float(eltype(expected))(NaN), size(expected))
            @invokelatest f!(out, [3.0, 5.0])
            @test out == expected
        end
    end
    return
end

function test_rank_three_dense_writes(generate)
    @variables a b u[1:6]
    rhs = reshape(sparse([2, 1], [1, 3], [a, b], 2, 3), 3, 1, 2)
    oop, iip = generate(rhs, [a, b], false)
    f, f! = eval(oop), eval(iip)
    result = @invokelatest f([3.0, 5.0])
    out = fill!(similar(result, Float64), NaN)
    @invokelatest f!(out, [3.0, 5.0])
    @test vec(out) == [0.0, 3.0, 0.0, 0.0, 5.0, 0.0]

    f_skip! = eval(last(generate(rhs, [a, b], true)))
    out = fill!(similar(result, Float64), NaN)
    @invokelatest f_skip!(out, [3.0, 5.0])
    @test isequal(vec(out), [NaN, 3.0, NaN, NaN, 5.0, NaN])

    aliased_rhs = reshape(sparsevec([5], [u[2]], 6), 3, 1, 2)
    g! = eval(last(generate(aliased_rhs, collect(u), false)))
    buffer = collect(1.0:6.0)
    @invokelatest g!(buffer, buffer)
    return @test buffer == [0.0, 0.0, 0.0, 0.0, 2.0, 0.0]
end

function test_similar_destination_writes(generate)
    @variables a b
    S = sparse([2, 1], [1, 3], [a, b], 2, 3)
    @testset "$name" for (name, rhs) in (
            ("transpose", transpose(S)), ("adjoint", adjoint(S)),
            ("rank-one reshape", reshape(S, 6)), ("rank-two reshape", reshape(S, 3, 2)),
            ("rank-three reshape", reshape(S, 3, 1, 2)),
            ("reshaped transpose", reshape(transpose(S), 6)),
        )
        oop, iip = generate(rhs, [a, b], false)
        f, f! = eval(oop), eval(iip)
        result = @invokelatest f([3.0, 5.0])
        out = similar(result, Float64)
        storage = out isa Array ? out : parent(out)
        fill!(storage isa Array ? storage : nonzeros(storage), NaN)
        @invokelatest f!(out, [3.0, 5.0])
        @test collect(out) == collect(result)
    end
    return
end
