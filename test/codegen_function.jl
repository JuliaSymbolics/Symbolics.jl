using Symbolics
using SymbolicUtils
using SymbolicUtils.Code
using SymbolicUtils: unwrap
using SparseArrays
using LinearAlgebra
using RuntimeGeneratedFunctions
using Serialization
using StaticArrays: MMatrix, SMatrix
import ForwardDiff

if VERSION >= v"1.11"
    @test Base.ispublic(Symbolics, :FunctionUnimplementedError)
end

RuntimeGeneratedFunctions.init(@__MODULE__)

@variables a b c1 c2 c3 d e g

ir = IRStructure{SymReal}()

@testset "NaNMath" begin
    oop, iip = Symbolics.codegen_function(ir, [sqrt(a), sin(b)], [[a, b]]; nanmath = true, sort_addmul = true)
    oop = eval(oop)
    @test all(isnan, @invokelatest oop([-1, Inf]))
    out = [0, 0.0]
    iip = eval(iip)
    @invokelatest iip(out, [-1, Inf])
    @test all(isnan, out)
end

@testset "Multiple arguments" begin
    h = [
        a + b + c1 + c2,
        c3 + d + e + g,
        0,
    ] # uses the same number of arguments as our application
    h_julia(a, b, c, d, e, g) = [
        a[1] + b[1] + c[1] + c[2],
        c[3] + d[1] + e[1] + g[1],
        0,
    ]
    function h_julia!(out, a, b, c, d, e, g)
        out .= [a[1] + b[1] + c[1] + c[2], c[3] + d[1] + e[1] + g[1], 0]
    end

    h_str = Symbolics.codegen_function(ir, h, [[a], [b], [c1, c2, c3], [d], [e], [g]]; sort_addmul = true)
    h_str2 = Symbolics.codegen_function(ir, h, [[a], [b], [c1, c2, c3], [d], [e], [g]]; sort_addmul = true)
    @test h_str[1] == h_str2[1]
    @test h_str[2] == h_str2[2]

    h_oop = eval(h_str[1])
    h_str_3 = Symbolics.codegen_function(ir, h, [[a], [b], [c1, c2, c3], [d], [e], [g]]; iip_config = (false, true), sort_addmul = true)
    h_str_4 = Symbolics.codegen_function(ir, h, [[a], [b], [c1, c2, c3], [d], [e], [g]]; iip_config = (true, false), sort_addmul = true)

    h_ip! = eval(h_str[2])
    h_ip_skip! = eval(Symbolics.codegen_function(ir, h, [[a], [b], [c1, c2, c3], [d], [e], [g]], skipzeros = true, sort_addmul = true)[2])

    h3_oop = let f = eval(h_str_3[1])
        (args...) -> @invokelatest f(args...)
    end
    h3_ip = let f = eval(h_str_3[2])
        (args...) -> @invokelatest f(args...)
    end
    h4_oop = let f = eval(h_str_4[1])
        (args...) -> @invokelatest f(args...)
    end
    h4_ip = let f = eval(h_str_4[2])
        (args...) -> @invokelatest f(args...)
    end
    inputs = ([1], [2], [3, 4, 5], [6], [7], [8])

    @test h_oop(inputs...) == h_julia(inputs...)
    out_1 = similar(h, Int)
    out_2 = similar(out_1)
    h_ip!(out_1, inputs...)
    h_julia!(out_2, inputs...)
    @test_throws Symbolics.FunctionUnimplementedError h3_oop(inputs...)
    @test out_1 == out_2
    h3_ip(out_1, inputs...)
    @test out_1 == out_2
    @test_throws Symbolics.FunctionUnimplementedError h4_ip(out_1, inputs...)
    @test h4_oop(inputs...) == h_julia(inputs...)
    out_1 = similar(h, Int)
    fill!(out_1, 10)
    h_ip_skip!(out_1, inputs...)
    @test out_1[3] == 10
    out_1[3] = 0
    @test out_1 == out_2
end

@testset "Disabled calling conventions across processes" begin
    julia = joinpath(Sys.BINDIR, Sys.iswindows() ? "julia.exe" : "julia")
    project = dirname(Base.active_project())
    worker = raw"""
        @assert VERSION == VersionNumber(ARGS[3])
        using Serialization, Symbolics
        oop, iip = deserialize(ARGS[1])
        if ARGS[2] == "oop"
            @assert Base.invokelatest(oop, [4.0]) == [8.0]
            disabled, args = iip, (zeros(1), [4.0])
        else
            out = zeros(1)
            Base.invokelatest(iip, out, [4.0])
            @assert out == [8.0]
            disabled, args = oop, ([4.0],)
        end
        @assert applicable(disabled, args...)
        @assert !applicable(disabled, args[1:end-1]...)
        @assert !applicable(disabled, args..., 1)
        err = try
            Base.invokelatest(disabled, args...)
            nothing
        catch e
            e
        end
        @assert err isa Symbolics.FunctionUnimplementedError
    """
    for (config, enabled) in (((true, false), "oop"), ((false, true), "iip"))
        expressions = Symbolics.codegen_function(ir, [2a], [[a]]; iip_config = config)
        functions = map(ex -> Core.eval(Main, ex), expressions)
        mktemp() do path, io
            serialize(io, functions)
            close(io)
            cmd = `$julia --startup-file=no --project=$project -e $worker $path $enabled $VERSION`
            @test success(run(ignorestatus(cmd)))
        end
    end
end

@testset "With unused arguments" begin
    h_skip = [a + b + c1; c2 + c3 + g] # skip d, e
    h_julia_skip(a, b, c, d, e, g) = [a[1] + b[1] + c[1]; c[2] + c[3] + g[1]]
    function h_julia_skip!(out, a, b, c, d, e, g)
        out .= [a[1] + b[1] + c[1]; c[2] + c[3] + g[1]]
    end

    h_str_skip = Symbolics.codegen_function(ir, h_skip, [[a], [b], [c1, c2, c3], [], [], [g]]; checkbounds = true, sort_addmul = true)
    h_oop_skip = let f = eval(h_str_skip[1])
        (args...) -> @invokelatest f(args...)
    end
    h_ip!_skip = let f = eval(h_str_skip[2])
        (args...) -> @invokelatest f(args...)
    end
    inputs_skip = ([1], [2], [3, 4, 5], [], [], [8])

    @test h_oop_skip(inputs_skip...) == h_julia_skip(inputs_skip...)
    out_1_skip = Array{Int64}(undef, 2)
    out_2_skip = similar(out_1_skip)
    h_ip!_skip(out_1_skip, inputs_skip...)
    h_julia_skip!(out_2_skip, inputs_skip...)
    @test out_1_skip == out_2_skip

    # Same as above, except test ability to call with non-matrix arguments (i.e., for `nt`)
    inputs_skip_2 = ([1], [2], [3, 4, 5], [], (a = 1, b = 2), [8])
    @test h_oop_skip(inputs_skip_2...) == h_julia_skip(inputs_skip_2...)
    out_1_skip_2 = Array{Int64}(undef, 2)
    out_2_skip_2 = similar(out_1_skip_2)
    h_ip!_skip(out_1_skip_2, inputs_skip_2...)
    h_julia_skip!(out_2_skip_2, inputs_skip_2...)
    @test out_1_skip_2 == out_2_skip_2
end

@testset "Multiple input scalar result" begin
    h_scalar = a + b + c1 + c2 + c3 + d + e + g
    h_julia_scalar(a, b, c, d, e, g) = a[1] + b[1] + c[1] + c[2] + c[3] + d[1] + e[1] + g[1]
    h_str_scalar, _ = Symbolics.codegen_function(ir, h_scalar, [[a], [b], [c1, c2, c3], [d], [e], [g]]; sort_addmul = true)
    h_str_scalar2, _ = Symbolics.codegen_function(ir, h_scalar, [[a], [b], [c1, c2, c3], [d], [e], [g]]; sort_addmul = true)
    @test h_str_scalar == h_str_scalar2

    h_oop_scalar = let f = eval(h_str_scalar)
        (args...) -> f(args...)
    end
    inputs = ([1], [2], [3, 4, 5], [6], [7], [8])
    @test h_oop_scalar(inputs...) == h_julia_scalar(inputs...)
end

@testset "Dependent variable arguments" begin
    @variables t x(t) y(t) k
    f = let _f = eval(Symbolics.codegen_function(ir, (x + y) / k, [[x, y, k]]; sort_addmul = true)[1])
        (args...) -> @invokelatest _f(args...)
    end
    @test f([1, 1, 2]) == 1

    f = let _f = eval(Symbolics.codegen_function(ir, [(x + y) / k], [[x, y, k]]; sort_addmul = true)[1])
        (args...) -> @invokelatest _f(args...)
    end
    @test f([1, 1, 2]) == [1]

    f = let _f = eval(Symbolics.codegen_function(ir, [(x + y) / k], [[x, y, k]]; sort_addmul = true)[2])
        (args...) -> @invokelatest _f(args...)
    end
    z = [0.0]
    f(z, [1, 1, 2])
    @test z == [1]

    f = let _f = eval(Symbolics.codegen_function(ir, sparse([1], [1], [(x + y) / k], 10, 10), [[x, y, k]]; sort_addmul = true)[1])
        (args...) -> @invokelatest _f(args...)
    end

    @test size(f([1.0, 1.0, 2])) == (10, 10)
    @test f([1.0, 1.0, 2])[1, 1] == 1.0
    @test sum(f([1.0, 1.0, 2])) == 1.0
end

@testset "Reshaped SparseMatrix" begin
    @variables a b c

    x = reshape(sparse([0 a 0; 0 b c]), 3, 2)
    f1, f2 = Symbolics.codegen_function(ir, x, [[a, b, c]]; sort_addmul = true)
    f1 = @RuntimeGeneratedFunction(f1)
    f2 = @RuntimeGeneratedFunction(f2)
    y = f1([1, 2, 3])
    @test y isa Base.ReshapedArray
    @test y.parent isa SparseMatrixCSC
    @test y.parent.rowval == x.parent.rowval
    @test y == [0 2; 0 0; 1 3]

    f1, f2 = Symbolics.codegen_function(ir, @views(x[2:3, 1:2]), [[a, b, c]]; sort_addmul = true)
    f1 = @RuntimeGeneratedFunction(f1)
    f2 = @RuntimeGeneratedFunction(f2)
    y = f1([1, 2, 3])
    @test y isa SparseMatrixCSC
    @test y == [0 0; 1 3]
end

@testset "ModelingToolkit.jl#800" begin
    @variables x
    y = sparse(1:3, 1:3, x)

    f1, f2 = Symbolics.codegen_function(ir, y, [x]; sort_addmul = true)
    sf1, sf2 = string(f1), string(f2)
    @test !contains(sf1, "CartesianIndex")
    @test !contains(sf2, "CartesianIndex")
    @test contains(sf2, ".nzval")
end

@testset "Issue#587" begin
    N = 100 # try with N = 5 and N = 100
    _S = sprand(N, N, 0.1)
    _Q = Array(sprand(N, N, 0.1))

    F(z) = [
        collect(_S * z)
        collect(_Q * z .^ 2)
    ]

    Symbolics.@variables z[1:N]

    sj = Symbolics.sparsejacobian(F(z), z)

    f_expr = Symbolics.codegen_function(ir, sj, [z]; sort_addmul = true)
    myf = eval(first(f_expr))
    J = @invokelatest myf(rand(N))

    @test typeof(J) <: SparseMatrixCSC
    @test nnz(J) == nnz(sj)
end

@testset "`wrap_code`" begin
    @variables x p t
    ex = t + p * x^2
    integrator = gensym(:MTKIntegrator)
    header = expr -> let integrator = integrator
        Func(
            [
                expr.args[1], expr.args[2], DestructuredArgs(
                    expr.args[3:end], integrator,
                    inds = [:p]
                ),
            ], [], expr.body
        )
    end
    f, _ = Symbolics.codegen_function(
        ir, ex, [[unwrap(x)], unwrap(t), [unwrap(p)]];
        wrap_code = (header, identity), sort_addmul = true
    )
    f = @RuntimeGeneratedFunction(f)
    p = (a = 10, p = [2])
    @test f([3], 1, p) == 19
end

@testset "Issue#658" begin
    @variables a, X1[1:3], X2[1:3]
    k = eval(Symbolics.codegen_function(ir, a * X1 + X2, [X1, X2, a]; sort_addmul = true)[1])
    @test @invokelatest(k(ones(3), ones(3), 1.5)) == [2.5, 2.5, 2.5]
end

@testset "`similarto`" begin
    @variables x[1:2]
    T = collect(unwrap(x .^ 2))
    fn = @RuntimeGeneratedFunction(Symbolics.codegen_function(ir, T, [collect(x)]; sort_addmul = true)[1])
    @test_throws MethodError fn((1.0, 2.0))
    fn = @RuntimeGeneratedFunction(Symbolics.codegen_function(ir, T, [collect(x)]; similarto = Array, sort_addmul = true)[1])
    @test fn((1.0, 2.0)) ≈ [1.0, 4.0]
end

@testset "`codegen_function` with `UpperTriangular`" begin
    function f_test(J, u)
        J[1, 1] = u[1]
        J[1, 2] = u[2]
        J[2, 1] = -u[1]
        J[2, 2] = -u[2]
        return nothing
    end

    @variables u[1:2]
    J = fill!(Array{Num}(undef, 2, 2), 0)
    f_test(J, u)
    up_J = UpperTriangular(J - Diagonal(J))

    out, fjac_upper_expr = Symbolics.codegen_function(ir, up_J, [u]; skipzeros = true, sort_addmul = true)
    fjac_upper_expr = @RuntimeGeneratedFunction(fjac_upper_expr)
    Jtmp = UpperTriangular(zeros(2, 2))
    utmp = rand(2)
    @test_nowarn fjac_upper_expr(Jtmp, utmp)
    @test Jtmp[3] == utmp[2]
end

@testset "Repeated codegen produces identical expressions" begin
    @variables t x(t) fn(..) y(t)
    expr = [x + fn(y + 2t), fn(x + 3sin(t)) * y]
    args = [[x, y], [fn], t]
    oopexprs = Expr[]
    iipexprs = Expr[]
    for i in 1:10
        foop, fiip = Symbolics.codegen_function(ir, expr, args; sort_addmul = true)
        push!(oopexprs, foop)
        push!(iipexprs, fiip)
    end
    @test allequal(oopexprs)
    @test allequal(iipexprs)
end


@testset "Issue#1999: out-of-place codegen over multiple sparse matrices" begin
    @variables x1999 y1999
    vals = [2.0, 3.0]
    # different nonzero counts
    mats_diff = [
        sparse([1, 2], [1, 2], [x1999, y1999], 2, 2),
        sparse([1], [1], [x1999 + y1999], 2, 2),
    ]
    expected_diff = [sparse([2.0 0.0; 0.0 3.0]), sparse([5.0 0.0; 0.0 0.0])]
    # equal nonzero counts but different sparsity patterns
    mats_same = [
        sparse([1], [1], [x1999], 2, 2),
        sparse([2], [2], [y1999], 2, 2),
    ]
    expected_same = [sparse([2.0 0.0; 0.0 0.0]), sparse([0.0 0.0; 0.0 3.0])]
    for (name, mats, expected) in (
            ("different nonzero counts", mats_diff, expected_diff),
            ("equal nonzero counts, different patterns", mats_same, expected_same),
        )
        @testset "$name" begin
            f_bf = let _f = eval(Symbolics.build_function(mats, [x1999, y1999])[1])
                (args...) -> @invokelatest _f(args...)
            end
            f_cg = let _f = eval(Symbolics.codegen_function(ir, mats, [[x1999, y1999]]; sort_addmul = true)[1])
                (args...) -> @invokelatest _f(args...)
            end
            for f in (f_bf, f_cg)
                got = f(vals)
                @test length(got) == length(expected)
                for (g, e) in zip(got, expected)
                    @test g isa SparseMatrixCSC
                    @test Matrix(g) == Matrix(e)
                    @test g.rowval == e.rowval
                    @test g.colptr == e.colptr
                end
            end
        end
    end
end

@testset "`CodegenFunctionOptions` struct interface" begin
    @variables a b c1 c2 c3 d e g
    @test (@doc Symbolics.CodegenFunctionOptions) !== nothing
    @test (@doc Symbolics.codegen_function) !== nothing
    @static if VERSION >= v"1.11"
        @test Base.ispublic(Symbolics, :CodegenFunctionOptions)
        @test Base.ispublic(Symbolics, :codegen_function)
    end
    # `CodegenFunctionOptions` is a single concrete type regardless of which options are set, so
    # functions that thread it through do not recompile per option-combination.
    @test isconcretetype(Symbolics.CodegenFunctionOptions)
    o1 = Symbolics.CodegenFunctionOptions(; nanmath = true)
    o2 = Symbolics.CodegenFunctionOptions(;
        nanmath = false, wrap_code = (x -> x, x -> x), checkbounds = true,
        iip_config = (true, false), sort_addmul = true, skipzeros = true, optimize = nothing
    )
    @test typeof(o1) === typeof(o2) === Symbolics.CodegenFunctionOptions

    # scalar/vector path: keyword form and struct form are identical
    kw = Symbolics.codegen_function(ir, [sqrt(a), sin(b)], [[a, b]]; nanmath = true, sort_addmul = true)
    st = Symbolics.codegen_function(
        ir, [sqrt(a), sin(b)], [[a, b]],
        Symbolics.CodegenFunctionOptions(; nanmath = true, sort_addmul = true)
    )
    @test string(kw) == string(st)

    # array path: keyword form and struct form are identical
    h = [a + b, c1 * c2, d / e]
    args = [[a], [b], [c1, c2, c3], [d], [e], [g]]
    kw2 = Symbolics.codegen_function(ir, h, args; skipzeros = true, checkbounds = true, sort_addmul = true)
    st2 = Symbolics.codegen_function(
        ir, h, args,
        Symbolics.CodegenFunctionOptions(; skipzeros = true, checkbounds = true, sort_addmul = true)
    )
    @test string(kw2) == string(st2)

    # unknown keyword arguments are dropped (backwards compatible with the old `kwargs...` sink)
    with_bogus = Symbolics.codegen_function(ir, [sqrt(a)], [[a]]; nanmath = true, sort_addmul = true, bogus = 42)
    without = Symbolics.codegen_function(ir, [sqrt(a)], [[a]]; nanmath = true, sort_addmul = true)
    @test string(with_bogus) == string(without)
end

# Records the `rewrites` that `codegen_function` hands to SymbolicUtils' code generation.
struct RewritesProbe end
const PROBED_REWRITES = Dict{Any, Any}()
function SymbolicUtils.Code.codegen_function!(
        ::RewritesProbe, cs::SymbolicUtils.Code.CodegenState{T},
        expr::SymbolicUtils.BasicSymbolic{T}, expr_idx::Integer
    ) where {T}
    merge!(PROBED_REWRITES, cs.rewrites)
    return SymbolicUtils.Code.codegen!(cs, expr_idx, cs(only(arguments(expr))))
end

@testset "`scalarize_single_element_regions`" begin
    @test Symbolics.CodegenFunctionOptions().scalarize_single_element_regions
    probe = SymbolicUtils.term(RewritesProbe(), unwrap(a); type = Real)
    # Both `codegen_function` methods: a symbolic expression and an array of them.
    for (expr, args) in ((probe, [a]), ([probe], [[a]])), setting in (nothing, true, false)
        empty!(PROBED_REWRITES)
        kwargs = setting === nothing ? (;) : (; scalarize_single_element_regions = setting)
        Symbolics.codegen_function(IRStructure{SymReal}(), expr, args; kwargs...)
        @test PROBED_REWRITES[:scalarize_single_element_regions] === something(setting, true)
    end

    # Longer than `SymbolicUtils.Code.FILL_ARR_LIMIT`, so the output is not scalarized as a whole.
    @variables p[1:20] q[1:20]
    regions = [[1:19], [20:20]]
    values = [unwrap(p[1:19] .+ q[1:19]), unwrap(p[20:20] .- q[1:1])]
    maker = SymbolicUtils.ArrayMaker{Symbolics.VartypeT}(regions, values)
    _, iip = Symbolics.codegen_function(ir, maker, [p, q])
    @test occursin("batched_setindex!", string(iip))
    # SymbolicUtils honours the rewrite from the first release after 4.50.0
    # (JuliaSymbolics/SymbolicUtils.jl#1154).
    if pkgversion(SymbolicUtils) > v"4.50.0"
        _, iip = Symbolics.codegen_function(ir, maker, [p, q]; scalarize_single_element_regions = false)
        @test !occursin("batched_setindex!", string(iip))
        f! = eval(iip)
        out = zeros(20)
        Base.invokelatest(f!, out, collect(1.0:20), collect(10.0:10:200))
        @test out ≈ [collect(1.0:19) .+ collect(10.0:10:190); 20.0 - 10.0]
    end
end

@testset "`fuse_broadcasts`" begin
    @test !Symbolics.CodegenFunctionOptions().fuse_broadcasts
    probe = SymbolicUtils.term(RewritesProbe(), unwrap(a); type = Real)
    for (expr, args) in ((probe, [a]), ([probe], [[a]])), setting in (nothing, true, false)
        empty!(PROBED_REWRITES)
        kwargs = setting === nothing ? (;) : (; fuse_broadcasts = setting)
        Symbolics.codegen_function(IRStructure{SymReal}(), expr, args; kwargs...)
        @test PROBED_REWRITES[:fuse_broadcasts] === something(setting, false)
    end

    # SymbolicUtils fuses from the release that adds `Code.FUSE_BROADCASTS_KEY`.
    if isdefined(SymbolicUtils.Code, :FUSE_BROADCASTS_KEY)
        @variables p[1:20] q[1:20]
        maker = SymbolicUtils.ArrayMaker{Symbolics.VartypeT}(
            [[1:19], [20:20]], [unwrap(p[2:20] .- 2 .* q[1:19]), unwrap(p[1:1] .+ q[20:20])]
        )
        _, iip = Symbolics.codegen_function(ir, maker, [p, q]; fuse_broadcasts = true)
        @test occursin("fused_materialize!", string(iip))
        f! = eval(iip)
        out = zeros(20)
        pv, qv = collect(1.0:20), collect(10.0:10:200)
        Base.invokelatest(f!, out, pv, qv)
        @test out == [pv[2:20] .- 2 .* qv[1:19]; pv[1] + qv[20]]
    end
end

@testset "`fuse_unalias`" begin
    @test Symbolics.CodegenFunctionOptions().fuse_unalias
    probe = SymbolicUtils.term(RewritesProbe(), unwrap(a); type = Real)
    for (expr, args) in ((probe, [a]), ([probe], [[a]]))
        empty!(PROBED_REWRITES)
        Symbolics.codegen_function(IRStructure{SymReal}(), expr, args)
        @test PROBED_REWRITES[:fuse_unalias] === true
        empty!(PROBED_REWRITES)
        Symbolics.codegen_function(IRStructure{SymReal}(), expr, args; fuse_unalias = false)
        @test PROBED_REWRITES[:fuse_unalias] === false
    end

    # SymbolicUtils updates in place from the release that adds `Code.FUSE_UNALIAS_KEY`.
    if isdefined(SymbolicUtils.Code, :FUSE_UNALIAS_KEY)
        @variables p[1:20] q[1:20] dt
        maker = SymbolicUtils.ArrayMaker{Symbolics.VartypeT}(
            [[1:10], [11:20]],
            [unwrap(p[1:10] .+ dt .* q[1:10]), unwrap(p[11:20] .- dt .* q[11:20])]
        )
        _, iip = Symbolics.codegen_function(
            ir, maker, [p, q, dt];
            fuse_broadcasts = true, fuse_unalias = false
        )
        @test occursin("fused_materialize_noalias!", string(iip))
        @test !occursin("unalias(", replace(string(iip), "noalias" => ""))
        f! = eval(iip)
        pv, qv = collect(1.0:20), collect(10.0:10:200)
        expected = [pv[1:10] .+ 0.5 .* qv[1:10]; pv[11:20] .- 0.5 .* qv[11:20]]
        Base.invokelatest(f!, pv, pv, qv, 0.5)
        @test pv == expected
    end
end

@testset "`fuse_output_eltype`" begin
    @test !Symbolics.CodegenFunctionOptions().fuse_output_eltype
    probe = SymbolicUtils.term(RewritesProbe(), unwrap(a); type = Real)
    for (expr, args) in ((probe, [a]), ([probe], [[a]])), setting in (nothing, true, false)
        empty!(PROBED_REWRITES)
        kwargs = setting === nothing ? (;) : (; fuse_output_eltype = setting)
        Symbolics.codegen_function(IRStructure{SymReal}(), expr, args; kwargs...)
        @test PROBED_REWRITES[:fuse_output_eltype] === something(setting, false)
    end

    # SymbolicUtils converts from the release that adds `Code.FUSE_OUTPUT_ELTYPE_KEY`.
    if isdefined(SymbolicUtils.Code, :FUSE_OUTPUT_ELTYPE_KEY)
        @variables p[1:20] q[1:20]
        maker = SymbolicUtils.ArrayMaker{Symbolics.VartypeT}([[1:20]], [unwrap(p .+ 0.1 .* q)])
        _, iip = Symbolics.codegen_function(
            ir, maker, [p, q]; fuse_broadcasts = true, fuse_output_eltype = true
        )
        f! = eval(iip)
        pv, qv = Float32.(1:20) ./ 3, Float32.(20:-1:1) ./ 7
        out = zeros(Float32, 20)
        Base.invokelatest(f!, out, pv, qv)
        @test out == pv .+ 0.1f0 .* qv
    end
end

@testset "`use_literal_pow`" begin
    @test Symbolics.CodegenFunctionOptions().use_literal_pow
    probe = SymbolicUtils.term(RewritesProbe(), unwrap(a); type = Real)
    for (expr, args) in ((probe, [a]), ([probe], [[a]])), setting in (nothing, true, false)
        empty!(PROBED_REWRITES)
        kwargs = setting === nothing ? (;) : (; use_literal_pow = setting)
        Symbolics.codegen_function(IRStructure{SymReal}(), expr, args; kwargs...)
        @test PROBED_REWRITES[:use_literal_pow] === something(setting, true)
    end

    # SymbolicUtils honours the rewrite from the release that adds `Code.USE_LITERAL_POW_KEY`.
    if isdefined(SymbolicUtils.Code, :USE_LITERAL_POW_KEY)
        @variables xlp
        oop, _ = Symbolics.codegen_function(ir, xlp^3, [[xlp]])
        @test occursin("literal_pow", string(oop))
        @test @invokelatest(eval(oop)([2])) == 8
        oop, _ = Symbolics.codegen_function(ir, xlp^3, [[xlp]]; use_literal_pow = false)
        @test !occursin("literal_pow", string(oop))
        @test @invokelatest(eval(oop)([2])) == 8
    end
end

@testset "In-place matrix product" begin
    # In-place functions for `A * B` from `build_function` and `codegen_function`
    function matmul_functions(sizeA, sizeB)
        A = only(@variables A[1:sizeA[1], 1:sizeA[2]])
        B = length(sizeB) == 1 ? only(@variables B[1:sizeB[1]]) :
            only(@variables B[1:sizeB[1], 1:sizeB[2]])
        f! = build_function(A * B, A, B; expression = Val(false))[2]
        g! = Symbolics.codegen_function(ir, A * B, [A, B])[2]
        return f!, @RuntimeGeneratedFunction(g!)
    end
    function allocations(f!, out, a, b)
        f!(out, a, b)
        return @allocated f!(out, a, b)
    end

    @testset "no allocations, same result: $T $sizeA * $sizeB" for T in (Float32, Float64, ComplexF64),
            (sizeA, sizeB) in (
                ((2, 2), (2, 2)), ((3, 3), (3, 3)), ((4, 4), (4, 4)), ((5, 3), (3, 7)),
                ((32, 32), (32, 32)), ((3, 3), (3,)), ((5, 3), (3,)), ((64, 32), (32,)),
            )
        a, b = rand(T, sizeA), rand(T, sizeB)
        expected = a * b
        # contiguous views of larger arrays
        va = view(rand(T, sizeA .+ 2), 2:(sizeA[1] + 1), 2:(sizeA[2] + 1))
        vb = view(rand(T, sizeB .+ 2), map(n -> 2:(n + 1), sizeB)...)
        vout = view(zeros(T, size(expected) .+ 2), map(n -> 2:(n + 1), size(expected))...)
        vexpected = va * vb
        for f! in matmul_functions(sizeA, sizeB)
            out = fill(T(NaN), size(expected))
            @test f!(out, a, b) === out
            @test isequal(out, expected)
            f!(vout, va, vb)
            @test isequal(vout, vexpected)
            @test allocations(f!, out, a, b) == 0
            @test allocations(f!, vout, va, vb) == 0
        end
    end

    @testset "output aliasing an input" begin
        for f! in matmul_functions((4, 4), (4, 4))
            a, b = rand(4, 4), rand(4, 4)
            expected = a * b
            for (out, x, y) in (
                    (x = copy(a); (x, x, b)),
                    (y = copy(b); (y, a, y)),
                    (x = copy(a); (reshape(x, 4, 4), x, b)),
                    (x = copy(a); (view(x, :, :), x, b)),
                )
                f!(out, x, y)
                @test out == expected
            end
            # partially overlapping views of one buffer
            buffer = rand(4, 6)
            x = view(buffer, :, 1:4)
            overlapping = x * b
            f!(view(buffer, :, 3:6), x, b)
            @test buffer[:, 3:6] == overlapping
            # distinct `Array`s over the same memory
            memory = rand(20)
            GC.@preserve memory begin
                x = unsafe_wrap(Array, pointer(memory), (4, 4))
                out = unsafe_wrap(Array, pointer(memory, 5), (4, 4))
                overlapping = x * b
                f!(out, x, b)
                @test out == overlapping
            end
        end
        for f! in matmul_functions((4, 4), (4,))
            a, x = rand(4, 4), rand(4)
            expected = a * x
            f!(x, a, x)
            @test x == expected
        end
    end

    # `mul!` rejects `out === a` even when empty, on Julia 1.10 and 1.11
    @testset "empty output that is also an input" begin
        for f! in matmul_functions((4, 4), (4, 4))
            a = zeros(0, 4)
            @test f!(a, a, ones(4, 4)) === a
            b = zeros(4, 0)
            @test f!(b, ones(4, 4), b) === b
        end
    end

    # `build_function` uses `copy!`, which needs matching axes
    @testset "offset-indexed output view" begin
        _, g! = matmul_functions((4, 4), (4, 4))
        a = rand(4, 4)
        offset = Base.IdentityUnitRange(2:5)
        buffer = zeros(5, 5)
        g!(view(buffer, offset, offset), a, a)
        @test buffer[2:5, 2:5] == a * a
    end

    @testset "fallback for other arrays and element types" begin
        # exact in binary: `x * y` can round differently here and in the generated function
        a, b = [1.0 2.0; 3.0 4.0] ./ 4, [5.0 6.0; 7.0 8.0] ./ 8
        for f! in matmul_functions((2, 2), (2, 2))
            for (out, x, y) in (
                    (zeros(BigFloat, 2, 2), big.(a), big.(b)),
                    (zeros(Int, 2, 2), [1 2; 3 4], [5 6; 7 8]),
                    (zeros(Float32, 2, 2), a, b),
                    (zeros(2, 2), Float32.(a), b),
                    (zeros(ComplexF64, 2, 2), a, b),
                    (zeros(ComplexF64, 2, 2), complex.(a, b), b),
                    (spzeros(2, 2), a, b),
                    (zeros(2, 2), sparse(a), b),
                    (zeros(2, 2), a', b),
                    (zeros(2, 2), a, transpose(b)),
                    (view(zeros(4, 2), 1:2:3, :), a, b),
                    (view(zeros(2, 2), :, 2:-1:1), a, b),
                    (zeros(2, 2), view(a, [2, 1], :), b),
                    (MMatrix{2, 2}(zeros(2, 2)), SMatrix{2, 2}(a), SMatrix{2, 2}(b)),
                    (zeros(2, 2), SMatrix{2, 2}(a), b),
                )
                f!(out, x, y)
                @test out == copyto!(similar(out), x * y)
            end
            dual = ForwardDiff.Dual.(a, b)
            out = similar(dual)
            f!(out, dual, dual)
            @test out == dual * dual
            @variables s t
            symbolic = [s t; t s]
            out = zeros(Num, 2, 2)
            f!(out, symbolic, symbolic)
            @test isequal(out, symbolic * symbolic)
            @test_throws DimensionMismatch f!(zeros(2, 2), rand(2, 3), rand(2, 2))
        end
    end

    # `mul!` has no `zero` for these, where the copy works
    @testset "union element type" begin
        T = Union{Float64, ComplexF32}
        for sizeB in ((4,), (4, 4)), f! in matmul_functions((4, 4), sizeB)
            a, b = fill!(Matrix{T}(undef, 4, 4), 1.0), fill!(Array{T}(undef, sizeB), 1.0)
            out = similar(b)
            f!(out, a, b)
            @test out == fill(4.0, sizeB)
        end
    end

    @testset "differently shaped output" begin
        f!, g! = matmul_functions((2, 2), (2, 2))
        a, b = rand(2, 2), rand(2, 2)
        # `build_function` uses `copy!`, which requires matching axes
        @test_throws ArgumentError f!(zeros(4, 1), a, b)
        # `codegen_function` uses `copyto!`, which only requires enough room
        for out in (zeros(4), zeros(4, 1), zeros(3, 3))
            g!(out, a, b)
            @test out[1:4] == vec(a * b)
        end
        f!, g! = matmul_functions((3, 3), (3,))
        a, x = rand(3, 3), rand(3)
        out = zeros(5)
        g!(out, a, x)
        @test out == [a * x; 0; 0]
        # `copy!` resizes a `Vector`
        f!(out, a, x)
        @test out == a * x
    end

    @testset "longer products" begin
        @variables A[1:3, 1:3] B[1:3, 1:3] C[1:3, 1:3] x[1:3]
        a, b, c, v = rand(3, 3), rand(3, 3), rand(3, 3), rand(3)
        for (expr, args, vals, expected) in (
                (A * B * C, [A, B, C], (a, b, c), a * b * c),
                (A * B * x, [A, B, x], (a, b, v), a * b * v),
                (2 * A * x, [A, x], (a, v), 2 * a * v),
                ((A + B) * x, [A, B, x], (a, b, v), (a + b) * v),
            )
            f! = build_function(expr, args...; expression = Val(false))[2]
            g! = eval(Symbolics.codegen_function(ir, expr, args)[2])
            out = similar(expected)
            f!(out, vals...)
            @test out ≈ expected
            out = similar(expected)
            Base.invokelatest(g!, out, vals...)
            @test out ≈ expected
        end
    end

    @testset "product bound to a name" begin
        @variables A[1:2, 1:2] B[1:2, 1:2] C[1:2, 1:2]
        p = A * B
        a, b, c = [1.0 2.0; 3.0 4.0], [5.0 6.0; 7.0 8.0], [9.0 10.0; 11.0 12.0]
        build(args...; kw...) = build_function(p, args...; expression = Val(false), kw...)[2]
        function codegen(args...; kw...)
            code = Symbolics.codegen_function(ir, p, Any[args...]; kw...)[2]
            return @RuntimeGeneratedFunction(code)
        end
        function check(f!, expected, vals...)
            out = fill(NaN, 2, 2)
            f!(out, vals...)
            @test out == expected
        end
        # binds the product to the third argument inside the in-place function
        function bind_product(f)
            body = Let([Assignment(unwrap(p), unwrap(C))], f.body, false)
            return Func(f.args, f.kwargs, body, f.pre)
        end
        # binds the factors, which are not arguments of the generated function
        function bind_factors(f)
            body = Let(
                [Assignment(unwrap(A), unwrap(C)), Assignment(unwrap(B), unwrap(C))],
                f.body, false
            )
            return Func(f.args, f.kwargs, body, f.pre)
        end

        for generate in (build, codegen)
            # the product is an argument
            check(generate(p), c, c)
            check(generate(A, p), c, a, c)
            # inside a destructured argument
            check(generate([p]), c, [c])
            check(generate(A, [p]), c, a, [c])
            # bound by `wrap_code`
            check(generate(A, B, C; wrap_code = (identity, bind_product)), c, a, b, c)
            check(generate(C; wrap_code = (identity, bind_factors)), c * c, c)
        end

        # bound by a rewrite rule in `states`
        states = SymbolicUtils.Code.LazyState()
        states.rewrites[unwrap(p)] = :C
        check(build(A, B, C; states), c, a, b, c)

        # with common subexpression elimination
        f! = build(A, B; cse = true)
        check(f!, a * b, a, b)
        @test allocations(f!, zeros(2, 2), a, b) == 0
        check(build(p; cse = true), c, c)
        check(build([p]; cse = true), c, [c])
        check(build(A, B, C; cse = true, wrap_code = (identity, bind_product)), c, a, b, c)
    end

    @testset "temporary used again is kept" begin
        product = Expr(:(=), :t, Expr(:call, *, :a, :b))
        reused = Expr(:block, product, Expr(:call, copy!, :out, :t), :t)
        @test Symbolics.use_mul_into!(copy(reused), copy!) == reused
    end

    # a splat is one `Expr` argument but any number of factors
    @testset "splatted operand" begin
        @variables A[1:2, 1:2] B[1:2, 1:2] Bs
        states = SymbolicUtils.Code.LazyState()
        states.rewrites[unwrap(B)] = Expr(:..., :Bs)
        f! = build_function(A * B, A, Bs; states, expression = Val(false))[2]
        a, b = [1.0 2.0; 3.0 4.0] ./ 4, [5.0 6.0; 7.0 8.0] ./ 8
        out = zeros(2, 2)
        f!(out, a, (b, a))
        @test out == a * b * a

        product = Expr(:call, *, :a, Expr(:..., :bs))
        for code in (
                Expr(:call, copy!, :out, product),
                Expr(:block, Expr(:(=), :t, product), Expr(:call, copy!, :out, :t), :out),
            )
            @test Symbolics.use_mul_into!(copy(code), copy!) == code
        end
    end
end
