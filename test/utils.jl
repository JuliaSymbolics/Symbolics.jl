using Symbolics
import Symbolics: symbolic_to_float, var_from_nested_derivative, unwrap, value,
                  isblock, flatten_expr!, get_variables, get_differential_vars,
                  is_singleton, diff2term, tosymbol, lower_varname,
                  degree, coeff
using Symbolics: gather_factor
import SymbolicUtils
using SymbolicUtils: symtype
import DynamicQuantities
import ForwardDiff
using SparseArrays
using Test

@testset "get_variables" begin
    @variables t x y z(t)

    ex1 = x + y + sin(z)
    vars1 = Symbolics.get_variables(ex1)
    @test length(vars1) == 3
    @test allunique(vars1)

    sorted_vars1 = Symbolics.get_variables(ex1)
    @test isequal(sorted_vars1, Set([x, y, z]))

    ex2 = x - y
    vars2 = Symbolics.get_variables(ex2)
    @test length(vars2) == 2
    @test allunique(vars2)

    sorted_vars2 = Symbolics.get_variables(ex2)
    @test isequal(sorted_vars2, Set([x, y]))

    @variables c(::Real)
    ex3 = c(x) + c(t) - c(c(t) + y)
    vars3 = Symbolics.get_variables(ex3)
    @test length(vars3) == 4

    sorted_vars3 = Symbolics.get_variables(ex3)
    @test isequal(sorted_vars3, Set([c, t, x, y]))
end

@testset "get_variables with an allowlist" begin
    @variables x y z w
    ex = x + y * z + sin(w)
    ux, uy = unwrap(x), unwrap(y)
    expected = Set([ux, uy])

    for allowed in ([x, y], [ux, uy], Set([ux, uy]), Set{Any}([ux, uy]), keys(Dict(ux => 1, uy => 2)))
        @test isequal(Set(get_variables(ex, allowed)), expected)
        buffer = Set()
        Symbolics.get_variables!(buffer, ex, allowed)
        @test isequal(buffer, expected)
    end

    # `IdSet` compares with `===`, but allowlist membership is decided by `isequal`
    ux_meta = SymbolicUtils.setmetadata(ux, Symbolics.VariableDefaultValue, 1.0)
    @test isequal(ux_meta, ux) && ux_meta !== ux
    idset = Base.IdSet{Any}()
    push!(idset, ux_meta)
    @test isequal(only(get_variables(ex, idset)), ux)

    # the allowlist may also be the output buffer
    allowed = Set([ux, uy])
    Symbolics.get_variables!(allowed, x + z, allowed)
    @test isequal(allowed, expected)

    # callbacks that mutate the allowlist do not affect the search in progress
    allowed = Set([ux])
    @test isequal(only(get_variables(x, allowed; is_atomic = _ -> (empty!(allowed); true))), ux)
    allowed = Set([ux, uy])
    recurse = ex -> (empty!(allowed); SymbolicUtils.iscall(ex))
    @test isequal(Set(get_variables(x + y, allowed; recurse)), expected)

    # searching against a `Set` does not allocate in proportion to its size
    function allowlist_allocations(n)
        vars = unwrap.(Symbolics.variables(:a, 1:n))
        allowed = Set(vars)
        buffer = empty(allowed)
        expr = vars[1] + vars[2]
        Symbolics.get_variables!(buffer, expr, allowed)
        return @allocated Symbolics.get_variables!(buffer, expr, allowed)
    end
    @test allowlist_allocations(10_000) < allowlist_allocations(10) + 10_000
end

@testset "symbolic_to_float" begin
    @variables x
    @test symbolic_to_float((1//2 * x)/x) isa Rational{Int}
    @test symbolic_to_float((1/2 * x)/x) isa Float64
    @test symbolic_to_float((1//2)*√(279//4)) isa Float64
    @test symbolic_to_float((big(1)//2)*√(279//4)) isa BigFloat
    @test symbolic_to_float((-1//2)*√(279//4)) isa Float64
end

@testset "var_from_nested_derivative" begin
    @variables t x(t) p(..)
    D = Differential(t)
    @test all(isequal.(var_from_nested_derivative(x), (x, 0)))
    @test all(isequal.(var_from_nested_derivative(D(x)), (x, 1)))
    @test all(isequal.(var_from_nested_derivative(p), (p, 0)))
    @test all(isequal.(var_from_nested_derivative(D(p(x))), (p(x), 1)))
end

@testset "fixpoint_sub maxiters" begin
    @variables x y
    VERSION >= v"1.11" && @test Base.ispublic(Symbolics, :fixpoint_sub)
    expr = Symbolics.fixpoint_sub(x, Dict(x => y, y => x))
    @test isequal(expr, y)
    expr = Symbolics.fixpoint_sub(x, Dict(x => y, y => x); maxiters = 9)
    @test isequal(expr, x)
end

@testset "public API docstrings" begin
    @test @doc(Symbolics.Arr) !== nothing
    @test @doc(Symbolics.NAMESPACE_SEPARATOR) !== nothing
    @test @doc(Symbolics.get_variables!) !== nothing
    @test @doc(Symbolics.map_subscripts) !== nothing
    @test @doc(Symbolics.@symbolic_wrap) !== nothing
    @test @doc(Symbolics.@wrapped) !== nothing
end

@testset "wrapper macro public API" begin
    VERSION >= v"1.11" && @test Base.ispublic(Symbolics, Symbol("@symbolic_wrap"))
    VERSION >= v"1.11" && @test Base.ispublic(Symbolics, Symbol("@wrapped"))
end

@testset "fixpoint_sub warn_maxiters" begin
    @variables x y
    # circular rules hit maxiters — warning should fire by default
    @test_logs (:warn,) Symbolics.fixpoint_sub(x, Dict(x => y, y => x); maxiters = 9)
    # warn_maxiters = false suppresses the warning
    @test_logs Symbolics.fixpoint_sub(x, Dict(x => y, y => x); maxiters = 9, warn_maxiters = false)
    # FixpointSubstituter directly
    @variables x y
    subber = Symbolics.FixpointSubstituter{false}(Dict(x => y, y => x); maxiters = 9, warn_maxiters = false)
    @test_logs isequal(subber(x), x)
end

@testset "Issue#1342 substitute working on called symbolics" begin
    @variables p(::Real) x y
    arg = unwrap(substitute(p(x), [p => identity]))
    @test iscall(arg) && operation(arg) == identity && isequal(only(arguments(arg)), x)
    @test unwrap_const(unwrap(substitute(p(x), [p => sqrt, x => 4.0]; fold = Val(true)))) ≈ 2.0
    arg = unwrap_const(Symbolics.fixpoint_sub(p(x), [p => sqrt, x => 2y + 3, y => 1.0 + p(4)]; fold = Val(true)))
    @test arg ≈ 3.0
end

# Helper Functions
@variables x y z t u(x, t) v(t) w[1:2]

@testset "isblock" begin
    @test isblock([Expr(:block, :(x + y))]) == true
    @test isblock([Expr(:call, :f, x, y)]) == false
    @test isblock([Expr(:block, :(begin x; y; end))]) == true
    @test isblock([Expr(:return, :(x + y))]) == false
end

@testset "flatten_expr!" begin
    expr = Expr(:block, :(x + y))
    @test flatten_expr!(expr.args) == Any[:(x + y)]

    expr2 = Expr(:block, :(begin x + y; z; end))
    @test flatten_expr!(expr2.args) == Any[:(x + y), :z]
end

@testset "is_singleton" begin
    @test is_singleton(x) == false
    @test is_singleton(sin(x)) == false
    @test is_singleton(u) == false
end

@testset "tosymbol" begin
    expr1 = sin(x)
    @test tosymbol(expr1) == Symbol("sin(x)")

    expr2 = cos(y)
    @test tosymbol(expr2) == Symbol("cos(y)")

    expr4 = u
    @test tosymbol(expr4) == Symbol("u(x, t)")
end

@testset "degree" begin
    expr1 = x^2 + y^3
    @test degree(expr1, x) == 2
    @test degree(expr1, y) == 3

    expr2 = x * y^2 + x^3
    @test degree(expr2, x) == 3
    @test degree(expr2, y) == 2

    expr3 = 1
    @test degree(expr3, x) == 0
end

@testset "coeff" begin
    expr1 = 3x + 2y
    @test coeff(expr1, x) == 3
    @test coeff(expr1, y) == 2
    @test coeff(expr1, x^2) == 0

    expr2 = x^2 + 3x + 2
    @test coeff(expr2, x) == 3
    @test coeff(expr2, x^2) == 1
end

@testset "gather_factor" begin
    @variables a b x y

    # basic single-variable collection
    @test isequal(expand(gather_factor(3x + 2x, x) - 5x), 0)

    # issue example: collect w.r.t. x
    expr = a*b*x + a*b + b*x
    gx = gather_factor(expr, x)
    @test isequal(expand(gx - expr), 0)
    @test isequal(Symbolics.coeff(gx, x), a*b + b)
    # constant part (x^0) should equal a*b; verify via expand after subtracting
    @test isequal(expand(gx - (a*b + b)*x - a*b), 0)

    # collect w.r.t. b
    gb = gather_factor(expr, b)
    @test isequal(expand(gb - expr), 0)
    @test isequal(Symbolics.coeff(gb, b), a*x + a + x)

    # quadratic in x
    quad = x^2 + 2x + 1
    gq = gather_factor(quad, x)
    @test isequal(expand(gq - quad), 0)
    @test isequal(Symbolics.coeff(gq, x^2), 1)
    @test isequal(Symbolics.coeff(gq, x), 2)

    # higher-degree terms
    expr2 = a*x^2 + b*x^2 + a*x
    gx2 = gather_factor(expr2, x)
    @test isequal(expand(gx2 - expr2), 0)
    @test isequal(Symbolics.coeff(gx2, x^2), a + b)
    @test isequal(Symbolics.coeff(gx2, x), a)

    # constant-only expression (no sym)
    @test isequal(gather_factor(a*b, x), a*b)

    # expr is already just sym
    @test isequal(gather_factor(x, x), x)

    # multi-symbol: sequential collection
    expr3 = a*x + b*x + a*y + b*y
    gxy = gather_factor(expr3, [x, y])
    @test isequal(expand(gxy - expr3), 0)
end

@testset "diff2term" begin
    @variables x t u(x, t) z(t)
    Dt = Differential(t)
    Dx = Differential(x)

    test_var = x
    result = diff2term(test_var)
    @test result === x

    test_nested_derivative = Dx(Dt(Dt(u)))
    result = diff2term(Symbolics.value(test_nested_derivative))
    @test symtype(result) === Real

    @testset "staged diff2term on arrays" begin
        @variables t x(t)[1:2]
        D = Differential(t)
        xt = diff2term(unwrap(D(x[1])))
        xtt = diff2term(D(xt))
        xtt_true = diff2term(unwrap(D(D(x[1]))))
        @test isequal(xtt, xtt_true)
    end
    @testset "array indexing" begin
        for dims in ((4,), (3, 4))
            @variables t x(t)[(1:n for n in dims)...]
            D = Differential(t)
            indices = length(dims) == 1 ?
                ((2,), (2:3,), (1:2:3,), (:,)) :
                ((2, 1), (2:3, 1), (1:2:3, 2), (:, 2:3), (1:2, 2:3))
            for idx in indices
                @test isequal(diff2term(D(x[idx...])), diff2term(D(x))[idx...])
                @test isequal(diff2term(D(D(x[idx...]))), diff2term(D(D(x)))[idx...])
            end
        end
    end

    @testset "diff2term rejects derivatives of non-variables" begin
        @variables t x(t) y(t)
        D = Differential(t)
        err1 = try
            diff2term(value(D(x * exp(-1 / y))))
            nothing
        catch e
            e
        end
        @test err1 isa ArgumentError
        @test occursin("expand_derivatives", sprint(showerror, err1))

        err2 = try
            diff2term(value(D(-x - y + 1)))
            nothing
        catch e
            e
        end
        @test err2 isa ArgumentError
        @test occursin("expand_derivatives", sprint(showerror, err2))
    end
end

@testset "get_differential_vars" begin
    @variables t x u(x, t) v(t) w[1:2]
    Dt = Differential(t)
    Dx = Differential(x)

    # Test with no differentials
    expr1 = u + v + x
    diff_vars1 = Symbolics.get_differential_vars(expr1)
    @test length(diff_vars1) == 0

    # Test with single differential
    expr2 = Dt(u) + u
    diff_vars2 = Symbolics.get_differential_vars(expr2)
    @test length(diff_vars2) == 1
    @test isequal(diff_vars2[1], Dt(u))

    # Test with multiple differentials
    expr3 = Dx(u) + Dt(u) + sin(Dt(v))
    diff_vars3 = Symbolics.get_differential_vars(expr3)
    @test length(diff_vars3) == 3
    @test any(isequal(Symbolics.value(Dt(u))), diff_vars3)
    @test any(isequal(Symbolics.value(Dx(u))), diff_vars3)
    @test any(isequal(Symbolics.value(Dt(v))), diff_vars3)

    # Test with nested differentials (finds both outer and inner)
    expr4 = Dx(Dt(u)) + u
    diff_vars4 = Symbolics.get_differential_vars(expr4)
    @test length(diff_vars4) == 2
    @test any(isequal(Symbolics.value(Dx(Dt(u)))), diff_vars4)
    @test any(isequal(Symbolics.value(Dt(u))), diff_vars4)

    # Test with duplicates (should be unique)
    expr5 = Dt(u) + 2*Dt(u) + sin(Dt(u))
    diff_vars5 = Symbolics.get_differential_vars(expr5)
    @test length(diff_vars5) == 1
    @test isequal(diff_vars5[1], Dt(u))

    # Test sorting
    expr6 = Dt(v) + Dx(u) + Dt(u)
    diff_vars6_sorted = Symbolics.get_differential_vars(expr6; sort = true)
    @test length(diff_vars6_sorted) == 3
    # Should be sorted by string representation
    strings = string.(diff_vars6_sorted)
    @test issorted(strings)

    # Test with varlist restriction  
    target_vars = [Symbolics.value(Dt(u)), Symbolics.value(Dx(u))]
    expr7 = Dt(u) + Dx(u) + Dt(v) + u
    diff_vars7 = Symbolics.get_differential_vars(expr7, target_vars)
    @test length(diff_vars7) == 2
    @test any(isequal(Symbolics.value(Dt(u))), diff_vars7)
    @test any(isequal(Symbolics.value(Dx(u))), diff_vars7)
    @test !any(isequal(Symbolics.value(Dt(v))), diff_vars7)

    # Test with Num wrapper
    expr8 = Num(Dt(u)) + Num(u)
    diff_vars8 = Symbolics.get_differential_vars(expr8)
    @test length(diff_vars8) == 1
    @test isequal(diff_vars8[1], Dt(u))

    # Test with array elements
    @variables z(t)[1:2]
    Dz1 = Dt(z[1])
    Dz2 = Dt(z[2])
    expr9 = Dz1 + Dz2 + z[1]
    diff_vars9 = Symbolics.get_differential_vars(expr9)
    @test length(diff_vars9) == 2
    @test any(isequal(Symbolics.value(Dz1)), diff_vars9)
    @test any(isequal(Symbolics.value(Dz2)), diff_vars9)

    # Test with equations
    eq = Dt(u) ~ Dx(u) + u
    diff_vars_eq = Symbolics.get_differential_vars(eq)
    @test length(diff_vars_eq) == 2
    @test any(isequal(Symbolics.value(Dt(u))), diff_vars_eq)
    @test any(isequal(Symbolics.value(Dx(u))), diff_vars_eq)
end

@testset "`substitute` inside array symbolics" begin
    @variables x y z
    @register_symbolic foo(a::AbstractArray, b)
    ex = foo([x, y], z)
    ex2 = Symbolics.fixpoint_sub(ex, Dict(y => 1.0, z => 2.0))
    @test isequal(ex2, foo([x, 1.0], 2.0))
end

@testset "`substitute` of subarray symbolics" begin
    @variables p[1:4] q[1:5]
    @test isequal(p[1:2], substitute(p[1:2], Dict()))
    @test isequal(p[1:2], substitute(p[1:2], p => p))
    @test isequal(q[1:2], substitute(p[1:2], Dict(p => q)))
    @test isequal(q[1:2], substitute(p[1:2], p => q))
end

@testset "`substitute` folding `getindex`" begin
    @variables x[1:3]
    @test isequal(substitute(x[1], Dict(unwrap(x) => collect(unwrap(x)))), x[1])
    @test isequal(substitute(x[1], unwrap(x) => collect(unwrap(x))), x[1])
end

@testset "`fixpoint_sub` and `substitute` on sparse arrays" begin
    @variables x y z
    mat = Num[x 0 0; 0 y 0; 0 0 z]
    mat = sparse(mat)
    rules = Dict(x => y, y => z, z => 1)
    res = Symbolics.fixpoint_sub(mat, rules)
    @test res isa SparseMatrixCSC
    @test res[1, 1] == res[2, 2] == res[3, 3] == 1
end

@testset "numerator and denominator" begin
    @variables x y
    num_den(x) = (numerator(x), denominator(x))
    @test num_den(x) == (x, 1)
    @test num_den(1/x) == (1, x)
    @test num_den(x/y) == (x, y)
end

@testset "factors and terms" begin
    @variables x y z

    @test Set(factors(0)) == Set(Num[0])
    @test Set(factors(1)) == Set(Num[1])
    @test Set(factors(x)) == Set([x])
    @test Set(factors(x*y*z)) == Set([x, y, z])

    @test Set(terms(0)) == Set(Num[0])
    @test Set(terms(x)) == Set([x])
    @test Set(terms(x + y + z)) == Set([x, y, z])
    @test Set(terms(-x - y + z)) == Set([-x, -y, z])
end

struct OrderOnlyReal <: Real
    v::Int
end
Base.isless(a::OrderOnlyReal, b::OrderOnlyReal) = isless(a.v, b.v)
Base.isequal(a::OrderOnlyReal, b::OrderOnlyReal) = isequal(a.v, b.v)
Base.hash(a::OrderOnlyReal, h::UInt) = hash(a.v, hash(:OrderOnlyReal, h))

struct OrderOnlyFloat <: AbstractFloat
    v::Int
    tag::Bool
end
Base.isless(a::OrderOnlyFloat, b::OrderOnlyFloat) = isless(a.v, b.v)
Base.isequal(a::OrderOnlyFloat, b::OrderOnlyFloat) = isequal(a.v, b.v)
Base.hash(a::OrderOnlyFloat, h::UInt) = hash(a.v, hash(:OrderOnlyFloat, h))
Base.promote_rule(::Type{OrderOnlyFloat}, ::Type{Float64}) = Float64
Base.convert(::Type{Float64}, a::OrderOnlyFloat) = Float64(a.v)

@testset "evaluate" begin
    @variables x y
    eqn_1 = x ~ y 
    gtr = x ≳ y
    ltr = x ≲ y

    @test Symbolics.evaluate(eqn_1, Dict(x => 1, y => 1))
    @test !Symbolics.evaluate(eqn_1, Dict(x => 1, y => 2))
    @test !Symbolics.evaluate(gtr, Dict(x => 1, y => 2))
    @test Symbolics.evaluate(gtr, Dict(x => 2, y => 1))
    @test Symbolics.evaluate(ltr, Dict(x => 1, y => 2))
    @test !Symbolics.evaluate(ltr, Dict(x => 2, y => 1))

    for val in (1, 2 // 3, 0.5)
        subs = Dict(x => val, y => val)
        @test Symbolics.evaluate(gtr, subs)
        @test Symbolics.evaluate(ltr, subs)
    end

    # A `Real` that only implements the ordering interface.
    lo, hi = OrderOnlyReal(1), OrderOnlyReal(2)
    @test Symbolics.evaluate(ltr, Dict(x => lo, y => lo))
    @test Symbolics.evaluate(gtr, Dict(x => lo, y => lo))
    @test Symbolics.evaluate(ltr, Dict(x => lo, y => hi))
    @test Symbolics.evaluate(gtr, Dict(x => hi, y => lo))
    @test !Symbolics.evaluate(ltr, Dict(x => hi, y => lo))
    @test !Symbolics.evaluate(gtr, Dict(x => lo, y => hi))

    subs = Dict(x => OrderOnlyFloat(1, true), y => OrderOnlyFloat(1, false))
    @test Symbolics.evaluate(ltr, subs)
    @test Symbolics.evaluate(gtr, subs)

    dnan = ForwardDiff.Dual(NaN, 1.0)
    meter = DynamicQuantities.u"m"
    qnan = NaN * meter
    function test_unordered(a, b)
        subs = Dict{Num, Number}(x => a, y => b)
        @test !Symbolics.evaluate(ltr, subs)
        @test !Symbolics.evaluate(gtr, subs)
    end
    reals = (1.0, lo, OrderOnlyFloat(1, true))
    for (nan, others) in ((NaN, reals), (dnan, reals), (qnan, (meter,)))
        test_unordered(nan, nan)
        for other in others
            test_unordered(nan, other)
            test_unordered(other, nan)
        end
    end

    seconds = NaN * DynamicQuantities.u"s"
    qm, qs = DynamicQuantities.RealQuantity.((meter, seconds))
    dm, ds = ForwardDiff.Dual(qm, qm), ForwardDiff.Dual(qs, qs)
    for (a, b) in ((meter, seconds), (qm, qs), (dm, ds), (1.0, ds))
        subs = Dict{Num, Number}(x => a, y => b)
        @test_throws DynamicQuantities.DimensionError Symbolics.evaluate(ltr, subs)
        @test_throws DynamicQuantities.DimensionError Symbolics.evaluate(gtr, subs)
    end
    tagged_nan = ForwardDiff.Dual{:a}(NaN, 1.0)
    subs = Dict{Num, Number}(x => tagged_nan, y => ForwardDiff.Dual{:b}(1.0, 1.0))
    @test_throws "Dual tags" Symbolics.evaluate(ltr, subs)
    @test_throws "Dual tags" Symbolics.evaluate(gtr, subs)
    subs = Dict{Num, Number}(x => 1 + im, y => dnan)
    @test_throws MethodError Symbolics.evaluate(ltr, subs)
    @test_throws MethodError Symbolics.evaluate(gtr, subs)

    for (a, b) in ((-0.0, 0.0), (0.0, -0.0), (-0.0, 0), (0, -0.0))
        subs = Dict{Num, Real}(x => a, y => b)
        @test Symbolics.evaluate(ltr, subs)
        @test Symbolics.evaluate(gtr, subs)
    end
end

@testset "Issue #1683: Scalarization of `Num` retains type" begin
    @variables x
    x2 = Symbolics.scalarize(x)
    @test x2 isa Num
end

@testset "`fixpoint_sub` accepts `substitute` kwargs" begin
    @variables x
    ex = unwrap(sin(x))
    @test iscall(Symbolics.fixpoint_sub(ex, Dict([x => 1.0])))
    @test SymbolicUtils.isconst(Symbolics.fixpoint_sub(ex, Dict([x => 1.0]); fold = Val(true)))

    filterer = Base.Fix2(!==, sin) ∘ operation
    @test isequal(ex, Symbolics.fixpoint_sub(ex, Dict([x => 1.0]); filterer))
end
