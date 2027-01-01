using Symbolics
using Symbolics: InverseFourierTransform, unwrap
using Symbolics.SymbolicUtils: iscall, operation, arguments, isconst, unwrap_const
using Test

@variables t w a d
@syms f(t)

# `h` stands for `f` in the numerical checks: smooth, decaying, neither even nor odd.
h(u) = exp(-u^2) * (1 + u / 2)

# Simpson's rule on [-L, L]; the integrands below decay like exp(-u^2/9).
function quad(g; L = 60.0, n = 24_000)
    du = 2L / n
    return du / 3 * sum((i == 0 || i == n ? 1 : iseven(i) ? 2 : 4) * g(-L + i * du) for i in 0:n)
end

# `(N, β)` with the transform N ∫ g(u) exp(iβku) du evaluated at k.
function kernel(::Type{T}, convention) where {T}
    N, β = Dict(FourierConvention.Angular => (1.0, -1.0), FourierConvention.Ordinary => (1.0, -2π), FourierConvention.Unitary => (1 / sqrt(2π), -1.0))[convention]
    T === FourierTransform && return N, β
    return (convention === FourierConvention.Angular ? 1 / 2π : N), -β
end
transform_num(T, convention, g, k) = ((N, β) = kernel(T, convention); N * quad(u -> g(u) * cis(β * k * u)))

# Value of `ex` with the symbols in `vals` and `f` replaced by `h`, computing every transform
# term by quadrature.
function evalnum(ex, vals)
    ex = unwrap(ex)
    isconst(ex) && return unwrap_const(ex)
    iscall(ex) || return vals[ex]
    op, args = operation(ex), arguments(ex)
    if (op === real || op === imag) && Symbolics.is_fourier_term(args[1])
        F = operation(args[1])
        integrand = only(arguments(args[1]))
        g = isequal(integrand, unwrap(f(F.var))) ? h : u -> evalnum(integrand, merge(vals, Dict(F.var => u)))
        return op(transform_num(typeof(F), F.convention, g, evalnum(F.point, vals)))
    end
    isequal(op, operation(unwrap(f(t)))) && return h(evalnum(only(args), vals))
    return op(map(x -> evalnum(x, vals), args)...)
end
evalnum(z::Complex{Num}, vals) = evalnum(real(z), vals) + im * evalnum(imag(z), vals)

# The multiplier of the transform term `F` in `result`, as generated code evaluates it at `k = kv`.
function multiplier(result, F, k, kv)
    ex = substitute(result, Dict(real(F) => 1, imag(F) => 0))
    return build_function(real(ex), k; expression = Val(false))(kv) +
        im * build_function(imag(ex), k; expression = Val(false))(kv)
end
# e^{iθ}, or e^{iπθ} if `halfturns`, correctly rounded to `ComplexF64`
cis_ref(θ; halfturns = false) = setprecision(() -> ComplexF64(cis((halfturns ? big(π) : 1) * big(θ))), BigFloat, 4096)

@testset "rules agree with quadrature of the definition" begin
    # forward in `t`, evaluated at `w`; inverse in `w`, evaluated at `t`
    for (T, x, k) in ((FourierTransform, t, w), (InverseFourierTransform, w, t)),
            convention in (FourierConvention.Angular, FourierConvention.Ordinary, FourierConvention.Unitary)
        transform = T === FourierTransform ? fourier : inverse_fourier
        cases = [
            (f(x), u -> h(u)),
            (3f(x) - 2a * f(x) / 5, u -> (3 - 2 * 0.7 / 5) * h(u)),
            (f(2x + 1), u -> h(2u + 1)),
            (f(-x), u -> h(-u)),
            (f(x - d), u -> h(u - 0.3)),
            (f(-x / 3 + d) + f(0.5x) / a, u -> h(-u / 3 + 0.3) + h(0.5u) / 0.7),
            (Complex{Num}(Num(f(x)), Num(f(x + 1))), u -> h(u) + im * h(u + 1)),
        ]
        for (ex, g) in cases
            result = transform(ex, x => k; convention)
            @test result isa Complex{Num}
            for kv in (-1.3, 0.0, 0.4, 2.1)
                vals = Dict(unwrap(a) => 0.7, unwrap(d) => 0.3, unwrap(k) => kv)
                @test evalnum(result, vals) ≈ transform_num(T, convention, g, kv) atol = 1.0e-10
            end
        end
    end
end

@testset "constants" begin
    F = FourierTransform(t => w)
    @test isequal(fourier(0, t => w), zero(Complex{Num}))
    @test isequal(fourier(Num(0), t => w), zero(Complex{Num}))
    @test isequal(fourier(a, t => w), a * F(Num(1)))
    @test isequal(fourier([f(t), 0], t => w), [F(f(t)), zero(Complex{Num})])
end

@testset "everything else stays an exact unevaluated term" begin
    F = FourierTransform(t => w)
    @syms s z
    I = Integral(s in Symbolics.DomainSets.ClosedInterval(0, t^2))(s)
    for ex in (
            f(t)^2, f(t) * f(2t), exp(-t^2), t * f(t), f(t^2), f(a * t), f(t + sign(t)),
            f(t) * I, f(t) / (1 + t^2), f(t + z), t, f(Inf * t), f(1.0e-320 * t),
        )
        @test isequal(fourier(ex, t => w), F(ex))
    end
    @test isequal(fourier(f(t)^2 + f(t - 1), t => w), F(f(t)^2) + fourier(f(t - 1), t => w))
    # the integrand is expanded first, and an operator term in it is not taken as constant
    inner = real(FourierTransform(d => t)(f(2d)))
    @test Symbolics.hasnode(unwrap(real(fourier(inner * f(t), t => w)))) do x
        Symbolics.is_fourier_term(x) && isequal(operation(x).point, unwrap(t * (1 // 2)))
    end
end

@testset "numeric overflow" begin
    # exact: integer arithmetic does not wrap around
    m = typemin(Int)
    @test isequal(fourier(f(m * t), t => w), abs(1 // big(m)) * FourierTransform(t => w * (1 // big(m)))(f(t)))
    lowered = fourier(f(Int64(2)^62 * (2t + 1)), t => 1)
    @test !isequal(lowered, FourierTransform(t => 1)(f(Int64(2)^62 * (2t + 1))))
    @test isequal(lowered, fourier(f(big(2)^63 * t + big(2)^62), t => 1))
    # floats are computed without underflow or overflow, and a result a Float64 cannot hold
    # leaves the term unevaluated
    small = fourier(f(1.0e-170t + 1.0e-170), t => 1.0e-170)
    @test multiplier(small, FourierTransform(t => 1.0)(f(t)), w, 0.0) ≈ 1.0e170 * cis(1.0e-170)
    for (s, k) in ((1.0e300, 1.0e300), (1.1, 1.0e20))
        @test multiplier(fourier(f(t + s), t => k), FourierTransform(t => k)(f(t)), w, 0.0) == cis_ref(big(s) * big(k))
    end
    for (ex, k) in ((f(t + 1.0e-200), 1.0e-200), (f(1.0e200t + 1.0e-200a), w))
        @test isequal(fourier(ex, t => k), FourierTransform(t => k)(ex))
    end
    @test Symbolics._hasbigfloat(Symbolics.TransformExpander(), unwrap(real(fourier(f(t + big(1) / 3), t => 1))))
    # a nonfinite point or shift leaves the term unevaluated
    nonfinite = (1 // 0, -1 // 0, Inf, -Inf, NaN)
    for (T, x) in ((FourierTransform, t), (InverseFourierTransform, w)),
            convention in (FourierConvention.Angular, FourierConvention.Ordinary, FourierConvention.Unitary)
        transform = T === FourierTransform ? fourier : inverse_fourier
        for (s, k) in ([(1, v) for v in nonfinite]..., [(v, 1) for v in nonfinite]..., (1 // 0, 0))
            @test isequal(transform(f(x + s), x => k; convention), T(x => k; convention)(f(x + s)))
        end
    end
end

@testset "phases of shifts" begin
    # a shift is applied only where its phase is exact: at a numeric frequency, where it is
    # evaluated exactly; generated code would round a symbolic one, even ±k itself for a
    # rational or large integer k
    v = Float64(Int64(2)^52 + 1)
    for (T, x, k) in ((FourierTransform, t, w), (InverseFourierTransform, w, t))
        transform = T === FourierTransform ? fourier : inverse_fourier
        sgn = T === FourierTransform ? 1 : -1  # f(x + s) has the phase e^{sgn iβ ks}
        shifted(s, p; convention = FourierConvention.Ordinary) = transform(f(x + s), x => p; convention)
        opaque(s, p; convention = FourierConvention.Ordinary) = isequal(shifted(s, p; convention), T(x => p; convention)(f(x + s)))
        F(p; convention = FourierConvention.Ordinary) = T(x => p; convention)(f(x))
        for s in (1 // 2, -1 // 2, 1, 1 // 4, 3 // 2, 1 // 3, d, Int64(2)^20 + 1 // 2, (Int64(2)^51 + 1) // 2, Float64(Int64(2)^50) + 0.5, Int64(2)^55 + 1, big(2)^1000 + 12345)
            @test opaque(s, k)
        end
        # a numeric phase is computed exactly, floats included, and reduced by the period
        for (p, s, z) in (
                (v, 3 // 2, -1), (0.5, big(2)^1000 + 1, -1), (1 // 2, big(2)^1000 + 1, -1), (1, big(2)^1000 + 12345, 1),
                (1, big(2)^1000 + 1 // 2, -1), (1.0, big(2)^1000 + 1 // 2, -1), (5.0, Float64(Int64(2)^50) + 0.5, -1),
            )
            @test multiplier(shifted(s, p), F(p), k, 0.0) == z
        end
        # about the nearest quarter turn, so a phase close to a half turn keeps its small component
        s = (Int64(2)^55 - 1) // Int64(2)^56
        @test multiplier(shifted(s, 1), F(1), k, 0.0) == cis_ref(sgn * 2s; halfturns = true)
        @test imag(cis_ref(2s; halfturns = true)) == 8.71967124502158e-17
        z = multiplier(shifted(-1.0e-20, 1), F(1), k, 1.0)
        @test imag(z) ≈ -sgn * 2π * 1.0e-20
        p = 1.0 + eps()
        z = multiplier(shifted(1.0 - eps(), p), F(p), k, 0.0)
        @test imag(z) ≈ -sgn * π * 2.0^-103
        # an irrational scale or frequency would be rounded before the reduction
        @test opaque(1, π)
        @test isequal(transform(f(π * x + 1), x => k; convention = FourierConvention.Ordinary), T(x => k; convention = FourierConvention.Ordinary)(f(π * x + 1)))
        for convention in (FourierConvention.Angular, FourierConvention.Unitary)
            # `3k` or `τk`, or `cos(k)` of a rational `k`, could be rounded by more than a radian
            for s in (1, -1, 3, 1 // 2, d, Int64(2)^60, (Int64(2)^51 + 1) // 2, big(2)^1000 + 12345)
                @test opaque(s, k; convention)
            end
            @test multiplier(shifted(3, v; convention), F(v; convention), k, 0.0) == cis_ref(sgn * 3 * big(v))
        end
    end
end

@testset "operator construction" begin
    @test isequal(FourierTransform(t => w), FourierTransform(t => w))
    @test hash(FourierTransform(t => w)) == hash(FourierTransform(t => w))
    @test FourierTransform(t => w) != InverseFourierTransform(t => w)
    @test !isequal(FourierTransform(t => w), FourierTransform(t => w; convention = FourierConvention.Unitary))
    @test isequal(FourierTransform(t => w)(f(t)), FourierTransform(t => w)(f(t)))
    @test hash(FourierTransform(t => w)(f(t))) == hash(FourierTransform(t => w)(f(t)))
    @test repr(FourierTransform(t => w)) == "FourierTransform(t => w)"
    @test repr(InverseFourierTransform(w => t; convention = FourierConvention.Ordinary)) == "InverseFourierTransform(w => t; convention = FourierConvention.Ordinary)"
    @syms z
    for p in (t => t, t => 2t + w, t => im, t => z, 2t => w, t => real(FourierTransform(d => w)(f(d))))
        @test_throws ArgumentError FourierTransform(p)
    end
    # a convention is a `FourierConvention`, so a misspelled one cannot be passed
    @test_throws TypeError FourierTransform(t => w; convention = :ordinary)
    @test_throws TypeError fourier(f(t), t => w; convention = :ordinary)
    @test_throws ArgumentError FourierTransform(t => w)(1)
    # a transform term rebuilt from new arguments, as a substitution entering it would, keeps its type and shape
    F = FourierTransform(t => w)
    z = unwrap(F(f(t)).re).args[1]
    rebuilt = Symbolics.maketerm(typeof(z), F, [unwrap(f(2t))], nothing)
    @test isequal(rebuilt, unwrap(F(f(2t)).re).args[1])
    @test Symbolics.symtype(rebuilt) == Complex{Real} && !Symbolics.SymbolicUtils.is_array_shape(Symbolics.SymbolicUtils.shape(rebuilt))
    @variables V[1:2]
    @test_throws ArgumentError Symbolics.maketerm(typeof(z), F, [unwrap(V)], nothing)
end

@testset "safety of unevaluated terms" begin
    T = FourierTransform(t => w)(f(t))
    Ta = FourierTransform(t => w)(f(a * t))
    # derivatives stay unevaluated, never 0 or a chain-rule product
    for (D, ex) in ((Differential(w), real(T)), (Differential(w), imag(T)), (Differential(a), real(Ta)), (Differential(t), real(T)))
        @test isequal(expand_derivatives(D(ex)), D(ex))
    end
    bare = unwrap(T)
    @test isequal(expand_derivatives(Differential(w)(bare)), Differential(w)(bare))

    # the sparsity pattern includes the evaluation point and the parameters
    @test Symbolics.jacobian_sparsity([real(T)], [t, w])[1, 2]
    @test all(Symbolics.jacobian_sparsity([imag(Ta)], [a, w]))

    # substitution replaces a whole term, and does not enter one
    @test isequal(substitute(real(T) + w, Dict(w => 1)), real(T) + 1)
    @test isequal(substitute_in_deriv(real(T), Dict(w => 1, t => 2)), real(T))
    @test isequal(substitute(real(T) + 1, Dict(real(T) => 2)), Num(3))
    G = Integral(t in Symbolics.DomainSets.ClosedInterval(0, a))(real(T))
    @test Symbolics.hasnode(isequal(unwrap(real(T))), unwrap(expand_derivatives(Differential(a)(G))))
    # with fixed bounds the Leibniz rule substitutes nothing
    Iw = Integral(w in Symbolics.DomainSets.ClosedInterval(0, 1))
    @test isequal(expand_derivatives(Differential(a)(Iw(a * real(T)))), Iw(real(T)))
    # the Leibniz rule would substitute the integration variable into a transform term
    @syms s
    for G in (
            Integral(w in Symbolics.DomainSets.ClosedInterval(0, a))(real(T)),
            Integral(s in Symbolics.DomainSets.ClosedInterval(0, a))(real(FourierTransform(t => w)(s * f(t)))),
        )
        @test isequal(expand_derivatives(Differential(a)(G)), Differential(a)(G))
    end
    # transform terms are opaque to the Hessian sparsity analysis
    @variables x y
    H = Symbolics.hessian_sparsity(real(FourierTransform(t => w)(a * f(t))) * x + y^2, [w, x, y, a, d])
    # rows and columns of `w` and `a` (in the transform term) are marked against every variable
    # that occurs; `d` does not occur, and `x`, `y` pair only as the rest of the expression says
    @test Matrix(H) == Bool[1 1 1 1 0; 1 0 0 1 0; 1 0 1 1 0; 1 1 1 1 0; 0 0 0 0 0]
    # a function of a symbolic array, next to or inside a transform term, adds no dependencies
    @variables A[1:3] B[1:2]
    @syms g(B::AbstractVector)::Real
    H = Symbolics.hessian_sparsity(real(FourierTransform(t => w)(f(t))) + g(A) + x^2 + y, [w, x, y, d])
    @test Matrix(H) == Bool[1 1 1 0; 1 1 0 0; 1 0 0 0; 0 0 0 0]
    TA = real(FourierTransform(t => w)(f(t) + g(A)))
    H = Symbolics.hessian_sparsity(TA, [w, a])
    @test Matrix(H) == Bool[1 0; 0 0]
    @syms ys(i::Int)::Real
    for vars in ([w, x, y], [w; [Num(ys(i)) for i in 1:128]], [w, B[1], B[2]]), full in (true, false)
        H = Symbolics.hessian_sparsity(TA, vars; full)
        @test findall(!iszero, H) == [CartesianIndex(1, 1)]
    end
    # a transform term holding a symbolic array does not depend on an unrelated variable,
    # and stays unevaluated for an element of that array
    TG = real(FourierTransform(t => w)(g(A)))
    @test isequal(expand_derivatives(Differential(a)(TG)), 0)
    @test isequal(expand_derivatives(Differential(a)(real(FourierTransform(t => g(A))(f(t))))), 0)
    # a variable in an integral's bounds inside a transform term counts as occurring there
    TI = real(FourierTransform(t => w)(Integral(s in Symbolics.DomainSets.ClosedInterval(0, a))(s) * f(t)))
    @test all(Symbolics.hessian_sparsity(TI, [a, w]))
    @test all(Symbolics.jacobian_sparsity([TI], [a, w]))
    @test isequal(expand_derivatives(Differential(A[1])(TG)), Differential(A[1])(TG))
    # an element of an array that occurs whole still cannot be tracked
    @test_throws ErrorException Symbolics.hessian_sparsity(TA, [w, A[1]])
    # with fixed bounds the transform guard does not run, and a symbolic array does not trip it
    @syms k
    for Ik in (Integral(k in Symbolics.DomainSets.ClosedInterval(0, 1)), Integral(k in Symbolics.DomainSets.ClosedInterval(0, d^2)))
        @test isequal(expand_derivatives(Differential(w)(Ik(TA))), Ik(Differential(w)(TA)))
    end
    # with a moving bound, a transform term in the integration variable stays unevaluated
    G = Integral(k in Symbolics.DomainSets.ClosedInterval(0, a))(real(FourierTransform(t => w)(k * f(t) + g(A))))
    @test isequal(expand_derivatives(Differential(a)(G)), Differential(a)(G))
    @test !Symbolics.isaffine(real(T), [w])

    # generated code cannot evaluate a transform term
    @test_throws UndefVarError build_function(real(T), w; expression = Val(false))(1.0)
end

@testset "dense, sparse and scalar derivatives of transform terms agree" begin
    u = real(FourierTransform(t => w)(f(t)))
    Jd = Symbolics.jacobian([u], [w])
    @test !isequal(Jd[1, 1], 0)
    @test isequal(Jd[1, 1], Symbolics.sparsejacobian([u], [w])[1, 1])
    @test isequal(Jd[1, 1], Symbolics.gradient(u, [w])[1])
    Hd = Symbolics.hessian(u, [w])
    @test !isequal(Hd[1, 1], 0)
    @test isequal(Hd[1, 1], Symbolics.sparsehessian(u, [w])[1, 1])
    # the moving bound of a sibling integral pairs with the evaluation point
    @variables x
    J = Integral(x in Symbolics.DomainSets.ClosedInterval(0, a))(x)
    S = Symbolics.hessian_sparsity(u * J, [a, w])
    @test S[1, 2] && S[2, 1]
    mixed = expand_derivatives(Differential(a)(expand_derivatives(Differential(w)(u * J))))
    @test !isequal(mixed, 0)
    @test isequal(Symbolics.sparsehessian(u * J, [a, w])[1, 2], mixed)
end

@testset "indexed arrays in hessian_sparsity" begin
    @variables A[1:3] xs[1:128]
    @syms G(v::AbstractVector)::Real
    # an array in an integral's bound is not seen element by element
    JA = Integral(t in Symbolics.DomainSets.ClosedInterval(0, Num(G(A))))(t)
    @test_throws ErrorException Symbolics.hessian_sparsity(JA, [A[1]])
    @test Matrix(Symbolics.hessian_sparsity(A[1]^2, [A[1]])) == Bool[1;;]
    v = collect(xs)
    H = Symbolics.hessian_sparsity(sum(v[i]^2 + v[i] * v[i + 1] for i in 1:127), v)
    @test Set(Tuple.(findall(H))) == Set([[(i, i) for i in 1:127]; [(i, i + 1) for i in 1:127]; [(i + 1, i) for i in 1:127]])
    # an integral over a domain other than an interval has no bounds to visit
    IN = Integral(t in Symbolics.DomainSets.ℕ)(a * t)
    @test Matrix(Symbolics.jacobian_sparsity([IN], [a])) == Bool[1;;]
    @test Matrix(Symbolics.hessian_sparsity(IN + A[1]^2, [A[1]])) == Bool[1;;]
    # on its own, so that the check reaches the integral whatever order a sum is walked in
    @test !any(Symbolics.hessian_sparsity(IN, [A[1]]))
end

@testset "array elements as shifts and frequencies" begin
    @variables A[1:2]
    # the constants of an index are not widened along with the arithmetic ones
    @test fourier(f(t + A[1]), t => w) isa Union{Num, Complex{Num}}
    @test fourier(f(2t), t => A[1]) isa Union{Num, Complex{Num}}
    @test isequal(expand_transforms(fourier(f(2t), t => A[1])), expand_transforms(fourier(f(2t), t => A[1])))
    @test !isequal(fourier(f(2t), t => A[1]), fourier(f(2t), t => A[2]))
end

@testset "expanding and dependence checks visit a shared subexpression once" begin
    function shared(n) # a tree walk would visit 2^n nodes
        y = w
        for _ in 1:n
            y = sin(y) + cos(y)
        end
        return y
    end
    function run(y)
        T = FourierTransform(t => y)(f(t))
        expand_transforms(real(T) + imag(T))
        fourier(f(2t + 1) * y, t => w)
    end
    run(shared(2)) # compile
    elapsed = @elapsed run(shared(26))
    @test elapsed < 10
    # shared subexpressions in the integrand and in the argument of a shifted function
    function integrand(n)
        s = f(t)
        for _ in 1:n
            s = a * s + d * s
        end
        return s
    end
    function argument(n)
        u = t
        for _ in 1:n
            u = u / a + u / d
        end
        return f(u)
    end
    F = FourierTransform(t => w)
    fourier(integrand(2), t => w), fourier(argument(2), t => w) # compile
    elapsed = @elapsed (Fi = fourier(integrand(40), t => w); Fa = fourier(argument(40), t => w))
    @test elapsed < 10
    vals = Dict(a => 0.5, d => 0.6, real(F(f(t))) => 1, imag(F(f(t))) => 0)
    @test Symbolics.value(substitute(real(Fi), vals)) ≈ 1.1^40
    @test Symbolics.value(substitute(imag(Fi), vals)) == 0
    @test isequal(Fa, F(argument(40)))
    # the shared evaluation point of a transform, in the sparsity checks
    @variables A[1:2]
    z = unwrap(real(FourierTransform(t => shared(26) + A[1])(f(t)))).args[1]
    elapsed = @elapsed (arrays = Symbolics._unindexed_arrays(z); dep = Symbolics._transform_depends_on(z, unwrap(A[2])))
    @test isempty(arrays) && !dep
    @test elapsed < 1
end

@testset "a rewrite that would change a value is declined" begin
    opaque(ex, p) = isequal(fourier(ex, t => p), FourierTransform(t => p)(ex))
    # an exact frequency is never rounded: distinct frequencies stay distinct
    k = Int64(2)^60
    for p in (k + 1, Num(k + 1), big(k) + 1, (big(k) + 1) // 1), c in (2.0, 0.5, 3.0)
        @test opaque(f(c * t), p)
    end
    for c in (2.0, 0.5, 3.0)
        @test !isequal(fourier(f(c * t), t => w + k + 1), fourier(f(c * t), t => w + k))
    end
    @test !isequal(fourier(f(2.0t), t => k + 1), fourier(f(2.0t), t => k))
    @test opaque(f(3.0t), 1) && opaque(f(3.0t), 2w) && opaque(f(2.0t + 1), k + 1)
    # exact frequencies that survive, and float ones, are still rewritten
    for (c, p) in ((2.0, k), (2.0, w + 1), (3.0, w), (3.0, 1.0), (0.1, 1.0), (3, k + 1), (2.0, big(2)^70))
        @test !opaque(f(c * t), p)
    end
    # the phase times the scale must not underflow, although each is representable
    for ex in (f(1.0e200t + 1), f(-1.0e200t + 1), f(big(10)^200 * t + 1)), convention in (FourierConvention.Angular, FourierConvention.Unitary)
        @test isequal(fourier(ex, t => 1.0; convention), FourierTransform(t => 1.0; convention)(ex))
    end
    @test !opaque(f(1.0e200t), 1.0) && !opaque(f(1.0e100t + 1), 1.0)
end

@testset "arguments of typed calls keep their type" begin
    @syms ys(i::Int)::Real
    A = only(@variables A[1:3])
    for k in (ys(1), 2ys(1) + 1, ys(1) / 3, ys(2)^2, A[1] + ys(3))
        @test isequal(fourier(f(2t), t => k), (1 // 2) * FourierTransform(t => k * (1 // 2))(f(t)))
    end
    for ex in (f(t + ys(1)), f(2t + ys(1) + 1), f(ys(1) * t)), k in (1, w, ys(2))
        @test isequal(fourier(ex, t => k), FourierTransform(t => k)(ex))
    end
    @test !isequal(fourier(f(t + 1), t => 1), FourierTransform(t => 1)(f(t + 1)))
    @test isequal(fourier(f(t + 1), t => ys(1)), FourierTransform(t => ys(1))(f(t + 1)))
end

@testset "a `TransformExpander` shares its caches between calls" begin
    te = Symbolics.TransformExpander()
    F = FourierTransform(t => 2)
    ex = 3f(2t + 1) + a * f(t)
    first = te(F(ex))
    @test isequal(first, fourier(ex, t => 2))
    sizes = map(length, (te.expanded, te.transformed, te.depends, te.affine))
    @test isequal(te(F(ex)), first)
    @test map(length, (te.expanded, te.transformed, te.depends, te.affine)) == sizes
    # the caches tell apart expressions that are `isequal` but not identical
    hasbig(x) = Symbolics._hasbigfloat(Symbolics.TransformExpander(), unwrap(real(x)))
    @test hasbig(te(F(f(big(2.0) * t)))) && !hasbig(te(F(f(2.0t))))
    @test !hasbig(te(F(f(2.0t + 1)))) && hasbig(te(F(f(big(2.0) * t + 1))))
end

@testset "expanding only some operator types" begin
    F, Fi = FourierTransform(t => w), InverseFourierTransform(w => t)
    ex = F(3f(t)) + Fi(3f(w))
    @test isequal(expand_transforms(ex; operators = FourierTransform), 3F(f(t)) + Fi(3f(w)))
    @test isequal(expand_transforms(ex; operators = InverseFourierTransform), F(3f(t)) + 3Fi(f(w)))
    @test isequal(expand_transforms(ex; operators = Union{}), ex)
    # a selected term inside the integrand of another operator's term is expanded
    @test isequal(expand_transforms(Fi(F(3f(t))); operators = FourierTransform), Fi(3F(f(t))))
    te = Symbolics.TransformExpander(; operators = FourierTransform)
    @test isequal(te(ex), expand_transforms(ex; operators = FourierTransform))
end

@testset "finding transform terms visits a shared subexpression once" begin
    @variables x
    y = x
    for _ in 1:26 # a tree walk would visit 2^26 nodes
        y = sin(y) + cos(y)
    end
    elapsed = @elapsed found = Symbolics._transform_terms(unwrap(y))
    @test isempty(found)
    @test elapsed < 1
    u = real(FourierTransform(t => w)(f(t)))
    @test length(Symbolics._transform_terms(unwrap(u * u + u))) == 1
end

@testset "transform terms in integral bounds" begin
    @variables x y
    u = real(FourierTransform(t => w)(f(t)))
    Ix = Integral(x in Symbolics.DomainSets.ClosedInterval(0, u))(x)
    for I in (
            Ix, Integral(x in Symbolics.DomainSets.ClosedInterval(u, 1))(x),
            Integral(y in Symbolics.DomainSets.ClosedInterval(0, Ix))(y),
        )
        g = Symbolics.gradient(I, [w])[1]
        @test !isequal(g, 0)
        @test isequal(Symbolics.jacobian([I], [w])[1, 1], g)
        @test isequal(Symbolics.sparsejacobian([I], [w])[1, 1], g)
        @test Symbolics.jacobian_sparsity([I], [w])[1, 1]
        @test Symbolics.hessian_sparsity(I, [w])[1, 1]
        H = Symbolics.hessian(I, [w])[1, 1]
        @test !isequal(H, 0)
        @test isequal(Symbolics.sparsehessian(I, [w])[1, 1], H)
    end
end
