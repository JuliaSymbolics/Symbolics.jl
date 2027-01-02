# Run in each revision with BenchmarkTools available in the load path.
# Warm calls, persistent caches enabled; report minimum time, bytes, allocations.
using Symbolics, BenchmarkTools
@variables x y z
probe(x) = x
@register_symbolic probe(x)
@register_derivative probe(x) 1 Symbolics.SConst(1)
function shared(x)
    e = x
    for _ in 1:12
        p = probe(e)
        e = sin(p) * cos(p)
    end
    return e
end
identity_expr = Differential(x)(x)
sine_expr = Differential(x)(sin(x))
ops = [10(y - x), x * (28 - z) - y, x * y - (8 // 3) * z]
vars = [x, y, z]
dag = shared(x)
@variables v[1:10000] p[1:128] wide_t
wide_zero = [sum(collect(v)[1:n]) for n in (10, 100, 1000, 10000)]
gradient_expr = wide_t + sum(collect(v)[1:1024])
gradient_vars = [wide_t; collect(p)]
wide_active = sum([sin(x + i * y) for i in 1:100])
for (label, f) in [
        ("identity", () -> expand_derivatives(identity_expr)),
        ("sin", () -> expand_derivatives(sine_expr)),
        ("jacobian3", () -> Symbolics.jacobian(ops, vars)),
        ("shared12", () -> Symbolics.derivative(dag, x)),
        ("wide_active100", () -> Symbolics.derivative(wide_active, x)),
        ("warm_gradient", () -> Symbolics.gradient(gradient_expr, gradient_vars)),
        [("zero$n", () -> Symbolics.derivative(e, wide_t)) for (n, e) in zip((10, 100, 1000, 10000), wide_zero)]...,
    ]
    f()
    trial = @benchmark $f() seconds = 2 samples = 1000 evals = 1
    t = minimum(trial)
    println("RESULT ", label, " ns=", t.time, " bytes=", t.memory, " allocs=", t.allocs)
end
