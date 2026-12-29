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
for (label, f) in [
        ("identity", () -> expand_derivatives(identity_expr)),
        ("sin", () -> expand_derivatives(sine_expr)),
        ("jacobian3", () -> Symbolics.jacobian(ops, vars)),
        ("shared12", () -> Symbolics.derivative(dag, x)),
    ]
    f()
    trial = @benchmark $f() seconds = 2 samples = 1000 evals = 1
    t = minimum(trial)
    println("RESULT ", label, " ns=", t.time, " bytes=", t.memory, " allocs=", t.allocs)
end
