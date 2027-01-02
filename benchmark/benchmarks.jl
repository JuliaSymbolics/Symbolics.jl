using BenchmarkTools, Symbolics, Random, LinearAlgebra
using SparseArrays: sparse, sparsevec
using Symbolics: IRStructure, SymReal, codegen_function, linear_expansion

const SUITE = BenchmarkGroup()

let mod = @__MODULE__, expr = :(@register_symbolic benchmark_register_five(a, b, c, d, e) false)
    SUITE["macroexpand/register_symbolic/5"] = @benchmarkable macroexpand($mod, $expr)
end

let
    @variables x
    scalar = x^2 + sin(x^2)
    shared = x
    for _ in 1:7
        shared = sin(shared) + cos(shared)
    end
    dense = [sin(shared + i) for i in 1:40]

    suite = SUITE["build_function"] = BenchmarkGroup()
    suite["scalar"] = @benchmarkable build_function($scalar, $x; cse = true)
    suite["shared_dense"] = @benchmarkable build_function($dense, $x; cse = true)
end

# ── matrix / linear-algebra ───────────────────────────────────────────────────

vars = @variables a, b, c, d, e, f, g, h, i

X = [
    0 b c;
    d e f;
    g h i
]

F = lu(X)
FbyX = F \ X

x = (
    f + (
        (((g * (c^2) * (e^2)) / d - e * h * (c^2)) / b + (-c * e * f * g) / d + c * e * i) /
            (i + ((c * e * g) / d - c * h) / b + (-f * g) / d) - c * e
    ) / b +
        ((g * (f^2)) / d + ((-c * e * f * g) / d + c * f * h) / b - f * i) /
        (i + ((c * e * g) / d - c * h) / b + (-f * g) / d)
) / d

o = (
    d + (e * ((c * (g + (-d * g) / d)) / (i + (-c * (h + (-e * g) / d)) / b + (-f * g) / d))) / b +
        (-f * (g + (-d * g) / d)) / (i + (-c * (h + (-e * g) / d)) / b + (-f * g) / d)
) / d

SUITE["iszero/1"] = @benchmarkable iszero($((b * (h + (-e * g) / d)) / b + (e * g) / d - h))
SUITE["isone/1"] = @benchmarkable FbyX == I
SUITE["iszero/2"] = @benchmarkable iszero(x)
SUITE["isone/2"] = @benchmarkable isone(o)
SUITE["lu"] = @benchmarkable lu(X)
SUITE["_solve"] = @benchmarkable Symbolics._solve(X, X, true)

let args = [a, b]
    for m in (32, 256, 1024)
        rhs = reshape(sparse([1, 3, 7], [1, 2, 1], [a, b, a + b], m, m), m, 1, m)
        SUITE["sparse_reshape/m=$m"] = @benchmarkable build_function(
            $rhs, $args; iip_config = (false, true), checkbounds = true
        )
    end
end

let input = [3.0]
    function add_sparse_write_benchmarks(key, rhs, out, skipzeros)
        build! = last(build_function(rhs, [a]; expression = Val{false}, iip_config = (false, true), skipzeros))
        codegen! = eval(last(codegen_function(IRStructure{SymReal}(), rhs, [[a]]; iip_config = (false, true), skipzeros)))
        for (generator, write!) in (("build_function", build!), ("codegen_function", codegen!))
            SUITE["sparse_inplace/$key/$generator"] = @benchmarkable $write!($out, $input)
        end
        return
    end
    for n in (128, 1024)
        diagonal = 1:n
        flat = 1:(n + 1):(n * n)
        storage = sparse(diagonal, diagonal, fill(a, n), n, n)
        for (name, rhs, out) in (
                    ("transpose", transpose(storage), sparse(diagonal, diagonal, ones(n), n, n)),
                    ("reshape_csc", reshape(storage, n * n, 1), sparse(flat, ones(Int, n), ones(n), n * n, 1)),
                    ("reshape_vector", reshape(storage, n * n), sparsevec(flat, ones(n), n * n)),
                ), skipzeros in (false, true)
            add_sparse_write_benchmarks("$name/n=$n/skipzeros=$skipzeros", rhs, out, skipzeros)
        end
    end
    for n in (1024, 4096)
        diagonal = 1:n
        rhs = transpose(sparse(diagonal, diagonal, [a; zeros(n - 1)], n, n))
        out = sparse(diagonal, diagonal, fill(19.0, n), n, n)
        add_sparse_write_benchmarks("transpose/n=$n/one_write", rhs, out, true)
    end
end

# ── random expression tree helpers ────────────────────────────────────────────

const _UNARY_OPS = [sin, cos, exp]

# Recursively build a random symbolic expression tree of the given depth.
# All leaf nodes are drawn from `atoms`. The RNG must be seeded before calling
# to ensure reproducibility.
function _random_expr(rng::AbstractRNG, atoms::AbstractVector, depth::Int)
    depth == 0 && return rand(rng, atoms)
    r = rand(rng)
    if r < 0.25      # unary: sin / cos / exp
        return rand(rng, _UNARY_OPS)(_random_expr(rng, atoms, depth - 1))
    elseif r < 0.5  # n-ary sum
        nargs = rand(rng, 2:4)
        return +([_random_expr(rng, atoms, depth - 1) for _ in 1:nargs]...)
    elseif r < 0.75  # n-ary product
        nargs = rand(rng, 2:3)
        return *([_random_expr(rng, atoms, depth - 1) for _ in 1:nargs]...)
    else             # binary difference
        return _random_expr(rng, atoms, depth - 1) - _random_expr(rng, atoms, depth - 1)
    end
end

# Build a linear expression in `var` with `depth` nested levels of multiplication:
#   coeff_d * (... (coeff_1 * var + b_1) ...) + b_d
# Symbolics distributes the products, yielding an Add with d+1 terms where the linear Mul
# has d+1 distinct complex factors. linear_expansion must iterate over every factor to
# locate var, so runtime scales with depth.
function _random_linear_expr_deep(
        rng::AbstractRNG, coeff_atoms::AbstractVector, var, depth::Int
    )
    depth == 0 && return var
    coeff = _random_expr(rng, coeff_atoms, 2)
    const_term = _random_expr(rng, coeff_atoms, 2)
    return coeff * _random_linear_expr_deep(rng, coeff_atoms, var, depth - 1) + const_term
end

# Build n expressions (one per unknown), each linear in all variables in `unknowns`.
function _random_linear_system(
        rng::AbstractRNG, coeff_atoms::AbstractVector, unknowns::AbstractVector, depth::Int
    )
    n = length(unknowns)
    return map(1:n) do _
        constant = _random_expr(rng, coeff_atoms, depth)
        linear_part = sum(_random_expr(rng, coeff_atoms, depth) * u for u in unknowns)
        constant + linear_part
    end
end

# Build a linear expression in `var` with `depth` nested ifelse layers:
#   ifelse(cond_d, tc_d * inner + b_d, fc_d * inner + d_d)  where inner = depth-1 version.
# Unlike plain multiplication, Symbolics does NOT distribute `tc * ifelse(...)`, so the
# nested ifelse structure is preserved in the expression tree. linear_expansion recurses
# through each layer — into both branches of every ifelse — before reaching var.
function _random_ifelse_linear_expr_deep(
        rng::AbstractRNG, coeff_atoms::AbstractVector, var, depth::Int
    )
    depth == 0 && return var
    inner = _random_ifelse_linear_expr_deep(rng, coeff_atoms, var, depth - 1)
    cond = rand(rng, coeff_atoms) > rand(rng, coeff_atoms)
    true_coeff = _random_expr(rng, coeff_atoms, 2)
    true_const = _random_expr(rng, coeff_atoms, 2)
    false_coeff = _random_expr(rng, coeff_atoms, 2)
    false_const = _random_expr(rng, coeff_atoms, 2)
    return ifelse(cond, true_coeff * inner + true_const, false_coeff * inner + false_const)
end

# Build n expressions (one per unknown) each containing per-unknown ifelse terms linear
# in all variables in `unknowns`.
function _random_ifelse_linear_system(
        rng::AbstractRNG, coeff_atoms::AbstractVector, unknowns::AbstractVector, depth::Int
    )
    n = length(unknowns)
    return map(1:n) do _
        constant = _random_expr(rng, coeff_atoms, depth)
        terms = map(unknowns) do u
            cond = rand(rng, coeff_atoms) > rand(rng, coeff_atoms)
            true_coeff = _random_expr(rng, coeff_atoms, depth)
            true_const = _random_expr(rng, coeff_atoms, depth)
            false_coeff = _random_expr(rng, coeff_atoms, depth)
            false_const = _random_expr(rng, coeff_atoms, depth)
            ifelse(cond, true_coeff * u + true_const, false_coeff * u + false_const)
        end
        constant + sum(terms)
    end
end

# ── symbolic AD: expand_derivatives ──────────────────────────────────────────

@variables p q

const _ad_atoms = [p, q]
const _Dp = Differential(p)

const SUITE_AD = SUITE["AD"] = BenchmarkGroup()

for depth in (3, 5, 7, 9, 11)
    expr = _random_expr(Xoshiro(42), _ad_atoms, depth)
    SUITE_AD["expand_derivatives/depth=$depth"] = @benchmarkable expand_derivatives($(_Dp(expr)))
    # absent when the suite is run against a base revision predating D*
    isdefined(Symbolics, :dstar_derivative) &&
        (SUITE_AD["dstar_derivative/depth=$depth"] = @benchmarkable Symbolics.dstar_derivative($expr, $p))
end

# ── symbolic AD: dstar_jacobian vs jacobian ───────────────────────────────────

@variables dx dy dz dw shx shy shz

# shared subexpression chain: p=x+y, q=x-y, r=pq, s=p/q, t=r+s, u=rs
_dj_p = dx + dy; _dj_q = dx - dy; _dj_r = _dj_p * _dj_q; _dj_s = _dj_p / _dj_q
_dj_t = _dj_r + _dj_s; _dj_u = _dj_r * _dj_s

include("spherical_harmonics.jl")

const SUITE_DJ = SUITE["dstar_jacobian"] = BenchmarkGroup()

# "sparse"/"mixed": roots contain subtrees with no vars — edges into them can
# never reach a requested var, exercising D*'s dead-edge handling
const _DJ_WORKLOADS = [
    ("simple", unwrap.([sin(dx) * dx^2 + dx]), unwrap.([dx])),
    ("shared", unwrap.([(dx^2 + dy^2)^2, (dx^2 + dy^2)^2 * dy]), unwrap.([dx, dy])),
    ("pq", unwrap.([_dj_t, _dj_u, _dj_t * _dj_u]), unwrap.([dx, dy])),
    (
        "sparse", unwrap.(
            [
                dx * (dy^3 + sin(dy) + cos(dy * dz)) + dx * (dz^2 + exp(dz * dw)) + sin(dx) * (dy + dz),
                dx * log(dy + dz) + dx^2 * (dw + dy),
            ]
        ), unwrap.([dx]),
    ),
    ("mixed", unwrap.([dx^2 + sin(dz), dy * cos(dz), dx * dy]), unwrap.([dx, dy])),
    ("sh4", unwrap.(spherical_harmonics(4, shx, shy, shz)), unwrap.([shx, shy, shz])),
    ("sh5", unwrap.(spherical_harmonics(5, shx, shy, shz)), unwrap.([shx, shy, shz])),
    ("sh8", unwrap.(spherical_harmonics(8, shx, shy, shz)), unwrap.([shx, shy, shz])),
]

for (name, roots, vars) in _DJ_WORKLOADS
    # absent when the suite is run against a base revision predating D*
    isdefined(Symbolics, :dstar_jacobian) &&
        (SUITE_DJ["$name/dstar"] = @benchmarkable Symbolics.dstar_jacobian($roots, $vars))
    SUITE_DJ["$name/jacobian"] = @benchmarkable Symbolics.jacobian($roots, $vars)
end

if isdefined(Symbolics, :_dstar_active_guard) && isdefined(Symbolics, :_DStarBranch)
    let op_then = Symbolics._DStarBranch(Symbolics.ifelse_branching, true)
        for width in (256, 512)
            active_sum = SymbolicUtils.add_worker(
                Symbolics.VartypeT,
                Symbolics.SymbolicT[
                    Symbolics._dstar_branch(op_then, unwrap(dx > i), unwrap(dy + i * dz)) for i in 1:width
                ]
            )
            SUITE_DJ["active_guard/width=$width/dstar"] = @benchmarkable Symbolics._dstar_active_guard($active_sum)
        end
    end
end

if isdefined(Symbolics, :dstar_jacobian)
    let
        n = 384
        @variables ss_w[1:n]
        xs = collect(ss_w)
        ss_p = +(xs...)
        ss_roots = unwrap.([cos(sin(ss_p) + i) for i in 1:n])
        ss_vars = unwrap.(xs)
        SUITE_DJ["shared_sum_384/dstar"] = @benchmarkable Symbolics.dstar_jacobian($ss_roots, $ss_vars)
    end
end

if isdefined(Symbolics, :dstar_sparsejacobian)
    let
        # 2D Brusselator PDE (8×8 grid, 128 state vars, sparse stencil)
        @variables br_u[1:8, 1:8] br_v[1:8, 1:8]
        uc, vc = collect(br_u), collect(br_v)
        br_vars = unwrap.(vcat(vec(uc), vec(vc)))
        alpha = 0.02 * 64.0
        du = Vector{Num}(undef, 64)
        dv = Vector{Num}(undef, 64)
        for j in 1:8, i in 1:8
            k = i + (j - 1) * 8
            lap_u = uc[mod1(i + 1, 8), j] + uc[mod1(i - 1, 8), j] + uc[i, mod1(j + 1, 8)] + uc[i, mod1(j - 1, 8)] - 4uc[i, j]
            lap_v = vc[mod1(i + 1, 8), j] + vc[mod1(i - 1, 8), j] + vc[i, mod1(j + 1, 8)] + vc[i, mod1(j - 1, 8)] - 4vc[i, j]
            u2v = uc[i, j]^2 * vc[i, j]
            du[k] = 3.4 + u2v - 2.0 * uc[i, j] + alpha * lap_u
            dv[k] = uc[i, j] - u2v + alpha * lap_v
        end
        br_eqs = unwrap.(vcat(du, dv))
        SUITE_DJ["brusselator_2d_8/dstar_sparse"] = @benchmarkable Symbolics.dstar_sparsejacobian($br_eqs, $br_vars)
        SUITE_DJ["brusselator_2d_8/sparsejacobian"] = @benchmarkable Symbolics.sparsejacobian($br_eqs, $br_vars)

        # 1D finite-volume PDE with shared nonlinear interface fluxes (64 cells)
        @variables fv_u[1:64]
        fv_vars = collect(fv_u)
        flux(uL, uR) = exp(0.5 * (uL + uR)) * (uR - uL) + 0.25 * (uL^2 + uR^2)
        F = [flux(fv_vars[i], fv_vars[mod1(i + 1, 64)]) for i in 1:64]
        fv_eqs = unwrap.([-64.0 * (F[i] - F[mod1(i - 1, 64)]) for i in 1:64])
        fv_vars_u = unwrap.(fv_vars)
        SUITE_DJ["fv1d_64/dstar_sparse"] = @benchmarkable Symbolics.dstar_sparsejacobian($fv_eqs, $fv_vars_u)
        SUITE_DJ["fv1d_64/sparsejacobian"] = @benchmarkable Symbolics.sparsejacobian($fv_eqs, $fv_vars_u)
    end
end

# ── linear_expansion ──────────────────────────────────────────────────────────

@variables r           # scalar unknown
@variables s[1:4]     # coefficient atoms
@variables w[1:64]    # vector unknowns (for matrix benchmarks)

const _le_unknown = r
const _le_coeffs = collect(s)
const _le_unknowns = collect(w)

const SUITE_LE = SUITE["linear_expansion"] = BenchmarkGroup()

# scalar: `coeff * linear_expr(var)` nested depth levels deep; each level adds one more
# factor to the linear Mul that linear_expansion must iterate through.
for depth in (2, 8, 32, 128, 512)
    expr = _random_linear_expr_deep(Xoshiro(42), _le_coeffs, _le_unknown, depth)
    SUITE_LE["scalar/depth=$depth"] = @benchmarkable linear_expansion($expr, $r)
end

# matrix: n×n system (n equations linear in n unknowns); coefficient depth fixed at 2
for n in (4, 8, 16, 32, 64)
    unknowns = _le_unknowns[1:n]
    eqs = _random_linear_system(Xoshiro(42), _le_coeffs, unknowns, 2)
    SUITE_LE["matrix/n=$n"] = @benchmarkable linear_expansion($eqs, $unknowns)
end

# ifelse/scalar: `tc * ifelse_expr(var)` nested depth levels deep.
# Symbolics does not distribute multiplication into ifelse, so the tree depth is preserved.
# linear_expansion recurses through each ifelse layer in both branches before reaching var.
for depth in (2, 8, 32, 128, 512)
    expr = _random_ifelse_linear_expr_deep(Xoshiro(42), _le_coeffs, _le_unknown, depth)
    SUITE_LE["ifelse/scalar/depth=$depth"] = @benchmarkable linear_expansion($expr, $r)
end

# ifelse/matrix: n equations where each per-unknown term is an ifelse expression.
for n in (4, 8, 16, 32)
    unknowns = _le_unknowns[1:n]
    eqs = _random_ifelse_linear_system(Xoshiro(42), _le_coeffs, unknowns, 2)
    SUITE_LE["ifelse/matrix/n=$n"] = @benchmarkable linear_expansion($eqs, $unknowns)
end

# ── laplace transform ─────────────────────────────────────────────────────────
# Exercises the MatchMaker rule machinery: repeated `laplace` calls reuse one
# globally compiled rule set, so per-call cost is workspace construction plus
# rule matching/rewriting. Covers direct table hits, the recursive s-shift and
# frequency-differentiation rules, and linearity over multi-term sums.

using Symbolics: laplace

@variables lt ls
@syms lf(lt)::Real lF(ls)::Real

const SUITE_LAPLACE = SUITE["laplace"] = BenchmarkGroup()

# direct rule hits — trig/exp/power table entries
SUITE_LAPLACE["table/exp"] = @benchmarkable laplace(exp(4lt) + 5, lf, lt, lF, ls)
SUITE_LAPLACE["table/trig"] = @benchmarkable laplace(cos(2lt) + 7sin(2lt), lf, lt, lF, ls)
SUITE_LAPLACE["table/power"] = @benchmarkable laplace(10 + 5lt + lt^2 - 4lt^3, lf, lt, lF, ls)
SUITE_LAPLACE["table/t_times_trig"] = @benchmarkable laplace(lt * sin(lt), lf, lt, lF, ls)

# recursive rules: the s-shift rule re-enters laplace with a shifted frequency
# variable, and the frequency-differentiation rule transforms the cofactor and
# differentiates the result — both stress repeated workspace/rule reuse
SUITE_LAPLACE["recursion/s_shift"] = @benchmarkable laplace(exp(-2lt) * cos(3lt) + 5exp(-2lt) * sin(3lt), lf, lt, lF, ls)
SUITE_LAPLACE["recursion/freq_diff"] = @benchmarkable laplace(lt^2 * lf(lt), lf, lt, lF, ls)
SUITE_LAPLACE["recursion/nested"] = @benchmarkable laplace(exp(3lt) * (lt^2 + 4lt + 2), lf, lt, lF, ls)

# linearity over a large sum: the transform is applied term by term, so the
# per-term rule dispatch dominates
laplace_sum = sum(rand(Xoshiro(42), [sin, cos, exp])(k * lt) for k in 1:10)
SUITE_LAPLACE["linearity/sum10"] = @benchmarkable laplace($laplace_sum, lf, lt, lF, ls)

# ── linearity propagation (hessian_sparsity) ──────────────────────────────────
# hessian_sparsity folds the expression bottom-up into the TermCombination
# lattice, memoized per subterm.

using Symbolics: hessian_sparsity

@variables lp_x lp_y lp_z lp_v[1:64]

const _lp_atoms = [lp_x, lp_y, lp_z]

const SUITE_LP = SUITE["linearity"] = BenchmarkGroup()

# random mixed tree: sin/cos/exp over sums, products and differences — hits
# every transfer-function family of the fold
for depth in (6, 8)
    expr = _random_expr(Xoshiro(42), _lp_atoms, depth)
    SUITE_LP["tree/depth=$depth"] = @benchmarkable hessian_sparsity($expr, $_lp_atoms)
end

# DAG-shared chain: each iteration squares the previous expression, so the
# tree form grows exponentially while the canonical DAG stays small —
# stresses the memoization
function _lp_dag_chain(x, y, n)
    e = x^2 + x * y
    for _ in 1:n
        e = e^2 + e * y + sin(e)
    end
    return e
end
lp_dag = _lp_dag_chain(lp_x, lp_y, 6)
SUITE_LP["dag"] = @benchmarkable hessian_sparsity($lp_dag, $([lp_x, lp_y]))

# rosenbrock: the canonical AD sparsity workload — a chain of squared terms
# coupling consecutive variables
const _lp_vars = collect(lp_v)
for n in (16, 64)
    expr = sum(((1 - _lp_vars[i])^2 + 100(_lp_vars[i + 1] - _lp_vars[i]^2)^2) for i in 1:(n - 1))
    SUITE_LP["rosenbrock/n=$n"] = @benchmarkable hessian_sparsity($expr, $(_lp_vars[1:n]))
end
