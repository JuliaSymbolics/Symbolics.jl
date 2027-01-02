module SymbolicsForwardDiffExt

using ForwardDiff
using ForwardDiff.NaNMath
using ForwardDiff.DiffRules
using ForwardDiff: value, Dual, partials
using Symbolics

function Symbolics._unordered_before_promotion(d::Dual, other::Real)
    return !(other isa Dual) && isunordered(value(d))
end

# The method generation in this file have been adapted from
# https://github.com/JuliaDiff/ForwardDiff.jl/blob/v0.10.36/src/dual.jl

const AMBIGUOUS_TYPES = (Num,)

####################################
# N-ary Operation Definition Tools #
####################################

macro define_binary_dual_op(f, xy_body, x_body, y_body, Ts)
    FD = ForwardDiff
    defs = quote end
    for R in Ts
        expr = quote
            @inline $(f)(x::$FD.Dual{Tx}, y::$R) where {Tx} = $x_body
            @inline $(f)(x::$R, y::$FD.Dual{Ty}) where {Ty} = $y_body
        end
        append!(defs.args, expr.args)
    end
    return esc(defs)
end

macro define_ternary_dual_op(f, xyz_body, xy_body, xz_body, yz_body, x_body, y_body, z_body, Ts)
    FD = ForwardDiff
    defs = quote end
    for R in Ts
        expr = quote
            @inline $(f)(x::$FD.Dual{Txy}, y::$FD.Dual{Txy}, z::$R) where {Txy} = $xy_body
            @inline $(f)(x::$FD.Dual{Tx}, y::$FD.Dual{Ty}, z::$R) where {Tx, Ty} = Ty ≺ Tx ? $x_body : $y_body
            @inline $(f)(x::$FD.Dual{Txz}, y::$R, z::$FD.Dual{Txz}) where {Txz} = $xz_body
            @inline $(f)(x::$FD.Dual{Tx}, y::$R, z::$FD.Dual{Tz}) where {Tx, Tz} = Tz ≺ Tx ? $x_body : $z_body
            @inline $(f)(x::$R, y::$FD.Dual{Tyz}, z::$FD.Dual{Tyz}) where {Tyz} = $yz_body
            @inline $(f)(x::$R, y::$FD.Dual{Ty}, z::$FD.Dual{Tz}) where {Ty, Tz} = Tz ≺ Ty ? $y_body : $z_body
        end
        append!(defs.args, expr.args)
        for Q in Ts
            Q === R && continue
            expr = quote
                @inline $(f)(x::$FD.Dual{Tx}, y::$R, z::$Q) where {Tx} = $x_body
                @inline $(f)(x::$R, y::$FD.Dual{Ty}, z::$Q) where {Ty} = $y_body
                @inline $(f)(x::$R, y::$Q, z::$FD.Dual{Tz}) where {Tz} = $z_body
            end
            append!(defs.args, expr.args)
        end
        expr = quote
            @inline $(f)(x::$FD.Dual{Tx}, y::$R, z::$R) where {Tx} = $x_body
            @inline $(f)(x::$R, y::$FD.Dual{Ty}, z::$R) where {Ty} = $y_body
            @inline $(f)(x::$R, y::$R, z::$FD.Dual{Tz}) where {Tz} = $z_body
        end
        append!(defs.args, expr.args)
    end
    return esc(defs)
end

function binary_dual_definition(M, f, Ts)
    FD = ForwardDiff
    dvx, dvy = DiffRules.diffrule(M, f, :vx, :vy)
    Mf = M == :Base ? f : :($M.$f)
    xy_work = FD.qualified_cse!(
        quote
            val = $Mf(vx, vy)
            dvx = $dvx
            dvy = $dvy
        end
    )
    dvx, _ = DiffRules.diffrule(M, f, :vx, :y)
    x_work = FD.qualified_cse!(
        quote
            val = $Mf(vx, y)
            dvx = $dvx
        end
    )
    _, dvy = DiffRules.diffrule(M, f, :x, :vy)
    y_work = FD.qualified_cse!(
        quote
            val = $Mf(x, vy)
            dvy = $dvy
        end
    )
    expr = quote
        @define_binary_dual_op(
            $M.$f,
            begin
                vx, vy = $FD.value(x), $FD.value(y)
                $xy_work
                return $FD.dual_definition_retval(Val{Txy}(), val, dvx, $FD.partials(x), dvy, $FD.partials(y))
            end,
            begin
                vx = $FD.value(x)
                $x_work
                return $FD.dual_definition_retval(Val{Tx}(), val, dvx, $FD.partials(x))
            end,
            begin
                vy = $FD.value(y)
                $y_work
                return $FD.dual_definition_retval(Val{Ty}(), val, dvy, $FD.partials(y))
            end,
            $Ts
        )
    end
    return expr
end

#####################
# Generic Functions #
#####################

# Predicates #
#------------#

for pred in [:isequal, :(==)]
    @eval begin
        @define_binary_dual_op(
            Base.$(pred),
            $(pred)(value(x), value(y)) && $(pred)(partials(x), partials(y)),
            $(pred)(value(x), y)        && iszero(partials(x)),
            $(pred)(x, value(y))        && iszero(partials(y)),
            $AMBIGUOUS_TYPES
        )
    end
end

Base.floor(d::Dual{T, Num}) where {T} = floor(value(d))
Base.ceil(d::Dual{T, Num}) where {T} = ceil(value(d))

function Base.hypot(d::Dual{T, Num}) where {T}
    x = value(d)
    return Dual{T}(hypot(x), Symbolics._abs_derivative(x) * partials(d))
end

###################################
# General Mathematical Operations #
###################################

for (M, f, arity) in DiffRules.diffrules(filter_modules = nothing)
    if (M, f) in ((:Base, :^), (:NaNMath, :pow), (:Base, :/), (:Base, :+), (:Base, :-), (:Base, :sin), (:Base, :cos))
        continue  # Skip methods which we define elsewhere.
    elseif !(isdefined(@__MODULE__, M) && isdefined(getfield(@__MODULE__, M), f))
        continue  # Skip rules for methods not defined in the current scope
    end
    if arity == 1
        # no-op
    elseif arity == 2
        eval(binary_dual_definition(M, f, AMBIGUOUS_TYPES))
    else
        # no-op
    end
end

#################
# Special Cases #
#################

# +/- #
#-----#

@eval begin
    @define_binary_dual_op(
        Base.:+,
        begin
            vx, vy = value(x), value(y)
            Dual{Txy}(vx + vy, partials(x) + partials(y))
        end,
        Dual{Tx}(value(x) + y, partials(x)),
        Dual{Ty}(x + value(y), partials(y)),
        $AMBIGUOUS_TYPES
    )
end

@eval begin
    @define_binary_dual_op(
        Base.:-,
        begin
            vx, vy = value(x), value(y)
            Dual{Txy}(vx - vy, partials(x) - partials(y))
        end,
        Dual{Tx}(value(x) - y, partials(x)),
        Dual{Ty}(x - value(y), -partials(y)),
        $AMBIGUOUS_TYPES
    )
end

# / #
#---#

# We can't use the normal diffrule autogeneration for this because (x/y) === (x * (1/y))
# doesn't generally hold true for floating point; see issue #264
@eval begin
    @define_binary_dual_op(
        Base.:/,
        begin
            vx, vy = value(x), value(y)
            Dual{Txy}(vx / vy, _div_partials(partials(x), partials(y), vx, vy))
        end,
        Dual{Tx}(value(x) / y, partials(x) / y),
        begin
            v = value(y)
            divv = x / v
            Dual{Ty}(divv, -(divv / v) * partials(y))
        end,
        $AMBIGUOUS_TYPES
    )
end

# exponentiation #
#----------------#

for (f, log) in ((:(Base.:^), :(Base.log)), (:(NaNMath.pow), :(NaNMath.log)))
    @eval begin
        @define_binary_dual_op(
            $f,
            begin
                vx, vy = value(x), value(y)
                expv = ($f)(vx, vy)
                powval = vy * ($f)(vx, vy - 1)
                if isconstant(y)
                    logval = one(expv)
                elseif iszero(vx) && vy > 0
                    logval = zero(vx)
                else
                    logval = expv * ($log)(vx)
                end
                new_partials = _mul_partials(partials(x), partials(y), powval, logval)
                return Dual{Txy}(expv, new_partials)
            end,
            begin
                v = value(x)
                expv = ($f)(v, y)
                if y == zero(y) || iszero(partials(x))
                    new_partials = zero(partials(x))
                else
                    new_partials = partials(x) * y * ($f)(v, y - 1)
                end
                return Dual{Tx}(expv, new_partials)
            end,
            begin
                v = value(y)
                expv = ($f)(x, v)
                deriv = (iszero(x) && v > 0) ? zero(expv) : expv * ($log)(x)
                return Dual{Ty}(expv, deriv * partials(y))
            end,
            $AMBIGUOUS_TYPES
        )
    end
end

# hypot #
#-------#

@eval begin
    @define_ternary_dual_op(
        Base.hypot,
        calc_hypot(x, y, z, Txyz),
        calc_hypot(x, y, z, Txy),
        calc_hypot(x, y, z, Txz),
        calc_hypot(x, y, z, Tyz),
        calc_hypot(x, y, z, Tx),
        calc_hypot(x, y, z, Ty),
        calc_hypot(x, y, z, Tz),
        $AMBIGUOUS_TYPES
    )
end

# muladd #
#--------#

@eval begin
    @define_ternary_dual_op(
        Base.muladd,
        calc_muladd_xyz(x, y, z),                         # xyz_body
        calc_muladd_xy(x, y, z),                          # xy_body
        calc_muladd_xz(x, y, z),                          # xz_body
        Base.muladd(y, x, z),                             # yz_body
        Dual{Tx}(muladd(value(x), y, z), partials(x) * y), # x_body
        Base.muladd(y, x, z),                             # y_body
        Dual{Tz}(muladd(x, y, value(z)), partials(z)),     # z_body
        $AMBIGUOUS_TYPES
    )
end

# distributions #
#---------------#

# ForwardDiff >= 1 breaks ties between equal values with the partials, which would move
# pointwise values at discontinuities, corners, and singular supports.
Symbolics._primal(x::Dual) = Symbolics._primal(value(x))
issymbolic(x::Dual) = issymbolic(value(x))
issymbolic(x) = x isa Num

# `Dual` promotes the value together with the slopes, so a floating-point slope would round an
# exact value onto a discontinuity or corner.
function Symbolics._signed(x::Dual{T}) where {T}
    return Dual{T}(Symbolics._signed(value(x)), map(Symbolics._signed, partials(x).values))
end
# the identity, so the partials stay as they are
Symbolics._widen(x::Dual{T}) where {T} = Dual{T}(Symbolics._widen(value(x)), partials(x))
Symbolics._value_type(::Type{Dual{T, V, N}}) where {T, V, N} = Dual{T, Symbolics._value_type(V), N}

# Piecewise constant: a number has zero slope even at a jump discontinuity, where the
# distributional derivative would throw.
for (f, slope) in (
        (:heaviside, :(Symbolics.dirac(v))),
        (:rect, :(Symbolics._dirac_at(v, -0.5, 0) - Symbolics._dirac_at(v, 0.5, 0))),
        (
            :dtri,
            :(Symbolics._dirac_at(v, -1, 0) - 2 * Symbolics.dirac(v) + Symbolics._dirac_at(v, 1, 0)),
        ),
    )
    @eval function Symbolics.$f(x::Dual{T}) where {T}
        x = Symbolics._signed(x)
        v = value(x)
        y = Symbolics.$f(v)
        issymbolic(v) || return Dual{T}(y, zero(partials(x)))
        return Dual{T}(y, $slope * partials(x))
    end
end
for (f, slope) in (
        (:tri, :(Symbolics.dtri(v))), (:dirac, :(Symbolics.dirac(v, 1))),
        (:_tri_root, :(3 * Symbolics._widen(v)^2 - 1)),
        # piecewise constant, so from the plain value: a nested dual cannot be branched on
        (:_rect_root, :(sign(Symbolics._primal(v)))),
        (
            :_tri_left, :(
                let p = Symbolics._primal(v)
                    ifelse(p < 0, zero(p), -one(p))
                end
            ),
        ),
        (
            :_tri_right, :(
                let p = Symbolics._primal(v)
                    ifelse(p <= 0, one(p), zero(p))
                end
            ),
        ),
    )
    @eval function Symbolics.$f(x::Dual{T}) where {T}
        x = Symbolics._signed(x)
        v = value(x)
        return Dual{T}(Symbolics.$f(v), $slope * partials(x))
    end
end
function Symbolics.dirac(x::Dual{T}, n::Integer) where {T}
    v = value(x)
    y = Symbolics.dirac(v, n)
    # off the support a number's next derivative equals `y`, so no larger order is needed
    slope = issymbolic(v) ? Symbolics.dirac(v, Base.Checked.checked_add(n, 1)) : y
    return Dual{T}(y, slope * partials(x))
end
function Symbolics._dirac_at(x::Dual{T}, a::Union{Integer, Rational, AbstractFloat}, n::Integer) where {T}
    v = value(x)
    y = Symbolics._dirac_at(v, a, n)
    slope = issymbolic(v) ? Symbolics._dirac_at(v, a, Base.Checked.checked_add(n, 1)) : y
    return Dual{T}(y, slope * partials(x))
end

for (A, B) in ((Dual, Dual), (Dual, Real), (Real, Dual), (Dual, Num), (Num, Dual))
    @eval function Symbolics.diraccomb(t::$A, T::$B)
        issymbolic(t) || issymbolic(T) || return invoke(Symbolics.diraccomb, Tuple{Real, Real}, t, T)
        return comb_derivative(t, T, 0, 0)
    end
end

# `iszero` on partials and duals holding a `Num` returns a symbolic condition, not a `Bool`
provably_zero(x) = iszero(x)
provably_zero(x::ForwardDiff.Partials) = all(provably_zero, x.values)
provably_zero(x::Dual) = provably_zero(value(x)) && provably_zero(partials(x))

# The comb differentiated `i` times by `t` and `j` times by `T`, as an unevaluated term.
function comb_derivative(t, T, i, j)
    if !(t isa Dual || T isa Dual)
        comb = Symbolics.diraccomb(Num(t), Num(T))
        for (x, other, order) in ((t, T, i), (T, t, j))
            order == 0 && continue
            # `Differential(x)` is the partial derivative only if `other` does not vary with `x`
            vars = Symbolics.get_variables(Num(x))
            if isempty(vars) || any(v -> Symbolics.hasnode(v, Num(other)), vars)
                throw(ArgumentError(COMB_MESSAGE))
            end
            comb = Symbolics.Differential(x, order)(comb)
        end
        return comb
    end
    # strip the outermost tag, as ForwardDiff does for its binary functions
    tag = if t isa Dual && T isa Dual
        tt, tT = ForwardDiff.tagtype(t), ForwardDiff.tagtype(T)
        tt === tT || ForwardDiff.:≺(tT, tt) ? tt : tT
    else
        ForwardDiff.tagtype(t isa Dual ? t : T)
    end
    vt, vT = t isa Dual{tag} ? value(t) : t, T isa Dual{tag} ? value(T) : T
    slope = zero(partials(t isa Dual{tag} ? t : T))
    if t isa Dual{tag} && !provably_zero(partials(t))
        slope += comb_derivative(vt, vT, i + 1, j) * partials(t)
    end
    if T isa Dual{tag} && !provably_zero(partials(T))
        slope += comb_derivative(vt, vT, i, j + 1) * partials(T)
    end
    return Dual{tag}(comb_derivative(vt, vT, i, j), slope)
end
const COMB_MESSAGE = "a partial derivative of diraccomb(t, T) needs a symbolic argument that shares no variables with the other one"

# cardano_root #
#--------------#

const DualOrComplexDual = Union{Dual, Complex{<:Dual}}

_dual_value(::Type{T}, x::Dual{T}) where {T} = value(x)
_dual_value(::Type{T}, x::Complex{<:Dual{T}}) where {T} = Complex(value(real(x)), value(imag(x)))
_dual_value(::Type{T}, x) where {T} = x

_dual_partial(::Type{T}, x::Dual{T}, i::Int) where {T} = partials(x, i)
function _dual_partial(::Type{T}, x::Complex{<:Dual{T}}, i::Int) where {T}
    return Complex(partials(real(x), i), partials(imag(x), i))
end
_dual_partial(::Type{T}, x, i::Int) where {T} = false

# Implicit differentiation of `y^3 + 3Qy - 2R = 0` keeps a simple root finite at `D = 0`
# where both Cardano radicals have singular partials.
function _cardano_root_for_tag(::Type{T}, ::Val{N}, Q, R) where {T, N}
    vQ = _dual_value(T, Q)
    vR = _dual_value(T, R)
    y_raw = Symbolics.cardano_root(vQ, vR)
    y = y_raw isa Number ? y_raw : Symbolics.wrap(y_raw)
    if N == 0
        if y isa Complex
            zp = ForwardDiff.Partials{0, typeof(real(y))}(())
            return Complex(Dual{T}(real(y), zp), Dual{T}(imag(y), zp))
        end
        return Dual{T}(y, ForwardDiff.Partials{0, typeof(y)}(()))
    end
    denom = y^2 + vQ
    dy = ntuple(Val(N)) do i
        dQ = _dual_partial(T, Q, i)
        dR = _dual_partial(T, R, i)
        ((2 // 3) * dR - y * dQ) / denom
    end
    if y isa Complex || eltype(dy) <: Complex
        return Complex(
            Dual{T}(real(y), ForwardDiff.Partials(map(real, dy))),
            Dual{T}(imag(y), ForwardDiff.Partials(map(imag, dy)))
        )
    end
    return Dual{T}(y, ForwardDiff.Partials(dy))
end

function _cardano_root_dual(
        Q::Union{Dual{Tx, Vx, Nx}, Complex{Dual{Tx, Vx, Nx}}},
        R::Union{Dual{Ty, Vy, Ny}, Complex{Dual{Ty, Vy, Ny}}}
    ) where {Tx, Vx, Nx, Ty, Vy, Ny}
    if Tx === Ty || ForwardDiff.:≺(Ty, Tx)
        return _cardano_root_for_tag(Tx, Val(Nx), Q, R)
    end
    return _cardano_root_for_tag(Ty, Val(Ny), Q, R)
end
function _cardano_root_dual(
        Q::Union{Dual{T, V, N}, Complex{Dual{T, V, N}}}, R
    ) where {T, V, N}
    return _cardano_root_for_tag(T, Val(N), Q, R)
end
function _cardano_root_dual(
        Q, R::Union{Dual{T, V, N}, Complex{Dual{T, V, N}}}
    ) where {T, V, N}
    return _cardano_root_for_tag(T, Val(N), Q, R)
end

Symbolics.cardano_root(Q::DualOrComplexDual, R::DualOrComplexDual) = _cardano_root_dual(Q, R)
Symbolics.cardano_root(Q::DualOrComplexDual, R::Number) = _cardano_root_dual(Q, R)
Symbolics.cardano_root(Q::Number, R::DualOrComplexDual) = _cardano_root_dual(Q, R)
Symbolics.cardano_root(Q::DualOrComplexDual, R::DualOrComplexDual, D) = _cardano_root_dual(Q, R)
Symbolics.cardano_root(Q::DualOrComplexDual, R::Number, D) = _cardano_root_dual(Q, R)
Symbolics.cardano_root(Q::Number, R::DualOrComplexDual, D) = _cardano_root_dual(Q, R)

# promotion #
#-----------#

# needed to avoid ambiguities
Base.promote_rule(::Type{Dual{T, V, N}}, ::Type{Num}) where {T, V, N} = Dual{T, promote_type(V, Num), N}

end
