module SymbolicsForwardDiffExt

using ForwardDiff
using ForwardDiff.NaNMath
using ForwardDiff.DiffRules
using ForwardDiff: value, Dual, partials
import SpecialFunctions: hankelh1, hankelh2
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

# promotion #
#-----------#

# `cis`/`cispi` on `Num` return atomic `CNum`, whereas ForwardDiff expects `Complex{Dual}`.
Base.cis(x::Dual{T, Num}) where {T} = Complex(cos(x), sin(x))
Base.cispi(x::Dual{T, Num}) where {T} = Complex(cospi(x), sinpi(x))

# `hankelh1`/`hankelh2` return atomic `CNum` even on real symbolic inputs, whereas ForwardDiff
# expects `Complex{Dual}` and dispatches `(Real, Dual)` / `(Dual, Real)` against `Num` methods.
const _HANKEL_REAL_TYPES = (AbstractFloat, Irrational, Integer, Rational, Real, RoundingMode)

@inline function _hankel_dual_x(f, x::Dual{Tx}, y) where {Tx}
    reval, imval = reim(f(value(x), y))
    p = NaN * partials(x)
    return Complex(Dual{Tx}(reval, p), Dual{Tx}(imval, zero(p)))
end

@inline function _hankel_dual_y(f, x, y::Dual{Ty}) where {Ty}
    vy = value(y)
    py = partials(y)
    reval, imval = reim(f(x, vy))
    redvy, imdvy = reim((f(x - 1, vy) - f(x + 1, vy)) / 2)
    return Complex(Dual{Ty}(reval, redvy * py), Dual{Ty}(imval, imdvy * py))
end

@inline function _hankel_dual_xy(f, x::Dual{Txy}, y::Dual{Txy}) where {Txy}
    vx, vy = value(x), value(y)
    px, py = partials(x), partials(y)
    reval, imval = reim(f(vx, vy))
    redvy, imdvy = reim((f(vx - 1, vy) - f(vx + 1, vy)) / 2)
    return Complex(
        Dual{Txy}(reval, NaN * px + redvy * py),
        Dual{Txy}(imval, zero(px) + imdvy * py),
    )
end

for f in (hankelh1, hankelh2)
    @eval begin
        @inline (::$(typeof(f)))(x::Dual{Txy, Num}, y::Dual{Txy, Num}) where {Txy} =
            _hankel_dual_xy($f, x, y)
        @inline (::$(typeof(f)))(x::Dual{Txy, Num}, y::Dual{Txy}) where {Txy} =
            _hankel_dual_xy($f, x, y)
        @inline (::$(typeof(f)))(x::Dual{Txy}, y::Dual{Txy, Num}) where {Txy} =
            _hankel_dual_xy($f, x, y)
        @inline (::$(typeof(f)))(x::Dual{Tx, Num}, y::Dual{Ty, Num}) where {Tx, Ty} =
            ForwardDiff.:≺(Ty, Tx) ? _hankel_dual_x($f, x, y) : _hankel_dual_y($f, x, y)
        @inline (::$(typeof(f)))(x::Dual{Tx, Num}, y::Dual{Ty}) where {Tx, Ty} =
            ForwardDiff.:≺(Ty, Tx) ? _hankel_dual_x($f, x, y) : _hankel_dual_y($f, x, y)
        @inline (::$(typeof(f)))(x::Dual{Tx}, y::Dual{Ty, Num}) where {Tx, Ty} =
            ForwardDiff.:≺(Ty, Tx) ? _hankel_dual_x($f, x, y) : _hankel_dual_y($f, x, y)
        @inline (::$(typeof(f)))(x::Dual{Tx}, y::Num) where {Tx} = _hankel_dual_x($f, x, y)
        @inline (::$(typeof(f)))(x::Num, y::Dual{Ty}) where {Ty} = _hankel_dual_y($f, x, y)
        @inline (::$(typeof(f)))(x::Dual{Tx, Num}, y::Num) where {Tx} = _hankel_dual_x($f, x, y)
        @inline (::$(typeof(f)))(x::Num, y::Dual{Ty, Num}) where {Ty} = _hankel_dual_y($f, x, y)
        @inline (::$(typeof(f)))(x::Dual{Tx}, y::CNum) where {Tx} = _hankel_dual_x($f, x, y)
        @inline (::$(typeof(f)))(x::CNum, y::Dual{Ty}) where {Ty} = _hankel_dual_y($f, x, y)
    end
    for R in _HANKEL_REAL_TYPES
        @eval begin
            @inline (::$(typeof(f)))(x::Dual{Tx, Num}, y::$R) where {Tx} = _hankel_dual_x($f, x, y)
            @inline (::$(typeof(f)))(x::$R, y::Dual{Ty, Num}) where {Ty} = _hankel_dual_y($f, x, y)
        end
    end
end

# needed to avoid ambiguities
Base.promote_rule(::Type{Dual{T, V, N}}, ::Type{Num}) where {T, V, N} = Dual{T, promote_type(V, Num), N}
Base.:/(p::ForwardDiff.Partials{0, V}, x::Num) where {V <: Real} = p
Base.:/(p::ForwardDiff.Partials{N, V}, x::Num) where {N, V <: Real} =
    invoke(/, Tuple{ForwardDiff.Partials, Real}, p, x)

# `CNum` is a `Number` subtype (not `<: Real`), so `Dual` arithmetic and derivative
# extraction need explicit disambiguation against `CNum`'s `(CNum, Real)` methods.
ForwardDiff.extract_derivative(::Type{T}, y::CNum) where {T} = zero(y)

Base.promote_rule(::Type{Dual{T, V, N}}, ::Type{CNum}) where {T, V, N} =
    Complex{Dual{T, promote_type(V, Num), N}}
Base.promote_rule(::Type{CNum}, ::Type{Dual{T, V, N}}) where {T, V, N} =
    Complex{Dual{T, promote_type(V, Num), N}}
Base.promote_rule(::Type{Complex{Dual{T, V, N}}}, ::Type{CNum}) where {T, V, N} =
    Complex{Dual{T, promote_type(V, Num), N}}
Base.promote_rule(::Type{CNum}, ::Type{Complex{Dual{T, V, N}}}) where {T, V, N} =
    Complex{Dual{T, promote_type(V, Num), N}}
Base.convert(::Type{Complex{Dual{T, V, N}}}, x::CNum) where {T, V, N} =
    convert(Complex{Dual{T, V, N}}, Complex(x))

for f in (:+, :-, :*, :^, :hypot, :(==), :(!=), :isequal)
    @eval begin
        Base.$f(a::CNum, b::Dual) = Base.$f(Complex(a), b)
        Base.$f(a::Dual, b::CNum) = Base.$f(a, Complex(b))
        Base.$f(a::CNum, b::Complex{<:Dual}) = Base.$f(Complex(a), b)
        Base.$f(a::Complex{<:Dual}, b::CNum) = Base.$f(a, Complex(b))
    end
end
# Invert the divisor before multiplying so Base's Complex division does not call
# `abs(::Dual{..., Num})` (which branches on symbolic `Num < 0`).
Base.:/(a::CNum, b::Dual) = Complex(a) * inv(b)
Base.:/(a::Dual, b::CNum) = a * Complex(inv(b))
Base.:/(a::CNum, b::Complex{<:Dual}) = Complex(a) * inv(b)
Base.:/(a::Complex{<:Dual}, b::CNum) = a * Complex(inv(b))
Base.:\(a::CNum, b::Dual) = b / a
Base.:\(a::Dual, b::CNum) = b / a
Base.:\(a::CNum, b::Complex{<:Dual}) = b / a
Base.:\(a::Complex{<:Dual}, b::CNum) = b / a

end
