using Symbolics
import Symbolics: getsource, getdefaultval, wrap, unwrap, getname
import SymbolicUtils: Term, symtype, FnType, BasicSymbolic, promote_symtype, SymReal, Const
import SymbolicUtils as SU
using LinearAlgebra
using Test

@variables t
Symbolics.@register_symbolic fff(t)
@test isequal(fff(t), Symbolics.Num(Symbolics.Term{SymReal}(fff, [Symbolics.value(t)]; type = Real)))

const SymMatrix{T,N} =  Symmetric{T, AbstractArray{T, N}}
many_vars = @variables t=0 a=1 x[1:4] y(t)[1:4] w[1:4] = 1:4 z(t)[1:4] = 2:5 p(..)[1:4]

let
    @register_array_symbolic ggg(x::AbstractVector) begin
        container_type=SymMatrix
        size=(length(x) * 2, length(x) * 2)
        eltype=eltype(x)
    end false

    ## @variables

    gg = ggg(x)

    @test ndims(gg) == 2
    @test size(gg) == (8,8)
    @test eltype(gg) == Num
    @test symtype(unwrap(gg)) == SymMatrix{Real, 2}
    @test promote_symtype(ggg, symtype(unwrap(x))) == Any # no promote_symtype defined

    gg = ggg([a, 2a])
    @test ndims(gg) == 2
    @test size(gg) == (4, 4)
    @test eltype(gg) == Num
    @test symtype(unwrap(gg)) == SymMatrix{Real, 2}
    @test promote_symtype(ggg, Vector{symtype(typeof(a))}) == Any

    _a = unwrap(a)
    gg = ggg([_a, 2_a])
    @test ndims(gg) == 2
    @test size(gg) == (4, 4)
    @test eltype(symtype(gg)) == Real
    @test symtype(unwrap(gg)) == SymMatrix{Real, 2}
    @test promote_symtype(ggg, Vector{symtype(typeof(a))}) == Any
end
let
    # redefine with promote_symtype
    @register_array_symbolic ggg(x::AbstractVector) begin
        container_type=SymMatrix
        size=(length(x) * 2, length(x) * 2)
        eltype=eltype(x)
    end
    @test promote_symtype(ggg, symtype(unwrap(x))) == SymMatrix{Real, 2}
end

# ndims specified

# in terms of argument
@register_array_symbolic ggg(x::AbstractVector) begin
    container_type=SymMatrix
    size=(length(x) * 2, length(x) * 2)
    eltype=eltype(x)
    ndims = ndims(x) + 1
end
@test promote_symtype(ggg, symtype(unwrap(x))) == SymMatrix{Real, 2}

@register_array_symbolic ggg(x::AbstractVector) begin
    container_type=SymMatrix
    size=(length(x) * 2, length(x) * 2)
    eltype=eltype(x)
    ndims = 2
end
@test promote_symtype(ggg, symtype(unwrap(x))) == SymMatrix{Real, 2}

gg = ggg(x)

struct CanCallWithArray{T}
    params::T
end

ccwa = CanCallWithArray((length=10,))
@register_array_symbolic (c::CanCallWithArray)(x::AbstractArray, b::AbstractVector) begin
    size=(size(x, 1), length(b), c.params.length)
    eltype=Real
end false # without promote_symtype

hh = ccwa(gg, x)
@test size(hh) == (8,4,10)
@test eltype(hh) == Num
@test isequal(arguments(unwrap(hh)), unwrap.([gg, x]))

_args = [[a 2a; 4a 6a; 3a 5a], [4a, 6a]]
hh = ccwa(_args...)
@test size(hh) == (3, 2, 10)
@test eltype(hh) == Num
@test isequal(arguments(unwrap(hh)), Const{SymReal}.(unwrap.(_args)))

@test all(t->getsource(t)[1] === :variables, many_vars)
@test getdefaultval(t) == 0
@test getdefaultval(a) == 1
@test getdefaultval(w[2]) == 2
@test getdefaultval(w[4]) == 4
@test getdefaultval(z[3]) == 4

@test symtype(p) <: FnType{Tuple, Array{Real,1}}
@test promote_symtype(ccwa, symtype(unwrap(gg)), symtype(unwrap(x))) == Any

struct CanCallWithArray2{T}
    params::T
end

ccwa = CanCallWithArray2((length=10,))
@register_array_symbolic (c::CanCallWithArray2)(x::AbstractArray, b::AbstractVector) begin
    size=(size(x, 1), length(b), c.params.length)
    eltype=Real
end
@test promote_symtype(ccwa, symtype(unwrap(gg)), symtype(unwrap(x))) == Array{Real, 3}

struct CanCallWithArray3{T}
    params::T
end

ccwa = CanCallWithArray3((length=10,))
# ndims specified
@register_array_symbolic (c::CanCallWithArray3)(x::AbstractArray, b::AbstractVector) begin
    size=(size(x, 1), length(b), c.params.length)
    eltype=Real
    ndims = 3
end
@test promote_symtype(ccwa, symtype(unwrap(gg)), symtype(unwrap(x))) == Array{Real, 3}

## Wrapper types

abstract type AbstractFoo{T} end

struct Foo{T}<:AbstractFoo{T}
end
@symbolic_wrap struct FooWrap{T} <: AbstractFoo{T}
    val::Foo{T}
end

Symbolics.unwrap(r::FooWrap) = r.val

@test Symbolics.wrapper_type(AbstractFoo) == FooWrap
@test Symbolics.wrapper_type(AbstractFoo{Int}) == FooWrap # removes the type param.
                                                          # If required,
                                                          # a new method must be defined
                                                          # by the user of @symbolic_wrap

x = Foo{Int}()
@test wrap(x) isa FooWrap{Int}
@test unwrap(wrap(x)) isa Foo{Int}

@wrapped function foo(f::AbstractFoo, x::Real)
    x > 1 ? (x > 5 ? "hi" : Foo{Int}()) : 0
end

@test !applicable(foo, x, 2)
@test applicable(foo, x, wrap(2))
@test applicable(foo, wrap(x), 2)
@test applicable(foo, wrap(x), wrap(2))

# @test foo(x, wrap(2)) isa FooWrap
# @test foo(x, wrap(1)) isa Num
# @test foo(x, wrap(6)) isa String

@wrapped function wrapped_kw(x::Real; scale = 2, offset::Int = 0, rest...)
    scale * x + offset + length(rest)
end

@testset "@wrapped keyword arguments" begin
    @variables a
    @test wrapped_kw(a) isa Num
    @test isequal(wrapped_kw(a), 2a)
    @test isequal(wrapped_kw(a; scale = 3, offset = 1), 3a + 1)
    @test isequal(wrapped_kw(a; p = 1, q = 2), 2a + 2)
    @test isequal(wrapped_kw(unwrap(a); scale = 5), unwrap(5a))
    @test !(wrapped_kw(unwrap(a)) isa Num)
end

@testset "@wrapped rejects varargs" begin
    for ex in (
            :(
                @wrapped function wrapped_va(x::Real, ys::Real...)
                    x
                end
            ),
            :(@wrapped wrapped_va(x::Real, ys...) = x),
        )
        @test_throws ArgumentError macroexpand(@__MODULE__, ex)
    end
end

@wrapped wrapped_five(a::Real, b::Real, c::Real, d::Real, e::Real) = a + 2b + 3c + 4d + 5e
@register_symbolic registered_five(a, b, c, d, e) false
@register_array_symbolic registered_array_five(a, b, c, d, e) begin
    size = (2,)
    eltype = Real
end false

@testset "Five-argument symbolic overloads" begin
    for f in (wrapped_five, registered_five, registered_array_five)
        signatures = [method.sig for method in methods(f)]
        @test length(signatures) == length(Set(signatures)) == 242
        @test !applicable(f, 1, 2, 3, 4, 5)
    end

    @variables x y
    raw_args = (1, unwrap(x), 2, unwrap(y), 3)
    mixed_args = (1, unwrap(x), 2, y, 3)
    @test isequal(wrapped_five(raw_args...), unwrap(22 + 2x + 4y))
    @test isequal(wrapped_five(mixed_args...), 22 + 2x + 4y)

    for (f, wrapper) in ((registered_five, Num), (registered_array_five, Symbolics.Arr))
        raw = f(raw_args...)
        mixed = f(mixed_args...)
        @test raw isa BasicSymbolic{SymReal}
        @test mixed isa wrapper
        @test operation(raw) === f
        @test isequal(Tuple(arguments(raw)), map(Const{SymReal}, raw_args))
        @test isequal(unwrap(mixed), raw)
    end
    @test size(registered_array_five(mixed_args...)) == (2,)
end

@testset "Five-argument wrapper expansion allocations" begin
    def = :(f(a::Real, b::Real, c::Real, d::Real, e::Real) = a + b + c + d + e)
    expand() = Symbolics.wrap_func_expr(@__MODULE__, def)
    expand()
    @test (@allocated expand()) < 1_150_000
end


let
    vars = @variables t a b(a) c(..) x[1:2] y(t)[1:3] z(..)[1:2]
    vars2 = [Symbolics.rename(v, Symbol(Symbolics.getname(v), "_2")) for v in vars]

    for (v, v2) in zip(vars, vars2)
        @test typeof(v) == typeof(v2)
        @test Symbol(Symbolics.getname(v), "_2") == Symbolics.getname(v2)
    end


    @test Symbolics.getname(Symbolics.rename(y[2], :u)) === :u
end

@testset "renamed metadata" begin
    metadata = Base.ImmutableDict{DataType, Any}(
        Symbolics.VariableSource, (:variables, :x),
    )
    renamed = Symbolics.renamed_metadata(metadata, :y)
    @test renamed[Symbolics.VariableSource] === (:variables, :y)
end

let
    s = :y
    x = (1:2,1:3)
    t, y = @variables t $s(t)[x...]

    @test ndims(y) == 2
    @test size(y) == (2,3)
end


# Edge case when no symbolic values are passed
struct A end
Symbolics.@register_symbolic bar(t, x::A)
Symbolics.@register_symbolic baz(x, y)
if !@isdefined(bar_catchall_defined)
    @test_throws MethodError bar(0.1, A())
    # @test_throws MethodError bar(Num(0.1), A())
else
    @warn("skipping 2 tests because this file was run more than once")
end

bar_catchall_defined = true
bar(t, x::A) = 1
@test bar(1, A()) == 1

let
    @variables x y
    @test bar(x, A()) isa Num
    @test bar(unwrap(x), A()) isa BasicSymbolic
    @test typeof(baz(x, unwrap(y))) == Num
    @test typeof(baz(unwrap(x), unwrap(y))) <: BasicSymbolic
end

# 402#issuecomment-1074261734
Symbolics.@register_symbolic oof(x::AbstractVector)
Symbolics.@variables x[1:100]
@test oof(x) isa Num

# Register callable structs
# 806
struct B
    x::Float64
end
(b::B)(x) = b.x * x

Symbolics.@register_symbolic (b::B)(x)

@test B(2.0)(2.0) == 4.0
let
    foo = B(2.0)
    @variables x
    @test foo(x) isa Num
    @test foo(unwrap(x)) isa BasicSymbolic
end

@variables t y(t)
yy = Symbolics.variable(:y, T = Symbolics.FnType{Tuple, Real, Nothing})
yyy = yy(t)
@test isequal(yyy, y)
@test yyy isa Num
@test y isa Num
yy = Symbolics.variable(:y, T = Symbolics.FnType{Tuple{Real}, Real, Nothing})
yyy = yy(t)
@test !isequal(yyy, y)
@variables y(::Real)
@test isequal(yyy, y(t))

@variables x
incomplete_fntype_err = try
    Symbolics.variable(:f, T = FnType)
    error("expected ArgumentError")
catch err
    err
end
@test incomplete_fntype_err isa ArgumentError
@test occursin("fully parameterized FnType", incomplete_fntype_err.msg)
@test occursin("FnType{Tuple, Real, Nothing}", incomplete_fntype_err.msg)
@test_throws ArgumentError Symbolics.variable(:f, T = FnType{Tuple, Real})
@test_throws ArgumentError Symbolics.variable(:f, T = FnType{Tuple{Real}, Real})
f = Symbolics.variable(:f, T = FnType{Tuple, Real, Nothing})
@test f isa Symbolics.CallAndWrap{Num}
@test symtype(unwrap(f)) === FnType{Tuple, Real, Nothing}
@test 2f(x) isa Num
@test 2f(x, x) isa Num

spam(x) = 2x
@register_symbolic spam(x::AbstractArray)

sym = spam([a, 2a])
@test sym isa Num
@test unwrap(sym) isa BasicSymbolic{SymReal}
@test symtype(sym) === Real

fn_defaults = [print, min, max, identity, (+), (-), max, sum, vcat, (*)]
fn_names = [Symbol(:f, i) for i in 1:10]

struct VariableFoo end
Symbolics.option_to_metadata_type(::Val{:foo}) = VariableFoo

function test_all_functions(fns)
    f1, f2, f3, f4, f5, f6, f7, f8, f9, f10 = fns
    @variables x y::Int z::Function w[1:3, 1:3] v[1:3, 1:3]::String
    @test symtype(unwrap(f1)) === FnType{Tuple, Real, Nothing}
    @test all(x -> symtype(x) <: Real, [f1(), f1(1), f1(x), f1(x, y), f1(x, y, x+y)])
    @test symtype(unwrap(f2)) === FnType{Tuple{Any, Vararg{Any}}, Int, Nothing}
    @test all(x -> symtype(x) <: Int, [f2(1), f2(z), f2(x), f2(x, y), f2(x, y, x+y)])
    @test_throws ErrorException f2()
    @test symtype(unwrap(f3)) === FnType{Tuple, Real, typeof(max)}
    @test all(x -> symtype(x) <: Real, [f3(), f3(1), f3(x), f3(x, y), f3(x, y, x+y)])
    @test symtype(unwrap(f4)) === FnType{Tuple{Int}, Real, Nothing}
    @test all(x -> symtype(x) <: Real, [f4(1), f4(y), f4(2y)])
    @test_throws ErrorException f4(x)
    @test symtype(unwrap(f5)) === FnType{Tuple{Int, Vararg{Int}}, Real, Nothing}
    @test all(x -> symtype(x) <: Real, [f5(1), f5(y), f5(y, y), f5(2, 3)])
    @test_throws ErrorException f5(x)
    @test symtype(unwrap(f6)) === FnType{Tuple{Int, Int}, Int, Nothing}
    @test all(x -> symtype(x) <: Int, [f6(1, 1), f6(y, y), f6(1, y), f6(y, 1)])
    @test_throws ErrorException f6()
    @test_throws ErrorException f6(1)
    @test_throws ErrorException f6(x, y)
    @test_throws ErrorException f6(y)
    @test symtype(unwrap(f7)) === FnType{Tuple{Int, Int}, Int, typeof(max)}
    # call behavior tested by f6
    @test symtype(unwrap(f8)) === FnType{Tuple{Function, Vararg}, Real, typeof(sum)}
    @test all(x -> symtype(x) <: Real, [f8(z), f8(z, x), f8(identity), f8(identity, x)])
    @test_throws ErrorException f8(x)
    @test_throws ErrorException f8(1)
    @test symtype(unwrap(f9)) === FnType{Tuple, Vector{Real}, Nothing}
    @test all(x -> symtype(unwrap(x)) <: Vector{Real} && size(x) == (3,), [f9(), f9(1), f9(x), f9(x + y), f9(z), f9(1, x)])
    @test symtype(unwrap(f10)) === FnType{Tuple{Matrix{<:Real}, Matrix{<:Real}}, Matrix{Real}, typeof(*)}
    @test all(x -> symtype(unwrap(x)) <: Matrix{Real} && size(x) == (3, 3), [f10(w, w), f10(w, ones(3, 3)), f10(ones(3, 3), ones(3, 3)), f10(w + w, w)])
    @test_throws ErrorException f10(w, v)
end

function test_functions_defaults(fns)
    for (fn, def) in zip(fns, fn_defaults)
        @test Symbolics.getdefaultval(fn, nothing) == def
    end
end

function test_functions_metadata(fns)
    for (i, fn) in enumerate(fns)
        @test Symbolics.getmetadata(fn, VariableFoo, nothing) == i
    end
end

fns = @test_nowarn @variables begin
    f1(..)
    f2(::Any, ..)::Int
    (f3::typeof(max))(..)
    f4(::Int)
    f5(::Int, (..)::Int)
    f6(::Int, ::Int)::Int
    (f7::typeof(max))(::Int, ::Int)::Int
    (f8::typeof(sum))(::Function, ..)
    f9(..)[1:3]
    (f10::typeof(*))(::Matrix{<:Real}, ::Matrix{<:Real})[1:3, 1:3]
    # f11[1:3](::Int)::Int
end

test_all_functions(fns)

fns = @test_nowarn @variables begin
    f1(..) = fn_defaults[1]
    f2(::Any, ..)::Int = fn_defaults[2]
    (f3::typeof(max))(..) = fn_defaults[3]
    f4(::Int) = fn_defaults[4]
    f5(::Int, (..)::Int) = fn_defaults[5]
    f6(::Int, ::Int)::Int = fn_defaults[6]
    (f7::typeof(max))(::Int, ::Int)::Int = fn_defaults[7]
    (f8::typeof(sum))(::Function, ..) = fn_defaults[8]
    f9(..)[1:3] = fn_defaults[9]
    (f10::typeof(*))(::Matrix{<:Real}, ::Matrix{<:Real})[1:3, 1:3] = fn_defaults[10]
end

test_all_functions(fns)
test_functions_defaults(fns)

fns = @variables begin
    f1(..) = fn_defaults[1], [foo = 1]
    f2(::Any, ..)::Int = fn_defaults[2], [foo = 2;]
    (f3::typeof(max))(..) = fn_defaults[3], [foo = 3;]
    f4(::Int) = fn_defaults[4], [foo = 4;]
    f5(::Int, (..)::Int) = fn_defaults[5], [foo = 5;]
    f6(::Int, ::Int)::Int = fn_defaults[6], [foo = 6;]
    (f7::typeof(max))(::Int, ::Int)::Int = fn_defaults[7], [foo = 7;]
    (f8::typeof(sum))(::Function, ..) = fn_defaults[8], [foo = 8;]
    f9(..)[1:3] = fn_defaults[9], [foo = 9;]
    (f10::typeof(*))(::Matrix{<:Real}, ::Matrix{<:Real})[1:3, 1:3] = fn_defaults[10], [foo = 10;]
end

test_all_functions(fns)
test_functions_defaults(fns)
test_functions_metadata(fns)

fns = @test_nowarn @variables begin
    f1(..), [foo = 1,]
    f2(::Any, ..)::Int, [foo = 2,]
    (f3::typeof(max))(..), [foo = 3,]
    f4(::Int), [foo = 4,]
    f5(::Int, (..)::Int), [foo = 5,]
    f6(::Int, ::Int)::Int, [foo = 6,]
    (f7::typeof(max))(::Int, ::Int)::Int, [foo = 7,]
    (f8::typeof(sum))(::Function, ..), [foo = 8,]
    f9(..)[1:3], [foo = 9,]
    (f10::typeof(*))(::Matrix{<:Real}, ::Matrix{<:Real})[1:3, 1:3], [foo = 10,]
end

test_all_functions(fns)
test_functions_metadata(fns)

fns = @test_nowarn @variables begin
    $(fn_names[1])(..)
    $(fn_names[2])(::Any, ..)::Int
    ($(fn_names[3])::typeof(max))(..)
    $(fn_names[4])(::Int)
    $(fn_names[5])(::Int, (..)::Int)
    $(fn_names[6])(::Int, ::Int)::Int
    ($(fn_names[7])::typeof(max))(::Int, ::Int)::Int
    ($(fn_names[8])::typeof(sum))(::Function, ..)
    $(fn_names[9])(..)[1:3]
    ($(fn_names[10])::typeof(*))(::Matrix{<:Real}, ::Matrix{<:Real})[1:3, 1:3]
end

test_all_functions(fns)

# Tests that variables can be declared using vectors of dependants.
let
    @variables x y z v w
    args1 = [x]
    args2 = [x, y]
    args3 = [x, y, z]

    v1 = only(@variables X(x))
    v2 = only(@variables X(args1...))
    @test isequal(v1, v2)

    v1 = only(@variables X(x,y))
    v2 = only(@variables X(args3[1:2]...))
    @test isequal(v1, v2)

    v1 = only(@variables X(x, y, z))
    v2 = only(@variables X([args2; z]...))
    @test isequal(v1, v2)

    v1 = only(@variables X(x, y, z, v))
    v2 = only(@variables X(vcat(args2, [z, v])...))
    @test isequal(v1, v2)

    v1 = only(@variables X(x, y, z, v, w))
    v2 = only(@variables X([v for v in [args3; [v, w]]]...))
    @test isequal(v1, v2)
end

@testset "Unwrap defaults and other metadata" begin
    @variables a b[1:2]
    @variables x = a [foo = 1 + a]
    @variables y[1:2] = b [foo = [a, b[1]]]

    @test getdefaultval(x) isa BasicSymbolic
    @test Symbolics.getmetadata(unwrap(x), VariableFoo, nothing) isa BasicSymbolic
    @test getdefaultval(y) isa BasicSymbolic
    @test Symbolics.getmetadata(unwrap(y), VariableFoo, nothing) isa Vector{Num}
end

@testset "Reject scalar variables with array defaults (#1073)" begin
    @test_throws ArgumentError (@variables x = [1, 2])
    @test_throws ArgumentError (@variables x::Real = [1, 2])
    @variables y
    @test_throws ArgumentError (@variables x = [y, y])
    @variables b[1:2]
    @test_throws ArgumentError (@variables x = b)

    @variables x = 1.0
    @test getdefaultval(x) == 1.0
    @variables z = y
    @test isequal(getdefaultval(z), unwrap(y))

    @variables a[1:2] = [1, 2]
    @test getdefaultval(a) == [1, 2]
    @test_throws ArgumentError (@variables c[1:2] = 1.0)
end

struct _DefaultValProbe
    x::Int
end

# Mimics ModelingToolkitStandardLibrary Parameter{T} (no size method).
struct _ParameterProbe{T}
    value::T
end

@testset "Scalar variables accept non-array defaults (#1073)" begin
    @variables p = "str"
    @test getdefaultval(p) == "str"
    @variables p2::String = "str"
    @test getdefaultval(p2) == "str"
    @variables s = :sym
    @test getdefaultval(s) === :sym
    @variables t = (1, 2)
    @test getdefaultval(t) == (1, 2)
    @variables t2::Tuple{Int, Int} = (1, 2)
    @test getdefaultval(t2) == (1, 2)
    @variables f::Function = sin
    @test getdefaultval(f) === sin
    @variables f2 = sin
    @test getdefaultval(f2) === sin
    @variables Tdef = Vector
    @test getdefaultval(Tdef) === Vector
    @variables d::Dict{Int, Int} = Dict(1 => 2)
    @test getdefaultval(d) == Dict(1 => 2)
    @variables c::_DefaultValProbe = _DefaultValProbe(1)
    @test getdefaultval(c) == _DefaultValProbe(1)

    # ModelingToolkitStandardLibrary patterns (sources.jl interpolation_type / Parameter)
    interp_type = Vector{Float64}
    @variables interpolation_type = interp_type
    @test getdefaultval(interpolation_type) === interp_type
    @variables p::_ParameterProbe{Float64} = _ParameterProbe(1.0)
    @test getdefaultval(p) == _ParameterProbe(1.0)
end

@testset "`hash` of callable is consistent with `isequal`" begin
    @variables f(..)
    ff = setmetadata(f, Int, 3)
    @test isequal(f, ff)
    @test hash(f) == hash(ff)
end

# https://github.com/SciML/ModelingToolkitNeuralNets.jl/issues/58
@testset "`getname` on symbolic functions returning arrays with interpolated names" begin
    name1 = :f1
    vs = @variables $name1(..)[1:3]
    @test getname(vs[1]) == name1
end

@testset "`@register_symbolic` edge cases" begin
    @register_symbolic foo1(x::AbstractArray)
    @register_symbolic foo1(x::AbstractArray{Int})
    @register_symbolic foo1(T::AbstractVector{Int})
end

@testset "`@register_array_symbolic` works without size" begin
    @register_array_symbolic foo3(x) begin
        eltype = Real
        ndims = 2
    end
    @variables x
    @test SU.shape(unwrap(foo3(x))) == SU.Unknown(2)
end

@testset "`@register_array_symbolic` promotion matches the constructed term" begin
    @register_array_symbolic foo4(A::AbstractMatrix, x::AbstractVector) begin
        size = (length(x),)
        eltype = eltype(x)
    end
    @variables A[1:2, 1:2] x[1:2] y[1:2]
    @test promote_symtype(foo4, Matrix{Real}, Vector{Real}) == Vector{Real}
    # Rebuilding the term goes through `promote_symtype`, which must give a concrete type
    ex = substitute(unwrap(foo4(A, x)), Dict(unwrap(x) => unwrap(y)))
    @test isequal(arguments(ex)[2], unwrap(y))
    @test symtype(ex) == Vector{Real}
    @test SU.shape(ex) == SU.shape(unwrap(foo4(A, x)))
end

_ndims_fallback_f(x::AbstractVector) = -x
_splat_size_f(A::AbstractArray) = reshape(A, 1, size(A)...)
_no_promo_ndims_f(x::AbstractVector) = -x
@test_logs (:warn, r"ndims") @eval @register_array_symbolic _ndims_fallback_f(x::AbstractVector) begin
    size = size(x)
    eltype = eltype(x)
end
@test_logs (:warn, r"ndims") @eval @register_array_symbolic _splat_size_f(A::AbstractArray) begin
    size = (1, size(A)...)
    eltype = eltype(A)
end
@register_array_symbolic _no_promo_ndims_f(x::AbstractVector) begin
    size = size(x)
    eltype = eltype(x)
end false

@testset "`@register_array_symbolic` warns when ndims cannot be inferred" begin
    @test_logs (:warn, r"ndims") @macroexpand @register_array_symbolic missing_ndims_warn_f(x::AbstractVector) begin
        size = size(x)
        eltype = eltype(x)
    end
    @variables yw[1:3]
    @test promote_symtype(_ndims_fallback_f, symtype(unwrap(yw))) == Array{Real}

    with_ndims_f(x::AbstractVector) = -x
    @register_array_symbolic with_ndims_f(x::AbstractVector) begin
        size = size(x)
        eltype = eltype(x)
        ndims = 1
    end
    t = unwrap(with_ndims_f(yw))
    @test promote_symtype(with_ndims_f, symtype(unwrap(yw))) === Vector{Real}
    @test isconcretetype(symtype(t))
    rebuilt = SU.maketerm(typeof(t), operation(t), arguments(t), nothing)
    @test rebuilt isa typeof(t)
    @test symtype(rebuilt) === Vector{Real}
end

@testset "`@register_array_symbolic` does not infer ndims from splatted size" begin
    @test_logs (:warn, r"ndims") @macroexpand @register_array_symbolic splatf_macro(A::AbstractArray) begin
        size = (1, size(A)...)
        eltype = eltype(A)
    end
    @variables A[1:2, 1:3]
    @test promote_symtype(_splat_size_f, symtype(unwrap(A))) == Array{Real}
    @test ndims(_splat_size_f(A)) == 3
end

@testset "`@register_array_symbolic` skips ndims warning when define_promotion=false" begin
    @test_logs @macroexpand @register_array_symbolic no_promo_macro(x::AbstractVector) begin
        size = size(x)
        eltype = eltype(x)
    end false
    @variables yw2[1:3]
    @test ndims(_no_promo_ndims_f(yw2)) == 1
end

struct Bar{T} end
struct Baz{T} end

@register_symbolic Bar(x::Int)::Bar{Int}
@register_symbolic Baz(x::String)::Baz{String}

@testset "Registration of struct constructors works correctly" begin
    @test SU.promote_symtype(Bar, Int) === Bar{Int}
    @test SU.promote_symtype(Baz, String) === Baz{String}
end

include("registration_signatures.jl")

view_sum(v) = sum(v)
@register_symbolic view_sum(v::AbstractVector)
@register_symbolic view_sum(v::AbstractMatrix)

@testset "Registered functions accept array views" begin
    @variables q[1:6] Q[1:3, 1:4]
    @testset "call: $(summary(v))" for v in (
            view(q, 1:3), view(view(q, 2:5), 2:3), view(q, [3, 1, 1]), view(Q, :, 2),
            view(Q, 2:3, 2:4), reshape(view(q, 1:4), 2, 2), view(collect(Q), 2:3, 2:4),
            view(Q, 2:4), view(vec(Q), 2:4), view(reshape(q, 2, 3), :, 1),
        )
        @test isequal(view_sum(v), view_sum(collect(v)))
    end

    V = collect(q)
    M = collect(Q)
    @testset "elements: $(summary(v))" for v in (
            view(q, 1:3), view(q, 2), view(q, 1:0), view(Q, 2:3, 2:4), view(Q, 2, 3),
            reshape(view(q, 1:4), 2, 2), transpose(view(Q, 1:2, 1:3)),
            view(V, 2:4), view(V, 2), view(M, 2:3, 2:4), view(M, 5),
            view(view(M, 2:3, :), 2, 2:3), reshape(view(M, 2:3, 2:4), 3, 2),
            view(Q, 2:4), view(reshape(q, 2, 3), 2, 2:3), view(view(reshape(q, 2, 3), :, 2:3), :, 1),
        )
        u = Symbolics._recursive_unwrap(v)
        @test size(u) == size(v)
        @test all(isequal(u[I], unwrap(v[I])) for I in CartesianIndices(v))
    end

    @variables p[0:5] P[0:2, -1:1]
    @testset "offset parent: $(summary(v))" for v in (
            view(p, :), view(p, 2:4), view(P, :, 0), view(P, 0, :), view(P, :, :),
            view(P, 1:2, :), view(P, 0:1, -1:0), view(P, 0, -1), view(P, 2:4),
            view(vec(P), Base.IdentityUnitRange(2:4)),
        )
        u = Symbolics._recursive_unwrap(v)
        @test size(u) == size(v)
        @test !Base.has_offset_axes(u)
        @test all(isequal.(collect(u), unwrap.(collect(v))))
        ndims(v) > 0 && @test isequal(view_sum(v), view_sum(collect(v)))
    end

    # offset axes of a view into an `Array` are preserved
    v = view(V, Base.IdentityUnitRange(2:4))
    u = Symbolics._recursive_unwrap(v)
    @test axes(u) == axes(v)
    @test all(isequal(u[i], unwrap(v[i])) for i in 2:4)

    # only the viewed elements are copied, not the whole parent
    u = Symbolics._recursive_unwrap(view(V, 2:3))
    @test u isa SubArray
    @test length(parent(u)) == 2

    u = Symbolics._recursive_unwrap(view([1.0, 2.0, 3.0], 2:3))
    @test u isa SubArray{Float64}
    @test u == [2.0, 3.0]
end
