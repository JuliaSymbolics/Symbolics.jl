using Pkg

Pkg.develop(PackageSpec(path = ARGS[1]))
Pkg.add(PackageSpec(name = "Nemo", version = v"0.58.0"))

using Test, Symbolics, Nemo

@testset "Nemo 0.58 compatibility" begin
    @test pkgversion(Nemo) == v"0.58.0"
    @test Base.get_extension(Symbolics, :SymbolicsNemoExt) !== nothing
    @variables x y
    polynomial = (-3 // 2) * (x + y) * (2x - y)^2
    unit, factors = Symbolics.factor_use_nemo(polynomial)
    @test isequal(Symbolics.expand(unit * prod(factors) - polynomial), 0)
    roots = Symbolics.symbolic_solve((2x + 1)^2 * (3x - 2), x; dropmultiplicity = false)
    @test sort(Symbolics.value.(roots)) == [-1 // 2, -1 // 2, 2 // 3]
end
