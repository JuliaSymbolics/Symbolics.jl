using SafeTestsets, Test, Pkg
using Symbolics

const GROUP = get(ENV, "GROUP", "All")

function activate_downstream_env()
    Pkg.activate("downstream")
    Pkg.develop(PackageSpec(path = dirname(@__DIR__)))
    return Pkg.instantiate()
end

function activate_sympy_env()
    Pkg.activate("sympy")
    Pkg.develop(PackageSpec(path = dirname(@__DIR__)))
    # Point PyCall at the Conda.jl Python *before* instantiation precompiles
    # SymbolicsSymPyExt. SymPy.jl's `pyimport_conda` can then install the `sympy`
    # module into that Python. Doing this only inside sympy.jl is too late: PyCall
    # reads its Python config at load/precompile time, so the extension would
    # already have failed to precompile against a system Python that lacks sympy
    # (as happens on the CI runners).
    if get(ENV, "CI", nothing) !== nothing
        ENV["PYTHON"] = ""
    end
    Pkg.instantiate()
    return if get(ENV, "CI", nothing) !== nothing
        Pkg.build("PyCall")
    end
end

function activate_sympy_pythoncall_env()
    Pkg.activate("sympy_pythoncall")
    Pkg.develop(PackageSpec(path = dirname(@__DIR__)))
    return Pkg.instantiate()
end

if haskey(ENV, "BENCHMARK_ONLY")
    include("benchmark.jl")
end

if GROUP == "QA"
    include("qa.jl")
end

# this needs to be defined at top level
limit2(a, N) = a == N + 1 ? 1 : a == 0 ? N : a
@register_symbolic limit2(a, N)::Integer

if GROUP == "All" || GROUP == "Core"
    @testset begin
        @safetestset "Invalidations Test" begin
            include("invalidations.jl")
        end
        @safetestset "Macro Test" begin
            include("macro.jl")
        end
        @safetestset "Arrays" begin
            include("arrays.jl")
        end
        @safetestset "SymStruct" begin
            include("symstruct.jl")
        end
        @safetestset "RecordLiteral" begin
            include("recordliteral.jl")
        end
        @safetestset "View-setting" begin
            include("stencils.jl")
        end
        @safetestset "Complex" begin
            include("complex.jl")
        end
        @safetestset "Semi-polynomial" begin
            include("semipoly.jl")
        end
        @safetestset "Fuzz Arrays" begin
            include("fuzz-arrays.jl")
        end
        @safetestset "Differentiation Test" begin
            include("diff.jl")
        end
        @safetestset "D* differentiation Test" begin
            include("derivativegraph.jl")
        end
        @safetestset "Benchmark suite" begin
            include("benchmark_suite.jl")
        end
        @safetestset "Utils Test" begin
            include("utils.jl")
        end
        @safetestset "ADTypes Test" begin
            include("adtypes.jl")
        end
        @safetestset "Degree Test" begin
            include("degree.jl")
        end
        @safetestset "Coeff Test" begin
            include("coeff.jl")
        end
        @safetestset "Parsing Test" begin
            include("parsing.jl")
        end
        @safetestset "Is Linear or Affine Test" begin
            include("islinear_affine.jl")
        end
        @safetestset "Linear Solver Test" begin
            include("linear_solver.jl")
        end
        @safetestset "Overloading Test" begin
            include("overloads.jl")
        end
        @safetestset "Dispatch Smoke Test" begin
            include("dispatch_smoke.jl")
        end
        @safetestset "ForwardDiff Extension Test" begin
            include("forwarddiff_symbolic_dual_ops.jl")
        end
        @safetestset "Nested ForwardDiff Sparsity Test" begin
            include("nested_forwarddiff_sparsity.jl")
        end
        @safetestset "Build Function Test" begin
            include("build_function.jl")
        end
        @safetestset "Conditionals Test" begin
            include("conditionals.jl")
        end
        @safetestset "Codegen Function Test" begin
            include("codegen_function.jl")
        end
        @safetestset "Build Function Array Test" begin
            include("build_function_arrayofarray.jl")
        end
        @safetestset "Build Function Array Test Named Tuples" begin
            include("build_function_arrayofarray_named_tuples.jl")
        end
        @safetestset "Rewrite Helper Function Test" begin
            include("rewrite_helpers.jl")
        end
        VERSION >= v"1.9" && @safetestset "Build Targets Test" begin
            include("build_targets.jl")
        end
        @safetestset "Latexify Test" begin
            include("latexify.jl")
        end
        @safetestset "Domain Test" begin
            include("domains.jl")
        end
        @safetestset "Inequality Test" begin
            include("inequality.jl")
        end
        @safetestset "Integral Test" begin
            include("integral.jl")
        end
        @safetestset "LogExpFunctions Test" begin
            include("logexpfunctions.jl")
        end
        @safetestset "Registration without using Test" begin
            include("registration_without_using.jl")
        end
        @safetestset "Show Test" begin
            include("show.jl")
        end
        @safetestset "RootFinding solver" begin
            include("solver.jl")
        end
        @safetestset "Function inverses test" begin
            include("inverse.jl")
        end
        @safetestset "Taylor Series Test" begin
            include("taylor.jl")
        end
        @safetestset "Discontinuity registration test" begin
            include("discontinuities.jl")
        end
        @safetestset "ODE solver test" begin
            include("diffeqs.jl")
        end
        @testset "Laplace first use in a fresh process" begin
            script = joinpath(@__DIR__, "laplace_lazy.jl")
            cmd = `$(Base.julia_cmd()) --project=$(Base.active_project()) --threads=2 $script`
            @test success(pipeline(cmd; stdout, stderr))
        end
        @safetestset "Laplace transform test" begin
            include("laplace.jl")
        end
        @safetestset "Distributions Test" begin
            include("distributions.jl")
        end
        @safetestset "Partial Fraction Decomposition Test" begin
            include("partialfractions.jl")
        end
    end
end

if GROUP == "Compat"
    @testset begin
        @safetestset "Macro Test" begin
            include("macro.jl")
        end
        @safetestset "Arrays" begin
            include("arrays.jl")
        end
        @safetestset "Differentiation Test" begin
            include("diff.jl")
        end
        @safetestset "Utils Test" begin
            include("utils.jl")
        end
        @safetestset "Linear Solver Test" begin
            include("linear_solver.jl")
        end
        @safetestset "Dispatch Smoke Test" begin
            include("dispatch_smoke.jl")
        end
        @safetestset "Build Function Test" begin
            include("build_function.jl")
        end
    end
end

if GROUP == "All" || GROUP == "GroebnerExt"
    @safetestset "Groebner extension Test" begin
        include("extensions/groebner.jl")
    end
end

if GROUP == "All" || GROUP == "D3TreesExt"
    @safetestset "D3Trees extension Test" begin
        include("extensions/d3trees.jl")
    end
end

if GROUP == "All" || GROUP == "HypergeometricFunctionsExt"
    @safetestset "HypergeometricFunctions extension Test" begin
        include("extensions/hypergeometric.jl")
    end
end

if GROUP == "All" || GROUP == "Core" || GROUP == "SymbolicIndexingInterface"
    @safetestset "SymbolicIndexingInterface Trait Test" begin
        include("symbolic_indexing_interface_trait.jl")
    end
    @safetestset "SymbolicIndexingInterface Parameter Indexing Test" begin
        include("symbolic_indexing_interface_parameter_indexing.jl")
    end
    @safetestset "SymbolicIndexingInterface Symbolic Evaluate Test" begin
        include("symbolic_indexing_interface_symbolic_evaluate.jl")
    end
end

if GROUP == "All" || GROUP == "Downstream"
    activate_downstream_env()
    @time @safetestset "ParameterizedFunctions MATLABDiffEq Regression Test" begin
        include("downstream/ParameterizedFunctions_MATLAB.jl")
    end
    @safetestset "ModelingToolkit Variable Utils Test" begin
        include("downstream/modeling_toolkit_utils.jl")
    end
    @safetestset "DI Test" begin
        include("downstream/differentiation_interface.jl")
    end
end

if GROUP == "All" || GROUP == "SymPy"
    activate_sympy_env()
    @safetestset "SymPy Test" begin
        include("sympy.jl")
    end
end

if GROUP == "All" || GROUP == "SymPyPythonCall"
    activate_sympy_pythoncall_env()
    @safetestset "SymPyPythonCall Test" begin
        include("sympy_pythoncall.jl")
    end
end
