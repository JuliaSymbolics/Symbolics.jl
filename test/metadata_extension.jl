using Test

@testset "domain metadata extension precompilation" begin
    fixture = joinpath(@__DIR__, "metadata_fixtures")
    script = """
    pushfirst!(LOAD_PATH, $(repr(fixture)))
    id = Base.identify_package("MetadataExtension")
    cache = Base.compilecache(id)
    cache isa Tuple || error("fixture did not precompile: \$cache")
    using MetadataExtension, Symbolics
    @assert Symbolics.getmetadata(Symbolics.unwrap(MetadataExtension.x), MetadataExtension.CustomDomain) === :sentinel
    """
    @test success(`$(Base.julia_cmd()) --startup-file=no --project=$(dirname(Base.active_project())) -e $script`)
end
