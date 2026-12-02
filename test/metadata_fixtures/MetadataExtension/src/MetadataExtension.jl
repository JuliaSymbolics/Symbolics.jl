module MetadataExtension
using Symbolics
struct CustomDomain <: Symbolics.AbstractVariableMetadata end
Symbolics.option_to_metadata_type(::Val{:domain}) = CustomDomain
@variables x [domain = :sentinel]
end
