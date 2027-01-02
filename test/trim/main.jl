using Symbolics

function (@main)(args::Vector{String})::Cint
    println(Core.stdout, "ok")
    return 0
end
