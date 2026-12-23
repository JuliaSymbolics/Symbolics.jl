function (ˍ₋out, u)
    #= /home/runner/work/Symbolics.jl/Symbolics.jl/src/build_function.jl:498 =# @inbounds begin
            #= /home/runner/work/Symbolics.jl/Symbolics.jl/src/build_function.jl:499 =#
            begin
                #= /home/runner/.julia/packages/SymbolicUtils/R3Nqv/src/code.jl:1318 =# @inbounds begin
                        #= /home/runner/.julia/packages/SymbolicUtils/R3Nqv/src/code.jl:1310 =#
                        ˍ₋out[1] = (+)((getindex)(u, 1), (*)(-1, (getindex)(u, 3)))
                        ˍ₋out[2] = (+)((*)(-1, (getindex)(u, 2)), (Base.literal_pow)(^, (getindex)(u, 1), (Val)(2)))
                        ˍ₋out[3] = (+)((getindex)(u, 2), (getindex)(u, 3))
                        #= /home/runner/.julia/packages/SymbolicUtils/R3Nqv/src/code.jl:1316 =#
                        ˍ₋out
                    end
            end
        end
end