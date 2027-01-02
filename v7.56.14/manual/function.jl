function (ˍ₋out, u)
    #= /home/runner/work/Symbolics.jl/Symbolics.jl/src/build_function.jl:551 =# @inbounds begin
            #= /home/runner/work/Symbolics.jl/Symbolics.jl/src/build_function.jl:552 =#
            begin
                #= /home/runner/.julia/packages/SymbolicUtils/gXDEp/src/code.jl:1309 =# @inbounds begin
                        #= /home/runner/.julia/packages/SymbolicUtils/gXDEp/src/code.jl:1306 =#
                        ˍ₋out[1] = (+)((getindex)(u, 1), (*)(-1, (getindex)(u, 3)))
                        ˍ₋out[2] = (+)((*)(-1, (getindex)(u, 2)), (Base.literal_pow)(^, (getindex)(u, 1), (Val)(2)))
                        ˍ₋out[3] = (+)((getindex)(u, 2), (getindex)(u, 3))
                        #= /home/runner/.julia/packages/SymbolicUtils/gXDEp/src/code.jl:1307 =#
                        ˍ₋out
                    end
            end
        end
end