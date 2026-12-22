:(
    function (x)
        return let _out = (zeros)(Float64, (4, 4))
            var"%_out" = for _2 in 1:1:4
                for _1 in 1:1:4
                    begin
                        _out[(CartesianIndex)(_1, _2)] = (+)((getindex)(_out, _1, _2), (getindex)(x, _2, _1))
                        nothing
                    end
                end
            end
            _out
        end
    end
)
