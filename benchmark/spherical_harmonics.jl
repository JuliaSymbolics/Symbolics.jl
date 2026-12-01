# real spherical harmonics Y(l, m) for l < max_l as polynomials on the unit sphere,
# ordered by l then m — heavily shared structure, as used in the D* paper
function spherical_harmonics(max_l::Integer, x, y, z)
    Pc = Dict{Tuple{Int, Int}, Any}()
    Cc = Dict{Int, Any}()
    Sc = Dict{Int, Any}()
    P(l, m) = get!(Pc, (l, m)) do
        if l == 0 && m == 0
            1.0
        elseif l == m
            (1 - 2m) * P(m - 1, m - 1)
        elseif l == m + 1
            (2m + 1) * z * P(m, m)
        else
            ((2l - 1) / (l - m)) * z * P(l - 1, m) - ((l + m - 1) / (l - m)) * P(l - 2, m)
        end
    end
    # real and imaginary parts of (y + im*x)^m
    C(m) = get!(Cc, m) do
        m == 0 ? 1 : y * C(m - 1) - x * S(m - 1)
    end
    S(m) = get!(Sc, m) do
        m == 0 ? 0 : x * C(m - 1) + y * S(m - 1)
    end
    function N(l, m)
        ratio = Float64(factorial(big(l - m)) // factorial(big(l + m)))
        return sqrt((m == 0 ? 1 : 2) * (2l + 1) / (4π) * ratio)
    end
    Y(l, m) = m < 0 ? N(l, -m) * P(l, -m) * S(-m) : N(l, m) * P(l, m) * C(m)
    return [Y(l, m) for l in 0:(max_l - 1) for m in -l:l]
end
