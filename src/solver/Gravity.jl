export getgvec, getgh

function getgvec(g0::T,g_angle::T=3/2*π) where {T<:Real}
    g = g0*[cos(g_angle),sin(g_angle)]
end

function getgh(g::Vector{T},x::Vector{T},y::Vector{T}) where {T<:Real}
    xy = [x';y']
    vec(sum(-g .* xy,dims=1));
end

function gravity_potential_interpolation(ξ, g, x, y, potential_fn)
    @assert applicable(potential_fn, g, x, y)
    return linear_interpolation(ξ, potential_fn(g, x, y), extrapolation_bc=Line())
end

"""
    construct_exact_gravity_integral_solution(tube, potential)

Return G(ξ) = ``-∫ Ac(s) Φ′(s) ds`` on [0, 2L].

Assumptions (UniformTube):
- Constant area
- Piecewise linear gravity potential
"""
function construct_exact_gravity_integral_solution(tube::UniformTube, potential::AbstractInterpolation)
    Φ₀ = potential(0.0)
    primitive(ξ) = tube.Ac * (Φ₀ - potential(ξ))
    return _gravity_mapping(tube.L, primitive, potential)
end

"""
    construct_exact_gravity_integral_solution(tube, potential)

Return G(ξ) = ``-∫ Ac(s) Φ′(s) ds`` on [0, 2L], note G(0) != G(L).

The solution is represented as piecewise quadratic.

Assumptions (VariableTube):
- Piecewise linear area
- Piecewise linear gravity potential
"""
function construct_exact_gravity_integral_solution(tube::VariableTube, potential::AbstractInterpolation)
    L = _tube_length(tube)
    gravity_pot_knots = filter(x -> 0 < x < L, collect(Interpolations.knots(potential)))
    combined_knots = sort!(union(tube.ξ_geometric_knots, gravity_pot_knots))
    area = Ac(tube, combined_knots)
    dx = diff(combined_knots)
    acceleration = -diff(potential.(combined_knots)) ./ dx
    linear = acceleration .* area[1:end-1]
    quadratic = acceleration .* diff(area) ./ (2 .* dx)
    cumulative = [0.0; cumsum(dx .* (linear .+ dx .* quadratic))]

    @inline function primitive(ξ)
        i = searchsortedlast(combined_knots, ξ)
        i == length(combined_knots) && return last(cumulative)
        s = ξ - combined_knots[i]
        return cumulative[i] + s * (linear[i] + s * quadratic[i])
    end
    return _gravity_mapping(L, primitive, potential)
end

function _gravity_mapping(L, primitive, potential)
    lap = primitive(L)
    @inline function gravity_integral(ξ::Real; potential_only=false)
        potential_only && return potential(ξ)
        0 <= ξ <= 2L || throw(DomainError(ξ, "gravity integral requires ξ in [0, 2L]"))
        return ξ <= L ? primitive(ξ) : lap + primitive(ξ - L)
    end
    gravity_integral(ξ::AbstractArray; potential_only=false) =
        gravity_integral.(ξ; potential_only)
    return gravity_integral
end

"""
    _calculate_gravity_forces(sys, ξ_L, ξ_R)

Return -ρₗ ∫ Ac dΦ for each slug. For constant area this reduces to ρₗ Ac (Φ_left - Φ_right).
"""
function _calculate_gravity_forces(sys::Union{UniformPhpSystem,VariablePhpSystem}, ξ_L, ξ_R)
    G = sys.mapping.gravity_integral_solution
    L = _tube_length(sys.tube)
    ρₗ = sys.liquid.ρₗ
    return [ρₗ * (G((ξ_R[i] < ξ_L[i]) ? ξ_R[i] + L : ξ_R[i]) - G(ξ_L[i]))
            for i in eachindex(ξ_L, ξ_R)]
end
