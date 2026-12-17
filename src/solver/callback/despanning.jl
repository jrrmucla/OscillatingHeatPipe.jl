# Read the accepted state directly since earlier callbacks can change the slug count.
function _despanning_state(u, sys)
    marker = findfirst(x -> abs(x + 1e10) <= 0.1, u)
    state = isnothing(marker) ? u : view(u, 1:marker-1)
    ζ_L, ζ_R, _, _, Af_L, Af_R, Lf_L, Lf_R = _ζMAL_views(state)
    tube = sys.tube
    if tube.closedornot
        V = _tube_volume(tube)
        ζ_L = mod.(ζ_L, V)
        ζ_R = mod.(ζ_R, V)
    end
    ξ_L = map_ζ_to_ξ.(Ref(tube), ζ_L)
    ξ_R = map_ζ_to_ξ.(Ref(tube), ζ_R)
    lengths = ξ_to_vapor_length(ξ_L, ξ_R, _tube_length(tube), tube.closedornot)
    L0 = sys.wall.L_newbubble
    return lengths, Lf_L, Lf_R, Af_L, Af_R, DEFAULT_L0_FILM_FRAC * L0, DEFAULT_L0_PURE_VAPOR_FRAC * L0
end

function _needs_despanning(L, Lf_L, Lf_R, minfilm, mingap)
    return (L > 0) && 
        (L - Lf_L - Lf_R < mingap) && # Conjoined
        min(Lf_L, Lf_R) <= minfilm && # One is minimum length
        !(Lf_L == Lf_R == L / 2)      # Both are not minimum
end

function despanning_condition(u, t, integrator)
    L, Lf_L, Lf_R, _, _, minfilm, mingap = _despanning_state(u, integrator.p)
    return any(i -> _needs_despanning(L[i], Lf_L[i], Lf_R[i], minfilm, mingap), eachindex(L))
end

"""
Assume a spanning film adheres to both interfaces. Split it at the bubble
midpoint and preserve its total liquid volume by assigning a common area.
"""
function redistribute_spanning_films!(L, Lf_left, Lf_right, Af_L, Af_R, minfilm, mingap)
    for i in eachindex(L)
        _needs_despanning(L[i], Lf_left[i], Lf_right[i], minfilm, mingap) || continue
        volume = Af_L[i] * Lf_left[i] + Af_R[i] * Lf_right[i]
        Af_L[i] = Af_R[i] = volume / L[i]
        Lf_left[i] = Lf_right[i] = L[i] / 2
    end
    return nothing
end

function despanning_affect!(integrator)
    redistribute_spanning_films!(_despanning_state(integrator.u, integrator.p)...)
end
