export duliquidθtovec,duwallθtovec,liquidθtovec,wallθtovec,newstate,getcurrentsys_nowall!,getcurrentsys_nowall

#=
Some notes on structures of liquid and vapor positions:
- The Xp is coupled by every liquid slug. For instance, if there is one liquid slug. Xp is a one-element tuple (Xp[1][1], Xp[1][2]).
    But sometimes we need Xp to be coupled by every vapor plug. For one liquid slug, we have two vapor plugs.
    So by adding 0 and L at the beginning and the end,
    we construct a two-element tuple ((0.0,Xp[1][1]) and ((Xp[1][2],L). Generally, for every N-element Xp, we construct an N+1 element Xpvapor
        Xp    ::   the locations of all interfaces, each element means a liquid slug.
        L     ::   the length of the 1D tube
- Xp contains the liquid slug begin/end positions (in arclength). It is arranged as a
  vector of tuples, where the first tuple element is the beginning and second element is
  the end
- If the tube is periodic, then `tube.closedornot = true` and there are as many vapor plugs as liquid slugs.
  Vapor plug i is bounded by liquid slugs i-1 and i. Plug 1 is bounded by N and 1.
- If the tube is not periodic, then there is one less vapor plug than liquid slugs. Vapor plug i is bounded
  by slugs i and i+1.
=#

"""
    ζMAL_to_u(ζ_L, ζ_R, Q_B, M, Af_L, Af_R, Lfilm_start, Lfilm_end)

Assemble `[ζ_L; ζ_R; Q_B; M; Af_L; Af_R; Lfilm_start; Lfilm_end]`.
Interface coordinates are volumes (m³), bulk flow rates are m³/s, and film areas are m².
"""
function ζMAL_to_u(ζ_L::Array{Float64,1}, ζ_R::Array{Float64,1}, Q_B::Array{Float64,1},M,Af_L,Af_R,Lfilm_start,Lfilm_end)
    return ([ζ_L;ζ_R;Q_B;M;Af_L;Af_R;Lfilm_start;Lfilm_end])
end

"""
    u_to_ζMAL(u)

Return the eight blocks `(ζ_L, ζ_R, Q_B, M, Af_L, Af_R, Lfilm_start, Lfilm_end)`.
Closed tubes have equal liquid/vapor counts; open tubes have one extra liquid slug.
"""
function u_to_ζMAL(u::AbstractVector)
    return map(copy, _ζMAL_views(u))
end

"""
    _ζMAL_views(u)

Return an editable version of the ζMAL state vector
"""
@views function _ζMAL_views(u::AbstractVector)
    # closed case: length = 8nL
    # open case: length = 8nL-5
    nV = div(length(u),8)

    if mod(length(u),8) == 3
        nL = nV + 1 # open ohp
    elseif mod(length(u),8) == 0
        nL = nV # closed ohp
    else
        return error("new function error")
    end

    ζ_L =   u[1:nL]
    ζ_R =   u[nL+1:2nL]
    Q_B =   u[2nL+1:3nL]
    M   =   u[3nL+1:3nL+nV]
    Af_L =          u[3nL+nV+1:3nL+2nV]
    Af_R =          u[3nL+2nV+1:3nL+3nV]
    Lfilm_start =   u[3nL+3nV+1:3nL+4nV]
    Lfilm_end =     u[3nL+4nV+1:3nL+5nV]
    return ζ_L,ζ_R,Q_B,M,Af_L,Af_R,Lfilm_start,Lfilm_end
end

"""
    A bunch of functions to transfer θ to state vector rate du
"""

function duliquidθtovec(duθarrays::Vector{Vector{Float64}})
    return vcat(map(oneduliquidθtovec, duθarrays)...)
end

function oneduliquidθtovec(duθarray::Vector{Float64})
    return [0.0; duθarray]
end

"""
    A bunch of functions to transfer θ to state vector u
"""

function liquidθtovec(θarrays::Vector{Vector{Float64}})
    return vcat(map(wallθtovec, θarrays)...)
end

function wallθtovec(θwall::Vector{Float64})
    return [SEPERATION_VAR; θwall]
end

function newstate(sys0::AbstractPHP)
    @unpack ζ_L, ζ_R, Q_B = sys0.liquid
    @unpack Af_L,Af_R,Lfilm_start,Lfilm_end,P = sys0.vapor
    mᵥ = getMvapor(sys0)
    u=[ζMAL_to_u(ζ_L,ζ_R,Q_B,mᵥ,Af_L,Af_R,Lfilm_start,Lfilm_end); liquidθtovec(sys0.liquid.θarrays)];
end

"""
Update slug and film geometry and bulk flow from the dynamics blocks.
Return vapor masses for callers that also update pressure.
"""
function _update_mechanical_state!(u, sys)
    ζ_L, ζ_R, Q_B, M, Af_L, Af_R, Lfilm_start, Lfilm_end = u_to_ζMAL(u)
    if sys.tube.closedornot
        tube_volume = _tube_volume(sys.tube)
        ζ_L .= mod.(ζ_L, tube_volume)
        ζ_R .= mod.(ζ_R, tube_volume)
    end

    sys.liquid.ζ_L = ζ_L
    sys.liquid.ζ_R = ζ_R
    sys.liquid.Q_B = Q_B
    sys.vapor.Af_L = Af_L
    sys.vapor.Af_R = Af_R
    sys.vapor.Lfilm_start = Lfilm_start
    sys.vapor.Lfilm_end = Lfilm_end
    return M
end

function _update_liquid_temperatures!(u, indexes, sys)
    θliquidrec = Vector{Float64}[]
    for i in 1:length(indexes)-1
        push!(θliquidrec, u[indexes[i]+1:indexes[i+1]-1])
    end
    push!(θliquidrec, u[indexes[end]+1:end])

    ξ_L = map_ζ_to_ξ(sys.tube, sys.liquid.ζ_L)
    ξ_R = map_ζ_to_ξ(sys.tube, sys.liquid.ζ_R)
    Xp = collect(zip(ξ_L, ξ_R))
    sys.liquid.θarrays = θliquidrec
    sys.liquid.ξarrays = updateXarrays(Xp, θliquidrec, _tube_length(sys.tube))
end

"""Update the current system and its interpolations while preserving wall temperatures."""
function getcurrentsys_nowall!(u, sys)
    indexes = findall(x -> abs(x + 1e10) <= 0.1, u)
    M = _update_mechanical_state!(view(u, 1:first(indexes)-1), sys)
    _update_liquid_temperatures!(u, indexes, sys)

    ρ = M ./ get_vapor_volume(sys)
    sys.vapor.P = sys.propconvert.DtoP.(ρ)
    sys.mapping = refresh_interpolations(sys)
    return sys
end
