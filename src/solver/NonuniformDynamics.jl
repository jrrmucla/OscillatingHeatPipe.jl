export dynamicsmodel

"""
Physics calculations for an OHP channel with non-uniform geometery

Params:
    - u :: Array{Float64,1} state vector
            [ζ_L (n); ζ_R (n); Q_B (n); M (n*); Af_L (n*); Af_R (n*); Lfilm_start (n*); Lfilm_end (n*)]
             m^3      m^3      m^3/s    kg      m^2        m^2        m                 m

    - php_sys :: VariablePhpSystem

Returns:
    - du :: Array{Float64,1} first derivative of the state vector w.r.t. time
            [Q_L (n); Q_R (n); dQᵦdt (n); ṁ (n*); Ȧf_L;  Ȧf_R;  L̇f_L; L̇f_R]
             m^3/s    m^3/s    m^3/s^2    kg/s    m^2/s  m^2/s  m/s   m/s
"""
function dynamicsmodel(u::Array{Float64,1}, php_sys::VariablePhpSystem)
    sys::VariablePhpSystem = php_sys
    # 1st pass will only support closed tubes
    @assert sys.tube.closedornot == true;

    du = zeros(size(u))
    
    @unpack closedornot = sys.tube
    @unpack σ,μₗ,ρₗ,ζ_L,ζ_R,Q_B = sys.liquid
    @unpack P,Eratio_plus,Eratio_minus,Af_L,Af_R,Lfilm_start,Lfilm_end,ad_fac = sys.vapor
    @unpack L_newbubble = sys.wall

    Vt::Float64 = _tube_volume(sys.tube)
    Lt::Float64 = _tube_length(sys.tube)

    # cache some information about our liquid slugs
    n_liquid_slugs::Int = length(sys.liquid.ζ_L)
    liquid_ξ_left = map_ζ_to_ξ.(Ref(sys.tube), ζ_L)
    liquid_ξ_right = map_ζ_to_ξ.(Ref(sys.tube), ζ_R)
    liquid_lengths = ξ_to_liquid_length(liquid_ξ_left, liquid_ξ_right, Lt)
    liquid_volumes = ζ_to_liquid_volume(ζ_L, ζ_R, Vt)

    # cache some information about the vapor bubbles
    n_vapor_bubbles::Int = length(sys.vapor.Af_L)
    vapor_lengths = ξ_to_vapor_length(liquid_ξ_left, liquid_ξ_right, Lt, closedornot)

    # Film Deposition
    Ac_left_interface::Vector{Float64} = Ac(sys.tube, liquid_ξ_left)
    Ac_right_interface::Vector{Float64} = Ac(sys.tube, liquid_ξ_right)
    old_velocity_left_interface = Q_B ./ Ac_left_interface
    old_velocity_right_interface = Q_B ./ Ac_right_interface
    characteristic_velocity_film_deposition = (old_velocity_left_interface .+ old_velocity_right_interface) ./ 2.0
    ## this value gets reduced to a common Ca for all slugs

    ## Yuxuan 2024, equation (3)
    Af_left_interface::Vector{Float64}, Af_right_interface::Vector{Float64} = Af_at_interfaces(
        sys, liquid_ξ_left, liquid_ξ_right, characteristic_velocity_film_deposition)

    # Conservation of Mass
    Q_left_interface::Vector{Float64} = Q_B ./ (1.0 .- ((Af_left_interface ./ Ac_left_interface)))
    Q_right_interface::Vector{Float64} = Q_B ./ (1.0 .- ((Af_right_interface ./ Ac_right_interface)))

    # Q = dζ/dt
    du[               1 :   n_liquid_slugs] = Q_left_interface
    du[n_liquid_slugs+1 : 2*n_liquid_slugs] = Q_right_interface

    # Conservation of Momentum
    
    # we will evaluate the slugs over simple segments
    #segments_by_slug = _slug_segment_pairs(liquid_ξ_left, liquid_ξ_right, sys.tube)

    ##
    # https://www.jlhub.com/julia/manual/en/function/circshift
    P_left_interface::Vector{Float64} = P # [Pa]
    P_right_interface::Vector{Float64} = circshift(P, -1) # [Pa]
    F_fluid_surfaces = (Ac_left_interface .* P_left_interface) .- (Ac_right_interface .* P_right_interface) # N

    F_solid_surfaces = _calculate_solid_surface_forces(
        sys, liquid_ξ_left, liquid_ξ_right
    )

    F_gravity = zeros(n_liquid_slugs) # TODO soon

    contraction_term = ρₗ .* Q_B .* (Q_left_interface ./ Ac_left_interface .- Q_right_interface ./ Ac_right_interface)

    println(F_gravity)
    println(F_fluid_surfaces)
    println(F_solid_surfaces)
    println(contraction_term)

    du[2n_liquid_slugs+1: 3n_liquid_slugs] = (F_gravity .+ F_fluid_surfaces .+ F_solid_surfaces .- contraction_term) ./ (ρₗ .* liquid_lengths)

    return du
end

"""
    _slug_segment_pairs(liquid_ξ_left, liquid_ξ_right, tube::VariableTube)

Chops slug into a list of segments we can analytically integrate over.
- Boundary slugs are split into `[left, L]` followed by `[0, right]`
- Coordinates must lie in `[0, L]`

Returns:
- `segments_by_slug :: Vector{Vector{Tuple{Float64,Float64}}}` 
    Each pair has increasing coordinates and contains no interior geometry knots.
"""
function _slug_segment_pairs(
    liquid_ξ_left::AbstractVector{<:Real},liquid_ξ_right::AbstractVector{<:Real}, tube::VariableTube)
    length(liquid_ξ_left) == length(liquid_ξ_right) ||
        throw(ArgumentError("left and right interface arrays must have equal lengths"))
    knots = tube.ξ_geometric_knots
    L = _tube_length(tube)
    segments_by_slug = Vector{Vector{Tuple{Float64,Float64}}}(undef, length(liquid_ξ_left))

    # Only visit knots strictly inside this non-wrapping coordinate interval.
    function append_interval!(segments, left, right)
        left == right && return
        previous = left
        first_knot = searchsortedlast(knots, left) + 1
        last_knot = searchsortedfirst(knots, right) - 1
        for k in first_knot:last_knot
            current = knots[k]
            push!(segments, (previous, current))
            previous = current
        end
        push!(segments, (previous, right))
        return nothing
    end

    for (i, (left_input, right_input)) in enumerate(zip(liquid_ξ_left, liquid_ξ_right))
        left, right = Float64(left_input), Float64(right_input)
        isfinite(left) && isfinite(right) && 0 <= left <= L && 0 <= right <= L ||
            throw(ArgumentError("slug $i interfaces must be finite and lie in [0, $L]"))
        segments = Tuple{Float64,Float64}[]
        if left <= right
            append_interval!(segments, left, right)
        else
            tube.closedornot ||
                throw(ArgumentError("slug $i has reversed interfaces in an open tube"))
            append_interval!(segments, left, L)
            append_interval!(segments, 0.0, right)
        end
        segments_by_slug[i] = segments
    end
    return segments_by_slug
end

"""
The exact solution for this term is given by ∫ ρ*(n̂(ξ)⋅ĝ(ξ))*Ac(ξ) dξ, from ξ_left to ξ_right
- Yuxuan 2024 makes the approximation of Ac const, so we get ρ*Ac*∫(n̂(ξ)⋅ĝ(ξ))dξ.
    Since gravity (if the field is the same everywhere) is conservative, we can just evaluate the scalar 
    potential at the endpoints. This potential is `heightg` (Φ), so we get the uniform expression of ρ*Ac*(Φ(ξ_R)-Φ(ξ_L)).
- In the non-uniform case, we need to solve a more complex integral of ρ ∫ [n̂(ξ)⋅ĝ(ξ)]*Ac(ξ) dξ. 
    The plan is to pre-compute that integral and reuse the interpolation at each timestep since potential != fn(t).
"""
function _calculate_gravity_forces(sys::VariablePhpSystem, liquid_ξ_left::Vector{Float64}, liquid_ξ_right::Vector{Float64}, segments_by_slug::Vector{Vector{Tuple{Float64,Float64}}})
    nL = length(liquid_ξ_left)
    F_gravity_conservative = zeros(nL)
    for i in eachindex(liquid_ξ_left)
        for (ξ1,ξ2) in segments_by_slug[i]
            F_gravity_conservative[i] += 0
        end
    end
    return
end

"""
ρ ∫ [n̂(ξ)⋅ĝ(ξ)]*Ac(ξ) dξ over a piecewise-linear segment
 = ρ ∫ [n̂(ξ)⋅ĝ(ξ)]*(mξ+b) dξ
 = ρ*b*[Φ(ξ2)-Φ(ξ1)] + ρ*m*∫ [n̂(ξ)⋅ĝ(ξ)] ξ dξ
"""
_gravity_force_piecewise_segment()

"""
    _calculate_solid_surface_forces(sys, liquid_ξ_left, liquid_ξ_right)

Return one axial solid-surface force per slug for a rectangular tube with
constant height and piecewise-linear width. Split every slug at geometry knots
and the loop boundary, then sum the segment equations using that slug's bulk
flow rate. Constant-width regions use the same equations as changing regions.
"""
function _calculate_solid_surface_forces(sys::VariablePhpSystem,
    liquid_ξ_left::Vector{Float64}, liquid_ξ_right::Vector{Float64})
    Q_B = sys.liquid.Q_B
    tube = sys.tube
    segments_by_slug = _slug_segment_pairs(liquid_ξ_left, liquid_ξ_right, tube)
    F_solid_surfaces = zeros(length(segments_by_slug))
    for i in eachindex(segments_by_slug)
        for (ξ1, ξ2) in segments_by_slug[i]
            F_solid_surfaces[i] += _nonuniform_force_piecewise_segment(tube, sys, ξ1, ξ2, Q_B[i])
        end
    end
    return F_solid_surfaces
end

"""
    _nonuniform_force_piecewise_segment(tube, sys, ξ1, ξ2, Qb)

Params:
- 0 < ξ1 <= ξ2 < L 
- Qb must be finite

Returns:
- `F_solid_surfaces_segment :: Float64`
    This is the force due to solid surfaces (in the ξ direction)
    within a single segment of a slug.

Approximations:
- The segment has strictly piecewise-linear area
- Within the segment, the mean Re number is good enough to represent the mean friction factor
- Pressure varies linearly from one end of the slug to the other
"""
function _nonuniform_force_piecewise_segment(tube::RectangularTube, sys::VariablePhpSystem,
    ξ1::Float64, ξ2::Float64, Qb::Float64)

    ξ1 == ξ2 && return 0.0

    @unpack μₗ,ρₗ = sys.liquid
    H = tube.H
    Δξ = ξ2 - ξ1
    W1 = tube.map_ξ_to_W(ξ1)
    W2 = tube.map_ξ_to_W(ξ2)
    m_w = (W2 - W1) / Δξ
    b_w = W1 - m_w * ξ1
    pressure = sys.mapping.P_interp_liquidtowall
    P1, P2 = pressure(ξ1), pressure(ξ2)
    m_p = (P2 - P1) / Δξ
    b_p = P1 - m_p * ξ1
    normal_force = _variable_surface_normal_force(ξ1, ξ2, H, m_p, b_p, m_w)

    # no flow -> no friction
    iszero(Qb) && return normal_force
    ξ_mean = ξ1 + Δξ / 2
    Re_mean = ρₗ * abs(Qb) * Dh(tube, ξ_mean) / (μₗ * Ac(tube, ξ_mean))
    fourth_of_f̄_ρ_Qb_Qb = 0.25 * f_churchill(Re_mean .+ 1e-4) * ρₗ * Qb * abs(Qb)
    A1, A2 = Ac(tube, ξ1), Ac(tube, ξ2)

    CS_shear_force = _constant_surface_shear_force(ξ1, ξ2, fourth_of_f̄_ρ_Qb_Qb, H, m_w, b_w)
    VS_shear_force = _variable_surface_shear_force(ξ1, ξ2, A1, A2, fourth_of_f̄_ρ_Qb_Qb, H, m_w)

    # in the case of a uniform square channel, we expect
    # the shear forces to equal one another, and the normal force to be zero
    # this is indeed what we see
    print("Constant-Surface Shear Force: ")
    println(CS_shear_force)
    print("Variable-Surface Shear Force: ")
    println(VS_shear_force)
    print("Variable-Surface Pressure Force: ")
    println(normal_force)

    return CS_shear_force +
           VS_shear_force +
           normal_force
end

"""
In a rectangular channel with uniform height and nonuniform width, 
this term emerges from integrating friction along the upper and lower surfaces.
Because we are assuming piecewise linear geometry, it is straightforward to 
analytically solve the integral (with the simplification of a mean friction factor).
"""
function _constant_surface_shear_force(ξ1::Float64, ξ2::Float64, fourth_of_f̄_ρ_Qb_Qb::Float64, H::Float64, m_w::Float64, b_w::Float64)
    if m_w == 0
        return -fourth_of_f̄_ρ_Qb_Qb * (ξ2 - ξ1) / (H^2 * b_w)
    else
        W1 = muladd(m_w, ξ1, b_w)
        return -fourth_of_f̄_ρ_Qb_Qb * log1p(m_w * (ξ2 - ξ1) / W1) / (H^2 * m_w)
    end
end

"""
Assumptions:
- ξ2, ξ1 are on the same piecewise linear segment of channel width (height is constant)
- Assumes linear pressure profile

Params:
- H   :: Float64 - Channel Height
- m_p :: Float64 - Pressure Slope
- b_p :: Float64 - Pressure Intercept
- m_w :: Float64 - Width Slope

Return:
- F_VSN :: Float64 - force exerted by pressure due to changes in area 
"""
function _variable_surface_normal_force(ξ1::Float64, ξ2::Float64, H::Float64, m_p::Float64, b_p::Float64, m_w::Float64)
    return 2H/(hypot(1.0,m_w)) * (_variable_surface_normal_antiderivative(ξ2, m_p, b_p, m_w) - _variable_surface_normal_antiderivative(ξ1, m_p, b_p, m_w))
end

function _variable_surface_normal_antiderivative(ξ::Float64, m_p::Float64, b_p::Float64, m_w::Float64)
    return (0.5*m_p*m_w)*(ξ^2) + (b_p*m_w)*ξ
end

"""
Corresponds to (A4) in my derivation notes
"""
function _variable_surface_shear_force(ξ1::Float64, ξ2::Float64, A1::Float64, A2::Float64, fourth_of_f̄_ρ_Qb_Qb::Float64, H::Float64, m_w::Float64)
    return -H/(sqrt(1+(m_w)^2)) * fourth_of_f̄_ρ_Qb_Qb * (ξ2 - ξ1) / (A1 * A2)
end
