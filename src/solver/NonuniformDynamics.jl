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
    Pc_left_interface::Vector{Float64} = Pc(sys.tube, liquid_ξ_left)
    Pc_right_interface::Vector{Float64} = Pc(sys.tube, liquid_ξ_right)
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
    ##
    # https://www.jlhub.com/julia/manual/en/function/circshift
    P_left_interface::Vector{Float64} = @view(P) # [Pa]
    P_right_interface::Vector{Float64} = circshift(P, 1) # [Pa]
    F_fluid_surfaces = (Ac_left_interface * P_left_interface) - (Ac_right_interface * P_right_interface) # N

    ##

    return du
end

"""
    Returns 
        knots_by_slugs::
            Vector{Vector{}} the length of the outer vector is `num_liquid_slugs`, length of the inner vector is ...
"""
function _which_geometry_knots_are_in_each_slug(liquid_ξ_left::Vector{Float64}, liquid_ξ_right::Vector{Float64},tube::VariableTube)
    n_liquid_slugs::Int = length(liquid_ξ_left)
    n_knots_by_slug_idx::Vector{Int64} = zeros(Int64, n_liquid_slugs)
    lookup_knot_ξ_by_slug_index::Dict{int,Vector{Float64}} = Dict(i => [] for i = 1:n_liquid_slugs)
    j = 1;
    for knot_ξ in ξ_geometric_knots
        if ifamong(knot_ξ, (liquid_ξ_left[j], liquid_ξ_right[j]))
            n_knots_by_slug_idx[j] += 1
            append!(lookup_knot_ξ_by_slug_index[j], knot_ξ)
        else
            j += 1;
        end
    end
    return n_knots_by_slug_idx, lookup_knot_ξ_by_slug_index
end

function _calculate_solid_surface_forces(u::Array{Float64,1}, sys::VariablePhpSystem, 
    liquid_ξ_left::Vector{Float64}, liquid_ξ_right::Vector{Float64}, 
    Af_left_interface::Vector{Float64}, Af_right_interface::Vector{Float64},
    Pc_left_interface::Vector{Float64}, Pc_right_interface::Vector{Float64},
    liquid_lengths::Vector{Float64})
    # assemble list of geometric knots in each liquid slug
    n_knots_by_slug_idx, lookup_knot_ξ_by_slug_index = _which_geometry_knots_are_in_each_slug(liquid_ξ_left, liquid_ξ_right, sys.tube)
    
    is_this_slug_exposed_to_nonuniform_geometry .= 
        (Ac_left_interface .!= Ac_right_interface) || (n_knots_by_slug_idx .> 0)

    τ_wall = τ_churchill()

    # uniform calculations
    F_solid_surfaces = Pc_left_interface .* liquid_lengths .* τ_wall

    # overwrite the non-uniform slugs
    _overwrite_solid_surface_forces_of_nonuniform_slugs!(F_solid_surfaces, is_this_slug_exposed_to_nonuniform_geometry, lookup_knot_ξ_by_slug_index)

    return F_solid_surfaces
end

"""
    Assumptions:
    - Duct is rectangular in shape.
    - It has constant depth but varying width.
    - Area changes are piecewise-linear, given by the knots in VariableTube object.
"""
function _overwrite_solid_surface_forces_of_nonuniform_slugs!(sys::VariablePhpSystem,
    F_solid_surfaces, is_this_slug_exposed_to_nonuniform_geometry, lookup_knot_ξ_by_slug_index, liquid_ξ_left, liquid_ξ_right)



    for i in eachindex(n_knots_by_slug_idx)
        if is_this_slug_exposed_to_nonuniform_geometry[i]
            F_solid_surfaces = 0;
            piecewise_regions = [liquid_ξ_left[i];lookup_knot_ξ_by_slug_index[i];liquid_ξ_right[i]]
            for (ξ1,ξ2) in zip(@view piecewise_regions[1:end-1], @view piecewise_regions[2:end])
                F_solid_surfaces[i] += _nonuniform_force_piecewise_segment(sys)
            end
        end
    end

    return 
end

"""
    Applies to a rectangular cross-section with uniform H, variable W
"""
function _nonuniform_force_piecewise_segment(tube::VariableTube, sys::VariablePhpSystem, ξ1::Float64, ξ2::Float64)
    @unpack σ,μₗ,ρₗ,ζ_L,ζ_R,Q_B = sys.liquid
    ξ_mean = (ξ2+ξ1)/2
    Re_mean = (ρₗ * Qb * sys.tube.map_ξ_to_Dh(ξ_mean)) / (μₗ * sys.tube.map_ξ_to_Ac(ξ_mean))
    fourth_of_f̄_ρ_Qb_Qb = 0.25 * f_churchill(Re_mean) * ρ * Qb * abs(Qb)

    A1 = tube.map_ξ_to_Ac(ξ1)
    A2 = tube.map_ξ_to_Ac(ξ2)

    W1 = A1 / tube.H
    W2 = A2 / tube.H

    m_w = (W2 - W1) / (ξ2 - ξ1)
    b_w = W1 - m_w*ξ1

    

    return _constant_surface_shear_force() + _variable_surface_shear_force() + _variable_surface_normal_force()
end

"""
In a rectangular channel with uniform height and nonuniform width, 
this term emerges from integrating friction along the upper and lower surfaces.
Because we are assuming piecewise linear geometry, it is straightforward to 
analytically solve the integral (with the simplification of a mean friction factor).

Params:
    ξ1
    ξ2

Returns:
    
"""
function _constant_surface_shear_force(ξ1::Float64, ξ2::Float64, fourth_of_f̄_ρ_Qb_Qb::Float64, H::Float64, m_w::Float64, b_w::Float64)
    if m_w == 0
        return -fourth_of_f̄_ρ_Qb_Qb * (ξ2 - ξ1) / (H^2 * b_w)
    else
        return -fourth_of_f̄_ρ_Qb_Qb * log(W2/W1) / (H^2 * m_w)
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
    return 2H/(sqrt(1+m_w^2)) * (_variable_surface_normal_antiderivative(ξ2, m_p, b_p, m_w) - _variable_surface_normal_antiderivative(ξ1, m_p, b_p, m_w))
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