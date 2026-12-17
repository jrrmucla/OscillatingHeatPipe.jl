"""
Yuxuan has two cases where a film reaches all the way from one side of the vapor bubble
to the other (the other film is trivial), and special code to handle.

If we reach that scenario, we might as well change the breakpoint between the two films
to be at the center of the bubble, then simplify downstream code.

Assumptions:
- If a film can reach all the way across the bubble, its opposite end will adhere to the liquid interface.
    Further evaporation would prefer to splice the film at the middle instead of at the interface.
"""
function redistribute_spanning_films!(L_vapor::Vector{Float64}, Lf_Lfilm::Vector{Float64}, Lf_Rfilm::Vector{Float64}, 
    Af_L::Vector{Float64}, Af_R::Vector{Float64}, L0threshold_film::Float64, L0threshold_pure_vapor::Float64)

    are_films_conjoined = Bool.(heaviside.(-L_vapor .+ Lf_Lfilm .+ Lf_Rfilm .+ L0threshold_pure_vapor))
    is_Lfilm_min_length = Bool.(L_Lfilm .<= L0threshold_film)
    is_Rfilm_min_length = Bool.(L_Rfilm .<= L0threshold_film)
    
    is_Lfilm_spanning = are_films_conjoined && is_Rfilm_min_length
    is_Rfilm_spanning = are_films_conjoined && is_Lfilm_min_length

    for i in eachindex(L_vapor)
        if is_Lfilm_spanning[i]
            split_volume = (Af_L[i]*Lf_Lfilm[i] + Af_R[i]*Lf_Rfilm[i])/2
            Lf_Lfilm[i] = split_volume/Af_L[i]
            Lf_Rfilm[i] = split_volume/Af_L[i]
            Af_R[i] = Af_L[i]
        elseif is_Rfilm_spanning[i]
            split_volume = (Af_L[i]*Lf_Lfilm[i] + Af_R[i]*Lf_Rfilm[i])/2
            Lf_Lfilm[i] = split_volume/Af_R[i]/2
            Lf_Rfilm[i] = split_volume/Af_R[i]/2
            Af_L[i] = Af_R[i]
        end
    end
end

function vapor_case(L_vapor::Vector{Float64},
    L_Lfilm::Vector{Float64}, L_Rfilm::Vector{Float64},
    dLdt_Lfilm::Vector{Float64}, dLdt_Rfilm::Vector{Float64},
    L0threshold_film::Float64, L0threshold_pure_vapor::Float64)::Vector{Int}
    
    is_Lfilm_min_length = Bool.(L_Lfilm .<= L0threshold_film)
    is_Rfilm_min_length = Bool.(L_Rfilm .<= L0threshold_film)
    
    is_Lfilm_lengthening = Bool.(dLdt_Lfilm .> 0)
    is_Rfilm_lengthening = Bool.(dLdt_Rfilm .> 0)
    
    are_films_conjoined = Bool.(heaviside.(-Lvaporplug .+ L_Lfilm .+ L_Rfilm .+ L0threshold_pure_vapor))
    are_films_approaching = Bool.(dLdt_Lfilm .> dLdt_Rfilm)

    # This films can't get any shorter, but they want to!
    is_Lfilm_length_locked = (is_Lfilm_min_length && ~is_Lfilm_lengthening)
    is_Rfilm_length_locked = (is_Rfilm_min_length && ~is_Rfilm_lengthening)
    
    case::Vector = zeros(length(L_vapor))

    for i in eachindex(L_vapor)
        if are_films_conjoined[i]
            if are_films_approaching[i]
                case[i] = 5 # Film collision
            else
                case[i] = 1 # Film separation
            end
        else
            if is_Rfilm_length_locked[i]
                if is_Lfilm_length_locked[i]
                    case[i] = 4 # Films locked at both ends
                else
                    case[i] = 3 # Film locked at right end
                end
            else
                if is_Lfilm_length_locked[i]
                    case[i] = 2 # Film locked at left end
                else
                    case[i] = 1 # Film locked at right end
                end
            end
        end
    end

    return case
end

# Each film is independent of the other for the simple case (1)
function _simple_case_dAdt_L(ṁ_latent::Float64, ρₗ::Float64, Af::Float64, dLdt::Float64, Ad_int::Float64, v_int::Float64, Lf::Float64)
    return (-ṁ_latent - (ρₗ * Af * dLdt) - (ρₗ * Ad_int * v_int) / (ρₗ .* Lf)); end

function _simple_case_dAdt_R(ṁ_latent::Float64, ρₗ::Float64, Af::Float64, dLdt::Float64, Ad_int::Float64, v_int::Float64, Lf::Float64)
    return (-ṁ_latent - (ρₗ * Af * dLdt) + (ρₗ * Ad_int * v_int) / (ρₗ .* Lf)); end  

function _solve_films_in_bubble(::Val{1}, ρₗ::Float64, 
    Lf_L::Float64, Af_L::Float64, 
    Lf_R::Float64, Af_R::Float64,
    ṁf_latent_L::Float64, dLdt_L::Float64, v_int_L::Float64, Ac_int_L::Float64, Ad_int_L::Float64,
    ṁf_latent_R::Float64, dLdt_R::Float64, v_int_R::Float64, Ac_int_R::Float64, Ad_int_R::Float64)

    dAdt_L = _simple_case_dAdt_L(ṁf_latent_L, ρₗ, Af_L, dLdt_L, Ad_int_L, v_int_L, Lf_L);
    dAdt_R = _simple_case_dAdt_L(ṁf_latent_R, ρₗ, Af_R, dLdt_R, Ad_int_R, v_int_R, Lf_R);
    
    return dLdt_L, dLdt_R, dAdt_L, dAdt_R, v_int_L, v_int_R
end

"""
    _solve_films_in_bubble(::Val{2}) -> (dLdt_L, dLdt_R, dAdt_L, dAdt_R, v_int_L, v_int_R)

Solve case #2, where the left film is locked at minimum length
"""
function _solve_films_in_bubble(::Val{2}, ρₗ::Float64, 
    Lf_L::Float64, Af_L::Float64, 
    Lf_R::Float64, Af_R::Float64,
    ṁf_latent_L::Float64, dLdt_L::Float64, v_int_L::Float64, Ac_int_L::Float64, Ad_int_L::Float64,
    ṁf_latent_R::Float64, dLdt_R::Float64, v_int_R::Float64, Ac_int_R::Float64, Ad_int_R::Float64)

    Q_L -= ṁf_latent_L / ρₗ
    v_int_L = Q_L / Ac_int_L
    
    dAdt_R = _simple_case_dAdt_L(ṁf_latent_R, ρₗ, Af_R, dLdt_R, Ad_int_R, v_int_R, Lf_R);
    
    return 0, dLdt_R, 0, dAdt_R, v_int_L, v_int_R
end

"""
    _solve_films_in_bubble(::Val{3}) -> (dLdt_L, dLdt_R, dAdt_L, dAdt_R, v_int_L, v_int_R)

Solve case #3, where the right film is locked at minimum length
"""
function _solve_films_in_bubble(::Val{3}, ρₗ::Float64, 
    Lf_L::Float64, Af_L::Float64, 
    Lf_R::Float64, Af_R::Float64,
    ṁf_latent_L::Float64, dLdt_L::Float64, v_int_L::Float64, Ac_int_L::Float64, Ad_int_L::Float64,
    ṁf_latent_R::Float64, dLdt_R::Float64, v_int_R::Float64, Ac_int_R::Float64, Ad_int_R::Float64)
 
    dAdt_L = _simple_case_dAdt_L(ṁf_latent_L, ρₗ, Af_L, dLdt_L, Ad_int_L, v_int_L, Lf_L);
    
    Q_R -= ṁf_latent_R / ρₗ;
    v_int_R = Q_R / Ac_int_R;
    
    return dLdt_L, 0, dAdt_L, 0, v_int_L, v_int_R
end

"""
    _solve_films_in_bubble(::Val{4}) -> (dLdt_L, dLdt_R, dAdt_L, dAdt_R, v_int_L, v_int_R)

Solve case #4, where both films are locked at minimum length
"""
function _solve_films_in_bubble(::Val{4}, ρₗ::Float64, 
    Lf_L::Float64, Af_L::Float64, 
    Lf_R::Float64, Af_R::Float64,
    ṁf_latent_L::Float64, dLdt_L::Float64, v_int_L::Float64, Ac_int_L::Float64, Ad_int_L::Float64,
    ṁf_latent_R::Float64, dLdt_R::Float64, v_int_R::Float64, Ac_int_R::Float64, Ad_int_R::Float64)
 
    Q_L -= ṁf_latent_L / ρₗ
    v_int_L = Q_L / Ac_int_L
    
    Q_R -= ṁf_latent_R / ρₗ;
    v_int_R = Q_R / Ac_int_R;
    
    return 0, 0, 0, 0, v_int_L, v_int_R
end

"""
    _solve_films_in_bubble(::Val{5}) -> (dLdt_L, dLdt_R, dAdt_L, dAdt_R, v_int_L, v_int_R)

Solve case #5, where the films collide with each other
"""
function _solve_films_in_bubble(::Val{4}, ρₗ::Float64, 
    Lf_L::Float64, Af_L::Float64, 
    Lf_R::Float64, Af_R::Float64,
    ṁf_latent_L::Float64, dLdt_L::Float64, v_int_L::Float64, Ac_int_L::Float64, Ad_int_L::Float64,
    ṁf_latent_R::Float64, dLdt_R::Float64, v_int_R::Float64, Ac_int_R::Float64, Ad_int_R::Float64)

    # we are replacing dLdt at each end with interface velocity
    dAdt_L = _simple_case_dAdt_L(ṁf_latent_L, ρₗ, Af_L, -v_int_L, Ad_int_L, v_int_L, Lf_L);
    dAdt_R = _simple_case_dAdt_R(ṁf_latent_R, ρₗ, Af_R,  v_int_R, Ad_int_R, v_int_R, Lf_R);
    
    return -v_int_L, v_int_R, dAdt_L, dAdt_R, v_int_L, v_int_R
end

function film_dynamics(ρₗ, Ac, Eratio_plus::AbstractFloat, Eratio_minus::AbstractFloat,
    ṁ_Lfilm_net, ṁ_Lfilm_positive, ṁ_Lfilm_negative, v_int_L, Ad_int_L, Af_L, Lf_L,
    m_Rfilm_net, ṁ_Rfilm_positive, ṁ_Rfilm_negative, v_int_R, Ad_int_R, Af_R, Lf_R,
    L_vapor::Vector{Float64},L0threshold_film::AbstractFloat,L0threshold_pure_vapor,
    v_momentum_vapor_start,v_momentum_vapor_end)

    redistribute_spanning_films!(L_vapor, Lf_L, Lf_R, Af_L, Af_R, L0threshold_film, L0threshold_pure_vapor)
    
    dLdt_L = -(ṁ_Lfilm_positive .* Eratio_plus .+ ṁ_Lfilm_negative .* Eratio_minus) ./ (ρₗ .* Af_L) .- v_int_L
    dLdt_R = -(ṁ_Rfilm_positive .* Eratio_plus .+ ṁ_Rfilm_negative .* Eratio_minus) ./ (ρₗ .* Af_L) .+ v_int_R

    dAdt_L = zeros(Float64, length(L_vapor))
    dAdt_R = zeros(Float64, length(L_vapor))
    for i in eachindex(L_vapor)
        case = vapor_case(L_vapor[i], Lf_L[i], Lf_R[i], 
            dLdt_L[i], dLdt_R[i], L0threshold_film[i], L0threshold_pure_vapor[i])
        dLdt_L[i], dLdt_R[i], dAdt_L[i], dAdt_R[i], v_int_L[i], v_int_R[i] = 
            _solve_films_in_bubble(Val(case), ρₗ, Lf_L[i], Af_L[i], Lf_R[i], Af_R[i],
            ṁ_Lfilm_net, dLdt_L, v_int_L, _, Ad_int_L,
            m_Rfilm_net, dLdt_R, v_int_R, _, Ad_int_R)
    end

    return dLdt_L, dLdt_R, dAdt_L, dAdt_R, v_int_L, v_int_R
end