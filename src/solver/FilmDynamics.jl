function vapor_case(L_vapor::Vector{Float64},
    L_Lfilm::Vector{Float64},    L_Rfilm::Vector{Float64},
    dLdt_Lfilm::Vector{Float64}, dLdt_Rfilm::Vector{Float64},
    v_int_L::Vector{Float64},    v_int_R::Vector{Float64},
    L0threshold_film::Float64,   L0threshold_pure_vapor::Float64)::Vector{Int}
    
    is_Lfilm_min_length = (L_Lfilm .<= L0threshold_film)
    is_Rfilm_min_length = (L_Rfilm .<= L0threshold_film)
    
    is_Lfilm_lengthening = (dLdt_Lfilm .> 0)
    is_Rfilm_lengthening = (dLdt_Rfilm .> 0)
    
    are_films_conjoined = 
        ((L_Lfilm .+ L_Rfilm .+ L0threshold_pure_vapor) .>= L_vapor)
    are_films_approaching = 
        ((v_int_L .+ dLdt_Lfilm) .> (v_int_R .- dLdt_Rfilm))

    # These films can't get any shorter, but they want to!
    is_Lfilm_length_locked = (is_Lfilm_min_length .& .!is_Lfilm_lengthening)
    is_Rfilm_length_locked = (is_Rfilm_min_length .& .!is_Rfilm_lengthening)
    
    case = zeros(Int, length(L_vapor))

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
                    case[i] = 1 # Both films separate and free
                end
            end
        end
    end

    return case
end

# Each film is independent of the other for the simple case (1)
function _simple_case_dAdt_L(ṁ_latent, ρₗ, Af, dLdt, Ad_int, v_int, Lf)
    iszero(Lf) && iszero(ṁ_latent) && return 0.0
    return (-ṁ_latent / ρₗ - Af * dLdt - Ad_int * v_int) / Lf
end

function _simple_case_dAdt_R(ṁ_latent, ρₗ, Af, dLdt, Ad_int, v_int, Lf)
    iszero(Lf) && iszero(ṁ_latent) && return 0.0
    return (-ṁ_latent / ρₗ - Af * dLdt + Ad_int * v_int) / Lf
end

"""
    _solve_films_in_bubble(::Val{1}) -> (dLdt_L, dLdt_R, dAdt_L, dAdt_R, v_int_L, v_int_R)

Solve case #1, where both films are separate and free to change length
"""
function _solve_films_in_bubble(::Val{1}, ρₗ::Float64, 
    Lf_L::Float64, Af_L::Float64, 
    Lf_R::Float64, Af_R::Float64,
    ṁf_latent_L::Float64, dLdt_L::Float64, v_int_L::Float64, Ac_int_L::Float64, Ad_int_L::Float64,
    ṁf_latent_R::Float64, dLdt_R::Float64, v_int_R::Float64, Ac_int_R::Float64, Ad_int_R::Float64)

    dAdt_L = _simple_case_dAdt_L(ṁf_latent_L, ρₗ, Af_L, dLdt_L, Ad_int_L, v_int_L, Lf_L);
    dAdt_R = _simple_case_dAdt_R(ṁf_latent_R, ρₗ, Af_R, dLdt_R, Ad_int_R, v_int_R, Lf_R);
    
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

    Q_L = (Ac_int_L - Ad_int_L) * v_int_L
    v_int_L = (Q_L - ṁf_latent_L / ρₗ) / Ac_int_L
    
    dAdt_R = _simple_case_dAdt_R(ṁf_latent_R, ρₗ, Af_R, dLdt_R, Ad_int_R, v_int_R, Lf_R);
    
    return 0.0, dLdt_R, 0.0, dAdt_R, v_int_L, v_int_R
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
    
    Q_R = (Ac_int_R - Ad_int_R) * v_int_R
    v_int_R = (Q_R + ṁf_latent_R / ρₗ) / Ac_int_R
    
    return dLdt_L, 0.0, dAdt_L, 0.0, v_int_L, v_int_R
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
 
    Q_L = (Ac_int_L - Ad_int_L) * v_int_L
    Q_R = (Ac_int_R - Ad_int_R) * v_int_R

    v_int_L = (Q_L - ṁf_latent_L / ρₗ) / Ac_int_L
    v_int_R = (Q_R + ṁf_latent_R / ρₗ) / Ac_int_R
    
    return 0.0, 0.0, 0.0, 0.0, v_int_L, v_int_R
end

"""
    _solve_films_in_bubble(::Val{5}) -> (dLdt_L, dLdt_R, dAdt_L, dAdt_R, v_int_L, v_int_R)

Solve case #5, where the films collide with each other
"""
function _solve_films_in_bubble(::Val{5}, ρₗ::Float64,
    Lf_L::Float64, Af_L::Float64, 
    Lf_R::Float64, Af_R::Float64,
    ṁf_latent_L::Float64, dLdt_L::Float64, v_int_L::Float64, Ac_int_L::Float64, Ad_int_L::Float64,
    ṁf_latent_R::Float64, dLdt_R::Float64, v_int_R::Float64, Ac_int_R::Float64, Ad_int_R::Float64)

    # we are replacing dLdt at each end with interface velocity
    dAdt_L = _simple_case_dAdt_L(ṁf_latent_L, ρₗ, Af_L, -v_int_L, Ad_int_L, v_int_L, Lf_L);
    dAdt_R = _simple_case_dAdt_R(ṁf_latent_R, ρₗ, Af_R,  v_int_R, Ad_int_R, v_int_R, Lf_R);
    
    return -v_int_L, v_int_R, dAdt_L, dAdt_R, v_int_L, v_int_R
end

"""
    film_dynamics() -> (dLdt_L, dLdt_R, dAdt_L, dAdt_R, v_int_L_final, v_int_R_final)

Solve film dynamics for either type of tube. The returned interface velocities
are stored separately so the normal velocities remain available for momentum calculations.

Spanning films are redistributed by the despanning callback after accepted steps.
"""
function film_dynamics(ρₗ,
    ṁ_Lfilm_net, ṁ_Lfilm_positive, ṁ_Lfilm_negative, v_int_L_normal, Ac_int_L, Ad_int_L, Af_L, Lf_L,
    ṁ_Rfilm_net, ṁ_Rfilm_positive, ṁ_Rfilm_negative, v_int_R_normal, Ac_int_R, Ad_int_R, Af_R, Lf_R,
    L_vapor::Vector{Float64},
    Eratio_plus::AbstractFloat, Eratio_minus::AbstractFloat,
    L0threshold_film::AbstractFloat, L0threshold_pure_vapor::AbstractFloat)

    dLdt_L = -(ṁ_Lfilm_positive .* Eratio_plus .+ ṁ_Lfilm_negative .* Eratio_minus) ./ (ρₗ .* Af_L) .- v_int_L_normal
    dLdt_R = -(ṁ_Rfilm_positive .* Eratio_plus .+ ṁ_Rfilm_negative .* Eratio_minus) ./ (ρₗ .* Af_R) .+ v_int_R_normal

    dAdt_L = zeros(Float64, length(L_vapor))
    dAdt_R = zeros(Float64, length(L_vapor))

    v_int_L_final = similar(v_int_L_normal)
    v_int_R_final = similar(v_int_R_normal)

    cases = vapor_case(L_vapor, Lf_L, Lf_R, dLdt_L, dLdt_R,
        v_int_L_normal, v_int_R_normal, L0threshold_film, L0threshold_pure_vapor)

    for i in eachindex(L_vapor)
        args = (ρₗ, Lf_L[i], Af_L[i], Lf_R[i], Af_R[i],
                ṁ_Lfilm_net[i], dLdt_L[i], v_int_L_normal[i], Ac_int_L[i], Ad_int_L[i],
                ṁ_Rfilm_net[i], dLdt_R[i], v_int_R_normal[i], Ac_int_R[i], Ad_int_R[i])

        # Optimization: literal Vals let Julia specialize each branch of the loop
        result = if cases[i] == 1
            _solve_films_in_bubble(Val(1), args...)
        elseif cases[i] == 2
            _solve_films_in_bubble(Val(2), args...)
        elseif cases[i] == 3
            _solve_films_in_bubble(Val(3), args...)
        elseif cases[i] == 4
            _solve_films_in_bubble(Val(4), args...)
        elseif cases[i] == 5
            _solve_films_in_bubble(Val(5), args...)
        else
            throw(ArgumentError("Unknown film case $(cases[i])"))
        end
        dLdt_L[i], dLdt_R[i], dAdt_L[i], dAdt_R[i], v_int_L_final[i], v_int_R_final[i] = result
    end

    return dLdt_L, dLdt_R, dAdt_L, dAdt_R, v_int_L_final, v_int_R_final
end