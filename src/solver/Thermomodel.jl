export dMdtdynamicsmodel,dynamicsmodel_steadyfilm,wallmodel,dynamicsmodel,sys_to_heatflux

function _open_tube_dynamics(du, liquid_velocity, sys, numofliquidslug, Adeposit_left, Adeposit_right,
    Ac, liquid_length, Xpvapor, ρₗ, Eratio_plus, Eratio_minus,
    Lvaporplug, Lfilm_start, Lfilm_end, L0threshold_film, L0threshold_pure_vapor,
    Af_L, Af_R, rhs_dXdt, rhs_g, heightg, rhs_press, P)

    #. initialize vapor velocities for left (smaller ξ) and right (larger ξ) side
    numofvaporbubble = numofliquidslug - 1
    v_vapor_left_normal=zeros(numofvaporbubble)
    v_vapor_right_normal=zeros(numofvaporbubble)

    # get average velocities of the liquid slugs
    v_momentum = liquid_velocity
    v_momentum_vapor_end = v_momentum[2:end]
    v_momentum_vapor_start = v_momentum[1:end-1]

    # Continuity of Liquid Slugs to determine interface velocities
    # Ref: Yuxuan 2024 (1)
    v_liquid_left_normal  = v_momentum .+ v_momentum .* Adeposit_left ./ (Ac .- Adeposit_left)
    v_liquid_right_normal = v_momentum .+ v_momentum .* Adeposit_right ./(Ac .- Adeposit_right)
    
    rhs_dLdt = -v_momentum .* (v_liquid_right_normal .- v_liquid_left_normal) ./ liquid_length

    # vapor δ
    v_vapor_left_normal = v_liquid_right_normal[1:end-1]
    v_vapor_right_normal = v_liquid_left_normal[2:end]

    Adeposit_vapor_end = Adeposit_left[2:end]
    Adeposit_vapor_start = Adeposit_right[1:end-1]


    dMdt_latent_start,dMdt_latent_end,dMdt_latent_start_positive,dMdt_latent_end_positive = dMdtdynamicsmodel(Xpvapor,sys)
    dMdt_latent_start_negative = dMdt_latent_start .- dMdt_latent_start_positive
    dMdt_latent_end_negative   = dMdt_latent_end   .- dMdt_latent_end_positive

    dLdt_start,dLdt_end,dAdt_start,dAdt_end,v_vapor_start_final,v_vapor_end_final = film_dynamics(ρₗ, Ac,dMdt_latent_start,dMdt_latent_end,dMdt_latent_start_positive,dMdt_latent_start_negative,Eratio_plus,Eratio_minus,
    v_vapor_left_normal,dMdt_latent_end_positive,dMdt_latent_end_negative,v_vapor_right_normal,Adeposit_vapor_start,Adeposit_vapor_end,
    Lvaporplug,Lfilm_start,Lfilm_end,L0threshold_film,L0threshold_pure_vapor,v_momentum_vapor_start,v_momentum_vapor_end,Af_L,Af_R)

    v_liquid_left_final = [0.0;vcat(v_vapor_end_final...)]
    v_liquid_right_final = [vcat(v_vapor_start_final...);0.0]

    du[1                 : numofliquidslug  ] = Ac * v_liquid_left_final
    du[numofliquidslug+1 : 2*numofliquidslug] = Ac * v_liquid_right_final

    # up tp here
    for i = 1:numofliquidslug
        if (i != 1) && (i != numofliquidslug)
            du[2*numofliquidslug + 2*i-1] = rhs_dXdt[i] + rhs_g[i]*(heightg[i][1]-heightg[i][end]) + rhs_press[i] * (P[i-1]-P[i]) + rhs_dLdt[i]
        else
            # the slugs at the start and end of the tubes have no bulk
            # velocity (or volumetric flow rate)
            du[2*numofliquidslug + 2*i-1] = 0.0
        end                
    end

    du[4*numofliquidslug+1:4*numofliquidslug+numofvaporbubble] = dMdt_latent_start+dMdt_latent_end
    du[4*numofliquidslug+numofvaporbubble+1:4*numofliquidslug+2*numofvaporbubble] .= 0.0 # equals to 0 for now
    du[4*numofliquidslug+2*numofvaporbubble+1:4*numofliquidslug+3*numofvaporbubble] .= 0.0 # equals to 0 for now
    # du[4*numofliquidslug+numofvaporbubble+1:4*numofliquidslug+2*numofvaporbubble] = dAdt_start # equals to 0 for now
    # du[4*numofliquidslug+2*numofvaporbubble+1:4*numofliquidslug+3*numofvaporbubble] = dAdt_end # equals to 0 for now
    du[4*numofliquidslug+3*numofvaporbubble+1:4*numofliquidslug+4*numofvaporbubble] = dLdt_start # equals to 0 for now
    du[4*numofliquidslug+4*numofvaporbubble+1:4*numofliquidslug+5*numofvaporbubble] = dLdt_end # equals to 0 for now

    return du
end

function _closed_tube_dynamics(du, liquid_velocity, sys, numofliquidslug, Adeposit_left, Adeposit_right,
    Ac, liquid_length, Xpvapor, ρₗ, Eratio_plus, Eratio_minus,
    Lvaporplug, Lfilm_start, Lfilm_end, L0threshold_film, L0threshold_pure_vapor,
    Af_L, Af_R, heightg, P, LHS_unsteady_term)

    #. initialize vapor velocities for left (smaller ξ) and right (larger ξ) side
    numofvaporbubble = numofliquidslug
    v_vapor_left_normal=zeros(numofvaporbubble)
    v_vapor_right_normal=zeros(numofvaporbubble)

    # get bulk velocities of the liquid slugs
    v_liquid_bulk = liquid_velocity
    v_momentum_vapor_end = v_liquid_bulk
    v_momentum_vapor_start = [v_liquid_bulk[end];v_liquid_bulk[1:end-1]]

    # Continuity of Liquid Slugs to determine interface velocities
    # Ref: Yuxuan 2024 (1)
    v_liquid_left_interface = v_liquid_bulk .+ (v_liquid_bulk .* Adeposit_left ./ (Ac .- Adeposit_left))
    v_liquid_right_interface = v_liquid_bulk .+ (v_liquid_bulk .* Adeposit_right ./(Ac .- Adeposit_right))

    # contraction or extension of the liquid slug from velocity mismatch
    contraction_term = ρₗ .* Ac .* v_liquid_bulk .* (v_liquid_right_interface .- v_liquid_left_interface)

    # vapor δ
    v_vapor_left_normal[2:end] = @view v_liquid_right_interface[1:end-1]
    v_vapor_left_normal[1] = v_liquid_right_interface[end]
    v_vapor_right_normal = v_liquid_left_interface

    Adeposit_vapor_end = Adeposit_left
    Adeposit_liquid_end = Adeposit_right
    Adeposit_vapor_start = zeros(size(Adeposit_vapor_end))
    Adeposit_vapor_start[2:end] = @view Adeposit_liquid_end[1:end-1]
    Adeposit_vapor_start[1] = Adeposit_liquid_end[end]

    dMdt_latent_start,dMdt_latent_end,dMdt_latent_start_positive,dMdt_latent_end_positive = dMdtdynamicsmodel(Xpvapor,sys)
    dMdt_latent_start_negative = dMdt_latent_start .- dMdt_latent_start_positive
    dMdt_latent_end_negative =   dMdt_latent_end   .- dMdt_latent_end_positive

    dLdt_start,dLdt_end,dAdt_start,dAdt_end,v_vapor_start_final,v_vapor_end_final = film_dynamics(ρₗ, Ac,dMdt_latent_start,dMdt_latent_end,dMdt_latent_start_positive,dMdt_latent_start_negative,Eratio_plus,Eratio_minus,
    v_vapor_left_normal,dMdt_latent_end_positive,dMdt_latent_end_negative,v_vapor_right_normal,Adeposit_vapor_start,Adeposit_vapor_end,
    Lvaporplug,Lfilm_start,Lfilm_end,L0threshold_film,L0threshold_pure_vapor,v_momentum_vapor_start,v_momentum_vapor_end,Af_L,Af_R)

    v_liquid_left_final = v_vapor_end_final
    v_liquid_right_final = [@view v_vapor_start_final[2:end];v_vapor_start_final[1]]

    # this looks like an implementation of the liquid momentum equation (6)

    # dζ/dt, volumetric flow rate
    # obtained by solving C
    # [m3/s]
    du[1                 : numofliquidslug  ] = Ac * v_liquid_left_final
    du[numofliquidslug+1 : 2*numofliquidslug] = Ac * v_liquid_right_final

    @unpack μₗ,ρₗ = sys.liquid
    solid_surface_forces = sys.tube.Pc .* liquid_length .* τ_churchill(liquid_velocity, sys.tube.Dh, μₗ, ρₗ)
    print("Shear Force (Uniform): ")
    println(solid_surface_forces)
    fluid_surface_forces = Ac .* (P .- circshift(P,-1))
    print("Fluid Forces (Uniform): ")
    println(fluid_surface_forces)
    gravity_forces = ρₗ .* Ac .* (first.(heightg)-last.(heightg))
    print("Gravity Forces (Uniform): ")
    println(gravity_forces)

    # dQ/dt
    # obtained by solving ξ-mom
    # [m3/s2]
    du[2*numofliquidslug+1:3numofliquidslug] = (Ac ./ LHS_unsteady_term) .* (solid_surface_forces .+ fluid_surface_forces .+ gravity_forces .- contraction_term)

    # new state vector only changes indices
    du[3*numofliquidslug+1:4*numofliquidslug] = dMdt_latent_start+dMdt_latent_end
    du[4*numofliquidslug+1:5*numofliquidslug] = dAdt_start # equals to 0 for now
    du[5*numofliquidslug+1:6*numofliquidslug] = dAdt_end # equals to 0 for now
    du[6*numofliquidslug+1:7*numofliquidslug] = dLdt_start # equals to 0 for now
    du[7*numofliquidslug+1:8*numofliquidslug] = dLdt_end # equals to 0 for now

    return du
end

# this is a equation takes the current u and returns du/dt, p was already updated from the current u.
"""
    This equation takes the current state vector (u) and returns du/dt
"""
function dynamicsmodel(u::Array{Float64,1}, php_sys::UniformPhpSystem)
    # 1st derivative of state vector w.r.t. time
    
    # u = [ζ_L (n); ζ_R (n); Q_B (n); M (n*); Af_L (n*); Af_R (n*); Lfilm_start (n*); Lfilm_end (n*)]
    #      m^3      m^3      m^3/s    kg      m^2        m^2        m                 m

    du = zeros(size(u))
    # du/dt = [Q_L (n); Q_R (n); dQᵦdt (n); ṁ (n*); Ȧf_L;  Ȧf_R;  L̇f_L; L̇f_R]
    #          m^3/s    m^3/s    m^3/s^2    kg/s    m^2/s  m^2/s  m/s   m/s

    # extracts essential information stored at sys::UniformPhpSystem
    sys :: UniformPhpSystem = php_sys
    @unpack Dh,Pc,Ac,g,L,closedornot = sys.tube
    @unpack σ,μₗ,ρₗ,ζ_L,ζ_R,Q_B = sys.liquid
    @unpack P,Eratio_plus,Eratio_minus,Af_L,Af_R,Lfilm_start,Lfilm_end,ad_fac = sys.vapor
    @unpack L_newbubble = sys.wall

    liquid_ξ_left = map_ζ_to_ξ.(Ref(sys.tube), ζ_L)
    liquid_ξ_right = map_ζ_to_ξ.(Ref(sys.tube), ζ_R)
    liquid_volume = ζ_R - ζ_L
    liquid_velocity = Q_B ./ Ac
    liquid_length = liquid_ξ_right - liquid_ξ_left
    if closedornot
        liquid_volume = ζ_to_liquid_volume(ζ_L, ζ_R, Ac * L)
        liquid_length .= mod.(liquid_length, L)
    end
    liquid_interfaces = collect(zip(liquid_ξ_left, liquid_ξ_right))

    # number of liquid slugs
    numofliquidslug = length(Q_B)

    # Yuxuan 2024, equation (3)
    
    Adeposit_left, Adeposit_right = Af_at_interfaces(sys, liquid_ξ_left, liquid_ξ_right, liquid_velocity)


    Lvaporplug = ξ_to_vapor_length(liquid_ξ_left, liquid_ξ_right,L,closedornot)

    # get gravity potential
    heightg_interp = sys.mapping.heightg_interp
    Xp1 = liquid_ξ_left
    Xp2 = liquid_ξ_right
    heightg = map(tuple,heightg_interp(Xp1),heightg_interp(Xp2))

    Xpvapor = getXpvapor(liquid_interfaces,closedornot)

    # get differential equation factors
    curv_interp = sys.mapping.curv_interp_walltoliquid
    LHS_unsteady_term = ρₗ .* liquid_volume

    # parameters for boolean flags
    L0threshold_film = DEFAULT_L0_FILM_FRAC*L_newbubble
    L0threshold_pure_vapor = DEFAULT_L0_PURE_VAPOR_FRAC*L_newbubble

    if closedornot == false
        return _open_tube_dynamics(du, liquid_velocity, sys, numofliquidslug, Adeposit_left, Adeposit_right,
            Ac, liquid_length, Xpvapor, ρₗ, Eratio_plus, Eratio_minus,
            Lvaporplug, Lfilm_start, Lfilm_end, L0threshold_film, L0threshold_pure_vapor,
            Af_L, Af_R, rhs_dXdt, rhs_g, heightg, rhs_press, P)
    end

    if closedornot == true
        return _closed_tube_dynamics(du, liquid_velocity, sys, numofliquidslug, Adeposit_left, Adeposit_right,
            Ac, liquid_length, Xpvapor, ρₗ, Eratio_plus, Eratio_minus,
            Lvaporplug, Lfilm_start, Lfilm_end, L0threshold_film, L0threshold_pure_vapor,
            Af_L, Af_R, heightg, P, LHS_unsteady_term)
    end
end

function film_dynamics(ρₗ, Ac,dMdt_latent_start,dMdt_latent_end,dMdt_latent_start_positive,dMdt_latent_start_negative,Eratio_plus,Eratio_minus,
    v_vapor_left_normal,dMdt_latent_end_positive,dMdt_latent_end_negative,v_vapor_right_normal,Adeposit_vapor_start,Adeposit_vapor_end,
    Lvaporplug,Lfilm_start,Lfilm_end,L0threshold_film,L0threshold_pure_vapor,v_momentum_vapor_start,v_momentum_vapor_end,Af_L,Af_R)

    # F is the cross-sectional area of the film multiplied by liquid density
    # With area as the state, d(ρ*A*L)/dA = ρ*L.

    F_start = ρₗ .* Af_L
    C_start = ρₗ

    F_end = ρₗ .* Af_R
    C_end = ρₗ

    # the dLdt under normal condition, without considering five different cases
    # first get the mass flow rate for the phase change portion of dLdt, 
    # then convert to the unit of dLdt by F, and then add the interface velocity
    dLdt_start_normal = -(dMdt_latent_start_positive .* Eratio_plus .+ dMdt_latent_start_negative .* Eratio_minus) ./ F_start .- v_vapor_left_normal
    dLdt_end_normal = -(dMdt_latent_end_positive .* Eratio_plus .+ dMdt_latent_end_negative .* Eratio_minus) ./ F_end .+ v_vapor_right_normal

    # get boolean flags for five cases
    he_matrix_start,he_matrix_end = case_flags(Lvaporplug,Lfilm_start,Lfilm_end,L0threshold_film,L0threshold_pure_vapor,dLdt_start_normal,dLdt_end_normal,v_vapor_left_normal,v_vapor_right_normal)

    # println(he_matrix_start)
    # println(he_matrix_end)
    # for case 2, L is very small and the L and δ are frozen to avoid code crash, so the vapor velocity needs to be slightly differ from bulk velocity
    # to account for the mass flow rate caused by the 'frozen' liquid film (very short but still not zero) 's phase change
    v_vapor_left_case2  = v_momentum_vapor_start .+ ((-dMdt_latent_start) ./ (ρₗ .* Ac))
    v_vapor_right_case2 = v_momentum_vapor_end   .- ((-dMdt_latent_end)   ./ (ρₗ .* Ac))

    # for case 5, the liquid interface is essentially eating the other side's liquid film, so need to account for the mass flow rate contributed by that liquid film
    v_vapor_left_case5  = Ac ./ (Ac .- Af_R)   .* v_vapor_left_case2
    v_vapor_right_case5 = Ac ./ (Ac .- Af_L) .* v_vapor_right_case2

    V_vapor_matrix_start = hcat(v_vapor_left_normal,v_vapor_left_case2,v_vapor_left_normal,v_vapor_left_normal,v_vapor_left_case5)'
    V_vapor_matrix_end   = hcat(v_vapor_right_normal,v_vapor_right_case2,v_vapor_right_normal,v_vapor_right_normal,v_vapor_right_case5)'

    v_vapor_start_final = sum(he_matrix_start .* V_vapor_matrix_start,dims=1)
    v_vapor_end_final = sum(he_matrix_end .* V_vapor_matrix_end,dims=1)

    dLdt_matrix_start = hcat(dLdt_start_normal,0 .* dLdt_start_normal,-v_vapor_left_normal,(v_vapor_right_case5 .- v_vapor_left_normal),0 .* dLdt_start_normal)'
    dLdt_matrix_end   = hcat(dLdt_end_normal,0 .* dLdt_end_normal,v_vapor_right_normal,(v_vapor_right_normal .- v_vapor_left_case5),0 .* dLdt_end_normal)'

    dLdt_start = sum(he_matrix_start .* dLdt_matrix_start,dims=1)
    dLdt_end = sum(he_matrix_end .* dLdt_matrix_end,dims=1)

    dAdt_start_normal = (-dMdt_latent_start .- F_start .* dLdt_start' .- ρₗ .* Adeposit_vapor_start  .* v_vapor_left_normal) ./ (C_start .* Lfilm_start)
    dAdt_end_normal = (-dMdt_latent_end     .- F_end   .* dLdt_end'   .+ ρₗ .* Adeposit_vapor_end .* v_vapor_right_normal) ./ (C_end .* Lfilm_end)

    dAdt_start_case4 = (-dMdt_latent_start .- F_start .* dLdt_start' .- ρₗ .* Adeposit_vapor_start  .* v_vapor_left_normal .+ ρₗ .* Af_L  .* v_vapor_right_case5) ./ (C_start .* Lfilm_start)
    dAdt_end_case4 = (-dMdt_latent_end     .- F_end   .* dLdt_end'   .+ ρₗ .* Adeposit_vapor_end .* v_vapor_right_normal .- ρₗ .* Af_R  .* v_vapor_left_case5) ./ (C_end .* Lfilm_end)

    dAdt_matrix_start = hcat(dAdt_start_normal,0 .* dAdt_start_normal,dAdt_start_normal,dAdt_start_case4,0 .* dAdt_start_normal)'
    dAdt_matrix_end   = hcat(dAdt_end_normal,0 .* dAdt_end_normal,dAdt_end_normal,dAdt_end_case4,0 .* dLdt_end_normal)'

    dAdt_start = sum(he_matrix_start .* dAdt_matrix_start,dims=1)
    dAdt_end = sum(he_matrix_end .* dAdt_matrix_end,dims=1)

    return dLdt_start,dLdt_end,dAdt_start,dAdt_end,v_vapor_start_final,v_vapor_end_final
end

"""
Determines which special cases will apply to each vapor region.
Case #1, 
"""
function case_flags(Lvaporplug,Lfilm_start,Lfilm_end,L0threshold_film,L0threshold_pure_vapor,dLdt_start_normal,dLdt_end_normal,v_vapor_left_normal,v_vapor_right_normal)
    # get boolean flags for five cases
    he_evap_start_positive = Bool.(heaviside.(-dLdt_start_normal - v_vapor_left_normal))
    he_evap_end_positive = Bool.(heaviside.(-dLdt_end_normal + v_vapor_right_normal))
    he_start_short = Bool.(heaviside.(-Lfilm_start .+ L0threshold_film))
    he_end_short = Bool.(heaviside.(-Lfilm_end .+ L0threshold_film))
    he_start_positive = Bool.(heaviside.(dLdt_start_normal))
    he_end_positive = Bool.(heaviside.(dLdt_end_normal))
    he_meet= Bool.(heaviside.(-Lvaporplug .+ Lfilm_start .+ Lfilm_end .+ L0threshold_pure_vapor))


    # zero Lfilm and negative dLdt case
    case2_flag_start = Bool.((1 .- he_meet) .* he_start_short .* (1 .- he_start_positive))
    # two ends meet and both nonzero case
    case3_flag_start = Bool.(he_meet .* he_start_short .* he_start_positive .+ he_meet .* (1 .- he_start_short) .* (1 .- he_end_short)) .* (1 .- he_evap_start_positive) .* (1 .- he_evap_end_positive)
    # two ends meet and other side zero case
    case4_flag_start = Bool.(he_meet .* (1 .- he_start_short) .* he_end_short .* (1 .- he_end_positive))
    # two ends meet and this side zero case
    case5_flag_start = Bool.(he_meet .* he_start_short .* (1 .- he_start_positive))
    # normal case
    case1_flag_start = Bool.((1 .- case3_flag_start) .* (1 .- case2_flag_start) .* (1 .- case4_flag_start) .* (1 .- case5_flag_start))

    # zero Lfilm and negative dLdt case
    case2_flag_end = Bool.((1 .- he_meet) .* he_end_short .* (1 .- he_end_positive))
    # two ends meet and both nonzero case
    case3_flag_end = Bool.(he_meet .* he_end_short .* he_end_positive .+ he_meet .* (1 .- he_end_short) .* (1 .- he_start_short))  .* (1 .- he_evap_start_positive) .* (1 .- he_evap_end_positive)
    # two ends meet and other side zero case
    case4_flag_end = Bool.(he_meet .* (1 .- he_end_short) .* he_start_short .* (1 .- he_start_positive))
    # two ends meet and this side zero case
    case5_flag_end = Bool.(he_meet .* he_end_short .* (1 .- he_end_positive))            
    # normal case
    case1_flag_end = Bool.((1 .- case3_flag_end) .* (1 .- case2_flag_end) .* (1 .- case4_flag_end) .* (1 .- case5_flag_end))

    he_matrix_start = hcat(case1_flag_start,case2_flag_start,case3_flag_start,case4_flag_start,case5_flag_start)'
    he_matrix_end   = hcat(case1_flag_end,case2_flag_end,case3_flag_end,case4_flag_end,case5_flag_end)'

    return he_matrix_start,he_matrix_end
end

"""
Assumptions: 
- Vapor is saturated (Yuxuan 2024)
- Heat enters the film in two ways: conduction from the channel walls and conduction from the liquid slug
"""
function dMdtdynamicsmodel(Xpvapor::Array{Tuple{Float64,Float64},1},sys::UniformPhpSystem)

    ṁ_left_film_to_vapor=zeros(length(Xpvapor))
    ṁ_right_film_to_vapor=zeros(length(Xpvapor))
    dMdt_latent_start_positive=zeros(length(Xpvapor))
    dMdt_latent_end_positive=zeros(length(Xpvapor))

    @unpack Ac,Pc,L = sys.tube
    @unpack Lfilm_start, Lfilm_end, Af_L, Af_R, P, δmin, k = sys.vapor

    θarrays = sys.liquid.θarrays
    ξarrays = sys.liquid.ξarrays

    @unpack PtoT, PtoHfg = sys.propconvert
    θ = PtoT.(P)

    Hfg = PtoHfg.(P)

    
    h_interp = sys.mapping.H_interp_liquidtowall
    θ_wall_interp = sys.mapping.θ_interp_walltoliquid

    dx_wall = sys.tube.L/sys.tube.N

    for i = 1:length(Xpvapor)

        Nstart = Int64(max(2 , div(Lfilm_start[i],dx_wall)))
        
        # looks like Yuxuan (14)
        power_wall_to_left_film = quad_trap(h_interp,θ_wall_interp,θ[i],Xpvapor[i][1],mod(Xpvapor[i][1]+Lfilm_start[i],L),L,Pc,Nstart)
        power_wall_to_left_film_positive = quad_trap_positive(h_interp,θ_wall_interp,θ[i],Xpvapor[i][1],mod(Xpvapor[i][1]+Lfilm_start[i],L),L,Pc,Nstart)

        Nend = Int64(max(2 , div(Lfilm_end[i],dx_wall)))

        power_wall_to_right_film = quad_trap(h_interp,θ_wall_interp,θ[i],mod(Xpvapor[i][2]-Lfilm_end[i],L),Xpvapor[i][2],L,Pc,Nend)
        power_wall_to_right_film_positive = quad_trap_positive(h_interp,θ_wall_interp,θ[i],mod(Xpvapor[i][2]-Lfilm_end[i],L),Xpvapor[i][2],L,Pc,Nend)

        slope_r = getslope(θarrays[i][2],θarrays[i][1],ξarrays[i][2],ξarrays[i][1])
        slope_l = (i == 1) ? getslope(θarrays[1][end],θarrays[1][end-1],ξarrays[1][end],ξarrays[1][end-1]) : getslope(θarrays[i-1][end],θarrays[i-1][end-1],ξarrays[i-1][end],ξarrays[i-1][end-1])

        # looks like Fourier's law in axial direction, but why is Ac being used?
        # the Af would be right for film/liquid conduction; Ac-Af for vapor/liquid interface (but Ac might be close enough)
        axial_rhs_end = Ac*k*slope_r /Hfg[i]
        axial_rhs_start = Ac*k*(-slope_l) /Hfg[i]

        # Yuxuan (15) except there is an extra term
        ṁ_left_film_to_vapor[i] = power_wall_to_left_film/Hfg[i] + axial_rhs_start
        ṁ_right_film_to_vapor[i] = power_wall_to_right_film/Hfg[i] + axial_rhs_end
        dMdt_latent_start_positive[i] = power_wall_to_left_film_positive/Hfg[i] + maximum([axial_rhs_start,0.0])
        dMdt_latent_end_positive[i] = power_wall_to_right_film_positive/Hfg[i]+ maximum([axial_rhs_end,0.0])

    end

    minimum_film_area = getδarea(sys.tube.Ac, sys.tube.Dh, δmin)
    ṁ_left_film_to_vapor = ṁ_left_film_to_vapor.*heaviside.(Af_L .- minimum_film_area)
    ṁ_right_film_to_vapor = ṁ_right_film_to_vapor.*heaviside.(Af_R .- minimum_film_area)
    dMdt_latent_start_positive = dMdt_latent_start_positive.*heaviside.(Af_L .- minimum_film_area)
    dMdt_latent_end_positive = dMdt_latent_end_positive.*heaviside.(Af_R .- minimum_film_area)

    return ṁ_left_film_to_vapor,ṁ_right_film_to_vapor,dMdt_latent_start_positive,dMdt_latent_end_positive
end

"""

"""
function integrate_heat_flux_along_film(tube::Union{UniformTube,VariableTube})
    return 
end

# q'
function sys_to_heatflux(p::UniformPhpSystem)
    @unpack θarray,Xarray = p.wall
    @unpack Pc = p.tube
    @unpack θ_interp_liquidtowall,H_interp_liquidtowall = p.mapping

    dθarray = map(θ_interp_liquidtowall, Xarray) .- θarray
    Harray  = map(H_interp_liquidtowall, Xarray)

    return -Harray.*dθarray*Pc
end

"""
Midpoint quadrature of heat flux over length
- Divides the domain [a,b] into N segments
- Multiplies by the wetted perimeter Pc [m] to return a heat rate [W]
"""
function quad_trap(H_interp::AbstractInterpolation,θ_interp::AbstractInterpolation,
    θvapor_one::Real, a::Real, b::Real, L::Real, Pc::Real, N::Integer)
    L_film_integral = mod((b-a),L)
    ΔL = L_film_integral/N

    int = 0
    h = H_interp(mod(a + L_film_integral/2,L))
    for i=0:N-1
        xk = mod(a + ΔL*i + ΔL/2, L)
        int = int + ΔL*h*(θ_interp(xk)-θvapor_one)
    end
    return Pc*int
end

"""
Midpoint quadrature of heat flux over length
- Only considering positive contributions
- Divides the domain [a,b] into N segments
- Multiplies by the wetted perimeter Pc [m] to return a heat rate [W]
"""
function quad_trap_positive(H_interp::AbstractInterpolation,θ_interp::AbstractInterpolation,
    θvapor_one::Real,a::Real,b::Real,L::Real,Pc::Real,N::Integer)

    L_film_integral = mod((b-a),L)
    ΔL = L_film_integral/N

    int = 0.0
    h = H_interp(mod(a + L_film_integral/2,L))
    for i=0:N-1
        xk = mod(a + ΔL*i + ΔL/2, L)
        int = int + ΔL*max(h*(θ_interp(xk)-θvapor_one),0.0)
    end
    return Pc*int
end

getslope(y2,y1,x2,x1) = (y2-y1)/(x2-x1)

heaviside(x::AbstractFloat) = ifelse(x < 0, zero(x), ifelse(x > 0, one(x), oftype(x,0.0)))
