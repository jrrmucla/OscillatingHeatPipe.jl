using Test
using OscillatingHeatPipe

using Statistics
using Interpolations
using LinearAlgebra

# ensure energy and mass are conserved
# test 1, 30 slugs, no heat transfer, given an initial velocity, with and without gravity
@testset "dynamicsmodel test1" begin
    numofslugs = 30

    for gi in [[0.0,0.0],[-9.8,0.0]]
  
        sys_tube = initialize_ohpsys(sys_plate,p_fluid,power,g=gi,slugnum=numofslugs,ηplus=rand())
        initial_velocity = 1.0E-6 + rand()
        sys_tube.liquid.Q_B .= sys_tube.tube.Ac * initial_velocity # bulk flow [m³/s]
        sys_tube.vapor.Af_L .= sys_tube.tube.Pc .* (zeros(numofslugs) .+ 1e-5 ) # initial film area

        u_tube = newstate(sys_tube) # initialize OHP tube

        σ = sys_tube.liquid.σ
        L = sys_tube.tube.L
        ρₗ = sys_tube.liquid.ρₗ
        μₗ = sys_tube.liquid.μₗ
        ad_fac = sys_tube.vapor.ad_fac
        d = sys_tube.tube.Dh
        Ac = sys_tube.tube.Ac
        peri = sys_tube.tube.Pc
        ξ_L = sys_tube.liquid.ζ_L ./ sys_tube.tube.Ac
        ξ_R = sys_tube.liquid.ζ_R ./ sys_tube.tube.Ac
        Xp = collect(zip(ξ_L, ξ_R))
        Af_R = sys_tube.vapor.Af_R
        # characteristic bulk velocities for each liquid slug
        V = sys_tube.liquid.Q_B ./ Ac
        # get a characteristic Capilarry number based on the average velocities
        Vavg = mean(abs.(V))
        Ca = getCa.(μₗ,σ,Vavg)

        δdep = Catoδ(d,Ca,adjust_factor=ad_fac)

        Lliquidslug = ξ_to_liquid_length(first.(Xp), last.(Xp), L)

        Adeposit_left, Adeposit_right = Af_at_interfaces(sys_tube, ξ_L, ξ_R, V)
        
    # The first test is to check the case where there is no heat transfer and an initial velocity
        uu_test1 = dynamicsmodel(u_tube[1:8*numofslugs],sys_tube)

        # compare interface velocity (m/s) to keep RHS unchanged
        @test all(uu_test1[1:numofslugs] ./ Ac .≈ Ac ./ (Ac .- Adeposit_left) .*  V)
        @test all(uu_test1[numofslugs+1:2*numofslugs] ./ Ac .≈ Ac ./ (Ac .- Adeposit_right) .*  V)
        # get differential equation factors
        lhs = ρₗ*Ac .* Lliquidslug

        # analytical solution for dXdt term (friction)
        Re = ρₗ .* abs.(V) .* d ./ μₗ
        f_coefficient = f_churchill.(Re .+ 1e-4) # same low-Re regularization as dynamicsmodel
        dXdt_to_stress = -1/8 .* f_coefficient .* ρₗ .* V .* abs.(V)
        rhs_dXdt = peri .* Lliquidslug .* dXdt_to_stress ./ lhs

        # analytical solution for dLdt term (mass conservation)
        dVdt_nodLdt = dXdt_to_stress*peri .* Lliquidslug ./ lhs # if dLdt = 0
        dLdt = (Ac ./ (Ac .- Adeposit_right) - Ac ./ (Ac .- Adeposit_left)) .*  V
        rhs_dLdt = -ρₗ .* Ac .* V .*  dLdt ./ lhs

        # analytical solution for gravity term, gh is the gravitational energy per unit mass
        G = sys_tube.mapping.gravity_integral_solution
        Xp1 = [elem[1] for elem in Xp]
        Xp2 = [elem[2] for elem in Xp]
        heightg_Xp1 = G(Xp1; potential_only=true)
        heightg_Xp2 = G(Xp2; potential_only=true)
        Δgh = heightg_Xp2 .- heightg_Xp1
        rhs_g_gh = -Δgh .* Ac*ρₗ ./ lhs

        if all(isapprox.(gi,0.0,atol=1e-12))
            @test all(isapprox.(rhs_g_gh,0.0,atol=1e-12))
        else
            @test !all(isapprox.(rhs_g_gh,0.0,atol=1e-12))
        end

        @test all(isapprox.(uu_test1[2*numofslugs+1:3*numofslugs] ./ Ac, rhs_dXdt .+ rhs_dLdt .+ rhs_g_gh, rtol=1e-7))

        @test all(isapprox.(uu_test1[3*numofslugs+1:4*numofslugs],0.0,atol=1e-12)) #dMdt = 0

        @test all(isapprox.(uu_test1[4*numofslugs+1:5*numofslugs],0.0,atol=1e-12)) #dAf_L/dt = 0

        F_end = ρₗ .* Af_R
        F2_end = ρₗ * Ac * (1 - (1 - 2δdep / d)^2)
        C_end = ρₗ
        Lfilm_end = sys_tube.vapor.Lfilm_end

        @test all(uu_test1[5*numofslugs+1:6*numofslugs] .≈ (F2_end .- F_end) .* Ac ./ (Ac .- Adeposit_left) .*  V ./ C_end ./ Lfilm_end)

        @test all(uu_test1[6*numofslugs+1:7*numofslugs] .≈ -uu_test1[numofslugs+1:2*numofslugs] ./ Ac)

        @test all(uu_test1[7*numofslugs+1:8*numofslugs] .≈ uu_test1[1:numofslugs] ./ Ac)


        # lastly, just to test if the Re is in laminar range, you get a stress value based on Poiseuille flow
        V_laminar = 1e-1
        Re_laminar = ρₗ .* abs.(V_laminar) .* d ./ μₗ
        @test (Re_laminar < 2300.0)
        f_coefficient_laminar = f_churchill.(Re_laminar)
        dXdt_to_stress_laminar = -1/8 .* f_coefficient_laminar .* ρₗ .* V_laminar .* abs.(V_laminar)
        @test isapprox(dXdt_to_stress_laminar, -8 * μₗ * V_laminar / d, atol=1e-12)
    end
                                                 
end

# test 2, 2 slugs, with heat transfer, given initial temperature differences, no initial velocity
@testset "dynamicsmodel test2" begin

    ηplusvalue = rand()
    ηminusvalue = 0.0
    numofslugs = 2
    sys_tube = initialize_ohpsys(sys_plate,p_fluid,power,slugnum=numofslugs,ηplus=ηplusvalue)

    ΔT = rand()
    ΔT_array = [ΔT,-ΔT]
    sys_tube.vapor.P[1] = sys_tube.propconvert.TtoP(Tref-ΔT_array[1])
    sys_tube.vapor.P[2] = sys_tube.propconvert.TtoP(Tref-ΔT_array[2])

    closedornot = sys_tube.tube.closedornot
    P1 = sys_tube.vapor.P[1]
    P2 = sys_tube.vapor.P[2]
    L = sys_tube.tube.L
    Ac = sys_tube.tube.Ac
    d = sys_tube.tube.Dh
    ρₗ = sys_tube.liquid.ρₗ
    ξ_L = sys_tube.liquid.ζ_L ./ sys_tube.tube.Ac
    ξ_R = sys_tube.liquid.ζ_R ./ sys_tube.tube.Ac
    Xp = collect(zip(ξ_L, ξ_R))
    Hfg = sys_tube.propconvert.PtoHfg.(sys_tube.vapor.P)
    k = sys_tube.vapor.k
    peri = sys_tube.tube.Pc
    Af_L = sys_tube.vapor.Af_L
    Af_R = sys_tube.vapor.Af_R
    Lfilm_start = sys_tube.vapor.Lfilm_start
    Lfilm_end = sys_tube.vapor.Lfilm_end

    u_tube = newstate(sys_tube) # initialize OHP tube

    uu_test2 = dynamicsmodel(u_tube[1:8*numofslugs],sys_tube)

    # compare in velocity units to keep RHS the same
    @test all(isapprox.(uu_test2[1:numofslugs] ./ Ac,0.0,atol=1e-12)) 
    @test all(isapprox.(uu_test2[numofslugs+1:2*numofslugs] ./ Ac,0.0,atol=1e-12)) 

    Lliquidslug = ξ_to_liquid_length(first.(Xp), last.(Xp), L)
    lhs = ρₗ*Ac .* Lliquidslug
    @test all(uu_test2[2*numofslugs+1:3*numofslugs] ./ Ac .≈ [1,-1] .* (P1-P2)*Ac ./ lhs) # bulk acceleration [m/s²]

    # analytical solution for dMdt_latent
    δ_start = sys_tube.tube.Dh / 2 .* (1 .- sqrt.(1 .- Af_L ./ Ac))
    δ_end = sys_tube.tube.Dh / 2 .* (1 .- sqrt.(1 .- Af_R ./ Ac))
    dMdt_latent_start_analytical = Lfilm_start .* peri .* k ./ δ_start ./ Hfg .* ΔT_array
    dMdt_latent_end_analytical = Lfilm_end .* peri .* k ./ δ_end ./ Hfg .* ΔT_array
    dMdt_latent_start_positive_analytical = heaviside.(dMdt_latent_start_analytical) .* dMdt_latent_start_analytical
    dMdt_latent_end_positive_analytical = heaviside.(dMdt_latent_end_analytical) .* dMdt_latent_end_analytical
    dMdt_latent_start_negative_analytical = heaviside.(-dMdt_latent_start_analytical) .* dMdt_latent_start_analytical
    dMdt_latent_end_negative_analytical = heaviside.(-dMdt_latent_end_analytical) .* dMdt_latent_end_analytical

    # run the dynamics model to get numerical dMdt_latent
    Xpvapor = getXpvapor(Xp,closedornot)
    dMdt_latent_start,dMdt_latent_end,dMdt_latent_start_positive,dMdt_latent_end_positive = dMdtdynamicsmodel(Xpvapor,sys_tube)
    dMdt_latent_start_negative = dMdt_latent_start .- dMdt_latent_start_positive
    dMdt_latent_end_negative = dMdt_latent_end .- dMdt_latent_end_positive

    @test all(isapprox.(dMdt_latent_start,dMdt_latent_start_analytical,atol=1e-12)) 
    @test all(isapprox.(dMdt_latent_end,dMdt_latent_end_analytical,atol=1e-12)) 
    @test all(isapprox.(dMdt_latent_start_positive,dMdt_latent_start_positive_analytical,atol=1e-12))
    @test all(isapprox.(dMdt_latent_end_positive,dMdt_latent_end_positive_analytical,atol=1e-12))
    @test all(isapprox.(dMdt_latent_start_negative,dMdt_latent_start_negative_analytical,atol=1e-12))
    @test all(isapprox.(dMdt_latent_end_negative,dMdt_latent_end_negative_analytical,atol=1e-12))

    dMdt_latent = dMdt_latent_start .+ dMdt_latent_end

    @test all(isapprox.(uu_test2[3*numofslugs+1:4*numofslugs],dMdt_latent,atol=1e-12)) #dMdt

    F_start = ρₗ .* Af_L
    F_end = ρₗ .* Af_R
    dLdt_start = -(ηplusvalue.*dMdt_latent_start_positive .+ ηminusvalue.*dMdt_latent_start_negative) ./ F_start
    dLdt_end = -(ηplusvalue.*dMdt_latent_end_positive .+ ηminusvalue.*dMdt_latent_end_negative) ./ F_end

    @test all(isapprox.(uu_test2[6*numofslugs+1:7*numofslugs],dLdt_start,atol=1e-12))
    @test all(isapprox.(uu_test2[7*numofslugs+1:8*numofslugs],dLdt_end,atol=1e-12))

    C_start = ρₗ
    C_end = ρₗ
    dAdt_start = -(dMdt_latent_start .+ dLdt_start.*F_start) ./ C_start ./ Lfilm_start
    dAdt_end = -(dMdt_latent_end .+ dLdt_end.*F_end) ./ C_end ./ Lfilm_end

    @test all(isapprox.(uu_test2[4*numofslugs+1:5*numofslugs], dAdt_start,atol=1e-12))
    @test all(isapprox.(uu_test2[5*numofslugs+1:6*numofslugs], dAdt_end,atol=1e-12))

end

# test 3, five slugs, with heat transfer, given different initial film lengthes and liquid velocities to represent five different film states

@testset "five possible film states" begin

    ηplusvalue = rand()
    ηminusvalue = 0.0
    numofslugs = 5


    for Xmag in [-1.0,1.0]
        sys_tube = initialize_ohpsys(sys_plate,p_fluid,power,slugnum=numofslugs,ηplus=ηplusvalue)

        sys_tube.vapor.Af_L .= sys_tube.tube.Pc .* (zeros(numofslugs) .+ 1e-5 .+ 1e-5 .* rand(numofslugs) ) # initial film area
        sys_tube.vapor.Af_R .= sys_tube.tube.Pc .* (zeros(numofslugs) .+ 1e-5 .+ 1e-5 .* rand(numofslugs) ) # initial film area
        sys_tube.liquid.Q_B .= sys_tube.tube.Ac .* Xmag .* rand(numofslugs)


        closedornot = sys_tube.tube.closedornot
        σ = sys_tube.liquid.σ
        L = sys_tube.tube.L
        ρₗ = sys_tube.liquid.ρₗ
        μₗ = sys_tube.liquid.μₗ
        ad_fac = sys_tube.vapor.ad_fac
        d = sys_tube.tube.Dh
        Ac = sys_tube.tube.Ac
        ξ_L = sys_tube.liquid.ζ_L ./ Ac
        ξ_R = sys_tube.liquid.ζ_R ./ Ac
        Xp = collect(zip(ξ_L, ξ_R))
        Hfg = sys_tube.propconvert.PtoHfg.(sys_tube.vapor.P)
        k = sys_tube.vapor.k
        peri = sys_tube.tube.Pc
        Af_L = sys_tube.vapor.Af_L
        Af_R = sys_tube.vapor.Af_R
        Lfilm_start = sys_tube.vapor.Lfilm_start
        Lfilm_end = sys_tube.vapor.Lfilm_end

        Lvaporplug = ξ_to_vapor_length(first.(Xp), last.(Xp),L,closedornot)

        # set up five different film states
        V = sys_tube.liquid.Q_B ./ Ac
        Vavg = mean(abs.(V))
        Ca = getCa.(μₗ,σ,Vavg)

        δdep = Catoδ(d,Ca,adjust_factor=ad_fac)
        Adeposit_left, Adeposit_right = Af_at_interfaces(sys_tube, ξ_L, ξ_R, V)
        V_normal_start = circshift(Ac ./ (Ac .- Adeposit_right) .*  V,1)
        V_normal_end = Ac ./ (Ac .- Adeposit_left) .*  V
        V_start_case5 = Ac / (Ac - Af_R[5]) *  V[4]
        V_end_case5   = Ac / (Ac - Af_L[4]) *  V[4]


        #case 2 to 5: set different initial film thicknesses
        Lfilm_start[2] = 0.1*sys_tube.wall.L_newbubble
        Lfilm_start[3] = Lvaporplug[3]/2 .- 0.1*sys_tube.wall.L_newbubble
        Lfilm_start[4] = Lvaporplug[4] .- 0.2*sys_tube.wall.L_newbubble
        Lfilm_start[5] = 0.1*sys_tube.wall.L_newbubble

        Lfilm_end[2] = 0.1*sys_tube.wall.L_newbubble
        Lfilm_end[3] = Lvaporplug[3]/2 .- 0.1*sys_tube.wall.L_newbubble
        Lfilm_end[4] = 0.1*sys_tube.wall.L_newbubble
        Lfilm_end[5] = Lvaporplug[5] .- 0.2*sys_tube.wall.L_newbubble

        u_tube = newstate(sys_tube) # initialize OHP tube

        uu_test3 = dynamicsmodel(u_tube[1:8*numofslugs],sys_tube)
        # dζ_L2,dζ_R2,dQ_B2,dM2,dAf_L2,dAf_R2,dLfilm_start2,dLfilm_end2 = OscillatingHeatPipe.u_to_ζMAL(uu_test2)

        V_start_analytical = zeros(numofslugs)
        V_end_analytical = zeros(numofslugs)

        if Xmag < 0

            V_start_analytical = [V_normal_start[1],
                                V_normal_start[2],
                                V_normal_start[3],
                                V_normal_start[4],
                                V_normal_start[5]]
            V_end_analytical = [V_normal_end[1],
                                V[2],
                                V_normal_end[3],
                                V_end_case5,
                                V_normal_end[5]]
            else

            V_start_analytical = [V_normal_start[1],
                            V[1],
                            V_normal_start[3],
                            V_normal_start[4],
                            V_start_case5]
            V_end_analytical = [V_normal_end[1],
                            V_normal_end[2],
                            V_normal_end[3],
                            V_normal_end[4],
                            V_normal_end[5]]
        end

        @test all(isapprox.(uu_test3[1:numofslugs] ./ Ac,V_end_analytical,atol=1e-12))
        @test all(isapprox.(uu_test3[numofslugs+1:2*numofslugs] ./ Ac,circshift(V_start_analytical,-1),atol=1e-12))

    end

end

# test 4, 2 slugs, with heat transfer, given initial temperature differences, with initial velocity, test mass conservation A L
@testset "mass conservation A L" begin

    ηplusvalue = rand()
    ηminusvalue = 0.0
    numofslugs = 2
    sys_tube = initialize_ohpsys(sys_plate,p_fluid,power,slugnum=numofslugs,ηplus=ηplusvalue)
    sys_tube.liquid.Q_B .= sys_tube.tube.Ac .* rand(numofslugs) # bulk velocities in [0, 1) m/s
   
    ΔT = rand()
    ΔT_array = [ΔT,-ΔT]
    sys_tube.vapor.P[1] = sys_tube.propconvert.TtoP(Tref-ΔT_array[1])
    sys_tube.vapor.P[2] = sys_tube.propconvert.TtoP(Tref-ΔT_array[2])

    closedornot = sys_tube.tube.closedornot
    P1 = sys_tube.vapor.P[1]
    P2 = sys_tube.vapor.P[2]
    σ = sys_tube.liquid.σ
    L = sys_tube.tube.L
    ρₗ = sys_tube.liquid.ρₗ
    μₗ = sys_tube.liquid.μₗ
    ad_fac = sys_tube.vapor.ad_fac
    d = sys_tube.tube.Dh
    Ac = sys_tube.tube.Ac
    ξ_L = sys_tube.liquid.ζ_L ./ Ac
    ξ_R = sys_tube.liquid.ζ_R ./ Ac
    Xp = collect(zip(ξ_L, ξ_R))
    Hfg = sys_tube.propconvert.PtoHfg.(sys_tube.vapor.P)
    k = sys_tube.vapor.k
    peri = sys_tube.tube.Pc
    Af_L = sys_tube.vapor.Af_L
    Af_R = sys_tube.vapor.Af_R
    Lfilm_start = sys_tube.vapor.Lfilm_start
    Lfilm_end = sys_tube.vapor.Lfilm_end

    u_tube = newstate(sys_tube) # initialize OHP tube

    uu_test2 = dynamicsmodel(u_tube[1:8*numofslugs],sys_tube)


    V = sys_tube.liquid.Q_B ./ Ac
    # get a characteristic Capilarry number based on the average velocities
    Vavg = mean(abs.(V))
    Ca = getCa.(μₗ,σ,Vavg)

    δdep = Catoδ(d,Ca,adjust_factor=ad_fac)
    Adeposit_left, Adeposit_right = Af_at_interfaces(sys_tube, ξ_L, ξ_R, V)
    Adeposit_start = circshift(Adeposit_right,1)
    Adeposit_end = Adeposit_left

    # run the dynamics model to get numerical dMdt_latent
    Xpvapor = getXpvapor(Xp,closedornot)
    dMdt_latent_start,dMdt_latent_end,dMdt_latent_start_positive,dMdt_latent_end_positive = dMdtdynamicsmodel(Xpvapor,sys_tube)
    dMdt_latent_start_negative = dMdt_latent_start .- dMdt_latent_start_positive
    dMdt_latent_end_negative = dMdt_latent_end .- dMdt_latent_end_positive

    dMdt_latent = dMdt_latent_start .+ dMdt_latent_end

    @test all(isapprox.(uu_test2[3*numofslugs+1:4*numofslugs],dMdt_latent,atol=1e-12)) #dMdt

    F_start = ρₗ .* Af_L
    F_end = ρₗ .* Af_R
    dLdt_start_analytical = -(ηplusvalue.*dMdt_latent_start_positive .+ ηminusvalue.*dMdt_latent_start_negative) ./ F_start .- Ac ./ (Ac .- Adeposit_start) .*  circshift(V,-1)
    dLdt_end_analytical  = -(ηplusvalue.*dMdt_latent_end_positive .+ ηminusvalue.*dMdt_latent_end_negative) ./ F_end .+ Ac ./ (Ac .- Adeposit_end) .*  V

    dLdt_start = uu_test2[6*numofslugs+1:7*numofslugs]
    dLdt_end = uu_test2[7*numofslugs+1:8*numofslugs]
    @test all(isapprox.(dLdt_start_analytical,dLdt_start,atol=1e-12))
    @test all(isapprox.(dLdt_end_analytical,dLdt_end,atol=1e-12))

    C_start = ρₗ
    C_end = ρₗ
    dAdt_start = -(dMdt_latent_start .+ dLdt_start.*F_start) ./ C_start ./ Lfilm_start
    dAdt_end = -(dMdt_latent_end .+ dLdt_end.*F_end) ./ C_end ./ Lfilm_end

    dAdt_start = uu_test2[4*numofslugs+1:5*numofslugs]
    dAdt_end = uu_test2[5*numofslugs+1:6*numofslugs]

    dMdt_start_lhs = F_start .* dLdt_start .+ C_start .* Lfilm_start .* dAdt_start
    dMdt_end_lhs = F_end .* dLdt_end .+ C_end .* Lfilm_end .* dAdt_end
    dMdt_start_rhs = -dMdt_latent_start - ρₗ .* Adeposit_start .* Ac ./ (Ac .- Adeposit_start) .*  circshift(V,-1)
    dMdt_end_rhs = -dMdt_latent_end + ρₗ .* Adeposit_end .* Ac ./ (Ac .- Adeposit_end) .*  V

    @test all(isapprox.(dMdt_start_lhs,dMdt_start_rhs,atol=1e-12))
    @test all(isapprox.(dMdt_end_lhs,dMdt_end_rhs,atol=1e-12))
end

@testset "liquidmodel" begin

    # p_fluid = SaturationFluidProperty("Butane",Tref)

    ηplusvalue = rand()
    ηminusvalue = 0.0
    numofslugs = 2
    sys_tube = initialize_ohpsys(sys_plate,p_fluid,power,slugnum=numofslugs,ηplus=ηplusvalue)

    closedornot = sys_tube.tube.closedornot

    N_varyT = 10
    dTs = [1.0,-1.0]

    sys_tube.liquid.θarrays[1][N_varyT] += dTs[1]
    sys_tube.liquid.θarrays[2][N_varyT] += dTs[2]

    # use the liquidmodel function to get the du
    dus = OscillatingHeatPipe.liquidmodel(sys_tube)


    α = sys_tube.liquid.αₗ
    # k = sys_tube.liquid.kₗ
    Cpₗ = sys_tube.liquid.Cpₗ
    Hₗ = sys_tube.liquid.Hₗ
    ρₗ = sys_tube.liquid.ρₗ
    peri = sys_tube.tube.Pc
    Ac = sys_tube.tube.Ac

    @test all(isapprox.(α,p_fluid.kₗ/(Cpₗ*ρₗ),atol=1e-12))

    H_rhs = peri / (ρₗ*Cpₗ*Ac)

    # hand calculate the du
    θarrays = sys_tube.liquid.θarrays
    dx1 = mod(sys_tube.liquid.ξarrays[1][2] - sys_tube.liquid.ξarrays[1][1], sys_tube.tube.L)

    dθarray1 = zero(θarrays[1])
    dθarray1[N_varyT-1] = α .* dTs[1] ./ dx1 ./ dx1
    dθarray1[N_varyT] = α .* -2dTs[1] ./ dx1 ./ dx1 - Hₗ .* dTs[1] .* peri ./ (ρₗ*Cpₗ*Ac)
    dθarray1[N_varyT+1] = α .* dTs[1] ./ dx1 ./ dx1

    @test all(isapprox.(dθarray1,dus[1],atol=1e-12))


    dx2 = mod(sys_tube.liquid.ξarrays[2][2] - sys_tube.liquid.ξarrays[2][1], sys_tube.tube.L)

    dθarray2 = zero(θarrays[2])
    dθarray2[N_varyT-1] = α .* dTs[2] ./ dx2 ./ dx2
    dθarray2[N_varyT] = α .* -2dTs[2] ./ dx2 ./ dx2 - Hₗ .* dTs[2] .* peri ./ (ρₗ*Cpₗ*Ac)
    dθarray2[N_varyT+1] = α .* dTs[2] ./ dx2 ./ dx2

    @test all(isapprox.(dθarray2,dus[2],atol=1e-12))

    u_tube = newstate(sys_tube) # initialize OHP tube
    


    liquiddu = duliquidθtovec(dus)
    liquiddu_analytical = [0.0; dθarray1;
                           0.0; dθarray2]


    @test all(isapprox.(liquiddu,liquiddu_analytical,atol=1e-12))    
end






# test 5, still under construction still 30 slugs, with heat transfer, testing mass conservation for these five states
@testset "mass conservation in film edge-cases" begin
    tspan = (0.0, 1.0); # start time and end time
    dt_record = 1.0   # saving time interval
    tstep = 4e-4 # one-step mass-conservation check

    ηplusvalue = 0.5
    ηminusvalue = 0.0
    numofslugs = 30
    Rn_disable = 1e-8
    sys_tube = initialize_ohpsys(sys_plate,p_fluid,power,Rn_boil=Rn_disable, slugnum=numofslugs,ηplus=ηplusvalue)

    for casei in [1,2,3,4,5]
        sys_tube.vapor.Af_L .= sys_tube.tube.Pc .* (zeros(numofslugs) .+ 1e-5 .+ 0e-5 .* rand(numofslugs) ) # initial film area
        sys_tube.vapor.Af_R .= sys_tube.tube.Pc .* (zeros(numofslugs) .+ 1e-5 .+ 0e-5 .* rand(numofslugs) ) # initial film area
        # 0.0 need to be replaced by 1.0
        ξ_L = sys_tube.liquid.ζ_L ./ sys_tube.tube.Ac;
        ξ_R = sys_tube.liquid.ζ_R ./ sys_tube.tube.Ac;
        if casei == 1
            sys_tube.liquid.Q_B .= -sys_tube.tube.Ac # bulk velocity -1 m/s
            sys_tube.vapor.P .= fill(sys_tube.propconvert.TtoP(Tref - 5.0),numofslugs)
        elseif casei == 2
            sys_tube.liquid.Q_B .= -sys_tube.tube.Ac # bulk velocity -1 m/s
            sys_tube.vapor.P .= fill(sys_tube.propconvert.TtoP(Tref - 5.0),numofslugs)
            Lvaporplug = ξ_to_vapor_length(ξ_L, ξ_R, sys_tube.tube.L,sys_tube.tube.closedornot)
            sys_tube.vapor.Lfilm_start .= Lvaporplug ./ 2
            sys_tube.vapor.Lfilm_end .= 1e-1 * sys_tube.wall.L_newbubble
        elseif casei == 3
            sys_tube.liquid.Q_B .= -sys_tube.tube.Ac # bulk velocity -1 m/s
            sys_tube.vapor.P .= fill(sys_tube.propconvert.TtoP(Tref + 5.0),numofslugs)
            Lvaporplug = ξ_to_vapor_length(ξ_L, ξ_R, sys_tube.tube.L,sys_tube.tube.closedornot)
            sys_tube.vapor.Lfilm_start .= Lvaporplug ./ 2 .- 1e-1 * sys_tube.wall.L_newbubble
            sys_tube.vapor.Lfilm_end .= Lvaporplug ./ 2 .- 1e-1 * sys_tube.wall.L_newbubble
        elseif casei == 4
            sys_tube.liquid.Q_B .= -sys_tube.tube.Ac # bulk velocity -1 m/s
            sys_tube.vapor.P .= fill(sys_tube.propconvert.TtoP(Tref + 5.0),numofslugs)
            Lvaporplug = ξ_to_vapor_length(ξ_L, ξ_R,sys_tube.tube.L,sys_tube.tube.closedornot)
            sys_tube.vapor.Lfilm_start .= Lvaporplug .- 2e-1 * sys_tube.wall.L_newbubble
            sys_tube.vapor.Lfilm_end .= 1e-1 * sys_tube.wall.L_newbubble
        elseif casei == 5
            sys_tube.liquid.Q_B .= sys_tube.tube.Ac # bulk velocity +1 m/s
            sys_tube.vapor.P .= fill(sys_tube.propconvert.TtoP(Tref + 5.0),numofslugs)
            Lvaporplug = ξ_to_vapor_length(ξ_L, ξ_R, sys_tube.tube.L, sys_tube.tube.closedornot)
            sys_tube.vapor.Lfilm_start .= 1e-1 * sys_tube.wall.L_newbubble
            sys_tube.vapor.Lfilm_end .= Lvaporplug .- 2e-1 * sys_tube.wall.L_newbubble
        end
    
        u_tube = newstate(sys_tube) # initialize OHP tube 
        integrator_tube = init(u_tube,tspan,deepcopy(sys_tube)); # construct integrator_tube

        u_plate = init_sol(sys_plate) # initialize plate T field to uniform Tref
        integrator_plate = init(u_plate,tspan,sys_plate) # construct integrator_plate

        SimuResult = SimulationResult(integrator_tube,integrator_plate);

        p_old = deepcopy(integrator_tube.p)
        Mvapor_old = sum(getMvapor(p_old))
        Mfilm_old = sum(sum.(getMfilm(p_old)))
        Mliquid_old = sum(getMliquid(p_old))
        Mold = Mvapor_old + Mfilm_old + Mliquid_old

        uu_test1 = dynamicsmodel(u_tube[1:8*numofslugs],sys_tube)

        for t in tspan[1]:tstep:tspan[1]
            timemarching!(integrator_tube,integrator_plate,tstep)
        end

        p_new = deepcopy(integrator_tube.p)
        Mvapor_new = sum(getMvapor(p_new))
        Mfilm_new = sum(sum.(getMfilm(p_new)))
        Mliquid_new = sum(getMliquid(p_new))
        Mnew = Mvapor_new + Mfilm_new + Mliquid_new

        println(1-Mnew/Mold)

        @test isapprox.(Mold,Mnew,rtol=1e-9)
    end

end




@testset "liquid Nu and Hₗ" begin

    Nuₗ=3.6

    sys_tube = initialize_ohpsys(sys_plate,p_fluid,power,Nu=Nuₗ)

    Hₗ_analytical = Nuₗ * p_fluid.kₗ / sys_tube.tube.Dh

    @test all(isapprox.(sys_tube.liquid.Hₗ,Hₗ_analytical,atol=1e-12))    
end

@testset "wall heat flux" begin

    numofslugs = 2
    sys_tube = initialize_ohpsys(sys_plate,p_fluid,power,slugnum=numofslugs)
    sys_tube.wall.θarray .+= [rand() for i in 1:length(sys_tube.wall.θarray)]
    u_tube = newstate(sys_tube) # initialize OHP tube
    sys_tube = getcurrentsys_nowall!(u_tube,sys_tube)

    qwall = sys_to_heatflux(sys_tube)

    xs = sys_tube.wall.Xarray

    @test all(isapprox.(sys_tube.wall.θarray,sys_tube.mapping.θ_interp_walltoliquid(xs),atol=1e-12))


    qwall_analytical = sys_tube.mapping.H_interp_liquidtowall(xs) .* (sys_tube.mapping.θ_interp_walltoliquid(xs) .- sys_tube.mapping.θ_interp_liquidtowall(xs)) .* sys_tube.tube.Pc

    @test all(isapprox.(qwall,qwall_analytical,atol=1e-12))    
end


@testset "heater area (for Rectangle only)" begin
    total_heater_area = (maximum(heater1.shape.x) - minimum(heater1.shape.x)) * (maximum(heater1.shape.y) - minimum(heater1.shape.y))
    @test isapprox(total_heater_area, areaheater_area, atol=1e-12)
end