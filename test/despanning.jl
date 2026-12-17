using Test
using OscillatingHeatPipe

@testset "Spanning film callback" begin
    ohp = OscillatingHeatPipe
    for closed in (true, false)
        uniform = ohp.UniformTube(0.001, 0.004, 1e-6, 1.0, [0.0, 0.0], closed, 10)
        variable = ohp.VariableTube([0.0, 0.5, 1.0], fill(0.001, 3),
            fill(0.004, 3), fill(1e-6, 3), [0.0, 0.0], closed, 10)
        for tube in (uniform, variable)
            sys = (; tube, wall=(L_newbubble=0.01,))
            # Three 0.2 m bubbles, including one across the periodic boundary.
            n = closed ? 3 : 4
            u = ohp.ζMAL_to_u([0.1, 0.4, 0.7, 0.99][1:n] .* 1e-6,
                [0.2, 0.5, closed ? 0.9 : 0.79, 1.0][1:n] .* 1e-6, zeros(n), ones(3),
                fill(1e-8, 3), fill(2e-8, 3), [0.199, 0.001, 0.01], [0.001, 0.199, 0.01])
            append!(u, [-1e10, 300.0, 301.0])
            before = copy(u)
            integrator = (; u, p=sys)
            @test ohp.despanning_condition(u, 0.0, integrator)
            @test u == before
            ohp.despanning_affect!(integrator)
            _, _, _, _, a, b, l, r = ohp.u_to_ζMAL(u[1:end-3])
            @test l ≈ r ≈ [0.1, 0.1, 0.01]
            @test a[1:2] == b[1:2]
            @test a .* l .+ b .* r ≈ [2.01e-9, 3.99e-9, 3e-10]
            @test u[1:3n+3] == before[1:3n+3]
            @test u[end-2:end] == before[end-2:end]
            @test !ohp.despanning_condition(u, 0.0, integrator)
        end
    end
end
