using Test
using Interpolations
using OscillatingHeatPipe

@testset verbose=true "Rectangular segment surface forces" begin
    ohp = OscillatingHeatPipe
    pressure = linear_interpolation([0.0, 2.0], [1e5, 1.2e5])
    properties = PropConvert("test", ntuple(_ -> pressure, 5)...)
    wall = Wall(fluid_type="test", boil_type="test", power=0.0,
        L_newbubble=0.01, Xstations=Float64[], boiltime_stations=Float64[],
        Xarray=[0.0, 2.0], θarray=[10.0, 10.0], curvarray=[0.0, 0.0])
    liquid = Liquid(2.0, 1000.0, 4000.0, 1e-7, 1e-3, 0.02,
        [0.0], [0.0], [1e-6], [[0.0, 1.0]], [[10.0, 10.0]])
    vapor = Vapor(k=0.1, P=[1e5], Af_L=[0.0], Af_R=[0.0],
                  Lfilm_start=[0.0], Lfilm_end=[0.0])
    
    @testset "Gravity" begin
        # test correctness of integral over a non-uniform case
        tube = RectangularTube([0., 1., 2.], 1., [1., 2., 1.], [], true, 10)
        Φ = linear_interpolation([0., 0.5, 2.], [0., 0.5, 0.], extrapolation_bc=Line())
        G = ohp.construct_exact_gravity_integral_solution(tube, Φ)
        sys = ohp.VariablePhpSystem(tube, liquid, vapor, wall, properties,
            Mapping(pressure; gravity_integral_solution=G), Cache(Any[], 0.0))
        forces = ohp._calculate_gravity_forces(sys, [0., 1.5], [0.5, 0.25])
        @test forces ≈ liquid.ρₗ .* [-5/8, -7/96]
        @test G(0.) == 0
        @test G(0.25) ≈ -9/32
        @test G(2.) ≈ 1/6
        @test G([0., 2., 4.]) ≈ [0., 1/6, 1/3]
        @test_throws DomainError G(4.1)

        # confirm parity between uniform tube and equivalent not-so-variable tube
        constant = RectangularTube([0., 2.], 1., [3., 3.], [], true, 10)
        flat = ohp.construct_exact_gravity_integral_solution(constant, Φ)
        uniform = UniformTube(1., 8., 3., 2., [], true, 10)
        simple = ohp.construct_exact_gravity_integral_solution(uniform, Φ)
        xs = [0., 0.25, 0.5, 1.5, 2., 2.25, 4.]
        @test simple(xs) ≈ flat(xs)
        @test simple(xs[1:5]; potential_only=true) == Φ.(xs[1:5])
        @test flat(1.5) - flat(0.25) ≈ 3 * (Φ(0.25) - Φ(1.5))
    end

    profiles = (("Widening", [0.002, 0.004]), ("Narrowing", [0.004, 0.002]),
                ("Constant width", [0.003, 0.003]),
                ("Nearly constant width", [0.003, 0.003 + 1e-14]))
    cases = map(profiles) do (name, widths)
        tube = RectangularTube([0.0, 2.0], 0.001, widths, [], false, 10)
        sys = ohp.VariablePhpSystem(tube, liquid, vapor, wall, properties,
            Mapping(pressure), Cache(Any[], 0.0))
        (name, tube, sys)
    end
    x1, x2 = 0.25, 1.75

    @testset "matches numerical integration" begin
        for (name, tube, sys) in cases
            @testset "$name" begin
                slope = (last(tube.W_geometric_knots) - first(tube.W_geometric_knots)) / 2
                # Independently integrate the existing surface-force model using
                # midpoint quadrature, including a nonzero segment origin.
                dx = (x2 - x1) / 10000
                xs = x1 .+ ((0:9999) .+ 0.5) .* dx
                ws = tube.map_ξ_to_W.(xs)
                normal = sum(2 * tube.H * slope / hypot(1, slope) .* pressure.(xs)) * dx
                for (direction, q) in (("Forward flow", 1e-6), ("Reverse flow", -1e-6), ("Zero flow", 0.0))
                    @testset "$direction" begin
                        friction = if iszero(q)
                            0.0
                        else
                            xm = (x1 + x2) / 2
                            re = liquid.ρₗ * abs(q) * ohp.Dh(tube, xm) / (liquid.μₗ * ohp.Ac(tube, xm))
                            c = 0.25 * ohp.f_churchill(re + 1e-4) * liquid.ρₗ * q * abs(q)
                            sum(-c ./ (tube.H^2 .* ws) .-
                                c * tube.H ./ (hypot(1, slope) .* (tube.H .* ws).^2)) * dx
                        end
                        actual = ohp._nonuniform_force_piecewise_segment(tube, sys, x1, x2, q)
                        @test actual ≈ normal + friction rtol=1e-8 atol=1e-12
                    end
                end
            end
        end
    end

    @testset "zero-length segments return zero force" begin
        for (name, tube, sys) in cases
            @testset "$name" begin
                @test ohp._nonuniform_force_piecewise_segment(tube, sys, x1, x1, only(liquid.Q_B)) == 0.0
            end
        end
    end
end
