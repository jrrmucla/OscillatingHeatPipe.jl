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
    profiles = (("Widening", [0.002, 0.004]), ("Narrowing", [0.004, 0.002]),
                ("Constant width", [0.003, 0.003]),
                ("Nearly constant width", [0.003, 0.003 + 1e-14]))
    cases = map(profiles) do (name, widths)
        tube = RectangularTube([0.0, 2.0], 0.001, widths, [], false, 10)
        sys = ohp.VariablePhpSystem(tube, liquid, vapor, wall, properties,
            Mapping(ntuple(_ -> pressure, 6)...), Cache(Any[], 0.0))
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
                            c = 0.25 * ohp.f_churchill(re) * liquid.ρₗ * q * abs(q)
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
