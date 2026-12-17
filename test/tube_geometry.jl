using Test
using Interpolations
using OscillatingHeatPipe

# Exercise mapping assembly without depending on the in-progress fluid structs.
struct GeometryTestSystem{T} <: OscillatingHeatPipe.AbstractPHP
    tube::T
    mapping::Mapping
end
OscillatingHeatPipe.sys_interpolation(sys::GeometryTestSystem) =
    ntuple(_ -> sys.mapping.θ_interp_walltoliquid, 5)

function check_tube_geometry_evaluation(tube::T) where T
    @test (@inferred OscillatingHeatPipe.Dh(tube, 0.5)) isa Float64
    @test (@inferred OscillatingHeatPipe.Pc(tube, 0.5)) isa Float64
    @test (@inferred OscillatingHeatPipe.Ac(tube, 0.5)) isa Float64
    @test (@inferred OscillatingHeatPipe.map_ξ_to_ζ(tube, 0.5)) isa Float64
    @test (@inferred OscillatingHeatPipe.map_ζ_to_ξ(tube, 0.5)) isa Float64
    OscillatingHeatPipe.Dh(tube, 0.5)
    OscillatingHeatPipe.map_ξ_to_ζ(tube, 0.5)
    OscillatingHeatPipe.map_ζ_to_ξ(tube, 0.5)
    @test (@allocated OscillatingHeatPipe.Dh(tube, 0.5)) == 0
    @test (@allocated OscillatingHeatPipe.map_ξ_to_ζ(tube, 0.5)) == 0
    @test (@allocated OscillatingHeatPipe.map_ζ_to_ξ(tube, 0.5)) == 0
end

@testset "Tube-owned geometry" begin
    ohp = OscillatingHeatPipe
    uniform = UniformTube(2.0, 6.0, 3.0, 2.0, [0.0, 0.0], false, 10)
    knots = [0.0, 1.0, 2.0]
    diameters, perimeters, areas = [2.0, 4.0, 2.0], [6.0, 8.0, 6.0], [3.0, 5.0, 3.0]
    variable = ohp.VariableTube(knots, diameters, perimeters, areas,
                                [0.0, 0.0], false, 10)
    @test ohp.Dh(variable, 0.5) ≈ 3.0
    @test ohp.Pc(variable, 0.5) ≈ 7.0
    @test ohp.Ac(variable, 0.5) ≈ 4.0
    @test ohp.map_ξ_to_ζ(variable, 0.5) ≈ 1.75
    @test ohp.construct_geometric_interpolations(variable) ===
        (variable.map_ξ_to_Dh, variable.map_ξ_to_Pc, variable.map_ξ_to_Ac)

    # Mutating caller-owned arrays must not invalidate cached geometry.
    fill!(knots, -1.0)
    fill!(diameters, -1.0)
    fill!(perimeters, -1.0)
    fill!(areas, -1.0)
    @test variable.ξ_geometric_knots == [0.0, 1.0, 2.0]
    @test ohp.Dh(variable, 0.5) ≈ 3.0
    @test ohp.Pc(variable, 0.5) ≈ 7.0
    @test ohp.Ac(variable, 0.5) ≈ 4.0
    @test ohp.map_ξ_to_ζ(variable, 0.5) ≈ 1.75

    placeholder = linear_interpolation([0.0, 2.0], [1.0, 1.0])
    mapping = Mapping(placeholder)
    rectangular = RectangularTube([0.0, 1.0, 2.0], 1.0, [2.0, 4.0, 2.0],
                                  [0.0, 0.0], false, 10)
    @test rectangular isa ohp.VariableTube
    @test variable isa ohp.VariableTube
    for tube in (uniform, variable, rectangular)
        check_tube_geometry_evaluation(tube)
        positions = [0.0 0.5; 1.0 2.0]
        for lookup in (ohp.Dh, ohp.Pc, ohp.Ac)
            @test lookup(tube, positions) == lookup.(Ref(tube), positions)
        end
        @test ohp.map_ζ_to_ξ(tube, ohp.map_ξ_to_ζ(tube, positions)) ≈ positions
        forward, inverse = ohp.construct_exact_coordinate_maps(tube)
        @test inverse(forward(positions)) ≈ positions
        sys = GeometryTestSystem(tube, mapping)
        @test ohp.Dh(sys, positions) == ohp.Dh(tube, positions)
        @test ohp.Pc(sys, positions) == ohp.Pc(tube, positions)
        @test ohp.Ac(sys, positions) == ohp.Ac(tube, positions)
        initial = ohp.initialize_interpolations(sys, placeholder)
        refreshed = ohp.refresh_interpolations(GeometryTestSystem(tube, initial))
        @test refreshed.gravity_integral_solution === initial.gravity_integral_solution
        @test initial.gravity_integral_solution(1.0) == 0.0
        @test initial isa Mapping
        @test refreshed isa Mapping
        @test refreshed.gravity_integral_solution(1.0; potential_only=true) == 1.0
        @test sys.tube === tube
    end
    @test ohp.Dh(uniform, 0.5) == 2.0
    @test ohp.Pc(uniform, 0.5) == 6.0
    @test ohp.Ac(uniform, 0.5) == 3.0
    @test ohp.map_ξ_to_ζ(uniform, 0.5) == 1.5
end

@testset "Constant-height rectangular tube" begin
    ohp = OscillatingHeatPipe

    # constructor
    knots, widths = [0.0, 1.0, 3.0], [2.0, 4.0, 1.0]
    tube = RectangularTube(knots, 0.5, widths, [0.0, -9.81], true, 20)
    @test tube.H == 0.5
    @test tube.W_geometric_knots == widths
    @test tube.closedornot
    @test tube.N == 20

    # geometric relationships for rectangular channel
    positions = [0.0, 0.5, 1.0, 2.0, 3.0]
    local_widths = [2.0, 3.0, 4.0, 2.5, 1.0]
    @test ohp.Ac(tube, positions) ≈ 0.5 .* local_widths
    @test ohp.Pc(tube, positions) ≈ 2 .* (0.5 .+ local_widths)
    @test ohp.Dh(tube, positions) ≈ 4 .* ohp.Ac(tube, positions) ./ ohp.Pc(tube, positions)
    @test ohp.Dh(tube, 0.5) ≈ 6 / 7

    # linear interpolation isn't used internally since Dh is nonlinear
    # but easy enough to calculate exactly
    linear_diameter = linear_interpolation(tube.ξ_geometric_knots, tube.Dh_geometric_knots)
    @test !isapprox(ohp.Dh(tube, 0.5), linear_diameter(0.5))

    # geometric maps
    diameter, perimeter, area = ohp.construct_geometric_interpolations(tube)
    @test diameter(positions) ≈ ohp.Dh(tube, positions)
    @test perimeter.(positions) ≈ ohp.Pc(tube, positions)
    @test area.(positions) ≈ ohp.Ac(tube, positions)
    @test ohp.map_ξ_to_ζ(tube, 0.5) ≈ 0.625
    @test ohp._tube_volume(tube) ≈ 4.0
    @test ohp._tube_length(tube) == 3.0
    @test ohp.map_ζ_to_ξ(tube, ohp.map_ξ_to_ζ(tube, positions)) ≈ positions # inverses

    # reject negative physical dims
    fill!(knots, -1.0)
    fill!(widths, -1.0)
    @test tube.W_geometric_knots == [2.0, 4.0, 1.0]
    @test ohp.Ac(tube, 0.5) ≈ 1.5
    constant = RectangularTube([0.0, 3.0], 0.5, [2.0, 2.0], [], false, 2)
    @test ohp.Dh(constant, positions) ≈ fill(0.8, length(positions))
    @test ohp.map_ξ_to_ζ(constant, positions) ≈ positions
    for height in (0.0, -1.0, Inf, NaN)
        @test_throws ArgumentError RectangularTube([0.0, 1.0], height, [1.0, 2.0], [], false, 2)
    end
    for bad_widths in ([0.0, 1.0], [-1.0, 1.0], [Inf, 1.0], [NaN, 1.0], [1.0])
        @test_throws ArgumentError RectangularTube([0.0, 1.0], 1.0, bad_widths, [], false, 2)
    end
    for bad_knots in ([0.0], [0.0, 0.0], [1.0, 2.0], [0.0, Inf])
        @test_throws ArgumentError RectangularTube(bad_knots, 1.0, [1.0, 2.0], [], false, 2)
    end
end
