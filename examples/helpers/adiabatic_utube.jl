using OscillatingHeatPipe
using Interpolations: linear_interpolation
import OscillatingHeatPipe as OHP

# Arc length starts at the top of the left leg and increases downwards.
function utube_geometry(; leg=0.100, radius=0.015, widths=(0.001, 0.0015))
    bend = π * radius
    half = leg + bend
    L = 2half
    # widths = (narrow, wide). Interpolate only along the two bends.
    w1, w2 = widths
    tube = RectangularTube([0.0, leg, half, half + leg, L], 0.001,
                           [w2, w2, w1, w1, w2], [0.0, -9.81], true, 400)
    # Use one centerline for both the gravity potential and the animation.
    """
        point(s) -> tuple{x,y,nx,ny}

    Convert arclength value into point (x,y) and normal vector (nx,ny)
    """
    function point(s)
        if s <= leg
            # left straightaway, top -> bottom
            return (-radius, leg - s, -1.0, 0.0)
        elseif s < half
            # lower U bend
            θ = (s - leg) / radius
            nx, ny = -cos(θ), -sin(θ)
            return (radius * nx, radius * ny, nx, ny)
        elseif s <= half + leg
            # right straightaway, bottom -> top
            return (radius, s - half, 1.0, 0.0)
        else
            # upper U bend
            θ = (s - half - leg) / radius
            nx, ny = cos(θ), sin(θ)
            return (radius * nx, leg + radius * ny, nx, ny)
        end
    end
    # nice smooth transitions
    s = sort!(unique([tube.ξ_geometric_knots; range(leg, half, length=121);
                      range(half + leg, L, length=121)]))
    points = point.(s)
    Φ = OHP.gravity_potential_interpolation(s, tube.g, first.(points), getindex.(points, 2), getgh)
    G = OHP.construct_exact_gravity_integral_solution(tube, Φ)

    # With zero gauge pressure the model balances area-weighted gravity.
    # Moving both ends forward by ΔV changes G(right) - G(left) by -2gΔV.
    Δvol_equilibrium = (G(half + leg/2) - G(leg/2)) / (2abs(tube.g[2]))
    ζeq_left = OHP.map_ξ_to_ζ(tube, leg/2) + Δvol_equilibrium
    ζeq_right = OHP.map_ξ_to_ζ(tube, half + leg/2) + Δvol_equilibrium
    return (; tube, point, s, leg, half, L, G, ζeq_left, ζeq_right)
end

function utube_initial_state(geometry, displacement)
    (; tube, ζeq_left, ζeq_right) = geometry
    ξ = OHP.map_ζ_to_ξ(tube, ζeq_left)
    # Positive displacement raises the left meniscus. Translate both ends
    # by the same volume even when their local areas differ.
    ΔV = OHP.map_ξ_to_ζ(tube, ξ - displacement) - ζeq_left
    Af_L = Af_R = 0.0
    length_film = 0.0
    vapor_volume = OHP._tube_volume(tube) - (ζeq_right - ζeq_left) - (length_film * (Af_L + Af_R))
    mass = 1.0 * vapor_volume  # reference vapor density of 1 kg/m³
    return OHP.ζMAL_to_u([ζeq_left + ΔV], [ζeq_right + ΔV], [0.0], [mass],
                         [Af_L], [Af_R], [length_film], [length_film])
end

function adiabatic_utube(; displacement=0.015, viscosity=1e-4, widths=(0.001, 0.0015))
    geometry = utube_geometry(; widths)
    (; tube, L, G) = geometry
    u0 = utube_initial_state(geometry, displacement)
    
    # A single connected vapor region sets the common pressure reference.
    zero_pressure = linear_interpolation([0.0, L], zeros(2))
    mapping = Mapping(zero_pressure; gravity_integral_solution=G)

    surface_tension = 0.02
    liquid = Liquid(0.0, 1000.0, 0.0, 0.0, viscosity, surface_tension,
                    [u0[1]], [u0[2]], [u0[3]], [Float64[]], [Float64[]])
    vapor = Vapor(k=0.0, P=[0.0], Af_L=[u0[5]], Af_R=[u0[6]],
                  Lfilm_start=[u0[7]], Lfilm_end=[u0[8]])
    wall = Wall(fluid_type="toy", boil_type="none", power=0.0, L_newbubble=0.0,
                Xstations=Float64[], boiltime_stations=Float64[], Xarray=Float64[],
                θarray=Float64[], curvarray=Float64[])
    Pᵥ_to_ρᵥ = linear_interpolation([0.0, 1.0], ones(2))
    props = PropConvert("toy", zero_pressure, zero_pressure, P_to_\rho, zero_pressure, zero_pressure)
    sys = OHP.VariablePhpSystem(tube, liquid, vapor, wall, props, mapping, Cache(Any[], 0.0))
    return (; sys, geometry, u0)
end
