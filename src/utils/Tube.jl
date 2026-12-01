export UniformTube, VariableTube, RectangularTube

"""
UniformTube is a struct containing tube geometries
    Dh          ::Float64   hydraulic diameter   [m]
    Pc          ::Float64   channel perimeter    [m] (may be an arbitrary shape so cannot be derived from d)
    Ac          ::Float64   cross-sectional area [m^2]
    L           ::Float64   tube length          [m]
    g           ::Float64   gravity vector       [J/kg] (in plate coordinates)
    closedornot ::Bool      if the tube is closed loop or not (open loop)
"""
struct UniformTube
    Dh::Float64
    Pc::Float64
    Ac::Float64
    L::Float64
    g::Vector{Float64}
    closedornot::Bool
    N::Int64
end

"""
    VariableTube(ξknots, diameters, perimeters, areas, g, closedornot, N)

Abstract type for nonuniform tubes with cached geometry and coordinate maps.
The constructor returns a `GeneralVariableTube` with independently interpolated
diameters, perimeters, and areas. Geometry inputs are copied.
Treat the stored knots as read-only; construct a new tube to change its geometry.
"""
abstract type VariableTube end

struct GeneralVariableTube{A,B,C,D,E} <: VariableTube
    ξ_geometric_knots::Array{Float64,1}
    Dh_geometric_knots::Array{Float64,1}
    Pc_geometric_knots::Array{Float64,1}
    Ac_geometric_knots::Array{Float64,1}
    g::Vector{Float64}
    closedornot::Bool
    N::Int64
    map_ξ_to_Dh::A
    map_ξ_to_Pc::B
    map_ξ_to_Ac::C
    map_ξ_to_ζ::D
    map_ζ_to_ξ::E
end

# Constructor for VariableTube
# we don't want to manually set the internal geometric maps,
# so they are computed automatically given the parameters in this function
function VariableTube(ξknots, diameters, perimeters, areas, g, closedornot, N)
    ξknots = collect(Float64, ξknots)
    diameters = collect(Float64, diameters)
    perimeters = collect(Float64, perimeters)
    areas = collect(Float64, areas)
    length(diameters) == length(perimeters) == length(areas) == length(ξknots) ||
        throw(ArgumentError("all geometry knot arrays must have equal lengths"))
    forward, inverse = construct_exact_coordinate_maps(ξknots, areas)
    diameter_map = linear_interpolation(ξknots, diameters)
    perimeter_map = linear_interpolation(ξknots, perimeters)
    area_map = linear_interpolation(ξknots, areas)
    return GeneralVariableTube(ξknots, diameters, perimeters, areas,
                        collect(Float64, g), Bool(closedornot), Int64(N),
                        diameter_map, perimeter_map, area_map, forward, inverse)
end

"""
    RectangularTube(ξknots, H, Wknots, g, closedornot, N)

A `VariableTube` with constant height `H` and piecewise-linear width specified
by `Wknots` at length coordinates `ξknots` [m]. 
- Height and widths must be finite and positive
- Coordinates must start at zero and increase strictly.
- At every position, `Ac = H*W`, `Pc = 2(H+W)`, and `Dh = 2H*W/(H+W)`.
- Volume coordinate maps integrate the linear area exactly.
- This struct is read-only.

```julia
tube = RectangularTube([0.0, 0.5, 1.0], 1e-3, [2e-3, 4e-3, 2e-3],
                       [0.0, -9.81], false, 100)
```
"""
struct RectangularTube{W,A,B,C,D,E} <: VariableTube
    H::Float64
    W_geometric_knots::Vector{Float64}
    ξ_geometric_knots::Vector{Float64}
    Dh_geometric_knots::Vector{Float64}
    Pc_geometric_knots::Vector{Float64}
    Ac_geometric_knots::Vector{Float64}
    g::Vector{Float64}
    closedornot::Bool
    N::Int64
    map_ξ_to_W::W
    map_ξ_to_Dh::A
    map_ξ_to_Pc::B
    map_ξ_to_Ac::C
    map_ξ_to_ζ::D
    map_ζ_to_ξ::E
end

_rectangular_hydraulic_diameter(H, W) = 2 * H * W / (H + W)

function RectangularTube(ξknots, H::Real, Wknots, g, closedornot, N)
    height = Float64(H)
    widths = collect(Float64, Wknots)
    isfinite(height) && height > 0 ||
        throw(ArgumentError("height must be finite and positive"))
    all(w -> isfinite(w) && w > 0, widths) ||
        throw(ArgumentError("width knots must be finite and positive"))
    geometry = VariableTube(ξknots, 2 .* height .* widths ./ (height .+ widths),
                            2 .* (height .+ widths), height .* widths,
                            g, closedornot, N)
    width_map = linear_interpolation(geometry.ξ_geometric_knots, widths)
    function diameter_map(ξ::Real)
        # if we tried to linearly interpolate on Dh, we'd get rough values.
        # this function uses the width map to get exact values instead 
        width = width_map(ξ)
        return _rectangular_hydraulic_diameter(height, width)
    end
    diameter_map(ξ::AbstractArray) = diameter_map.(ξ)
    return RectangularTube(height, widths, geometry.ξ_geometric_knots,
                           geometry.Dh_geometric_knots, geometry.Pc_geometric_knots,
                           geometry.Ac_geometric_knots, geometry.g,
                           geometry.closedornot, geometry.N, width_map, diameter_map,
                           geometry.map_ξ_to_Pc, geometry.map_ξ_to_Ac,
                           geometry.map_ξ_to_ζ, geometry.map_ζ_to_ξ)
end

_tube_volume(tube::UniformTube) = tube.Ac * tube.L
_tube_volume(tube::VariableTube) = map_ξ_to_ζ(tube, last(tube.ξ_geometric_knots))

_tube_length(tube::UniformTube) = tube.L
_tube_length(tube::VariableTube) = last(tube.ξ_geometric_knots)

Dh(tube::UniformTube, ξ::Real) = tube.Dh
Pc(tube::UniformTube, ξ::Real) = tube.Pc
Ac(tube::UniformTube, ξ::Real) = tube.Ac
Dh(tube::VariableTube, ξ::Real) = tube.map_ξ_to_Dh(ξ)
# Width is piecewise linear; hydraulic diameter is nonlinear in width.
Dh(tube::RectangularTube, ξ::Real) =
    _rectangular_hydraulic_diameter(tube.H, tube.map_ξ_to_W(ξ))
Pc(tube::VariableTube, ξ::Real) = tube.map_ξ_to_Pc(ξ)
Ac(tube::VariableTube, ξ::Real) = tube.map_ξ_to_Ac(ξ)

map_ξ_to_ζ(tube::UniformTube, ξ::Real) = tube.Ac * ξ
map_ζ_to_ξ(tube::UniformTube, ζ::Real) = ζ / tube.Ac
map_ξ_to_ζ(tube::VariableTube, ξ::Real) = tube.map_ξ_to_ζ(ξ)
map_ζ_to_ξ(tube::VariableTube, ζ::Real) = tube.map_ζ_to_ξ(ζ)

for lookup in (:Dh, :Pc, :Ac, :map_ξ_to_ζ, :map_ζ_to_ξ)
    @eval $lookup(tube::Union{UniformTube,VariableTube}, positions::AbstractArray) =
        $lookup.(Ref(tube), positions)
end

# Retain existing geometry consumers while returning the tube's cached lookups.
construct_geometric_interpolations(tube::VariableTube) =
    (tube.map_ξ_to_Dh, tube.map_ξ_to_Pc, tube.map_ξ_to_Ac)
construct_geometric_interpolations(tube::UniformTube) =
    (ξ -> Dh(tube, ξ), ξ -> Pc(tube, ξ), ξ -> Ac(tube, ξ))
construct_exact_coordinate_maps(tube::VariableTube) =
    (tube.map_ξ_to_ζ, tube.map_ζ_to_ξ)
construct_exact_coordinate_maps(tube::UniformTube) =
    (ξ -> map_ξ_to_ζ(tube, ξ), ζ -> map_ζ_to_ξ(tube, ζ))

_tube_diameters(tube::Union{UniformTube,VariableTube}, positions) = Dh(tube, positions)
_tube_perimeters(tube::Union{UniformTube,VariableTube}, positions) = Pc(tube, positions)
_tube_areas(tube::Union{UniformTube,VariableTube}, positions) = Ac(tube, positions)

"""
    construct_exact_coordinate_maps(ξknots::AbstractVector, areas::AbstractVector)

Return `(map_ξ_to_ζ, map_ζ_to_ξ)` for `ζ = ∫_0^ξ A(s) ds`.
Used by the tube constructor; passing a tube instead returns its cached maps.
Both maps accept scalars or arrays within the tube. Knots must start at zero
and increase strictly, with positive areas.

One-point Gauss quadrature is exact for each linear
area segment, including partial segments, up to floating-point roundoff.

Use broadcasting into a preallocated array (`dest .= map_ξ_to_ζ.(src)`) to reuse output storage.
"""
function construct_exact_coordinate_maps(ξknots::AbstractVector, areas::AbstractVector)
    ξknots = collect(Float64, ξknots)
    areas = collect(Float64, areas)

    # io validation
    length(ξknots) == length(areas) >= 2 ||
        throw(ArgumentError("coordinate and area knots must have equal lengths of at least two"))
    all(isfinite, ξknots) && first(ξknots) == 0 && all(>(0), diff(ξknots)) ||
        throw(ArgumentError("coordinate knots must be finite, start at zero, and increase strictly"))
    all(a -> isfinite(a) && a > 0, areas) ||
        throw(ArgumentError("area knots must be finite and positive"))

    widths = diff(ξknots)
    slopes = diff(areas) ./ widths

    # Gauss node 0 and weight 2 on [-1, 1], mapped to each segment.
    ζknots = [0.0; cumsum(widths .* (areas[1:end-1] ./ 2 .+ areas[2:end] ./ 2))]
    halfslopes = slopes ./ 2
    squared_areas = areas .^ 2
    inverse_volumes = 1 ./ diff(ζknots)
    nsegments = length(slopes)
    ξmax = last(ξknots)
    ζmax = last(ζknots)

    @inline function map_ξ_to_ζ(ξ::Real)
        0 <= ξ <= ξmax ||
            throw(DomainError(ξ, "length coordinate is outside the tube"))
        i = min(searchsortedlast(ξknots, ξ), nsegments)
        @inbounds begin
            s = ξ - ξknots[i]
            return ζknots[i] + s * (areas[i] + halfslopes[i] * s)
        end
    end

    @inline function map_ζ_to_ξ(ζ::Real)
        0 <= ζ <= ζmax ||
            throw(DomainError(ζ, "volume coordinate is outside the tube"))
        i = min(searchsortedlast(ζknots, ζ), nsegments)
        @inbounds begin
            Δζ = ζ - ζknots[i]
            # This equals Aᵢ² + 2mᵢΔζ, avoiding subtraction for decreasing area.
            fraction = Δζ * inverse_volumes[i]
            area_squared = (1 - fraction) * squared_areas[i] + fraction * squared_areas[i+1]
            s = 2Δζ / (areas[i] + sqrt(area_squared))
            return ξknots[i] + s
        end
    end

    map_ξ_to_ζ(ξ::AbstractArray) = map_ξ_to_ζ.(ξ)
    map_ζ_to_ξ(ζ::AbstractArray) = map_ζ_to_ξ.(ζ)
    return map_ξ_to_ζ, map_ζ_to_ξ
end
