using Plots

# Insert both interfaces into the polygon so the liquid tracks the solution
# continuously even on straight sections with widely spaced geometry knots.
function channel_shape(g, left, right)
    s = [left; filter(x -> left < x < right, g.s); right]
    function edge(ξ, side)
        x, y, nx, ny = g.point(ξ)
        offset = side * g.tube.map_ξ_to_W(ξ) / 2
        return (1000(x + nx * offset), 1000(y + ny * offset))
    end
    points = [edge.(s, 1); edge.(reverse(s), -1)]
    return Shape(first.(points), last.(points))
end

function utube_animation(sol, g)
    left = OHP.map_ζ_to_ξ.(Ref(g.tube), sol[1, :])
    right = OHP.map_ζ_to_ξ.(Ref(g.tube), sol[2, :])
    equilibrium = OHP.map_ζ_to_ξ(g.tube, g.left)
    height = 1000 .* (equilibrium .- left)
    # Bubble end sits on the left leg, bubble start on the right. Convert m³ to μL.
    left_film = 1e9 .* sol[6,:] .* sol[8,:]
    right_film = 1e9 .* sol[5,:] .* sol[7,:]
    film_limit = 1.2 * max(maximum(left_film), maximum(right_film))
    channel = channel_shape(g, 0.0, g.L)
    ink, blue, accent = "#19334B", "#007DB8", "#CE542A"
    return @animate for i in eachindex(sol.t)
        loop = plot(channel; fillcolor="#E1ECF0", linecolor=ink, linewidth=1,
                    aspect_ratio=:equal, axis=false, grid=false, legend=false,
                    xlims=(-31,31), ylims=(-20,120), title="Closed U-tube")
        plot!(loop, channel_shape(g, left[i], right[i]); fillcolor=blue,
              linecolor=blue, linewidth=0.7)
        plot!(loop, [-24,-6], fill(1000(g.leg - equilibrium), 2); color=ink, alpha=0.5, linestyle=:dash)
        plot!(loop, [0,0], [91,74]; arrow=true, color=ink, linewidth=1.5)
        annotate!(loop, 0, 96, text("g", 11, ink))
        annotate!(loop, 0, 6, text("Liquid", 10, blue))
        annotate!(loop, 0, 107, text("Vapor", 10, ink))
        scatter!(loop, [-15,15], [1000(g.leg - left[i]), 1000(right[i] - g.half)];
                 color=accent, markersize=3, markerstrokewidth=0)
        trace = plot(sol.t[1:i], height[1:i]; color=blue, linewidth=2, legend=false,
                     xlims=(0, last(sol.t)), ylims=(-17,17), yticks=-15:5:15,
                     ylabel="Displacement (mm)",
                     title="Left liquid level", framestyle=:box, gridalpha=0.12)
        hline!(trace, [0]; color=ink, linestyle=:dash, alpha=0.45)
        scatter!(trace, [sol.t[i]], [height[i]]; color=accent, markerstrokewidth=0)
        films = plot(sol.t[1:i], left_film[1:i]; label="Left leg", color=blue,
                     linewidth=2, xlims=(0,last(sol.t)), ylims=(0,film_limit),
                     ylabel="Volume (μL)", xlabel="Time (s)", title="Liquid in films",
                     legend=:topright, framestyle=:box, gridalpha=0.12)
        plot!(films, sol.t[1:i], right_film[1:i]; label="Right leg", color=accent, linewidth=2)
        layout = @layout [a{0.32w} [b; c]]
        plot(loop, trace, films; layout, size=(940,620),
             titlefontcolor=ink, margin=6 * Plots.mm)
    end
end
