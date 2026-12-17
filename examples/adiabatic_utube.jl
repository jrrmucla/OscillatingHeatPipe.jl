# Run from the repository root with julia --project examples/adiabatic_utube.jl
using OrdinaryDiffEqLowOrderRK: ODEProblem, RK4, solve
include("helpers/adiabatic_utube.jl")
include("helpers/utube_plot.jl")

# Release a single slug from rest with its left meniscus 15 mm above equilibrium.
(; sys, geometry, u0) = adiabatic_utube(displacement=0.015, viscosity=1e-4)
problem = ODEProblem(ODE_adiabatic, u0, (0.0, 4.0), sys)
solution = solve(problem, RK4(); dt=1e-4, adaptive=false, saveat=1/30)

animation = utube_animation(solution, geometry)
gif(animation, joinpath(@__DIR__, "adiabatic_utube.gif"); fps=30)
