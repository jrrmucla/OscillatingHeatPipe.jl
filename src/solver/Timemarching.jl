import ConstrainedSystems: init, solve

export ODE_adiabatic,ODE_innertube,ODE_steadyfilm,timemarching!

"""
    ODE_innertube(u,p,t) -> dudt::Vector{Float64}

The ODE function for the tube system, to be used in `ODEProblem`.

`p` is used as the input for the dynamicsmodel and liquidmodel to get the current system state. Needs to be updated
    everytime this function is called. When called by the ODE solver, `p` is not updated automatically when `u` is 
    changed, this can be because of callbacks or substeps of the ODE solver.
getcurrentsys_nowall! is used to update the system state from `u` and `p`, without updating wall temperature.

See also [`dynamicsmodel`](@ref)
"""
function ODE_innertube(state_vector::Vector{Float64},php_system::UniformPhpSystem,time::Float64)

    sys_init = php_system

    index_dynamics_end = findfirst(x->abs(x+1e10) <= 10^(-1), state_vector)

    # These updated don't have wall temperature updated yet so getcurrentsys_nowall! can be used.
    newsys = getcurrentsys_nowall!(state_vector,sys_init)

    dynamicsdu = dynamicsmodel(state_vector[1:index_dynamics_end-1],newsys)

    liquiddu = duliquidθtovec(liquidmodel(newsys))

    du = [dynamicsdu;liquiddu]
    
    return du
end

"""
    temperature_linesource(integrator_plate::ODEIntegrator)

Get the temperature distribution on the plate from the plate integrator, to be used as wall temperature boundary condition for the tube system.
"""
function temperature_linesource(integrator_plate::ODEIntegrator)

    T = ComputationalHeatTransfer.temperature(integrator_plate)
    ohp_E = integrator_plate.p.extra_cache.fcache[end].region_cache.cache.E;
    ohp_E*T
end

"""
    timemarching!(integrator_tubez::ODEIntegrator,integrator_plate::ODEIntegrator,tstep::Float64)

Perform one time step of size `tstep` for both the tube and plate integrators, exchanging information between them.
This is a Jacobi style weakly coupled alternate time marching (exchange info at the same time after each step)
"""
function timemarching!(integrator_tube::ODEIntegrator,integrator_plate::ODEIntegrator,tstep::Float64; force_sequential::Bool=false)

    # initial exchange info at t=0
    if isapprox(integrator_tube.t,0.0)
        exchangepinfo!(integrator_tube,integrator_plate) # initial exchange info
        println("Initial exchange info done.")
    end

    # CONDITIONAL EXECUTION SWITCH
    if force_sequential
        # Single-threaded execution (RUN SEQUENTIALLY)
        # This acts as your reference control run
        step!(integrator_tube, tstep, true)
        step!(integrator_plate, tstep, true)
    else
        # Multi-threaded execution (RUN PARALLEL)
        # use two threads to step the two integrators together
        @sync begin
            Threads.@spawn step!(integrator_tube,tstep,true);
            Threads.@spawn step!(integrator_plate,tstep,true);
        end

    end    

    # exchange info after stepping at each time step
    exchangepinfo!(integrator_tube,integrator_plate)

    integrator_tube,integrator_plate
end

function init(u_tube::Vector{Float64},tspan::Tuple{Any, Any},sys_tube::UniformPhpSystem,kwargs...)
    
    cb_boiling =  DiscreteCallback(boiling_condition,boiling_affect!)
    cb_liquidmerging =  DiscreteCallback(merging_condition,merging_affect!)
    cb_vapormerging = DiscreteCallback(vaporMergingCondition,vaporMergingAffect!)
    cb_fixdx =  DiscreteCallback(fixdx_condition,fixdx_affect!)
    cb_slugbc = DiscreteCallback(slugbc_condition,slugbc_affect!)
    cb_despanning = DiscreteCallback(despanning_condition, despanning_affect!)
    cbst = CallbackSet(cb_fixdx,cb_boiling,cb_vapormerging,cb_liquidmerging,cb_despanning,cb_slugbc);

    prob = ODEProblem(ODE_innertube, u_tube, tspan, sys_tube,kwargs...) # construct integrator_tube problem
    return init(prob, alg=RK4(),dt=1e-3,save_on=false, callback=cbst,maxiters=1e10,kwargs...)
end

function exchangepinfo!(integrator_tube::ODEIntegrator,integrator_plate::ODEIntegrator)

    # update interpolated wall temperature to tube system
    # currentsys.wall.θarray = temperature_linesource(integrator_plate)
    integrator_tube.p.wall.θarray = temperature_linesource(integrator_plate)
    # update the system of integrator_tube.p from the latest integrator_tube.u, without updating wall temperature
    currentsys = getcurrentsys_nowall!(integrator_tube.u,integrator_tube.p)


    # update heat flux to plate system
    qtmp = sys_to_heatflux(currentsys)
    integrator_plate.p.phys_params["ohp_flux"] = -qtmp # q' source per length
    
    integrator_tube,integrator_plate
end

"""
    ODE_adiabatic(u, sys::VariablePhpSystem, t)

Integrate the closed-loop mechanical and film state with no phase change.
Vapor mass and the prescribed pressure remain fixed. No thermal state is required.
"""
function ODE_adiabatic(u, sys::VariablePhpSystem, t)
    length(u) == 8 * length(sys.liquid.Q_B) ||
        throw(ArgumentError("Expected eight dynamics blocks for a closed tube"))
    _update_mechanical_state!(u, sys)
    return dynamicsmodel(u, sys)
end
