# Run with julia --project benchmark/film_dynamics.jl
using OscillatingHeatPipe, Statistics, Printf
const OHP = OscillatingHeatPipe

function film_inputs(n, mixed)
    # Cases 1–4 evaporate. Case 5 condenses at both tips.
    cases = mixed ? mod1.(1:n, 5) : ones(Int, n)
    ρ, Ac = 1000.0, 1e-6
    area = fill(Ac, n)
    al, ar = fill(4e-8,n), fill(3e-8,n)
    dl, dr = fill(2e-8,n), fill(1e-8,n)
    bl, br = fill(0.001,n), fill(-0.001,n)
    vl, vr = Ac .* bl ./ (Ac .- dl), Ac .* br ./ (Ac .- dr)
    L = fill(0.02,n)
    l = [c == 5 ? 0.01 : c in (2,4) ? 0.0001 : 0.005 for c in cases]
    r = [c == 5 ? 0.01 : c in (3,4) ? 0.0001 : 0.006 for c in cases]
    ml = ifelse.(cases .== 5, -1e-7, 1e-7)
    mr = 0.8 .* ml
    pl, pr = max.(ml,0), max.(mr,0)
    nl, nr = min.(ml,0), min.(mr,0)
    ep, em, lf, gap = 0.15, 0.3, 0.00015, 0.0005
    old = (ρ,Ac,ml,mr,pl,nl,ep,em,vl,pr,nr,vr,dl,dr,L,l,r,lf,gap,bl,br,al,ar)
    new = (ρ,ml,pl,nl,vl,area,dl,al,l,mr,pr,nr,vr,area,dr,ar,r,L,ep,em,lf,gap)
    left = -(pl .* ep .+ nl .* em) ./ (ρ .* al) .- vl
    right = -(pr .* ep .+ nr .* em) ./ (ρ .* ar) .+ vr
    @assert OHP.vapor_case(L,l,r,left,right,vl,vr,lf,gap) == cases
    return old, new
end

function batch(args, reps)
    start = time_ns()
    for _ in 1:reps
        OHP.film_dynamics(args...)
    end
    return (time_ns() - start) / reps / 1000
end

function compare(n, mixed)
    old, new = film_inputs(n,mixed)
    a, b = OHP.film_dynamics(old...), OHP.film_dynamics(new...)
    @assert all(isapprox(vec(x),vec(y); rtol=1e-11,atol=1e-15) for (x,y) in zip(a,b))
    reps = clamp(10000 ÷ n, 10, 500)
    batch(old, reps)
    batch(new, reps)
    bytes_old = @allocated OHP.film_dynamics(old...)
    bytes_new = @allocated OHP.film_dynamics(new...)
    t = zeros(21,2)
    GC.gc()
    for i in axes(t,1)
        for j in (isodd(i) ? (1,2) : (2,1))
            t[i,j] = j == 1 ? batch(old,reps) : batch(new,reps)
        end
    end
    x,y = median(t,dims=1)
    @printf("%6d %6s %10.2f %10.2f %8.2f %10d %10d\n", n, mixed ? "mixed" : "free", x,y,x/y,bytes_old,bytes_new)
end

println("Julia ", VERSION, " on ", Sys.CPU_NAME)
println("     n  cases     old μs     new μs  speedup  old bytes  new bytes")
for n in (5,30,100,300,1000), mixed in (false,true)
    compare(n,mixed)
end
