# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# The columns in the papers are stored as rows of successive stage weights.
const RK4 = (rows=[Rational{Int}[],[1//2],[0//1,1//2],[0//1,0//1,1//1]],
             high=[1//6,1//3,1//3,1//6],low=Rational{Int}[])
# Dormand & Prince (1980), Table 4, RK5(4)6M.
const DP6 = (rows=[Rational{Int}[],[1//5],[3//40,9//40],[3//10,-9//10,6//5],
                   [226//729,-25//27,880//729,55//729],
                   [-181//270,5//2,-266//297,-91//27,189//55]],
             high=[19//216,0//1,1000//2079,-125//216,81//88,5//56],
             low=[31//540,0//1,190//297,-145//108,351//220,1//20])
# Cash & Karp (1990), (5), orders five and four.
const CK = (rows=[Rational{Int}[],[1//5],[3//40,9//40],[3//10,-9//10,6//5],
                  [-11//54,5//2,-70//27,35//27],
                  [1631//55296,175//512,575//13824,44275//110592,253//4096]],
            high=[37//378,0//1,250//621,125//594,0//1,512//1771],
            low=[2825//27648,0//1,18575//48384,13525//55296,277//14336,1//4])
function tableau(method)
    method in (:rk4,:lawson4) && return RK4
    method in (:dp6,:lawson_dp6) && return DP6
    method in (:ck,:lawson_ck) && return CK
    throw(ArgumentError("unknown time integrator :$method; expected one of (:rk4, :dp6, :ck, :lawson4, :lawson_dp6, :lawson_ck)"))
end

"""
    linear(p, y, dt::Real)

Propagate the linear gravity-wave system over a finite signed time `dt`.
The linear part of [Zakharov (1968)](@cite:Zakharov1968) uses the grid
depth and leaves the mean elevation fixed. The potential mean follows
`ψ̂₀(t) = ψ̂₀(0) - g t η̂₀`, including at zero frequency. The result is a
new spectral state. An unrepresentable time raises `ArgumentError` and
a nonfinite phase or propagated state raises `StageFailure`.

```jldoctest
julia> using ClamondGrue

julia> g = Grid(16); fields(g,linear(g,state(g,0.25,0),2)).psi[1] ≈ -0.5
true
```
"""
function linear(grid::Grid{D,T},y::State,dt) where {D,T}
    check_state(grid,y)
    τ = scalar(T,dt,"dt")
    a,b = similar(y.eta),similar(y.psi)
    small = cbrt(eps(T))
    for i in eachindex(a)
        G = grid.G[i]
        square = grid.g*G
        ω = isfinite(square) && !iszero(square) ? sqrt(square) : sqrt(grid.g)*sqrt(G)
        θ = τ*ω
        isfinite(θ) || throw(StageFailure("linear phase exceeds the range of $T"))
        sn,c = sincos(θ)
        s = iszero(ω) ? τ : abs(θ) < small ? τ*(1-θ^2/6+θ^4/120) : sn/ω
        a[i] = c*y.eta[i] + (G*s)*y.psi[i]
        b[i] = c*y.psi[i] - (grid.g*s)*y.eta[i]
    end
    all(isfinite,a) && all(isfinite,b) || throw(StageFailure("nonfinite linear propagation"))
    State(a,b)
end

function combine(y,dt,weights,stages)
    a,b = copy(y.eta),copy(y.psi)
    for j in eachindex(weights)
        iszero(weights[j]) && continue
        axpy!(dt*typeof(dt)(weights[j]),stages[j].eta,a)
        axpy!(dt*typeof(dt)(weights[j]),stages[j].psi,b)
    end
    State(a,b)
end

"""
    timestep(p, y, dt::Real; method=:lawson_dp6, embedded=false, kwargs...)

Take one signed time step and return a new spectral state.
The plain methods are `:rk4`, `:dp6` and `:ck`. Their counterparts
`:lawson4`, `:lawson_dp6` and `:lawson_ck` apply the integrating factor of
[Lawson (1967)](@cite:Lawson1967). Each stage accepts the boundary and
projection keywords of `normal`.

The classical four-stage formula is Kutta's method in Table II.1.2 of
[Hairer et al. (1993)](@cite:Hairer1993a). The six-stage pairs are
RK5(4)6M of [Dormand and Prince (1980)](@cite:Dormand1980) and the
formula of [Cash and Karp (1990)](@cite:Cash1990). For these pairs
`embedded=true` returns `(high, low)` of orders five and four. Asking
for an embedded estimate with a four-stage method raises `ArgumentError`.

```jldoctest
julia> using ClamondGrue

julia> g = Grid(16); iszero(timestep(g,state(g,0,0),0.01).eta[1])
true
```
"""
function timestep(grid::Grid{D,T},y::State,dt;method=:lawson_dp6,embedded=false,_calls=nothing,kwargs...) where {D,T}
    dt = scalar(T,dt,"dt")
    embedded isa Bool || throw(ArgumentError("embedded must be a Boolean"))
    tab = tableau(method)
    embedded && isempty(tab.low) &&
        throw(ArgumentError("method = :$method has no embedded pair; use :dp6, :ck, :lawson_dp6, or :lawson_ck"))
    lawson = method in (:lawson4,:lawson_dp6,:lawson_ck)
    stages = typeof(y)[]
    for row in tab.rows
        t = T(sum(row))*dt
        z = isempty(row) ? y : combine(y,dt,row,stages)
        v = lawson && !iszero(t) ? linear(grid,z,t) : z
        isnothing(_calls) || (_calls[] += 1)
        f = rates(grid,v,lawson;kwargs...)
        push!(stages,lawson && !iszero(t) ? linear(grid,f,-t) : f)
    end
    function finish(weights)
        z = combine(y,dt,weights,stages)
        w = lawson ? linear(grid,z,dt) : z
        check_surface(grid,w)
        w
    end
    high = finish(tab.high)
    embedded ? (high,finish(tab.low)) : high
end

# RMS per field by Parseval, excluding the dynamically irrelevant potential constant.
function error_ratio(y,high,low,rtol,atol)
    result = zero(rtol)
    for field in (:eta,:psi)
        a,b,c = map(z->getproperty(z,field),(y,high,low))
        first = field==:psi ? 2 : 1
        i = first:length(a)
        scale = atol + rtol*(max(norm(view(a,i)),norm(view(b,i)))/length(a))
        isfinite(scale) || throw(StageFailure("nonfinite error scale"))
        result = max(result,(norm(view(b,i) .- view(c,i))/length(a))/scale)
    end
    result
end

"""
    advance(p, y, duration::Real;
            dt, method=:lawson_dp6, rtol=nothing, atol=1e-13,
            dtmax=Inf, maxsteps=100000, kwargs...)

Evolve the state over a finite signed duration without changing its arrays.
A negative duration integrates backwards. Supply a positive step magnitude
`dt` and optionally an upper bound `dtmax`. The final trial is shortened to
reach the endpoint. The method symbols are those of `timestep`. The solve
accepts the boundary and projection keywords of `normal`.

Omit `rtol` for fixed steps. A positive `rtol` selects an embedded pair
and controls the root mean square error of each field with absolute floor
`atol`. The potential mean is excluded from this estimate. The proportional
and integral controller described by [Hairer and Wanner (1996)](@cite:Hairer1996)
uses the exponents of [Clamond et al. (2007)](@cite:Clamond2007) with a
safety factor of 0.9 and limited growth. A failed intermediate stage halves
the trial step. Initial failures propagate immediately.

The result `(; state, accepted, rejected, largest, evaluations, retries)`
contains the final state, step counts, largest accepted step magnitude,
number of rate calls and number of retries due to failed stages.
The budget `maxsteps` counts both accepted and rejected trials. Exhaustion
raises an error. Invalid options raise `ArgumentError` even at zero duration.

```jldoctest
julia> using ClamondGrue

julia> g = Grid(16); advance(g,state(g,0,0),0.1; dt=0.05).accepted == 2
true
```
"""
function advance(grid::Grid{D,T},y::State,duration;dt,method=:lawson_dp6,rtol=nothing,
                 atol=1//10^13,dtmax=Inf,maxsteps=100000,projection=:padded,kwargs...) where {D,T}
    duration = scalar(T,duration,"duration")
    dt = positive(T,dt,"dt")
    dtmax = positive(T,dtmax,"dtmax";infinite=true)
    maxsteps = count_arg(maxsteps,"maxsteps",1)
    atol = positive(T,atol,"atol")
    check_surface(grid,y)
    check_projection(grid,projection)
    opts = flux_options(grid;kwargs...)
    tab = tableau(method)
    adaptive = !isnothing(rtol)
    if adaptive
        !isempty(tab.low) || throw(ArgumentError("adaptive rtol = $rtol requires an embedded pair (:dp6, :ck, :lawson_dp6, or :lawson_ck), got :$method"))
        rtol = positive(T,rtol,"rtol")
    end
    t,stop = zero(T),abs(duration)
    h = min(dt,dtmax)
    last = one(T)
    safety = T(9)/10
    # The end tolerance cannot swallow a sizeable fraction of a tiny interval.
    slack = min(8eps(stop),stop/1024)
    accepted = rejected = retries = 0
    calls = Ref(0)
    largest = zero(T)
    iszero(stop) && (y=copy(y))
    while t<stop
        accepted+rejected < maxsteps ||
            error("time-step budget exhausted at t = $t / $stop after $accepted accepted and $rejected rejected steps (maxsteps = $maxsteps)")
        # Anchor fixed steps to the original time. Avoid a spurious tiny
        # final step when the requested duration is a whole number of steps.
        whole = !adaptive && stop >= h && (accepted+1)*h-stop <= slack
        trial = whole ? h : min(h,stop-t)
        t+trial>t || error("time-step underflow at t = $t / $stop with trial step $trial")
        first = calls[]
        result = try
            timestep(grid,y,copysign(trial,duration);method,embedded=adaptive,_calls=calls,projection,opts...)
        catch e
            # The first stage is independent of h. A failure there cannot be
            # repaired by halving the step. Never hide a programming error.
            adaptive && calls[]>first+1 &&
                (e isa DomainError || e isa FluxFailure || e isa StageFailure) || rethrow()
            h = trial/2
            last = one(T)
            retries += 1
            rejected += 1
            continue
        end
        if adaptive
            high,low = result
            err = error_ratio(y,high,low,rtol,atol)
            if !isfinite(err)
                h = trial/2
                last = one(T)
                rejected += 1
                continue
            end
            # PI exponents of Clamond, Fructus & Grue (2007), with safety and growth limits.
            factor = safety*max(err,T(1)/10^16)^(-T(7)/50)*last^(T(2)/25)
            if err>1
                h = trial*clamp(safety*err^(-T(1)/5),T(1)/10,safety)
                last = one(T)
                rejected += 1
                continue
            end
            last = max(err,T(1)/10000)
            h = min(dtmax,trial*clamp(factor,T(1)/5,T(4)))
            y = high
        else
            y = result
        end
        t = whole ? (accepted+1)*h : t+trial
        stop-t <= slack && (t=stop)
        largest = max(largest,trial)
        accepted += 1
    end
    (; state=y,accepted,rejected,largest,evaluations=calls[],retries)
end
