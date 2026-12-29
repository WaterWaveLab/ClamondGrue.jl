# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    ClamondGrueProblem(grid::Grid; kwargs...)
    ClamondGrueProblem(domain::WaterWaveBase.PeriodicBoxDomain; pad=2, kwargs...)
    ClamondGrueProblem(n; depth=Inf, gravity=1, density=1, pad=2, kwargs...)

Pair a periodic domain with a solver grid and reusable numerical choices.
Give `length` on a line or `lengths` on a plane. The keyword `g` is an
alias for `gravity`. The stored options include those of `normal` and
an optional time method. Explicit call keywords override these defaults.
Three substitutions are the default for both the method of
[Clamond and Grue (2001)](@cite:Clamond2001) and the plane method of
[Fructus et al. (2005)](@cite:Fructus2005). Set `tol` to require convergence.

Use `advance` for a new state or `WaterWaveBase.evolve!` to modify the
supplied arrays. Shared evolution defaults to `WaveTimeSteppers.LawsonDP54()`.
A stored method object applies to shared evolution only. A method symbol
also selects the corresponding tableau for `advance` and `timestep`.
At finite depth a fixed step that reaches the bed raises `DomainError`
and leaves the last wet state intact. Adaptive evolution retries the
trial with a shorter step before calling the observer.

WaterWaveBase measures domain integrals with the specified density.
The function `invariants` reports averages at unit density. Kinetic and
potential energy exchange during a wave cycle. Use their sum to monitor
energy conservation.

```jldoctest
julia> using ClamondGrue

julia> p = ClamondGrueProblem(16; depth=2, kernel=:cached, tol=1e-12);

julia> normal(p,state(p,0,cos)).flux[1] ≈ tanh(2)
true
```
"""
struct ClamondGrueProblem{D,T<:AbstractFloat,G<:Grid{D,T},O<:NamedTuple} <: WaterWaveBase.AbstractWaveProblem{D,T}
    box::WaterWaveBase.PeriodicBoxDomain{D,T}
    grid::G
    options::O
end

const SurfaceProblem = Union{Grid,ClamondGrueProblem}
get_grid(g::Grid) = g
get_grid(p::ClamondGrueProblem) = p.grid
get_options(::Grid) = NamedTuple()
get_options(p::ClamondGrueProblem) = p.options
without_method(;method=nothing,kw...) = (;kw...)
spatial_options(p) = without_method(;get_options(p)...)

WaterWaveBase.domain(g::Grid{D,T}) where {D,T} =
    WaterWaveBase.PeriodicBoxDomain{D,T}(g.lengths,g.n,g.depth,g.g,g.density)
WaterWaveBase.domain(p::ClamondGrueProblem) = p.box

function ClamondGrueProblem(g::Grid;projection=:padded,method=nothing,kwargs...)
    check_projection(g,projection)
    if method isa Symbol
        tableau(method)
    elseif !isnothing(method) && !(method isa Union{WaveTimeSteppers.TimeMethod,WaveTimeSteppers.Relaxation})
        throw(ArgumentError("method must be a time method or an integration symbol"))
    end
    options = (;flux_options(g;kwargs...)...,projection,method)
    ClamondGrueProblem(WaterWaveBase.domain(g),g,options)
end
ClamondGrueProblem(d::WaterWaveBase.PeriodicBoxDomain;pad=2,kwargs...) =
    ClamondGrueProblem(Grid(d;pad);kwargs...)
function ClamondGrueProblem(n::Union{Integer,Tuple};length=nothing,lengths=nothing,depth=Inf,
                            gravity=1,g=nothing,density=1,pad=2,kwargs...)
    !isnothing(length) && !isnothing(lengths) && throw(ArgumentError("give length or lengths"))
    dims = n isa Integer ? (n,) : n
    L = isnothing(length) ? lengths : (length,)
    grid = Grid(dims;lengths=L,depth,g=something(g,gravity),density,pad)
    ClamondGrueProblem(grid;kwargs...)
end

nodes(p::ClamondGrueProblem) = nodes(p.grid)
state(p::ClamondGrueProblem,eta,psi) = state(p.grid,eta,psi)
fields(p::ClamondGrueProblem,y) = fields(p.grid,y)
normal(p::ClamondGrueProblem,y;kw...) = normal(p.grid,y;spatial_options(p)...,kw...)
velocity(p::ClamondGrueProblem,y;kw...) = velocity(p.grid,y;spatial_options(p)...,kw...)
rhs(p::ClamondGrueProblem,y;kw...) = rhs(p.grid,y;spatial_options(p)...,kw...)
invariants(p::ClamondGrueProblem,y;kw...) = invariants(p.grid,y;spatial_options(p)...,kw...)
diagnose(p::ClamondGrueProblem,y;kw...) = diagnose(p.grid,y;spatial_options(p)...,kw...)
linear(p::ClamondGrueProblem,y,dt) = linear(p.grid,y,dt)
legacy_method(p) = p.options.method isa Symbol ? p.options.method : :lawson_dp6
timestep(p::ClamondGrueProblem,y,dt;method=legacy_method(p),kw...) =
    timestep(p.grid,y,dt;method,spatial_options(p)...,kw...)
advance(p::ClamondGrueProblem,y,t;method=legacy_method(p),kw...) =
    advance(p.grid,y,t;method,spatial_options(p)...,kw...)

WaveTimeSteppers.components(y::State) = (y.eta,y.psi)
Base.similar(y::State) = State(similar(y.eta),similar(y.psi))
Base.copy(y::State) = State(copy(y.eta),copy(y.psi))
function Base.copyto!(dest::State,src::State)
    axes(dest.eta)==axes(src.eta) && axes(dest.psi)==axes(src.psi) ||
        throw(DimensionMismatch("the two states must have matching axes"))
    copyto!(dest.eta,src.eta)
    copyto!(dest.psi,src.psi)
    dest
end
Base.:(==)(x::State,y::State) = x.eta==y.eta && x.psi==y.psi
Base.isapprox(x::State,y::State;kw...) =
    isapprox(x.eta,y.eta;kw...) && isapprox(x.psi,y.psi;kw...)


WaterWaveBase.bathymetry(p::SurfaceProblem,coords...) = get_grid(p).depth
WaterWaveBase.surface_representation(::SurfaceProblem) = WaterWaveBase.GraphSurface()
WaterWaveBase.surface_nodes(p::SurfaceProblem) = nodes(p)
function WaterWaveBase.surface_nodes(p::SurfaceProblem,y::State)
    g = get_grid(p)
    eta = WaterWaveBase.surface_elevation(p,y)
    length(g.n)==1 && return (nodes(g),eta)
    x,v = nodes(g)
    (repeat(x,1,g.n[2]),repeat(v,g.n[1],1),eta)
end
WaterWaveBase.surface_elevation(p::SurfaceProblem,y::State) = fields(p,y).eta
WaterWaveBase.surface_potential(p::SurfaceProblem,y::State) = fields(p,y).psi
WaterWaveBase.dirichlet_neumann(p::SurfaceProblem,y::State;kwargs...) =
    normal(p,y;kwargs...,projection=:padded).flux
function WaterWaveBase.normal_velocity(p::SurfaceProblem,y::State;kwargs...)
    grid = get_grid(p)
    V = WaterWaveBase.dirichlet_neumann(p,y;kwargs...)
    s = map(k->sample(grid,im .* k .* y.eta),grid.k)
    V ./ sqrt.(1 .+ inner(s,s))
end

# The legacy invariants are averages at unit density. WaterWaveBase uses
# domain integrals, per unit transverse width on a line.
function WaterWaveBase.excess_volume(p::SurfaceProblem,y::State)
    g = get_grid(p)
    check_state(g,y)
    prod(g.lengths)*mean_level(y)
end
function WaterWaveBase.volume(p::SurfaceProblem,y::State)
    g = get_grid(p)
    check_state(g,y)
    isinf(g.depth) ? g.depth : prod(g.lengths)*(g.depth+mean_level(y))
end
function impulse(g,psi,s)
    weight = -g.density*prod(g.lengths)
    values = map(d->weight*(dot(psi,d)/length(psi)),s)
    length(values)==1 ? only(values) : values
end
function WaterWaveBase.momentum(p::SurfaceProblem,y::State)
    g = get_grid(p)
    check_state(g,y)
    impulse(g,physical(g,remove_dc(y.psi)),gradient(g,y.eta))
end

# Reuse the same physical trace and flux for impulse and kinetic energy.
# A potential-energy query alone needs no integral solve.
function energy_terms(p,y,potential_only=false;kwargs...)
    g = get_grid(p)
    z = potential_only ? nothing : surface(g,y;spatial_options(p)...,kwargs...,projection=:padded)
    eta = potential_only ? check_surface(g,y) : z.eta
    weight = g.density*prod(g.lengths)
    potential = weight*g.g*(dot(eta,eta)/length(eta))/2
    potential_only && return (;potential)
    psi = physical(g,remove_dc(y.psi))
    kinetic = weight*(dot(psi,z.V)/length(psi))/2
    (;potential,kinetic,energy=kinetic+potential,psi,slopes=z.s)
end

function WaterWaveBase.conserved_quantities(p::SurfaceProblem,y::State;kwargs...)
    g = get_grid(p)
    e = energy_terms(p,y;kwargs...)
    A = prod(g.lengths)
    b = mean_level(y)
    values = (;excess_volume=A*b, momentum=impulse(g,e.psi,e.slopes), e.energy)
    isinf(g.depth) ? values : (;volume=A*(g.depth+b),values...)
end
WaterWaveBase.potential_energy(p::SurfaceProblem,y::State) =
    energy_terms(p,y,true).potential
WaterWaveBase.kinetic_energy(p::SurfaceProblem,y::State;kw...) =
    energy_terms(p,y;kw...).kinetic
WaterWaveBase.energy(p::SurfaceProblem,y::State;kw...) =
    energy_terms(p,y;kw...).energy
WaterWaveBase.diagnostics(p::SurfaceProblem,y::State;kw...) = diagnose(p,y;kw...)
WaterWaveBase.residual(p::SurfaceProblem,y::State;kw...) = rhs(p,y;kw...)
WaterWaveBase.capabilities(p::SurfaceProblem) = WaterWaveBase.SolverCapabilities(
    horizontal_dimension=length(get_grid(p).n),domain_type=WaterWaveBase.PeriodicBoxDomain,
    surface=WaterWaveBase.GraphSurface(),arbitrary_precision=true,time_reversible=true,
    conserves_energy=true,conserves_momentum=true)

function WaterWaveBase.reverse_flow!(y::State,p::SurfaceProblem)
    check_state(get_grid(p),y)
    pointer(y.eta)==pointer(y.psi) && throw(ArgumentError("state fields must use separate storage"))
    y.psi .*= -1
    y
end

function WaterWaveBase.time_reversal_check(y::State,p::SurfaceProblem,duration;kwargs...)
    g = get_grid(p)
    t = positive(eltype(g.K),duration,"duration")
    haskey(kwargs,:stop_after) && throw(ArgumentError("a reversal check requires two complete runs, omit stop_after"))
    z = copy(y)
    for _ in 1:2
        run = WaterWaveBase.evolve!(z,p,t;kwargs...)
        start = oftype(run.time,get(kwargs,:start_time,0))
        run.time == start + oftype(run.time,t) ||
            throw(ErrorException("reversal leg stopped at $(run.time) before completing duration $t"))
        WaterWaveBase.reverse_flow!(z,p)
    end
    max(maximum(abs,sample(g,z.eta .- y.eta)),
        maximum(abs,sample(g,remove_dc(z.psi .- y.psi))))
end

# The periodic pullback f(x-s) has the negative Fourier phase. Reflection
# reverses just the selected index of each scalar field.
function WaterWaveBase.symmetries(p::SurfaceProblem)
    D = length(get_grid(p).n)
    shifts = D==1 ? (WaterWaveBase.Translation1D(),) : (WaterWaveBase.Translation2D(),)
    reflections = ntuple(i->WaterWaveBase.SpatialReflection(i),D)
    combined = Tuple(WaterWaveBase.ShiftReflect(i,j) for i in 1:D for j in 1:D)
    (shifts...,reflections...,combined...,WaterWaveBase.TimeReversal())
end

function axis_index(g,d)
    d in eachindex(g.n) || throw(ArgumentError("axis $d is outside the horizontal domain"))
    d
end
function translate(g,y,shifts)
    check_state(g,y)
    T = eltype(g.K)
    s = map((v,L)->rem(scalar(T,v,"translation"),L),shifts,g.lengths)
    phase = cis.(-inner(g.k,s))
    State(phase .* y.eta,phase .* y.psi)
end
function WaterWaveBase.apply_symmetry(p::SurfaceProblem,s::WaterWaveBase.Translation1D,y::State,t)
    g = get_grid(p)
    d = axis_index(g,s.axis)
    translate(g,y,ntuple(i->i==d ? t : zero(g.g),length(g.n)))
end
function WaterWaveBase.apply_symmetry(p::SurfaceProblem,::WaterWaveBase.Translation2D,y::State,t)
    g = get_grid(p)
    length(g.n)==2 && t isa Union{Tuple,AbstractVector} && length(t)==2 ||
        throw(ArgumentError("give two horizontal shifts on a plane"))
    translate(g,y,(t[1],t[2]))
end
function WaterWaveBase.apply_symmetry(p::SurfaceProblem,s::WaterWaveBase.SpatialReflection,y::State)
    g = get_grid(p)
    check_state(g,y)
    d = axis_index(g,s.axis)
    m = size(g.K,d)
    inds = ntuple(i->i==d ? [1; m:-1:2] : Colon(),length(g.n))
    State(y.eta[inds...],y.psi[inds...])
end
function WaterWaveBase.apply_symmetry(p::SurfaceProblem,s::WaterWaveBase.ShiftReflect,y::State)
    g = get_grid(p)
    d = axis_index(g,s.shift_axis)
    z = WaterWaveBase.apply_symmetry(p,WaterWaveBase.SpatialReflection(s.reflect_axis),y)
    for i in CartesianIndices(z.eta)
        if iseven(i[d])
            z.eta[i] = -z.eta[i]
            z.psi[i] = -z.psi[i]
        end
    end
    z
end
WaterWaveBase.apply_symmetry(p::SurfaceProblem,::WaterWaveBase.TimeReversal,y::State) =
    WaterWaveBase.reverse_flow!(copy(y),p)

function translation_generator(g,y,d)
    check_state(g,y)
    k = g.k[axis_index(g,d)]
    State(-im .* k .* y.eta,-im .* k .* y.psi)
end
WaterWaveBase.symmetry_generator(p::SurfaceProblem,s::WaterWaveBase.Translation1D,y::State) =
    translation_generator(get_grid(p),y,s.axis)
WaterWaveBase.symmetry_generator(p::SurfaceProblem,::WaterWaveBase.Translation2D,y::State) =
    ntuple(d->translation_generator(get_grid(p),y,d),2)

function WaterWaveBase.escalate_precision(p::SurfaceProblem,y::State,::Type{S}) where {S<:AbstractFloat}
    g = get_grid(p)
    check_state(g,y)
    box = WaterWaveBase.escalate_precision(WaterWaveBase.domain(p),S)
    grid = Grid(box;pad=g.pad)
    out = if p isa ClamondGrueProblem
        # Preserve the exact number of cells, even if the old physical
        # radius had been rounded to the lower precision.
        r = p.options.radius
        if g isa Grid{1} && isfinite(r)
            _,cells,_ = line_radius_cells(g.lengths[1],length(g.K),r)
            r = (grid.lengths[1]/length(grid.K))*cells
        elseif g isa Grid{2} && !isnothing(r)
            spec = plane_window_spec(g,r)
            r = (grid.lengths ./ size(grid.K)) .* (spec.nx,spec.ny)
        end
        ClamondGrueProblem(grid;p.options...,radius=r)
    else
        grid
    end
    z = State(Complex{S}.(y.eta),Complex{S}.(y.psi))
    check_state(grid,z)
    out,z
end


# A symbol selects a legacy tableau. The six-stage RK5(4)6M has different
# weights from the shared seven-stage Dormand-Prince method.
function shared_method(p,method)
    m = something(method,get(get_options(p),:method,nothing),WaveTimeSteppers.LawsonDP54())
    m isa Symbol || return m
    m == :rk4 && return WaveTimeSteppers.ClassicalRK4()
    m == :lawson4 && return WaveTimeSteppers.LawsonRK4()
    m in (:ck,:lawson_ck) && return WaveTimeSteppers.LawsonCashKarp54()
    tab = tableau(m)
    WaveTimeSteppers.LawsonRungeKutta(nodes=map(sum,tab.rows),rows=tab.rows[2:end],
                                      weights=tab.high,companion=tab.low)
end

function uses_linear_part(p,method)
    selected = isnothing(method) ? get(get_options(p),:method,nothing) : method
    !(selected in (:rk4,:dp6,:ck))
end

WaveTimeSteppers.SemilinearProblem(p::SurfaceProblem;method=nothing) =
    time_problem(p,uses_linear_part(p,method))

# Tag the energy callable so that only steppers built for this equation
# acquire the wetness check. A State can also be used with unrelated ODEs.
struct SurfaceEnergy{P,R}
    problem::P
    # Keep the original domain error for fixed runs. The shared integrator
    # otherwise reports all rejected finalisations as failed energy solves.
    rejection::R
end
SurfaceEnergy(p) = SurfaceEnergy(p,Ref{Union{Nothing,DomainError}}(nothing))
(e::SurfaceEnergy)(u) = WaterWaveBase.energy(e.problem,u)

function time_problem(p,split::Bool)
    g = get_grid(p)
    opts = spatial_options(p)
    # Keep the off-diagonal -g even at K=0. The nilpotent block advances
    # the potential mean, and the nonlinear force adds its Bernoulli rate.
    L = split ? WaveTimeSteppers.PairLinear(zero(g.g),g.G,-g.g,zero(g.g)) :
                WaveTimeSteppers.NoLinear()
    function force!(du,u,t)
        try
            copyto!(du,rates(g,u,split;opts...))
        catch e
            e isa Union{DomainError,FluxFailure,StageFailure} || rethrow()
            # The controller retries nonfinite trial stages. Initial data
            # are checked separately, before entering the shared driver.
            fill!(du.eta,eltype(du.eta)(NaN))
            fill!(du.psi,eltype(du.psi)(NaN))
        end
        nothing
    end
    model = (;solver=ClamondGrueProblem,g.n,g.lengths,g.depth,g.g,g.density,g.pad,
             bits=precision(g.g),opts,split)
    WaveTimeSteppers.SemilinearProblem(force!,L;energy=SurfaceEnergy(p),model)
end

# WaveTimeSteppers 0.1 through 0.3 have no public acceptance callback.
# Their internal settle! runs after the last stage, before the clock,
# saved states and observers advance. Verify the hook and its keyword
# contract at load time. A changed driver must never silently skip this
# check. Only semilinear equations tagged by SurfaceEnergy participate.
const settle_trial! = let hook = :settle!
    msg = "WaveTimeSteppers lacks the compatible trial acceptance hook required for finite depth"
    isdefined(WaveTimeSteppers,hook) || error(msg)
    f = getfield(WaveTimeSteppers,hook)
    for mode in (Any,WaveTimeSteppers.Relaxation)
        hasmethod(f,Tuple{Any,mode,Any,Any,Any},(:land,:keep,:short)) || error(msg)
    end
    f
end
const SurfaceEquation = WaveTimeSteppers.SemilinearProblem{N,L,E} where {N,L,E<:SurfaceEnergy}
const SurfaceStepper = WaveTimeSteppers.TimeStepper{T,C,S,M,P} where {T,C,S<:State,M,P<:SurfaceEquation}

function admissible_trial(s)
    energy = s.problem.energy
    energy.rejection[] = nothing
    g = get_grid(energy.problem)
    isinf(g.depth) && return true
    try
        check_surface(g,s.trial)
        true
    catch e
        e isa Union{DomainError,StageFailure} || rethrow()
        e isa DomainError && (energy.rejection[] = e)
        false
    end
end

# A nonfinite length leaves the last wet state in place. The adaptive
# controller reduces the trial size and retries before accepting a step.
function settle_trial!(s::SurfaceStepper,method::WaveTimeSteppers.TimeMethod,
                       u::State,t,h;land,keep=true,short=false)
    admissible_trial(s) ? (h,true) : (oftype(h,NaN),false)
end

function settle_trial!(s::SurfaceStepper,method::WaveTimeSteppers.Relaxation,
                       u::State,t,h;land,keep=true,short=false)
    # Relaxation can move a wet candidate along a chord. Check the final
    # candidate too and let adaptive stepping retry failed energy probes.
    reject = (oftype(h,NaN),false)
    admissible_trial(s) || return reject
    result = try
        invoke(settle_trial!,Tuple{Any,WaveTimeSteppers.Relaxation,Any,Any,Any},
               s,method,u,t,h;land,keep,short)
    catch e
        e isa Union{DomainError,FluxFailure,StageFailure} || rethrow()
        e isa DomainError && (s.problem.energy.rejection[] = e)
        return reject
    end
    isfinite(first(result)) && admissible_trial(s) ? result : reject
end

function with_surface_errors(f,energy)
    energy.rejection[] = nothing
    try
        f()
    catch e
        reason = energy.rejection[]
        e isa DomainError && !isnothing(reason) && throw(reason)
        rethrow()
    end
end

function initial_check(p,y)
    pointer(y.eta)==pointer(y.psi) && throw(ArgumentError("state fields must use separate storage"))
    # A bad first solve is independent of the trial length and must
    # propagate its original exception rather than request shorter steps.
    rhs(p,y)
    nothing
end

function WaveTimeSteppers.TimeStepper(p::SurfaceProblem,y::State;method=nothing,kwargs...)
    initial_check(p,y)
    eq = WaveTimeSteppers.SemilinearProblem(p;method)
    WaveTimeSteppers.TimeStepper(eq,y;method=shared_method(p,method),kwargs...)
end

function WaterWaveBase.step!(y::State,s::SurfaceStepper,dt::Real)
    g = get_grid(s.problem.energy.problem)
    h = scalar(eltype(g.K),dt,"step length")
    check_surface(g,y)
    with_surface_errors(s.problem.energy) do
        invoke(WaterWaveBase.step!,Tuple{Any,WaveTimeSteppers.TimeStepper,Real},y,s,h)
    end
end

function WaterWaveBase.step!(y::State,p::SurfaceProblem,dt::Real;method=nothing,kwargs...)
    stepper = WaveTimeSteppers.TimeStepper(p,y;method,kwargs...)
    WaterWaveBase.step!(y,stepper,dt)
end

function WaterWaveBase.evolve!(y::State,p::SurfaceProblem,tspan;method=nothing,kwargs...)
    if tspan isa Bool || (tspan isa Tuple && any(t -> t isa Bool,tspan))
        throw(ArgumentError("time duration and endpoints must be real numbers other than Bool"))
    end
    for key in (:step,:first_step,:max_step,:start_time,:until)
        get(kwargs,key,nothing) isa Bool && throw(ArgumentError("$key must not be Bool"))
    end
    initial_check(p,y)
    resume = tspan isa WaveTimeSteppers.EvolutionRestart
    # The same shared tableau can advance either the full right-hand side
    # or the nonlinear remainder. A restart must preserve that choice.
    reuse = resume && isnothing(method)
    split = reuse && hasproperty(tspan.model,:split) && tspan.model.split isa Bool ?
        tspan.model.split : uses_linear_part(p,method)
    eq = time_problem(p,split)
    settings = reuse ? (;) : (;method=shared_method(p,method))
    if !resume && !haskey(kwargs,:step) && isnothing(get(kwargs,:atol,nothing)) &&
            (all(iszero,y.eta) || all(iszero,y.psi))
        # A state at rest has no intrinsic amplitude for the automatic floor.
        T = eltype(get_grid(p).K)
        settings = (;settings...,atol=length(y.eta)*eps(T))
    end
    result = with_surface_errors(eq.energy) do
        WaveTimeSteppers.evolve!(y,eq,tspan;kwargs...,settings...)
    end
    check_surface(get_grid(p),y)
    result
end

