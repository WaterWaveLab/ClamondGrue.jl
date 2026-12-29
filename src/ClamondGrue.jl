# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    ClamondGrue

Evolve smooth periodic gravity waves over a horizontal bed or in deep water.
The surface variables of [Zakharov (1968)](@cite:Zakharov1968) are elevation
and the trace of the velocity potential. The solver uses the periodic Cauchy
integral of [Clamond and Grue (2001)](@cite:Clamond2001) on a line and the
Green integral of [Fructus et al. (2005)](@cite:Fructus2005) on a plane.
The fluid is inviscid, incompressible and irrotational. The surface must
remain a single-valued graph. Check spatial refinement separately from
boundary iteration and time integration.

```jldoctest
julia> using ClamondGrue

julia> g = Grid(16); y = state(g, x -> 0.02cos(x), 0);

julia> diagnose(g,y).max_elevation ≈ 0.02
true
```
"""
module ClamondGrue

using Base.Checked: checked_mul
using FFTW: fft, ifft, plan_fft, plan_ifft
using LinearAlgebra: axpy!, dot, norm
using DoubleFloats: Double64
import GenericFFT
import WaterWaveBase
import WaveTimeSteppers

export Grid, State, ClamondGrueProblem, FluxFailure, StageFailure,
       nodes, state, fields, normal, velocity, rhs, invariants, diagnose,
       linear, timestep, advance

# Convert before constructing symbols, so a finite depth cannot become deep water.
function scalar(::Type{T}, x, name; infinite=false) where {T<:AbstractFloat}
    x isa Real && !(x isa Bool) || throw(ArgumentError("$name = $x must be a real number"))
    infinite && x == Inf && return T(Inf)
    isfinite(x) || throw(ArgumentError("$name = $x must be finite"))
    v = T(x)
    isfinite(v) && (iszero(x) || !iszero(v)) ||
        throw(ArgumentError("$name = $x is out of range for $T"))
    v
end

function positive(::Type{T}, x, name; infinite=false) where T
    v = scalar(T,x,name;infinite)
    v > 0 || throw(ArgumentError("$name = $x must be positive"))
    v
end

function count_arg(x, name, least=0)
    x isa Integer && !(x isa Bool) && least <= x <= typemax(Int) ||
        throw(ArgumentError("$name = $x must be an integer ⩾ $least in the Int range"))
    Int(x)
end

checked_product(xs...) = foldl(checked_mul, xs; init=1)
frequency(i,m) = i-1 < m÷2 ? i-1 : i-1-m
flat_symbol(K,h) = isinf(h) ? copy(K) : K .* tanh.(h .* K)
image_factor(k,h) = iszero(k) ? one(k) : exp(-2*(h*k))

# GenericFFT implements allocating transforms for general floating-point matrices.
function transforms(::Type{T},m) where T
    T <: Union{Float32,Float64} || return nothing, nothing
    z = zeros(Complex{T},m)
    plan_fft(z), plan_ifft(z)
end

"""
    Grid(n; length=2π, depth=Inf, g=1, density=1, pad=2)
    Grid((nx, ny); lengths=(2π, 2π), depth=Inf, g=1, density=1, pad=2)
    Grid(T, n; kwargs...)
    Grid(domain::WaterWaveBase.PeriodicBoxDomain; pad=2)

Construct a periodic grid in one or two horizontal directions.
Choose an even size of at least four per direction and an integer padding
factor of at least two. Lengths, gravity and density must be finite and
positive. The bed lies at minus the positive depth. Use `Inf` for deep water.
The default arithmetic is `Float64`. Pass a concrete floating-point type
or a typed domain for other precisions. Set BigFloat precision before
constructing the grid and retain it throughout the computation.

The flat symbol in [Clamond and Grue (2001)](@cite:Clamond2001) is
`K tanh(K depth)`, with `K` the magnitude of the horizontal wavenumber.
Lengths and depth are in metres, gravity in m/s² and density in kg/m³
for SI input. Invalid geometry raises `ArgumentError`.

```jldoctest
julia> using ClamondGrue

julia> g = Grid(Float32, (16,8); depth=1, lengths=(6,4));

julia> size(g.K), eltype(g.G)
((32, 16), Float32)
```
"""
struct Grid{D,T<:AbstractFloat,F,B,Tables} <: WaterWaveBase.AbstractWaveProblem{D,T}
    n::NTuple{D,Int}
    lengths::NTuple{D,T}
    depth::T
    g::T
    density::T
    pad::Int
    k::NTuple{D,Array{T,D}}
    K::Array{T,D}
    G::Array{T,D}
    keep::BitArray{D}
    forward::F
    backward::B
    tables::Tables
end

Grid(n::Union{Integer,Tuple}; kwargs...) = Grid(Float64,n;kwargs...)
Grid(::Type{T}, n::Integer; length=nothing, kwargs...) where {T<:AbstractFloat} =
    Grid(T,(n,);lengths=isnothing(length) ? nothing : (length,),kwargs...)

function Grid(::Type{T}, sizes::Tuple; lengths=nothing, depth=Inf, g=1, density=1, pad=2) where {T<:AbstractFloat}
    isconcretetype(T) || throw(ArgumentError("choose a concrete floating-point type"))
    D = length(sizes)
    D in (1,2) || throw(ArgumentError("expected 1 or 2 horizontal dimensions, got D = $D"))
    n = map(j->count_arg(j,"native size",4),sizes)
    all(iseven,n) || throw(ArgumentError("native sizes $n must be even"))
    pad = count_arg(pad,"pad",2)
    h = positive(T,depth,"depth";infinite=true)
    gravity = positive(T,g,"gravity")
    rho = positive(T,density,"density")
    isnothing(lengths) && (lengths = ntuple(_->2*T(π),D))
    lengths isa Union{Tuple,AbstractVector} && length(lengths)==D ||
        throw(ArgumentError("expected $D domain lengths"))
    L = ntuple(i->positive(T,lengths[i],"length"),D)
    m = map(j->checked_mul(pad,j),n)
    checked_product(sizeof(Complex{T}),m...)
    all(>(zero(T)),L ./ m) || throw(ArgumentError("working grid spacing underflows in $T"))
    indices = CartesianIndices(m)
    k = ntuple(d->[2*T(π)*frequency(i[d],m[d])/L[d] for i in indices],D)
    K = D==1 ? abs.(k[1]) : hypot.(k[1],k[2])
    G = flat_symbol(K,h)
    all(isfinite,K) && all(isfinite,G) && count(iszero,G)==1 ||
        throw(ArgumentError("wavenumbers or dispersion are out of range for $T"))
    keep = BitArray([all(d->abs(frequency(i[d],m[d]))<n[d]÷2,1:D) for i in indices])
    tables = D==1 ? line_tables(L[1],m[1],h,K,G) : nothing
    forward, backward = transforms(T,m)
    Grid(n,L,h,gravity,rho,pad,k,K,G,keep,forward,backward,tables)
end

Grid(box::WaterWaveBase.PeriodicBoxDomain{D,T};pad=2) where {D,T} =
    Grid(T,box.sizes;lengths=box.lengths,depth=box.depth,g=box.gravity,density=box.density,pad)

function Base.show(io::IO,g::Grid{D,T}) where {D,T}
    print(io,"Grid{",D,"}(n=",g.n,", lengths=",g.lengths,", depth=",g.depth,
          ", g=",g.g,", pad=",g.pad,", T=",T,")")
end
function Base.show(io::IO,::MIME"text/plain",g::Grid)
    show(io,g)
    print(io,"\n  retained modes: ",count(g.keep)," / ",length(g.K),
          " (strict passband excluding native Nyquist)")
end

"""
    State{D,T}(eta, psi)

Store the two Fourier arrays of a periodic surface in `D` dimensions.
Use `state` to construct this representation from physical data. Each array
holds unnormalised `Complex{T}` coefficients on the padded grid, with native
Nyquist lines removed. Divide by the padded point count for modal amplitudes.
The potential retains its Bernoulli constant. The two arrays must have
independent storage for in-place evolution of the surface variables of
[Zakharov (1968)](@cite:Zakharov1968).

```jldoctest
julia> using ClamondGrue

julia> state(Grid(8), 0, 1) isa State{1,Float64}
true
```
"""
struct State{D,T<:AbstractFloat} <: WaterWaveBase.AbstractWaveState{D,T}
    eta::Array{Complex{T},D}
    psi::Array{Complex{T},D}
end

function Base.show(io::IO,y::State{D,T}) where {D,T}
    print(io,"State{",D,"}(working=",size(y.eta),", T=",T,
          ", finite=",all(isfinite,y.eta) && all(isfinite,y.psi),")")
end

coordinates(L::T,n) where {T<:AbstractFloat} = [L*(T(i)/n) for i in 0:n-1]

"""
    nodes(p)

Return native periodic coordinates starting at zero without the repeated
endpoint. The line gives a vector. The plane gives an `nx` vector and a
`1 × ny` row for broadcasting on the horizontal mesh used by
[Fructus et al. (2005)](@cite:Fructus2005). These coordinates precede padding.

```jldoctest
julia> using ClamondGrue

julia> nodes(Grid(4; length=2)) == [0,0.5,1,1.5]
true
```
"""
nodes(g::Grid{1}) = coordinates(g.lengths[1],g.n[1])
nodes(g::Grid{2}) = (coordinates(g.lengths[1],g.n[1]),
                    reshape(coordinates(g.lengths[2],g.n[2]),1,:))

function lift(grid::Grid{D,T},data) where {D,T}
    a = if data isa Real
        fill(scalar(T,data,"sample"),grid.n)
    elseif data isa AbstractArray
        data
    else
        coords = D==1 ? (nodes(grid),) : nodes(grid)
        applicable(data,ntuple(_->zero(T),D)...) ||
            throw(ArgumentError("expected a real scalar, sample array or function of $D coordinates"))
        data.(coords...)
    end
    size(a)==grid.n || throw(DimensionMismatch("expected native grid size $(grid.n), got $(size(a))"))
    all(ax->first(ax)==1,axes(a)) || throw(ArgumentError("use one-based sample arrays"))
    values = map(x->scalar(T,x,"sample"),a)
    out = zeros(Complex{T},size(grid.K))
    lo,hi = extrema(values)
    if lo == hi && all(==(first(a)),a)
        out[1] = lo*length(out)
    else
        # An additive gauge can dwarf every resolved mode. Centre one-sided
        # data before the FFT. A zero offset keeps mixed signs in range.
        offset = lo > 0 || hi < 0 ? lo + (hi-lo)/2 : zero(T)
        isfinite(offset*length(values)) || (offset = zero(T))
        # Preserve extra digits supplied by the caller until after centring.
        if !iszero(offset)
            values = map(x->T(x-offset),a)
        end
        A = fft(complex.(values))
        A[1] += length(values)*offset
        all(isfinite,A) || throw(ArgumentError("native Fourier transform overflows in $T"))
        for i in CartesianIndices(A)
            any(d->i[d]==grid.n[d]÷2+1,1:D) && continue
            j = ntuple(d->i[d]<=grid.n[d]÷2 ? i[d] : i[d]+size(out,d)-grid.n[d],D)
            out[j...] = grid.pad^D*A[i]
        end
    end
    all(isfinite,out) || throw(ArgumentError("padded Fourier coefficients overflow in $T"))
    out
end

"""
    state(p, eta, psi)

Lift surface elevation and potential to padded Fourier coefficients.
Give each field as a real array of the native size, a scalar or a function
of the horizontal coordinates. The elevation and surface potential follow
[Zakharov (1968)](@cite:Zakharov1968) and have units m and m²/s in SI.
The lift removes all native Nyquist lines and leaves its inputs unchanged.
A large potential offset is separated before the transform. Add extreme
offsets directly to the constant Fourier mode when sampling would round
away the wave. A mismatched array throws `DimensionMismatch`. Nonfinite samples are rejected.

```jldoctest
julia> using ClamondGrue

julia> y = state(Grid((8,6)), (x,y) -> cos(x+y), 0);

julia> size(y.eta)
(16, 12)
```
"""
state(g::Grid,eta,psi) = State(lift(g,eta),lift(g,psi))

function remove_dc(A)
    result = copy(A)
    result[1] = zero(eltype(A))
    result
end
physical(g::Grid,A) = real.(isnothing(g.backward) ? ifft(A) : g.backward*A)
fourier(g::Grid,a) = isnothing(g.forward) ? fft(complex.(a)) : g.forward*complex.(a)
project(g,A) = A .* g.keep
function sample(g,A)
    a = physical(g,A)[map(n->1:g.pad:n,size(g.K))...]
    all(isfinite,a) || throw(StageFailure("nonfinite transformed samples"))
    a
end
gradient(g,A) = map(k->physical(g,im .* k .* A),g.k)
inner(a,b) = sum(x->x[1].*x[2],zip(a,b))

function check_state(g::Grid{D,T},y::State) where {D,T}
    size(y.eta)==size(y.psi)==size(g.K) ||
        throw(DimensionMismatch("state size ($(size(y.eta)), $(size(y.psi))) disagrees with working grid $(size(g.K))"))
    y isa State{D,T} || throw(ArgumentError("state and grid must have the same precision $T"))
    all(isfinite,y.eta) && all(isfinite,y.psi) || throw(StageFailure("nonfinite state"))
    nothing
end

"""
    fields(p, y)

Recover native real elevation and surface potential without mutating `y`.
The result `(; eta, psi)` is sampled at `nodes(p)` and retains the mean
potential of the surface description in [Zakharov (1968)](@cite:Zakharov1968).
Use the same grid that produced the state.

```jldoctest
julia> using ClamondGrue

julia> g = Grid(8); f = fields(g,state(g,0,3));

julia> all(==(3),f.psi)
true
```
"""
function fields(g::Grid,y::State)
    check_state(g,y)
    eta = elevation(g,y)
    (;eta=eta[map(n->1:g.pad:n,size(g.K))...],psi=sample(g,y.psi))
end

"""
    StageFailure(message)

Report an invalid numerical stage in a surface calculation.
Nonfinite fields, fluxes or rates and a nonpositive projected Bernoulli
denominator invalidate a stage. The adaptive procedure based on
[Clamond et al. (2007)](@cite:Clamond2007) can retry later stages at a smaller step.

```jldoctest
julia> using ClamondGrue

julia> StageFailure("nonfinite state").message
"nonfinite state"
```
"""
struct StageFailure <: Exception
    message::String
end
Base.showerror(io::IO,e::StageFailure) = print(io,"StageFailure: ",e.message)

# Inverse FFT normalisation need not round like one division by the
# padded point count. Keep the mean separate until after the wetness test.
mean_level(y) = real(y.eta[1])/length(y.eta)
function elevation(grid,y; check_bed=false)
    b = mean_level(y)
    eta0 = physical(grid,iszero(b) ? y.eta : remove_dc(y.eta))
    if check_bed
        h = grid.depth + b
        h > 0 && (isinf(grid.depth) || isfinite(h)) ||
            throw(DomainError(h,"the mean water depth must be positive and representable"))
        clearance = h + minimum(eta0)
        clearance > 0 || throw(DomainError(clearance,"surface touches the bed (minimum clearance = $clearance)"))
    end
    iszero(b) || (eta0 .+= b)
    all(isfinite,eta0) || throw(StageFailure("nonfinite transformed elevation"))
    eta0
end

function check_surface(grid,y)
    check_state(grid,y)
    elevation(grid,y;check_bed=true)
end

"""
    FluxFailure(calls, residual)

Report failure to reach the requested relative boundary defect.
The fields give the number of operator evaluations and the final
relative infinity-norm defect of the iteration of
[Clamond and Grue (2001)](@cite:Clamond2001) or
[Fructus et al. (2005)](@cite:Fructus2005). Check resolution and
quadrature as well as the iteration budget.

```jldoctest
julia> using ClamondGrue

julia> FluxFailure(5,1f-4) isa FluxFailure{Float32}
true
```
"""
struct FluxFailure{T<:AbstractFloat} <: Exception
    calls::Int
    residual::T
end
Base.showerror(io::IO,e::FluxFailure) = print(io,"FluxFailure: flux iteration failed after ",
    e.calls," evaluations (relative residual ",e.residual,
    "). Check grid resolution, padding, radius or convolution precision.")

function iteration_options(T,iterations,tol,maxiter)
    n = count_arg(iterations,"iterations")
    limit = count_arg(maxiter,"maxiter",1)
    threshold = isnothing(tol) ? nothing : positive(T,tol,"tol")
    (;iterations=n,tol=threshold,maxiter=limit)
end

function iterate_flux(update,v,iterations,tol,maxiter)
    all(isfinite,v) || throw(StageFailure("nonfinite initial flux"))
    r = zero(eltype(v))
    for i in 1:(isnothing(tol) ? iterations : maxiter)
        w = update(v)
        all(isfinite,w) || throw(StageFailure("nonfinite flux iterate at evaluation $i"))
        if !isnothing(tol)
            scale = max(maximum(abs,v),maximum(abs,w))
            r = iszero(scale) ? zero(scale) : maximum(abs,w .- v)/scale
            r <= tol && return (;V=v,iterations=i,residual=r)
        end
        v = w
    end
    isnothing(tol) || throw(FluxFailure(maxiter,r))
    (;V=v,iterations,residual=missing)
end

# Move the vertical origin only inside the integral equation. The time
# integrator retains the original gravity datum and linear multiplier.
function reference_surface(g::Grid{D,T},y,eta) where {D,T}
    b = mean_level(y)
    h = g.depth+b
    h > 0 && (isinf(g.depth) || isfinite(h)) ||
        throw(DomainError(h,"the mean water depth must be positive and representable"))
    z = iszero(b) ? eta : physical(g,remove_dc(y.eta))
    minimum(z) > -h || throw(DomainError(h,"the shifted surface reaches the bed"))
    h == g.depth && return g,z
    G = flat_symbol(g.K,h)
    tables = D==1 ? line_tables(g.lengths[1],length(z),h,g.K,G) : nothing
    Grid(g.n,g.lengths,h,g.g,g.density,g.pad,g.k,g.K,G,g.keep,g.forward,g.backward,tables),z
end

function solve_flux(g::Grid,y,eta,s,u;reuse=false,kwargs...)
    opts = flux_options(g;kwargs...)
    ref,z = reference_surface(g,y,eta)
    if all(iszero,z)
        V = physical(ref,ref.G .* y.psi)
        all(isfinite,V) || throw(StageFailure("nonfinite flat flux"))
        return (;V,iterations=0,residual=isnothing(opts.tol) ? missing : zero(eltype(z)))
    end
    boundary_flux(ref,y,z,s,u;reuse,opts...)
end

include("cauchy.jl")
include("green.jl")

function check_projection(grid,projection)
    projection==:padded || (projection in (:split,:good,:balanced) && length(grid.n)==1) ||
        throw(ArgumentError("invalid projection :$projection for $(length(grid.n))D grid; use :padded (1D/2D), or :split, :good, :balanced on a 1D line"))
end

function surface(grid,y;projection=:padded,kwargs...)
    check_projection(grid,projection)
    eta = check_surface(grid,y)
    s, u = gradient(grid,y.eta), gradient(grid,y.psi)
    extension = projection in (:good,:balanced)
    solution = extension ? solve_flux(grid,y,eta,s,u;reuse=true,kwargs...) :
                                   solve_flux(grid,y,eta,s,u;kwargs...)
    all(isfinite,solution.V) || throw(StageFailure("nonfinite surface flux"))
    if extension
        # Extend the trace in the part of w_low * eta outside the native
        # band. Use the same coefficient in the Bernoulli correction.
        w = (solution.V .+ inner(s,u)) ./ (1 .+ inner(s,s))
        low = grid.K .< (eltype(eta)(π)*grid.n[1]/(2grid.lengths[1]))
        coefficient = physical(grid,low .* fourier(grid,w))
        tail = .!grid.keep .* fourier(grid,coefficient .* eta)
        extended = State(y.eta,y.psi .+ tail)
        v = gradient(grid,extended.psi)
        corrected = hasproperty(solution,:again) ? solution.again(extended.psi,v[1]) :
                    solve_flux(grid,extended,eta,s,v;kwargs...)
        all(isfinite,corrected.V) || throw(StageFailure("nonfinite corrected flux"))
        return (; corrected...,iterations=solution.iterations+corrected.iterations,eta,s,u=v,coefficient,predictor=solution.V,original=u)
    end
    (; solution...,eta,s,u)
end

"""
    normal(p, y; iterations=3, tol=nothing, maxiter=40, projection=:padded, kwargs...)

Compute the upward graph flux on the native grid.
The flux `V = ∂_z φ - ∇η ⋅ ∇φ` at the surface is the elevation rate in m/s.
For speed along the unit normal use `WaterWaveBase.normal_velocity`.
The integral follows [Clamond and Grue (2001)](@cite:Clamond2001) on a line
and [Fructus et al. (2005)](@cite:Fructus2005) on a plane.

The result `(; flux, iterations, residual)` gives the projected flux, the
total number of substitutions or defect evaluations, and the final
relative infinity-norm defect. The defect measures iteration error only.
It is `missing` for a fixed number of substitutions. A positive `tol`
replaces the fixed count by a defect test with at most `maxiter` evaluations
per solve. A flat wet surface uses the exact flat multiplier at its actual
depth and requires no iteration.

Use `projection=:padded` for the retained trace. A line also supports
`:split`, `:good` and `:balanced`. The last two return the flux of the
extended trace before any rate correction. Set `radius` to a positive
integer multiple of each working mesh spacing. The default includes
all periodic images on a line and one period on each side on a plane.
The `kernel` choices are `:direct` and `:cached`. The line defaults to
`:direct` and the plane to `:cached`. The default `bed=:auto` selects
the reflected kernel. Use `:fourier` in either geometry, `:pairs` on a
line or `:series` on a plane to force a representation.

On a line, `approximation=:full` solves the integral equation. Deep water
also admits the explicit `:quadratic`, `:cubic` and `:quartic` options
with `tol=nothing`. On a plane, choose `quadrature=:staggered`, `:subtracted`
or `:expanded`. The expanded rule extracts `terms=1` or `2` Fourier pairs
following [Wang and Ma (2015)](@cite:Wang2015c). Set `convolution=:auto`
for automatic widening, `:extended` for wider arithmetic where available,
or `:float64` for the grid precision. The default `cache_bytes=256*1024^2`
limits plane pair storage. Larger kernels are evaluated in parts.

Invalid choices raise `ArgumentError`. A bed crossing raises `DomainError`,
a missed defect target raises `FluxFailure` and nonfinite stages raise
`StageFailure`.

```jldoctest
julia> using ClamondGrue

julia> g = Grid(16); normal(g,state(g,0,cos)).iterations == 0
true
```
"""
function normal(grid,y;kwargs...)
    z = surface(grid,y;kwargs...)
    (; flux=sample(grid,project(grid,fourier(grid,z.V))), z.iterations, z.residual)
end

"""
    velocity(p, y; kwargs...)

Recover Cartesian fluid velocity at the free surface.
The surface chain rule in [Lannes (2005)](@cite:Lannes2005) gives the
upward component `w = (V + ∇η ⋅ ∇ψ)/(1 + |∇η|²)` and the horizontal
velocity `∇ψ - w ∇η`. Both use m/s for SI input. The result contains
`horizontal`, a tuple with one array per horizontal direction, and
`vertical`, a single array. Each is projected onto the native passband
and sampled at `nodes(p)`. The solve accepts the keywords of `normal`.

```jldoctest
julia> using ClamondGrue

julia> g = Grid(16); maximum(abs,velocity(g,state(g,0,cos)).vertical) ≈ 1
true
```
"""
function velocity(grid,y;kwargs...)
    z = surface(grid,y;kwargs...)
    w = (z.V .+ inner(z.s,z.u)) ./ (1 .+ inner(z.s,z.s))
    out(a) = sample(grid,project(grid,fourier(grid,a)))
    (; horizontal=map((u,s)->out(u .- w.*s),z.u,z.s), vertical=out(w))
end

# Remove the components of the rate across the impulse and energy level
# sets, with the linear wave energy as the norm. Work in the laboratory
# frame before taking out the Lawson propagator. Never alter the mean.
function balance!(a,b,g::Grid{1},y,ea,eb)
    k = only(g.k)
    ia,ib = im .* k .* y.psi, -im .* k .* y.eta
    pairing(x,y,u,v) = real(dot(x,u) + dot(y,v))
    # The mean-free inverse of the flat Dirichlet–Neumann map.
    pa,pb = ia ./ g.g, g.tables.inverseG .* ib
    normI = pairing(ia,ib,pa,pb)
    isfinite(normI) || throw(StageFailure("nonfinite impulse gradient"))
    normI>0 || return
    rate = b .- g.g .* y.eta
    α = pairing(ia,ib,a,rate)/normI
    a .-= α .* pa
    b .-= α .* pb
    # A travelling wave has parallel gradients. Penalise this second
    # correction when its direction is poorly determined.
    c = pairing(ea,eb,pa,pb)/normI
    ea .-= c .* ia
    eb .-= c .* ib
    qa,qb = ea ./ g.g, g.tables.inverseG .* eb
    orth = pairing(ea,eb,qa,qb)
    scale = orth + c^2*normI
    isfinite(scale) || throw(StageFailure("nonfinite energy gradient"))
    scale>0 || return
    β = pairing(ea,eb,a, b .- g.g .* y.eta)/(orth + scale/100_000_000)
    a .-= β .* qa
    b .-= β .* qb
    nothing
end

function rates(grid,y,nonlinear;projection=:padded,kwargs...)
    z = surface(grid,y;projection,kwargs...)
    # A wildly divergent trial may remain finite with scaled kernels.
    # Reject it when the graph metric no longer resolves its unit term.
    slopes2 = inner(z.s,z.s)
    any(x->!isfinite(x) || one(x)+x==x,slopes2) &&
        throw(StageFailure("the graph metric cannot resolve 1 + |∇η|² at this stage"))
    q = inner(z.s,z.u)
    a = project(grid,fourier(grid,z.V))
    if projection in (:padded,:good,:balanced)
        bernoulli = ((z.V .+ q).^2 ./ (1 .+ slopes2) .- inner(z.u,z.u)) ./ 2
        if projection in (:good,:balanced)
            bernoulli .-= z.coefficient .* (z.V .- physical(grid,a))
        end
    elseif projection==:split && length(grid.n)==1
        # Partially dealiased quotient, Clamond & Grue (2001), end of §4.2.
        # Fix the convention at the intermediate cut: use the retained flux.
        V = physical(grid,a)
        band(x) = physical(grid,project(grid,fourier(grid,x)))
        A = band(V.^2 .- only(z.u).^2 .+ 2 .* V .* q)
        B = band(1 .+ slopes2)
        minimum(B)>0 || throw(StageFailure("nonpositive projected Bernoulli denominator"))
        bernoulli = A ./ (2 .* B)
    else
        throw(ArgumentError("invalid projection :$projection; use :padded (1D/2D), or :split, :good, :balanced on a 1D line"))
    end
    b = project(grid,fourier(grid,bernoulli))
    a[1] = 0
    if projection==:balanced
        # The constraints refer to the physical energy of the retained
        # trace. Its velocity was already computed by the predictor.
        F = ((z.predictor .+ inner(z.s,z.original)).^2 ./ (1 .+ slopes2) .-
             inner(z.original,z.original)) ./ 2
        eeta = grid.g .* y.eta .- project(grid,fourier(grid,F))
        epsi = project(grid,fourier(grid,z.predictor))
        eeta[1] = epsi[1] = 0
        balance!(a,b,grid,y,eeta,epsi)
    end
    if nonlinear
        a .-= grid.G .* y.psi
    else
        b .-= grid.g .* y.eta
    end
    all(isfinite,a) && all(isfinite,b) || throw(StageFailure("nonfinite surface rates"))
    State(a,b)
end

"""
    rhs(p, y; kwargs...) -> State{D,T}

Compute the laboratory time derivatives of elevation and surface potential.
The equations of [Zakharov (1968)](@cite:Zakharov1968) use the original
gravity datum even when the boundary solve shifts the mean water level.
The elevation rate has zero mean. The potential rate retains its Bernoulli
constant. Use `fields(p, rhs(p,y))` to convert the padded Fourier result to
native samples in m/s and m²/s². The solve accepts the keywords of `normal`.

```jldoctest
julia> using ClamondGrue

julia> g = Grid(16); iszero(rhs(g,state(g,0.1,0)).eta[1])
true
```
"""
rhs(grid,y;kwargs...) = rates(grid,y,false;kwargs...)

"""
    invariants(p, y; projection=:padded, kwargs...)

Compute averages over the horizontal domain at unit fluid density.
The result contains mean elevation `volume`, horizontal impulse `momentum`
as a tuple even on a line, and total mechanical `energy`. The formulas are
`⟨η⟩`, `-⟨ψ° ∇η⟩` and `⟨g η² + ψ° V⟩ / 2`. Here `ψ°` omits the spatially
constant Fourier mode before transformation. Periodic integration by
parts gives the impulse sign from [Lannes (2013)](@cite:Lannes2013),
Remark 1.1.

The Hamiltonian of [Zakharov (1968)](@cite:Zakharov1968) pairs the retained
trace with its own physical flux for every projection. Other keywords
select the boundary solve as in `normal`. Use `WaterWaveBase.energy` and
`WaterWaveBase.momentum` for domain integrals including fluid density.

```jldoctest
julia> using ClamondGrue

julia> g = Grid(16); invariants(g,state(g,0.25,0)).energy ≈ 1/32
true
```
"""
function invariants(grid,y;projection=:padded,kwargs...)
    # Pair the retained trace with its physical flux, independent of the
    # projection used for evolution. Do not mix extended and retained data.
    check_projection(grid,projection)
    z = surface(grid,y;kwargs...)
    eta,psi = z.eta,physical(grid,remove_dc(y.psi))
    n = length(eta)
    (; volume=real(y.eta[1])/n, momentum=map(s->-dot(psi,s)/n,z.s),
       energy=(grid.g*dot(eta,eta) + dot(psi,z.V))/(2n))
end

function outer_quarter_amplitude(grid::Grid{D}, A) where D
    m = size(grid.K)
    n = length(A)
    peak = zero(eltype(grid.K))
    for i in CartesianIndices(A)
        grid.keep[i] || continue
        outer = false
        for d in 1:D
            f = abs(mod(i[d]-1+m[d]÷2,m[d])-m[d]÷2)
            if 4*f >= 3*(grid.n[d]÷2)
                outer = true
                break
            end
        end
        outer && (peak = max(peak, abs(A[i])))
    end
    2 * peak / n
end

"""
    diagnose(p, y; projection=:padded, kwargs...)

Measure invariants, spectral resolution and sampled clearance without changing `y`.
The solve accepts the keywords of `normal`. Refine the grid to test the
quadrature of [Clamond and Grue (2001)](@cite:Clamond2001) or
[Fructus et al. (2005)](@cite:Fructus2005). A positive sampled clearance
does not exclude an intersection between nodes.

The fields `volume`, `momentum` and `energy` use the conventions of
`invariants`. The fields `flux_iterations` and `flux_residual` describe
the same solve as `normal`. The working mesh gives `min_elevation`,
`max_elevation`, the minimum thickness `min_clearance` and `max_slope`.

The fields `top_quarter_eta` and `top_quarter_psi` give twice the largest
coefficient magnitude in the outer quarter of the retained band divided
by the padded point count. The field `nyquist_leak` gives the largest
discarded coefficient magnitude divided by that count.

The field `bed_strategy` selects `:none`, `:pairs`, `:fourier` or `:series`.
Only the series has an integer `bed_order`. Other strategies report
`nothing`. The flag `wide_precision` indicates wider plane convolutions.
The estimate `pair_storage_bytes` counts array entries at the grid scalar
size, excluding separate precision storage. The flag `streaming` indicates
on-demand plane kernel evaluation.

```jldoctest
julia> using ClamondGrue

julia> g = Grid(16); iszero(diagnose(g,state(g,0,cos)).nyquist_leak)
true
```
"""
function diagnose(grid::Grid{D}, y::State{D}; projection=:padded, kwargs...) where D
    check_projection(grid, projection)
    z = surface(grid, y; projection, kwargs...)
    eta = z.eta
    psi = physical(grid, remove_dc(y.psi))
    n = length(eta)
    V_ret = hasproperty(z, :predictor) ? z.predictor : z.V
    ref, shifted = reference_surface(grid,y,eta)
    plan = flux_plan(ref, shifted; projection, flux_options(grid;kwargs...)...)
    leak = zero(eltype(eta))
    for i in CartesianIndices(y.eta)
        if !grid.keep[i]
            leak = max(leak, abs(y.eta[i]), abs(y.psi[i]))
        end
    end
    min_eta, max_eta = extrema(eta)
    (;
        volume = real(y.eta[1]) / n,
        momentum = map(s -> -dot(psi, s) / n, z.s),
        energy = (grid.g * dot(eta, eta) + dot(psi, V_ret)) / (2n),
        flux_iterations = z.iterations,
        flux_residual = z.residual,
        min_elevation = min_eta,
        max_elevation = max_eta,
        min_clearance = ref.depth + minimum(shifted),
        max_slope = maximum(sqrt.(inner(z.s, z.s))),
        top_quarter_eta = outer_quarter_amplitude(grid, y.eta),
        top_quarter_psi = outer_quarter_amplitude(grid, y.psi),
        nyquist_leak = leak / n,
        plan...,
    )
end

include("time.jl")
include("interface.jl")
include("subsurface.jl")
end
