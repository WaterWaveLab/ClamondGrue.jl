# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Fructus, Clamond, Grue & Kristiansen (2005), Part I, (14)-(17).
# A small-grid reference with half-mesh targets, ordinary source nodes.
# The missing origin in this quadrature is essential: the kernels are
# weakly singular in two horizontal directions.
# Remove the leading angular coefficient of each 1/R singularity on
# a disk. Add back its exact radial integral and a periodic angular sum.
function singular_weights(grid,eta,phase,dx,dy,rho,expansion)
    k,l = grid.k
    E = phase .* fourier(grid,eta)
    sx,sy = gradient(grid,E)
    xx,xy,yy = map(d->physical(grid,-d .* E),(k.^2,k.*l,l.^2))
    T = eltype(eta)
    x,y,weight = T[],T[],T[]
    # Integral of (1-t²)^4 over [0,1] is 128/315.
    for i in 0:63
        push!(x,cospi(T(i)/32))
        push!(y,sinpi(T(i)/32))
        push!(weight,128rho/(315*64))
    end
    for iy in 1-ceil(Int,rho/dy):ceil(Int,rho/dy), ix in 1-ceil(Int,rho/dx):ceil(Int,rho/dx)
        a,b = (ix-(one(T)/2))*dx,(iy-(one(T)/2))*dy
        R = hypot(a,b)
        R<rho || continue
        push!(x,a/R)
        push!(y,b/R)
        push!(weight,-dx*dy/(2*T(π)*R)*(1-(R/rho)^2)^4)
    end
    c3,c4 = zero(eta),zero(eta)
    for i in eachindex(eta)
        for j in eachindex(weight)
            a,b = x[j],y[j]
            d2 = (sx[i]*a+sy[i]*b)^2
            curvature = xx[i]*a^2+2xy[i]*a*b+yy[i]*b^2
            t = sqrt(1+d2)
            f,h = angular(d2,t,expansion)
            c3[i] -= weight[j]*curvature*f/2
            c4[i] += weight[j]*h
        end
    end
    c3,c4
end

# After the optional Fourier terms, the two remainders start at D^4
# and D^6. Factoring the square root avoids cancellation for small D.
@inline function angular(z,t,expansion)
    a = z/(1+t)             # sqrt(1+z) - 1
    v = inv(t)
    if expansion==2
        f = a^3*(15t+45+v*(48+v*(24+8v)))/8
        h = -(a*a)^2*(5t*t+20t+29+16v)/16
    elseif expansion==1
        f = -a^2*(3+v*(6+v*(4+2v)))/2
        h = a^3*(3t+9+8v)/8
    else
        f = a*v*(1+v+v*v)
        h = -a^2*(1+2v)/2
    end
    f,h
end

# The two high derivatives are ill-conditioned when the product of the
# elevation scale and cutoff is large. Use the same polynomial and modes
# in extra precision, including the real powers, FFTs and binomial sum.
struct WidePlane{W<:AbstractFloat}
    k::NTuple{2,Matrix{W}}
    K::Matrix{W}
    roots::NTuple{2,Vector{Complex{W}}}
end
wider(::Type{Float32}) = Float64
wider(::Type{Float64}) = Double64
wider(::Type{T}) where T = T

function WidePlane(g::Grid{2,T}) where T
    W = wider(T)
    m = size(g.K)
    k = ntuple(2) do d
        step = 2*W(π)/W(g.lengths[d])
        [step*frequency(i[d],m[d]) for i in CartesianIndices(m)]
    end
    WidePlane(k,hypot.(k[1],k[2]),map(n->odd_roots(n,W),m))
end

# Split a length b*r into r subsequences j*r+s, with b a power of two.
# The output frequency k+b*l then needs the b-point transforms at k,
# weighted by exp(-2πi*s*(k+b*l)/(b*r)). Reuse only a table of n roots.
function odd_roots(n,::Type{W}=Double64) where W
    r = n >> trailing_zeros(n)
    (W!==Double64 || r==1 || r>31) && return Complex{W}[]
    [cispi(-2*W(j)/n) for j in 0:n-1]
end

function axis_transform(a,roots)
    isempty(roots) && return fft(a,1)
    n,m = size(a)
    b = 1 << trailing_zeros(n)
    r = n÷b
    v = fft(permutedims(reshape(a,r,b,m),(2,1,3)),1)
    out = similar(a)
    @inbounds for j in 1:m, h in 0:n-1
        k = 1 + h%b
        z = v[k,1,j]
        for s in 1:r-1
            z += roots[1+(s*h)%n]*v[k,1+s,j]
        end
        out[1+h,j] = z
    end
    out
end

function pair_fft(roots,a)
    f = axis_transform(a,roots[1])
    permutedims(axis_transform(permutedims(f),roots[2]))
end

function fourier(g::WidePlane,a)
    all(isempty,g.roots) && return fft(complex.(a))
    pair_fft(g.roots,complex.(a))
end

function physical(g::WidePlane,A)
    all(isempty,g.roots) && return real.(ifft(A))
    # Only the real part of the inverse is needed.
    real.(pair_fft(g.roots,conj.(A))) ./ length(A)
end

# Scale estimate, not a bound on the iteration or discretisation error.
# Compare a typical roundoff term in the highest difference to the target.
function wide_convolution(grid,shifted,terms,tol,mode)
    mode in (:auto,:float64,:extended) ||
        throw(ArgumentError("unknown convolution option :$mode; expected one of (:auto, :float64, :extended)"))
    T = eltype(grid.K)
    (terms==0 || wider(T)===T) && return false
    mode==:auto || return mode==:extended
    p = 2terms+2
    ak = maximum(abs,shifted)*maximum(grid.K[grid.keep])
    eps(T)*ak^p > something(tol,T(1)/10^12)*factorial(p)/2
end

# See Wang & Ma (2015), Scheme 3 and Appendix A, for the paired split.
# Binomial differences applied to Fourier multipliers. With d=eta'-eta,
# the two extracted terms involve d^3 grad' psi and d^4 V respectively.
function expanded_third(grid,eta,u,order)
    K = grid.K
    T = eltype(K)
    out = zero(eta)
    symbol = K.^(order-2)
    for j in 0:order
        div = zeros(Complex{T},size(eta))
        for i in eachindex(u)
            div .+= im .* grid.k[i] .* fourier(grid,eta.^j .* u[i])
        end
        out .-= (T(binomial(order,j))/factorial(order)) .* (-eta).^(order-j) .* physical(grid,symbol .* div)
    end
    fourier(grid,out)
end

function expanded_fourth(grid,eta,V,order)
    out = zero(eta)
    T = eltype(eta)
    symbol = grid.K.^(order-1)
    for j in 0:order
        term = physical(grid,symbol .* fourier(grid,eta.^j .* V))
        out .-= (T(binomial(order,j))/factorial(order)) .* (-eta).^(order-j) .* term
    end
    fourier(grid,out)
end

# A local rectangle that visits each source at most once needs a column
# per target with only the visited weights. Periodic halos make each row
# contiguous. Both the offset factors and the halo indices are reused.
function compact_plane(eta,target,s,phi,nx,ny,dx,dy,::Val{N}) where N
    T = eltype(eta)
    m,n = size(eta)
    rows = mod1.(2-nx:m+nx,m)
    cols = mod1.(2-ny:n+ny,n)
    halo(a) = a[rows,cols]
    z,sx,sy,p = halo.((eta,s[1],s[2],phi))
    x = ((1:2nx) .- nx .- (one(T)/2)).*dx
    y = ((1:2ny) .- ny .- (one(T)/2)).*dy
    inverse = inv.(x.^2 .+ (y.^2)')
    weights = (dx*dy/(2*T(π))) .* sqrt.(inverse)
    A = Array{T}(undef,2nx,2ny,m,n)
    b = zero(eta)
    @inbounds for iy in 1:n, ix in 1:m
        total = zero(T)
        for l in 1:2ny
            j = iy+l-1
            @simd for k in 1:2nx
                i = ix+k-1
                d = z[i,j]-target[ix,iy]
                v = d*d*inverse[k,l]
                f,h = angular(v,sqrt(1+v),N)
                total += weights[k,l]*inverse[k,l]*p[i,j]*f*(d-x[k]*sx[i,j]-y[l]*sy[i,j])
                A[k,l,ix,iy] = weights[k,l]*h
            end
        end
        b[ix,iy] = total
    end
    function compact_apply(V)
        v = halo(V)
        out = zero(V)
        @inbounds for iy in 1:n, ix in 1:m
            value = zero(T)
            for l in 1:2ny
                @simd for k in 1:2nx
                    value += A[k,l,ix,iy]*v[ix+k-1,iy+l-1]
                end
            end
            out[ix,iy] = value
        end
        out
    end
    compact_apply,b
end

function plane_window_spec(grid::Grid{2,T},radius) where T
    m,n = size(grid.K)
    dx,dy = grid.lengths ./ (m,n)
    r = isnothing(radius) ? grid.lengths : radius isa Real ? (radius,radius) : radius
    r isa Tuple && length(r)==2 ||
        throw(ArgumentError("radius = $radius must be a positive finite real or 2-tuple of positive finite half-widths"))
    r = map(t->positive(T,t,"radius"),r)
    nx,ny = window_cells.(r,(dx,dy))
    if !(nx>0 && ny>0 && isapprox(nx*dx,r[1]) && isapprox(ny*dy,r[2]))
        nearest = (max(1,nx)*dx, max(1,ny)*dy)
        throw(ArgumentError("window half-widths radius = $r must be positive integer multiples of working spacing (dx, dy) = ($dx, $dy); nearest valid: $nearest"))
    end
    local_window = 2nx<=m && 2ny<=n
    entries = local_window ? checked_product(2nx,2ny) : length(grid.K)
    storage = checked_product(sizeof(T),entries,length(grid.K))
    (; r, nx, ny, dx, dy, local_window, storage)
end

function plane_kernels(grid,eta,s,phi,radius,cache_bytes,quadrature,expansion)
    (; r, nx, ny, dx, dy, local_window, storage) = plane_window_spec(grid,radius)
    phase = cis.((dx .* grid.k[1] .+ dy .* grid.k[2]) ./ 2)
    target = physical(grid,phase .* fourier(grid,eta))
    store = storage<=cache_bytes
    if store && local_window
        apply,b = compact_plane(eta,target,s,phi,nx,ny,dx,dy,Val(expansion))
    else
        apply,b = general_plane(eta,target,s,phi,nx,ny,dx,dy,store,Val(expansion))
    end
    if quadrature!=:staggered
        rho = min(minimum(r),minimum(grid.lengths)/2)
        c3,c4 = singular_weights(grid,eta,phase,dx,dy,rho,expansion)
        shift(v) = physical(grid,phase .* fourier(grid,v))
        b .+= c3 .* shift(phi)
        return (v->apply(v) .+ c4 .* shift(v)),b,phase,storage
    end
    apply,b,phase,storage
end

# Domain-spanning windows include repeated periodic images. This path
# also gives a streaming reference for any window at zero cache budget.
function general_plane(eta,target,s,phi,nx,ny,dx,dy,store_pairs,::Val{expansion}) where expansion
    T = eltype(eta)
    m,n = size(eta)
    A = store_pairs ? zeros(T,m*n,m*n) : nothing
    b = zeros(T,m,n)
    scale = dx*dy/(2*T(π))
    @inbounds for iy in 1:n, ix in 1:m
        i = ix + (iy-1)*m
        for ly in 1-ny:ny, lx in 1-nx:nx
            j = mod1(ix+lx,m) + (mod1(iy+ly,n)-1)*m
            x,y = (lx-(one(T)/2))*dx,(ly-(one(T)/2))*dy
            r2 = x*x+y*y
            d = eta[j]-target[i]
            d2 = d*d/r2
            t = sqrt(1+d2)
            # Use rationalised forms of 1-1/t^3 and 1-d2/2-1/t.
            f,h = angular(d2,t,expansion)
            b[i] += scale*phi[j]*f*(d-x*s[1][j]-y*s[2][j])/(r2*sqrt(r2))
            isnothing(A) || (A[j,i] += scale*h/sqrt(r2))
        end
    end
    function apply(V)
        !isnothing(A) && return reshape(transpose(A)*vec(V),size(V))
        # Recompute the weak kernel in the same source order without storing
        # the quadratic array. Repeated periodic images contribute separately.
        out = zero(V)
        @inbounds for iy in 1:n, ix in 1:m
            i = ix + (iy-1)*m
            for ly in 1-ny:ny, lx in 1-nx:nx
                j = mod1(ix+lx,m) + (mod1(iy+ly,n)-1)*m
                r2 = ((lx-(one(T)/2))*dx)^2 + ((ly-(one(T)/2))*dy)^2
                d2 = (eta[j]-target[i])^2/r2
                t = sqrt(1+d2)
                _,h = angular(d2,t,expansion)
                out[i] += scale*h/sqrt(r2)*V[j]
            end
        end
        out
    end
    apply,b
end

# An alternative evaluation of the smooth image in (5). Differentiate
# the periodic Green Fourier series at the source, then integrate by
# parts to remove the constant potential. Form the difference dB from
# the flat basis before summing, even when K*h is much less than one.
function bed_image(grid,eta,grad,y,store_pairs)
    isinf(grid.depth) && return V->zero(y.eta)
    dx,dy = grid.lengths ./ size(eta)
    T = eltype(eta)
    coords = CartesianIndices(eta)
    x = [(i[1]-1)*dx for i in coords]
    ycoord = [(i[2]-1)*dy for i in coords]
    # Keep the same symmetric Fourier rectangle for the image and its flat subtraction.
    modes = findall(grid.keep .& (grid.K .> 0))
    dB = Matrix{Complex{T}}(undef,length(eta),store_pairs ? length(modes) : 1)
    source = Vector{Complex{T}}(undef,length(modes))
    K = grid.K[modes]
    flat = exp.(-grid.depth .* K)
    lower = grid.depth .+ min.(vec(eta),zero(T))
    shift = abs.(vec(eta))
    direction = sign.(vec(eta))
    function build(l,i)
        kx,ky = grid.k[1][i],grid.k[2][i]
        col = view(dB,:,store_pairs ? l : 1)
        col .= exp.(-K[l] .* lower .+ im .* (kx .* vec(x) .+ ky .* vec(ycoord))) .*
               direction .* expm1.(-K[l] .* shift)
        col
    end
    for (l,i) in enumerate(modes)
        kx,ky = grid.k[1][i],grid.k[2][i]
        col = build(l,i)
        source[l] = im*((kx/K[l])*dot(col,vec(grad[1])) +
                        (ky/K[l])*dot(col,vec(grad[2])))/K[l]
    end
    function correction(V)
        # For B = B0 + dB the difference of the two image products
        # is dB*B' + B0*dB'. Evaluate B0 and B0' by Fourier transforms.
        base = flat .* (y.psi[modes] .+ fourier(grid,V)[modes]./K)
        if store_pairs
            delta = source .- (dB'*vec(V))./K
            values = dB*((delta .- base) ./ length(V))
        else
            delta = similar(source)
            values = zeros(Complex{T},length(V))
            for (l,i) in enumerate(modes)
                col = build(l,i)
                delta[l] = source[l]-dot(col,vec(V))/K[l]
                axpy!((delta[l]-base[l])/length(V),col,values)
            end
        end
        result = fourier(grid,reshape(real.(values),size(eta)))
        result[modes] .+= flat .* delta
        result
    end
end

# A Taylor segment from zero to eta never reaches a shallower layer
# than hmin. Maximise the absolute remainder on the retained interval,
# and compare the power remainder to the first nonconstant power at
# kmax. Logarithms avoid intermediate factorial and power overflow.
function plane_image_order(eta,h,kmax,::Type{T}) where T
    a = maximum(abs,eta)
    iszero(a) && return 0
    hmin = h + min(zero(T),minimum(eta))
    hmin > 0 || throw(DomainError(hmin,"the image requires a wet graph"))
    logeps = log(eps(T))
    logfac = zero(T)
    loga = log(T(a))
    logka = log(T(kmax)) + loga
    for j in 2:25
        logfac += log(T(j))
        (j-1)*logka - logfac <= logeps || continue
        k = min(kmax,T(j)/hmin)
        j*(log(k)+loga) - k*hmin - logfac <= logeps && return j-1
    end
    nothing
end

# A scalar amplitude alone supplies only the symmetric height bound.
plane_image_order(a::Real,h,kmax) = a >= h ? nothing :
    plane_image_order((-a,a),h,kmax,float(promote_type(typeof(a),typeof(h),typeof(kmax))))

function separated_image(grid,eta,grad,y,order)
    order==0 && return V->zero(y.eta)
    K = grid.K
    invK = [iszero(k) ? zero(k) : inv(k) for k in K]
    a = maximum(abs,eta)
    z = eta ./ a
    flat = exp.(-grid.depth .* K) .* grid.keep
    power = Vector{typeof(z)}(undef,order)
    coeff = similar(power)
    source = zero(y.eta)
    for j in 1:order
        power[j] = j==1 ? z : power[j-1] .* z
        previous = j==1 ? flat : coeff[j-1]
        coeff[j] = previous .* (-a/j) .* K
        for i in 1:2
            source .+= im .* coeff[j] .* grid.k[i] .* invK.^2 .*
                        fourier(grid,power[j] .* grad[i])
        end
    end
    function correction(V)
        delta = copy(source)
        for j in 1:order
            delta .-= coeff[j] .* invK .* fourier(grid,power[j] .* V)
        end
        # Subtract the flat image analytically, before transforming back.
        total = delta .- flat .* (y.psi .+ invK .* fourier(grid,V))
        value = zero(V)
        for j in 1:order
            value .+= power[j] .* physical(grid,coeff[j] .* total)
        end
        flat .* delta .+ fourier(grid,value)
    end
end

function image_plan(grid::Grid{2,T},eta,bed,quadrature,kernel) where T
    isinf(grid.depth) && return (:none,nothing)
    if bed==:fourier || (bed==:auto && (quadrature!=:expanded || kernel==:direct))
        return (:fourier,nothing)
    end
    kmax = maximum(grid.K[grid.keep])
    # At roundoff-scale depth use the expm1 difference directly, even
    # when the polynomial would need only a single nonconstant term.
    if bed==:auto && kmax*(grid.depth+min(zero(T),minimum(eta))) <= eps(T)
        return (:fourier,nothing)
    end
    q = plane_image_order(eta,grid.depth,kmax,T)
    !isnothing(q) && return (:series,q)
    bed==:series && throw(ArgumentError("bed = :series needs more than 24 non-constant terms (25 total terms). Use :auto or :fourier."))
    (:fourier,nothing)
end

function flux_options(grid::Grid{2,T};iterations=3,tol=nothing,maxiter=40,
                      radius=nothing,cache_bytes=256*1024^2,kernel=:cached,quadrature=:staggered,
                      terms=1,bed=:auto,convolution=:auto,kwargs...) where T
    isempty(kwargs) || throw(ArgumentError("unknown plane options $(keys(kwargs))"))
    opts = iteration_options(T,iterations,tol,maxiter)
    cache_bytes = count_arg(cache_bytes,"cache_bytes")
    terms = count_arg(terms,"terms")
    convolution in (:auto,:float64,:extended) ||
        throw(ArgumentError("unknown convolution option $convolution"))
    bed in (:auto,:fourier,:series) ||
        throw(ArgumentError("unknown 2D bed option :$bed; expected one of (:auto, :fourier, :series)"))
    quadrature in (:staggered,:subtracted,:expanded) ||
        throw(ArgumentError("unknown 2D quadrature :$quadrature; expected one of (:staggered, :subtracted, :expanded)"))
    terms isa Int && (terms in 1:2 || (terms==0 && quadrature!=:expanded)) ||
        throw(ArgumentError("terms = $terms is invalid for quadrature = :$quadrature; use 1 or 2 with :expanded"))
    kernel in (:cached,:direct) ||
        throw(ArgumentError("unknown 2D kernel option :$kernel; expected one of (:cached, :direct)"))
    spec = plane_window_spec(grid,radius)
    r = isnothing(radius) ? nothing : spec.r
    (;opts...,radius=r,cache_bytes,kernel,quadrature,terms,bed,convolution)
end

function flux_plan(grid::Grid{2},eta; iterations,tol,maxiter,radius,cache_bytes,kernel,
                   quadrature,terms,bed,convolution,projection)
    expansion = quadrature==:expanded ? terms : 0
    spec = plane_window_spec(grid,radius)
    budget = kernel==:cached ? cache_bytes : 0
    wide = wide_convolution(grid,eta,expansion,tol,convolution)
    bed_strategy,bed_order = image_plan(grid,eta,bed,quadrature,kernel)
    storage = all(iszero,eta) ? 0 : spec.storage
    (;bed_strategy,bed_order,wide_precision=wide,
      pair_storage_bytes=storage,streaming=storage>budget)
end

function boundary_flux(grid::Grid{2,T},y,eta,s,u;iterations,tol,maxiter,radius,cache_bytes,kernel,
                       quadrature,terms,bed,convolution,reuse) where T
    expansion = quadrature==:expanded ? terms : 0
    strategy, order = image_plan(grid,eta,bed,quadrature,kernel)
    m = length(eta)
    budget = kernel==:cached ? cache_bytes : 0
    K = grid.K
    E = isinf(grid.depth) ? zero(K) : image_factor.(K,grid.depth)
    # Both surface and image now refer to the mean surface.
    shifted = eta
    V1 = K .* y.psi
    V2 = -K .* fourier(grid,shifted .* physical(grid,V1))
    for d in 1:2
        V2 .-= im .* grid.k[d] .* fourier(grid,shifted .* u[d])
    end
    phi = physical(grid,remove_dc(y.psi))
    apply,b,phase,storage = plane_kernels(grid,shifted,s,phi,radius,budget,quadrature,expansion)
    # Evaluate the half-grid integral, translate back, and discard out-of-band modes.
    V3 = K .* conj.(phase) .* fourier(grid,b)
    wide = wide_convolution(grid,shifted,expansion,tol,convolution)
    conv = wide ? WidePlane(grid) : grid
    W = wider(T)
    heights = wide ? W.(shifted) : shifted
    gradients = wide ? map(a->W.(a),u) : u
    for l in 1:expansion
        term = expanded_third(conv,heights,gradients,2l+1)
        V3 .+= K .* Complex{T}.(term)
    end
    C = K ./ (1 .+ E)
    base = grid.G .* y.psi .+ (V2 .+ V3) ./ (1 .+ E)
    remaining = budget>=storage ? budget-storage : budget
    store = checked_product(sizeof(Complex{T}),m,count(grid.keep)-1) <= remaining
    image = strategy==:series ? separated_image(grid,eta,u,y,order) : bed_image(grid,eta,u,y,store)
    eta2 = shifted.^2
    D(f) = physical(grid,K .* fourier(grid,f))
    function update(V)
        global4 = fourier(grid,eta2 .* D(V) .- 2 .* shifted .* D(shifted .* V) .+ D(eta2 .* V))
        local4 = conj.(phase) .* fourier(grid,apply(V))
        values = wide ? W.(V) : V
        for l in 1:expansion
            term = expanded_fourth(conv,heights,values,2l+2)
            local4 .+= Complex{T}.(term)
        end
        physical(grid,project(grid,base .+ C .* (local4 .- global4 ./ 2 .+ image(V))))
    end
    iterate_flux(update,physical(grid,project(grid,base)),iterations,tol,maxiter)
end

# The Bernoulli trace contains sums of two native wavevectors. Treat the
# original working mesh as its native mesh and pad again for the products
# in the integral equation. This gives the same strict Fourier rectangle
# to the iteration, both bed images, and the image error estimate.
function _bernoulli_plane(grid::Grid{2,T}, eta, chi, opts) where T
    plane = Grid(T, size(eta); lengths=grid.lengths, depth=grid.depth,
                 g=grid.g, density=grid.density, pad=2)
    trace = state(plane, eta, chi)
    trace.psi[1] = zero(Complex{T})
    heights = check_surface(plane, trace)
    s = gradient(plane, trace.eta)
    u = gradient(plane, trace.psi)
    V = solve_flux(plane, trace, heights, s, u; opts...).V
    # These are exact samples of the retained solution. Both Nyquist
    # lines were excluded by the projection on the larger plane.
    restrict(a) = a[1:2:end, 1:2:end]
    flux = restrict(V)
    flux .-= sum(flux) / length(flux)
    constant = sum(chi .- eta .* flux) / length(eta)
    return (; grad=map(restrict, u), flux, constant)
end
