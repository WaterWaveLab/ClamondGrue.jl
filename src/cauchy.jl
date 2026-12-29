# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Clamond & Grue (2001), (2.6). V is MINUS their streamfunction derivative.
# For r=x'-x, d=eta'-eta, D=d/r, s=eta_x, the regular kernels multiplying
# V' and phi_x' inside the Hilbert transform are A and D*A respectively.
function periodic_pair(r,d,s,L,cubic)
    a = typeof(L)(π)/L
    w,c = sincos(a*r)
    if cubic
        return a^2*d/w^2 * (a*d*c/w-s), zero(a)
    end
    # Multiply the hyperbolic numerator and denominator by 4 exp(-2|ad|).
    x = -2*abs(a*d)
    t,u = exp(x),-expm1(x)
    den = u^2 + 4t*w^2
    M = a*(c/w)*(u^2/den)
    P = a*sign(d)*u*(1+t)/den
    M-s*P, d*a^2/w^2-P-s*M
end

function local_pair(r,d,s,cubic)
    D = d/r
    a = D*(D-s)/r
    cubic ? (a,zero(a)) : (a/(1+D^2),D*a/(1+D^2))
end

# Differentiated image in (B1), with the flat image handled as a multiplier.
# Exponentials with negative arguments keep the deep limit well scaled.
function image_pair(r,b,L)
    T = typeof(L)
    a = 2*T(π)/L
    x = a*b
    if iszero(r)
        P = x < sqrt(eps(T)) ? inv(b) + a*x/12 : (a/2)*(1+exp(-x))/(-expm1(-x))
        return zero(T),P
    end
    t = exp(-x)
    den = (-expm1(-a*b))^2 + 4t*sin(a*r/2)^2
    (a*t*sin(a*r)/den, -a/2*expm1(-2*x)/den)
end

function window_cells(r,dx)
    q = r/dx
    isfinite(q) && q < typemax(Int)÷4 || throw(ArgumentError("radius $r is too large for spacing $dx"))
    round(Int,q)
end

function line_radius_cells(L,m,radius)
    dx = L/m
    periodic = isinf(radius)
    radius>0 || throw(ArgumentError("radius = $radius must be > 0 (or Inf for all periodic images)"))
    rmax = periodic ? 0 : window_cells(radius,dx)
    if !periodic && !(rmax>=1 && isapprox(rmax*dx,radius))
        nearest = max(1,rmax)*dx
        throw(ArgumentError("radius = $radius must be a positive integer multiple of working spacing dx = $dx (nearest valid: $nearest)"))
    end
    periodic, rmax, dx
end

function line_kernels(grid,eta,s,curvature,u,radius,cubic,h=grid.depth)
    L = grid.lengths[1]
    m = length(eta)
    periodic, rmax, dx = line_radius_cells(L,m,radius)
    # A local deep-water stencil only needs its actual band.
    compact = !periodic && isinf(h) && 2rmax+1<m
    T = eltype(eta)
    rows = compact ? 2rmax+1 : m
    checked_product(sizeof(T),rows,m)
    A = zeros(T,rows,m)
    b = zeros(T,m)
    for i in 1:m
        for l in (periodic ? (0:m-1) : (-rmax:rmax))
            j = mod1(i+l,m)
            r,d = l*dx,eta[j]-eta[i]
            if l==0
                v = s[i]*curvature[i]/2
                p,q = cubic ? (v,zero(v)) : (v/(1+s[i]^2),s[i]*v/(1+s[i]^2))
            else
                p,q = periodic ? periodic_pair(r,d,s[i],L,cubic) : local_pair(r,d,s[i],cubic)
            end
            weight = dx/T(π) / (!periodic && abs(l)==rmax ? 2 : 1)
            A[compact ? l+rmax+1 : j,i] += weight*p
            b[i] += weight*q*u[j]
        end
        if isfinite(h)
            for j in 1:m
                r = (j-i)*dx
                K,P = image_pair(r,(h+eta[i])+(h+eta[j]),L)
                K0,P0 = image_pair(r,2h,L)
                A[j,i] += dx/T(π)*(K0-K+s[i]*P)
                b[i] += dx/T(π)*(P0-P-s[i]*K)*u[j]
            end
        end
    end
    A,b
end

function apply_kernel(A,V)
    size(A,1)==length(V) && return transpose(A)*V
    half = size(A,1)÷2
    wrap = [V[end-half+1:end]; V; V[1:half]]
    [dot(view(A,:,i),view(wrap,i:i+2half)) for i in eachindex(V)]
end

# Only grid-dependent coefficients live across stages. The zero offset has
# a removable singularity in the surface pair, but not in the bed formula.
function line_tables(L,m,h,K,G)
    a = typeof(L)(π)/L
    T = typeof(L)
    t0 = exp(-4*(a*h))
    offsets = -(m-1):(m-1)
    w,c = sinpi.(T.(offsets) ./ m),cospi.(T.(offsets) ./ m)
    w2,sc = w.^2,w .* c
    den = expm1(-4*(a*h))^2 .+ 4t0 .* w2
    den[m] = one(T)
    K0,P0 = 4a*t0 .* sc ./ den, -a*expm1(-8*(a*h)) ./ den
    K0[m],P0[m] = image_pair(zero(T),2h,L)
    w[m] = w2[m] = one(T)
    cotangent = a .* c ./ w
    inverse = a^2 ./ w2
    H = [j==1 || j==m÷2+1 ? 0im : j<=m÷2 ? 1im : -1im for j in 1:m]
    invE = isinf(h) ? ones(T,m) : inv.(1 .+ image_factor.(K,h))
    inverseG = [iszero(x) ? zero(T) : inv(x) for x in G]
    (; w2,sc,cotangent,inverse,K0,P0,H=Complex{T}.(H),invE,inverseG)
end

# On a fixed graph both pair matrices are independent of the potential.
# Store the second one only when another trace will follow in this stage.
function cached_kernels(grid,eta,s,curvature,u,h=grid.depth,Q=nothing)
    L = grid.lengths[1]
    m = length(eta)
    a = typeof(L)(π)/L
    T = eltype(eta)
    weight = L/(m*T(π))
    heights = a .* (eta .- (maximum(eta)/2+minimum(eta)/2))
    sh,ch = sinh.(heights),cosh.(heights)
    e = isfinite(h) ? exp.((-2a) .* (h .+ eta)) : nothing
    (;w2,sc,cotangent,inverse,K0,P0) = grid.tables
    A,b = Matrix{T}(undef,m,m),zeros(T,m)
    # The diagonal surface part is temporarily zero. Add its analytic
    # value afterwards. At the diagonal the image has zero horizontal offset.
    @inbounds for i in 1:m
        total = zero(T)
        @simd for j in 1:m
            l = j-i+m
            z = sh[j]*ch[i]-ch[j]*sh[i]
            t = ch[j]*ch[i]-sh[j]*sh[i]
            iden = inv(w2[l]+z*z)
            M = cotangent[l]*z*z*iden
            P = a*z*t*iden
            p = M-s[i]*P
            q = (eta[j]-eta[i])*inverse[l]-P-s[i]*M
            if isfinite(h)
                r = e[i]*e[j]
                if j==i
                    K,P = image_pair(zero(T),2*(h+eta[i]),L)
                else
                    diff = r>T(19)/20 ? -expm1(-2a*((h+eta[i])+(h+eta[j]))) : 1-r
                    scale = a/(diff^2+4r*w2[l])
                    K,P = scale*4r*sc[l],scale*diff*(1+r)
                end
                p += K0[l]-K+s[i]*P
                q += P0[l]-P-s[i]*K
            end
            A[j,i] = weight*p
            isnothing(Q) || (Q[j,i] = weight*q)
            total += q*u[j]
        end
        diag = s[i]*curvature[i]/(2*(1+s[i]^2))
        A[i,i] += weight*diag
        isnothing(Q) || (Q[i,i] += weight*s[i]*diag)
        b[i] = weight*(total+s[i]*diag*u[i])
    end
    A,b
end

# For a thin fluid layer, direct sampling of the reflected kernel aliases
# a narrow peak. Sum its Fourier series instead, including both signs by
# taking twice the real part of the positive modes.
function line_image(grid,eta)
    m = length(eta)
    pos = 2:m÷2
    K = grid.K[pos]
    T = eltype(eta)
    checked_product(sizeof(Complex{T}),m,length(K))
    x = coordinates(grid.lengths[1],m)
    B0 = exp.((im .* x .- grid.depth) .* transpose(K))
    scale = exp.((im .* x .- (grid.depth .+ min.(eta,zero(T)))) .* transpose(K))
    dB = scale .* sign.(eta) .* expm1.(-abs.(eta) .* transpose(K))
    B = exp.((im .* x .- (grid.depth .+ eta)) .* transpose(K))
    function image(u,V)
        # Take the difference from the flat image before summation. The
        # two large flat contributions then cancel algebraically.
        f = im .* u .- V
        values = dB * ((B'*f) ./ K) .+ B0 * ((dB'*f) ./ K)
        fourier(grid,(T(2)/m) .* real.(values))
    end
end

function flux_options(grid::Grid{1,T}; approximation=:full, iterations=3, tol=nothing,
                      maxiter=40, radius=nothing, kernel=:direct, bed=:auto, kwargs...) where T
    isempty(kwargs) || throw(ArgumentError("unknown line options $(keys(kwargs))"))
    opts = iteration_options(T,iterations,tol,maxiter)
    radius = positive(T,something(radius,Inf),"radius";infinite=true)
    line_radius_cells(grid.lengths[1],length(grid.K),radius)
    bed in (:auto,:pairs,:fourier) ||
        throw(ArgumentError("unknown 1D bed option :$bed; expected one of (:auto, :pairs, :fourier)"))
    kernel in (:direct,:cached) ||
        throw(ArgumentError("unknown 1D kernel option :$kernel; expected one of (:direct, :cached)"))
    approximation in (:quadratic,:cubic,:quartic,:full) ||
        throw(ArgumentError("unknown 1D approximation :$approximation; expected one of (:full, :quadratic, :cubic, :quartic)"))
    if approximation != :full
        isinf(grid.depth) || throw(ArgumentError("approximation = :$approximation requires depth = Inf"))
        isnothing(tol) || throw(ArgumentError("tol requires approximation = :full"))
    end
    (;approximation,opts...,radius,kernel,bed)
end

function line_mode_choices(grid::Grid{1,T},eta,approximation,radius,kernel,bed) where T
    cubic = approximation==:cubic
    clearance = grid.depth + min(zero(T),minimum(eta))
    thin = 4*T(π)*(clearance/grid.lengths[1])*length(eta) < 42
    modal = isfinite(grid.depth) && (bed==:fourier || (bed==:auto && thin))
    cached = kernel==:cached && isinf(radius) && !cubic &&
             (maximum(eta)-minimum(eta))/grid.lengths[1] <= 2/T(π)
    (; radius, cubic, modal, cached)
end

function flux_plan(grid::Grid{1},eta; approximation=:full, iterations=3, tol=nothing,
                   maxiter=40, radius=Inf, kernel=:direct, bed=:auto, projection=:padded)
    choices = line_mode_choices(grid,eta,approximation,radius,kernel,bed)
    m = length(eta)
    bed_strategy = isinf(grid.depth) ? :none : (choices.modal ? :fourier : :pairs)
    bytes = sizeof(eltype(eta))
    storage = if approximation==:quadratic || all(iszero,eta)
        0
    elseif choices.cached
        checked_product(bytes,m,m,projection in (:good,:balanced) ? 2 : 1)
    else
        periodic, rmax, _ = line_radius_cells(grid.lengths[1],m,choices.radius)
        h = choices.modal ? Inf : grid.depth
        compact = !periodic && isinf(h) && 2rmax+1<m
        checked_product(bytes,compact ? 2rmax+1 : m,m)
    end
    (; bed_strategy, bed_order=nothing, wide_precision=false,
       pair_storage_bytes=storage, streaming=false)
end

function boundary_flux(grid::Grid{1,T},y,eta,slopes,grad;approximation,iterations,tol,
                       maxiter,radius,kernel,bed,reuse) where T
    choices = line_mode_choices(grid,eta,approximation,radius,kernel,bed)
    k = grid.k[1]
    (; H, invE) = grid.tables
    u,s = grad[1],slopes[1]
    function quadratic(psi,ux)
        grid.G .* psi .- (im .* k .* fourier(grid,eta .* ux) .+
          grid.K .* fourier(grid,eta .* physical(grid,grid.K .* psi))) .* invE
    end
    if approximation==:quadratic
        return (; V=physical(grid,quadratic(y.psi,u)),iterations=0,residual=missing)
    end
    cubic = choices.cubic
    curvature = physical(grid,-k.^2 .* y.eta)
    modal = choices.modal
    h = modal ? Inf : grid.depth
    # Avoid subtracting large hyperbolic values for extreme aspect ratios.
    cached = choices.cached
    cached && checked_product(sizeof(T),length(eta),length(eta),reuse ? 2 : 1)
    Q = reuse && cached ? Matrix{T}(undef,length(eta),length(eta)) : nothing
    A,b = cached ? cached_kernels(grid,eta,s,curvature,u,h,Q) :
                   line_kernels(grid,eta,s,curvature,u,radius,cubic,h)
    image = modal ? line_image(grid,eta) : nothing
    function solve(psi,ux,source)
        base = quadratic(psi,ux)
        V2 = physical(grid,base)
        function update(V)
            z = base .- H .* invE .* fourier(grid,source + apply_kernel(A,V))
            isnothing(image) || (z .+= grid.K .* invE .* image(ux,V))
            physical(grid,z)
        end
        if cubic || approximation==:quartic
            start = cubic ? physical(grid,grid.K .* psi) : V2
            return (; V=update(start),iterations=1,residual=missing)
        end
        iterate_flux(update,V2,iterations,tol,maxiter)
    end
    solution = solve(y.psi,u,b)
    isnothing(Q) && return solution
    # Recompute the source and initial iterate even for a small change of
    # trace. This preserves the meaning of a fixed substitution count.
    again(psi,ux) = solve(psi,ux,transpose(Q)*ux)
    (; solution...,again)
end
