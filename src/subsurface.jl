# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

"""
    WaterWaveBase.subsurface_velocity(p::Union{Grid, ClamondGrueProblem}, y::State, points; kwargs...)

Evaluate the fluid velocity at each point, in input order. Supply an iterable
of tuples or vectors `(x, z)` or `(x, y, z)`. Horizontal coordinates are
periodic. The last component points up. Points on the bed are allowed.

For a flat line each Fourier mode continues directly to the target. Curved
lines use the periodic Cauchy integral and bed reflection of
[Clamond and Grue (2001)](@cite:Clamond2001), with refined quadrature
near the surface. In two horizontal dimensions the Fourier form of the Green
integral of [Fructus et al. (2005)](@cite:Fructus2005) requires points strictly
below the lowest surface sample on the padded grid.

The physical potential trace determines the flux, independently of the
evolution projection. Solver keywords override the problem settings. The
default flux tolerance is `64eps(T)` when the evolution uses a fixed count.

```jldoctest
using ClamondGrue: Grid, state
import WaterWaveBase
p = Grid(16)
y = state(p, 0, sin)
u, w = only(WaterWaveBase.subsurface_velocity(p, y, [(0, -1)]))
u ≈ exp(-1) && abs(w) < 1e-14

# output
true
```
"""
function WaterWaveBase.subsurface_velocity(p::Union{Grid, ClamondGrueProblem}, y::State,
                                           points; kwargs...)
    return _interior(get_grid(p), y, points, Val(false), merge(get_options(p), (; kwargs...)))
end

"""
    WaterWaveBase.subsurface_kinematics(p::Union{Grid, ClamondGrueProblem}, y::State, points; kwargs...)

Return `(; velocity, acceleration, pressure)` for each point accepted by
`WaterWaveBase.subsurface_velocity`. Acceleration follows a fluid
particle. Pressure is the dynamic pressure relative to the still-water
hydrostatic profile. Add `-ρgz` to recover pressure relative to the atmosphere.

In the surface variables of [Zakharov (1968)](@cite:Zakharov1968), the
Eulerian time derivative `χ = ∂ₜΦ` has trace `-gη - |v|²/2`. A second
harmonic solve on the same graph gives its gradient, as in the boundary
formulation of [Lannes (2013)](@cite:Lannes2013). The result includes the
convective acceleration `(∇²Φ)v` and the spatial constant in `χ`. On a
plane the second solve pads the working mesh again to retain the sum
frequencies of the velocity products.

```jldoctest
using ClamondGrue: Grid, state
import WaterWaveBase
p = Grid(16; depth=1, g=10, density=1000)
y = state(p, 0.125, 0)
r = only(WaterWaveBase.subsurface_kinematics(p, y, [(0, -1)]))
r.pressure ≈ 1250 && all(iszero, r.acceleration)

# output
true
```
"""
function WaterWaveBase.subsurface_kinematics(p::Union{Grid, ClamondGrueProblem}, y::State,
                                             points; kwargs...)
    return _interior(get_grid(p), y, points, Val(true), merge(get_options(p), (; kwargs...)))
end

# Evaluate the retained Fourier polynomial at the target, including off-grid crests.
function _graph_height(grid::Grid{D,T}, A, point) where {D,T}
    height = zero(T)
    for i in eachindex(A)
        grid.keep[i] || continue
        phase = sum(d -> grid.k[d][i] * point[d], 1:D)
        height += real(A[i] * cis(phase))
    end
    return height / length(A)
end

function _targets(grid::Grid{D,T}, A, points, trough) where {D,T}
    targets = NTuple{D+1,T}[]
    gap = T(Inf)
    for point in points
        point isa Union{Tuple,AbstractVector} && length(point) == D + 1 ||
            throw(ArgumentError("supply each point as a tuple or vector of $(D+1) coordinates, got $point"))
        all(t -> t isa Real && !(t isa Bool) && isfinite(t), point) ||
            throw(ArgumentError("expected finite real, non-Boolean coordinates, got $point"))
        coords = ntuple(j -> T(point[firstindex(point) + j - 1]), D + 1)
        all(isfinite, coords) || throw(ArgumentError("point $point overflows $T"))
        p = ntuple(D + 1) do j
            j > D && return coords[j]
            L = grid.lengths[j]
            x = mod(coords[j], L)
            x == L ? zero(T) : x
        end
        z = last(p)
        height = _graph_height(grid, A, p)
        if !(-grid.depth <= z < height)
            throw(DomainError(point, "at $point choose -depth = $(-grid.depth) ≤ z < η = $height " *
                                     "(local surface height), got z = $z"))
        end
        if D == 2 && z >= trough
            throw(DomainError(point, "the separated periodic Green representation requires targets " *
                "strictly below the minimum trough elevation, z < min(η) = $trough " *
                "on the working grid. Here z = $z, local η = $height and depth = $(grid.depth)"))
        end
        gap = min(gap, height - z)
        push!(targets, p)
    end
    return targets, gap
end

# Take only the boundary-solve options. The physical solve always uses the
# padded graph and full integral equation, even for a modified evolution.
function _physical_options(::Type{T}; method, projection, approximation=:full, tol, kwargs...) where T
    target = isnothing(tol) ? 64eps(T) : tol
    return (; kwargs..., tol=target)
end

function _interior_flux(grid, y, eta, s, u, opts)
    V = solve_flux(grid, y, eta, s, u; opts...).V
    all(isfinite, V) || throw(StageFailure("nonfinite interior boundary flux"))
    # The flux of a periodic harmonic potential through the entire graph vanishes.
    return V .- sum(V) / length(V)
end

function _interior(grid::Grid{D,T}, y::State, points, kin::Val{K}, opts) where {D,T,K}
    # Validate method, projection and all flux keywords even for empty batches.
    validated = get_options(ClamondGrueProblem(grid; opts...))
    physical_opts = _physical_options(T; validated...)
    eta = check_surface(grid, y)
    trough = minimum(eta)
    targets, gap = _targets(grid, y.eta, points, trough)
    U = NTuple{D+1,T}
    R = K ? NamedTuple{(:velocity, :acceleration, :pressure),Tuple{U,U,T}} : U
    out = Vector{R}(undef, length(targets))
    isempty(out) && return out

    trace = State(y.eta, remove_dc(project(grid, y.psi)))
    s, u = gradient(grid, trace.eta), gradient(grid, trace.psi)
    V = _interior_flux(grid, trace, eta, s, u, physical_opts)
    second = if K
        w = (V .+ inner(s, u)) ./ (one(T) .+ inner(s, s))
        Utop = map((v, slope) -> v .- w .* slope, u, s)
        chi = .-grid.g .* eta .- (inner(Utop, Utop) .+ w.^2) ./ 2
        # Form the product on the padded grid so that twice the largest
        # retained frequency still fits in the working band.
        if D == 2
            _bernoulli_plane(grid, eta, chi, physical_opts)
        else
            A = remove_dc(fourier(grid, chi))
            grad = gradient(grid, A)
            flux = _interior_flux(grid, State(y.eta, A), eta, s, grad, physical_opts)
            constant = sum(chi .- eta .* flux) / length(eta)
            (; chi, grad, flux, constant, A)
        end
    end
    if D == 1 && all(==(trough), eta)
        _flat_line!(out, grid, targets, trough, trace.psi, second, kin)
    else
        _evaluate_interior!(out, grid, targets, gap, trough, eta, s, u, V, second, kin)
    end
    return out
end

# On a flat graph the two vertical factors are cosh(κ(z+h))/cosh(κ(b+h))
# and sinh(κ(z+h))/cosh(κ(b+h)). Factor out the growing exponentials
# and take the odd difference with expm1, even one ulp above the bed.
function _flat_line!(out, grid::Grid{1,T}, targets, b, psi, second, ::Val{K}) where {T,K}
    h = grid.depth
    depth = h + b
    m = length(psi)
    for (i, (x,z)) in enumerate(targets)
        ux = w = xx = xz = tx = tz = zero(T)
        chi = K ? second.constant : zero(T)
        du = dw = dxx = dxz = dtx = dchi = zero(T)
        near = maximum(grid.K) * (b - z) < one(T)
        # Each positive wavenumber represents a conjugate pair. The
        # quadratic trace fits strictly below the working Nyquist.
        for j in 2:m÷2
            k = grid.K[j]
            top = k * (z - b)
            bed = -2 * (k * (z + h))
            phase = cis(k*x) * ((T(2) / m) / (1 + exp(-2 * (k * depth))))
            even = exp(top) * (1 + exp(bed))
            odd = exp(top) * (-expm1(bed))
            f = phase * psi[j]
            ux -= k * imag(f) * even
            w  += k * real(f) * odd
            if K
                ft = phase * second.A[j]
                xx -= k^2 * real(f) * even
                xz -= k^2 * imag(f) * odd
                chi += real(ft) * even
                tx -= k * imag(ft) * even
                tz += k * real(ft) * odd
                if near
                    # Differences from the surface, factored before they
                    # round away. Dynamic pressure can be of order h².
                    mirror = top + bed
                    deven = expm1(top) * expm1(mirror)
                    dodd = -expm1(top) * (1 + exp(mirror))
                    du -= k * imag(f) * deven
                    dw += k * real(f) * dodd
                    dxx -= k^2 * real(f) * deven
                    dxz -= k^2 * imag(f) * dodd
                    dchi += real(ft) * deven
                    dtx -= k * imag(ft) * deven
                end
            end
        end
        velocity = (ux, w)
        if K
            az = tz + xz*ux - xx*w
            if near
                # On the flat surface Bernoulli gives p_dyn = ρgb and
                # its tangential derivative gives zero horizontal acceleration.
                ax = -dtx - xx*du - xz*dw - dxx*(ux+du) - dxz*(w+dw)
                pressure = grid.density * (grid.g*b + dchi + ux*du + w*dw + (du^2 + dw^2)/2)
            else
                ax = tx + xx*ux + xz*w
                pressure = -grid.density * (chi + (ux^2 + w^2)/2)
            end
            out[i] = (; velocity, acceleration=(ax, az), pressure)
        else
            out[i] = velocity
        end
    end
end

# Close to a pole, write the integral of f as the quotient of the integrals
# of f and 1. The error then integrates (f(γ) - f(Z)) C(γ - Z), whose pole
# is removable. Integrating by parts replaces the double pole for q' by
# the single pole times d(q ∘ γ)/ds. The same operation on the logarithmic
# layer gives the analytic potential F with d Im(F ∘ γ)/ds = -Vχ.
function _close_densities(grid, slope, u, V, second, refine)
    k = only(grid.k)
    trace = complex.(u, .-V) ./ complex.(one(eltype(k)), slope)
    # Differentiate the two real traces separately. In a shallow layer the
    # vertical component can be many orders smaller than the horizontal one.
    derivative(v) = refine(only(gradient(grid, fourier(grid, v))))
    Jx = complex.(derivative(real.(trace)), derivative(imag.(trace)))
    primitive = fourier(grid, second.flux)
    for i in eachindex(k)
        primitive[i] = iszero(k[i]) ? zero(eltype(primitive)) : im * primitive[i] / k[i]
    end
    # Set the constant by <F(γ)γ'> = <χ - η Vχ>, real also at the bed.
    primitive[1] = -sum(slope .* second.chi)
    return Jx, refine(physical(grid, primitive))
end

# Split the real Nyquist coefficient equally between its two travelling waves.
function _refine_line(v::Vector{T}, m) where T
    n = length(v)
    n == m && return v
    A = fft(complex.(v))
    B = zeros(Complex{T}, m)
    j = n ÷ 2
    copyto!(B, 1, A, 1, j)
    copyto!(B, m-j+2, A, j+2, j-1)
    B[j+1] = B[m-j+1] = real(A[j+1]) / 2
    return real.(ifft(B)) .* (T(m) / n)
end

# C = a cot(a r), dC/d(target) = a² csc²(a r). The third value is
# |1 - t|, the periodic logarithmic Green kernel's argument.
@inline function _contour_kernel(dx, dz, a)
    if iszero(dz)
        s, c = sincos(a * dx)
        return complex(a * c / s), complex((a / s)^2), 2abs(s)
    end
    b = copysign(a, dz)
    r = -2 * (b * dz)
    θ = b * dx
    s, c = sincos(θ)
    e = exp(r)
    # Resolve 1 - exp(r + 2iθ) even when both r and θ are small.
    den = complex(-expm1(r) + 2 * e*s*s, -2 * e*s*c)
    t = e * complex(c*c - s*s, 2s*c)
    C = -im * b * (1 + t) / den
    return C, -4 * (a / den)^2 * t, abs(den)
end

# Let H and t be the heights of the source and target above the bed.
# The two cotangents have common denominator sin(a r) sin(a r_b).
# The numerators of their difference and sum are -i a sinh(2aH) and
# a sin(2a(dx-it)). Scale all three by 4exp(-2a max(H,t)) and form
# the small real and imaginary parts separately, before division.
@inline function _reflected_pair(dx, dz, H, t, a)
    s, c = sincos(a*dx)
    decay = exp(-2 * (a*abs(dz)))
    source, target = dz >= 0 ? (one(a), decay) : (decay, one(a))
    even = target * (1 + exp(-4 * (a*t)))
    odd = target * (-expm1(-4 * (a*t)))
    product = sign(dz) * expm1(-2 * (a*abs(dz))) * expm1(-2 * (a*(H+t)))
    den = complex(2s*s*even + product, -2s*c*odd)
    difference = complex(zero(a), 2a * source * expm1(-4 * (a*H))) / den
    total = 2a * complex(2s*c*even, (s*s-c*c)*odd) / den
    return difference, total
end

# J C - conj(J) B = Re(J) (C-B) + i Im(J) (C+B).
@inline _paired_layer(J, difference, total) = real(J)*difference + im*imag(J)*total

function _evaluate_interior!(out, grid::Grid{1,T}, targets, gap, trough, eta, s, u, V,
                             second, kin) where T
    L = only(grid.lengths)
    n = length(eta)
    m = n
    if gap < 3 * (L / n) && n < 4096
        goal = ceil(Int, 6 * (L / max(gap, L / 4096)))
        m = nextpow(2, min(4096, max(n, goal)))
    end
    # Below one mesh spacing the paired integral resolves the vertical
    # velocity through horizontal differences of neighbouring samples.
    # Interpolate and accumulate with guard digits in that regime.
    R = T === Float32 ? Float64 : grid.depth + trough < L / m ? wider(T) : T
    _line_quadrature!(out, grid, targets, gap, eta, s, u, V, second, kin, m, R)
end

function _line_quadrature!(out, grid::Grid{1,T}, targets, gap, eta, s, u, V,
                           second, ::Val{K}, m, ::Type{R}) where {T,K,R}
    L, h = R(only(grid.lengths)), R(grid.depth)
    a = R(π) / L
    refine(v) = _refine_line(convert(Vector{R}, v), m)
    heights = refine(eta)
    J = complex.(refine(only(u)), .-refine(V))
    # A trapezoidal pole at distance δ contributes an alias of order
    # exp(-2π m δ/L). Compensate it when it can exceed the working precision.
    close = 2a * gap * m < -log(eps(T)) + 6
    coincidence = max(floatmin(R), eps(R) * (L / m))
    slope = refine(only(s))
    if K
        chi = refine(second.chi)
        flux = refine(second.flux)
        Jt = complex.(refine(only(second.grad)), .-flux)
        if close
            Jx, stream = _close_densities(grid, only(s), only(u), V, second, refine)
        end
    end
    for (i, (x, z)) in enumerate(targets)
        q = dq = qt = zero(Complex{R})
        scalar = zero(R)
        F = zero(Complex{R})
        # Subtract a real constant before taking the quotient, so the
        # small imaginary velocity is independent of a large local current.
        nearest = mod(round(Int, (x/L)*m), m) + 1
        current = close && isfinite(h) ? real(J[nearest]) : zero(R)
        # At infinite depth the lower edge contributes only to the
        # integral of the constant function.
        weight = isinf(h) ? -im * (a*m) : zero(Complex{R})
        for j in eachindex(heights)
            dx = (j - 1) * (L / m) - x
            abs(dx) > L / 2 && (dx -= copysign(L, dx))
            dz = heights[j] - z
            tangent = complex(one(R), slope[j])
            if close && max(abs(dx), abs(dz)) <= coincidence
                # Take the removable limit before the reciprocal can
                # overflow, including when interpolation rounds the gap to zero.
                weight, q = tangent, J[j] - current*tangent
                if K
                    dq, qt = Jx[j], Jt[j]
                    F = tangent * (chi[j] - second.constant)
                end
                break
            end
            if close
                if isinf(h)
                    difference = total = first(_contour_kernel(dx, dz, a))
                else
                    difference, total = _reflected_pair(dx, dz, h + heights[j], h + z, a)
                end
                q += _paired_layer(J[j] - current*tangent, difference, total)
                weight += _paired_layer(tangent, difference, total)
                if K
                    qt += _paired_layer(Jt[j], difference, total)
                    dq += _paired_layer(Jx[j], difference, total)
                    value = tangent * complex(chi[j] - second.constant, stream[j])
                    F += _paired_layer(value, difference, total)
                end
                continue
            end
            C, Cp, d = _contour_kernel(dx, dz, a)
            B, Bp, b = isinf(h) ? (zero(C), zero(Cp), one(T)) :
                _contour_kernel(dx, -((h + heights[j]) + (h + z)), a)
            q += J[j] * C - conj(J[j]) * B
            if K
                qt += Jt[j] * C - conj(Jt[j]) * B
                dq += J[j] * Cp - conj(J[j]) * Bp
                # The unscaled Green function is -log|2sin(a r)|/(2π).
                # Peel off its linear part and the mean double layer to
                # expose <χ - η Vχ>. The image reverses the source normal's
                # vertical component. At infinite depth subtract (z + η)/(2L).
                G = -log(d) - log(b) - 2a * max(z - heights[j], zero(T))
                D = slope[j] * real(C + B) + (imag(C) + a) - (isinf(h) ? zero(T) : imag(B) - a)
                scalar += G * flux[j] - D * chi[j]
            end
        end
        scale = close ? inv(weight) : im / (2a * m)
        q = q * scale + current
        ux, w = real(q), z == -h ? zero(T) : -imag(q)
        velocity = (ux, w)
        if K
            dq *= scale
            qt *= scale
            potential = second.constant + (close ? real(F * scale) : scalar / (2a * m))
            ax = real(qt) + real(dq)*ux - imag(dq)*w
            az = z == -h ? zero(T) : -imag(qt) - imag(dq)*ux - real(dq)*w
            pressure = -grid.density * (potential + (ux^2 + w^2) / 2)
            out[i] = (; velocity, acceleration=(ax, az), pressure)
        else
            out[i] = velocity
        end
    end
end

# Factor the evanescent modes at the lowest sampled elevation. Both the
# source and the target exponentials then have nonpositive real parts.
function _plane_coefficients(grid::Grid{2,T}, trough, eta, u, V, second, ::Val{K}) where {T,K}
    x = (0:size(eta,1)-1) .* (grid.lengths[1] / size(eta,1))
    y = (0:size(eta,2)-1) .* (grid.lengths[2] / size(eta,2))
    modes = Tuple{T,T,T,Complex{T},Complex{T}}[]
    sizehint!(modes, K ? length(eta) : count(grid.keep))
    for l in CartesianIndices(grid.K)
        κ = grid.K[l]
        iszero(κ) && continue
        native = grid.keep[l]
        # Only χ needs the product band. Exclude the two working Nyquist
        # lines, exactly as in the projected second solve.
        native || (K && l[1] != size(eta,1)÷2 + 1 && l[2] != size(eta,2)÷2 + 1) || continue
        kx, ky = grid.k[1][l], grid.k[2][l]
        px, py = cis.(-kx .* x), cis.(-ky .* y)
        c = ct = zero(Complex{T})
        for j in axes(eta,2), i in axes(eta,1)
            E = px[i] * py[j] * exp(κ * (trough - eta[i,j]))
            if native
                c += E * complex(V[i,j], -(kx * u[1][i,j] + ky * u[2][i,j]) / κ)
            end
            if K
                ux, uy = second.grad
                ct += E * complex(second.flux[i,j], -(kx * ux[i,j] + ky * uy[i,j]) / κ)
            end
        end
        scale = inv(2κ * length(eta))
        push!(modes, (kx, ky, κ, c * scale, ct * scale))
    end
    return modes
end

function _evaluate_interior!(out, grid::Grid{2,T}, targets, gap, trough, eta, s, u, V,
                             second, kin::Val{K}) where {T,K}
    modes = _plane_coefficients(grid, trough, eta, u, V, second, kin)
    h = grid.depth
    for (i, (x, y, z)) in enumerate(targets)
        vx = vy = w = zero(T)
        xx = xy = xz = yy = yz = zz = zero(T)
        tx = ty = tz = zero(T)
        chi = K ? second.constant : zero(T)
        for (kx, ky, κ, c, ct) in modes
            E = cis(kx*x + ky*y) * exp(κ * (z - trough))
            r = -2 * (κ * (z + h))
            even, odd = one(T) + exp(r), -expm1(r)
            f = E * c
            vx -= kx * even * imag(f)
            vy -= ky * even * imag(f)
            w  += κ * odd * real(f)
            if K
                xx -= kx^2 * even * real(f)
                xy -= kx * ky * even * real(f)
                yy -= ky^2 * even * real(f)
                xz -= kx * κ * odd * imag(f)
                yz -= ky * κ * odd * imag(f)
                zz += κ^2 * even * real(f)
                ft = E * ct
                chi += even * real(ft)
                tx -= kx * even * imag(ft)
                ty -= ky * even * imag(ft)
                tz += κ * odd * real(ft)
            end
        end
        velocity = (vx, vy, w)
        if K
            acceleration = (tx + xx*vx + xy*vy + xz*w,
                            ty + xy*vx + yy*vy + yz*w,
                            tz + xz*vx + yz*vy + zz*w)
            pressure = -grid.density * (chi + (vx^2 + vy^2 + w^2) / 2)
            out[i] = (; velocity, acceleration, pressure)
        else
            out[i] = velocity
        end
    end
end
