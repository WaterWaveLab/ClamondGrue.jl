# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module SubsurfaceTests

import ClamondGrue as CG
import WaterWaveBase as W
using Test: @test, @test_throws, @testset

# Specify the fields throughout the fluid. Differentiate a mode directly,
# using cosh rather than a surface kernel or a reflected Fourier coefficient.
function harmonic(modes, X, z, h, constant=0.0)
    D = length(X)
    T = typeof(z)
    f, v, H = T(constant), zeros(T,D+1), zeros(T,D+1,D+1)
    for (k, amplitude, phase) in modes
        K = sqrt(T(sum(abs2, k)))
        s, c = sincos(sum(k .* X) + phase)
        r = isinf(h) ? exp(K*z) : cosh(K*(h+z)) / cosh(K*h)
        dr = isinf(h) ? K*r : K*sinh(K*(h+z)) / cosh(K*h)
        f += amplitude * c * r
        for d in 1:D
            v[d] -= amplitude * s * k[d] * r
            for j in 1:D
                H[d,j] -= amplitude * c * k[d] * k[j] * r
            end
            H[d,end] -= amplitude * s * k[d] * dr
            H[end,d] = H[d,end]
        end
        v[end] += amplitude * c * dr
        H[end,end] += amplitude * c * K^2 * r
    end
    return f, v, H
end

# Prescribe independent harmonic Φ and χ = ∂ₜΦ. Bernoulli's equation
# determines a non-flat graph on which this pair is an exact instantaneous
# solution, so the pressure and material derivative are known off that graph.
function free_surface(grid, phi, chi, offset, X)
    z = 0.0
    for _ in 1:6
        _, v, H = harmonic(phi, X, z, grid.depth)
        f, grad, _ = harmonic(chi, X, z, grid.depth, offset)
        z -= (grid.g*z + f + sum(abs2, v)/2) /
             (grid.g + grad[end] + sum(v .* H[:,end]))
    end
    return z
end

function compare_fields(grid, phi, chi, offset, points, results, tol)
    for (p, result) in zip(points, results)
        X, z = Base.front(p), last(p)
        _, v, H = harmonic(phi, X, z, grid.depth)
        f, grad, _ = harmonic(chi, X, z, grid.depth, offset)
        @test maximum(abs, result.velocity .- v) < tol
        @test maximum(abs, result.acceleration .- (grad + H*v)) < 5tol
        @test abs(result.pressure + grid.density*(f + sum(abs2, v)/2)) < 5tol
        if z == -grid.depth
            @test iszero(last(result.velocity))
            @test iszero(last(result.acceleration))
        end
    end
end

@testset "Interior fields on exact non-flat flows" begin
    for D in 1:2, h in (Inf, 0.85)
        line = D == 1
        grid = CG.Grid(line ? (64,) : (16,16); depth=h, g=1.7, density=3.25)
        phi = line ? (((1,), 0.081, 0.3), ((3,), -0.016, 0.4)) :
                     (((1,1), 0.023, 0.4), ((1,-1), -0.014, 0.8))
        chi = line ? (((1,), -0.118, 0.1), ((2,), 0.021, -0.3)) :
                     (((1,0), -0.011, 0.3), ((0,1), 0.006, -0.6))
        offset = 0.0027
        height(X) = free_surface(grid, phi, chi, offset, X)
        horizontal = line ? tuple.(CG.nodes(grid)) : tuple.(CG.nodes(grid)...)
        eta = height.(horizontal)
        psi = map((X, z) -> first(harmonic(phi, X, z, h)), horizontal, eta)
        y = CG.state(grid, eta, psi)
        opts = line ? (; projection=:balanced) :
                      (; quadrature=:expanded, terms=2, radius=(π/2, π/2))
        p = CG.ClamondGrueProblem(grid; opts...)
        bottom = isinf(h) ? -1.35 : -h
        points = if line
            crest = height((0.1,))
            @test crest - 0.03 > minimum(eta)
            [(0.1, crest-0.03), (0.1, crest-0.02), (1.27,-0.38),
             (0.72, bottom), (2π + 0.1, crest-0.03)]
        else
            [(0.17, 0.8, -0.24), (-1.2, 1.5, -0.61),
             (1.07, 2.3, bottom), (2π+0.17, 0.8-2π, -0.24)]
        end
        results = W.subsurface_kinematics(p, y, (collect(x) for x in points))
        @test length(results) == length(points)
        @test eltype(results) == NamedTuple{(:velocity,:acceleration,:pressure),
            Tuple{NTuple{D+1,Float64},NTuple{D+1,Float64},Float64}}
        compare_fields(grid, phi, chi, offset, points, results, line ? 3e-14 : 1e-13)
        @test maximum(abs, first(results).velocity .- last(results).velocity) < 1e-14
        velocities = W.subsurface_velocity(grid, y, points; opts...)
        @test velocities == getproperty.(results, :velocity)
        shifted = copy(y)
        shifted.psi[1] += 1e16 * length(y.psi)
        @test W.subsurface_kinematics(p, shifted, points) == results
        if line
            @test W.subsurface_velocity(p, y, points; projection=:good) == velocities
            @test W.subsurface_velocity(p, y, points; projection=:padded) == velocities
            # Check the logarithmic layer directly, isolated from the
            # closer batch that needs pole compensation.
            regular = [(0.1, height((0.1,))-0.05), (0.72, bottom)]
            values = W.subsurface_kinematics(p, y, regular)
            compare_fields(grid, phi, chi, offset, regular, values, 3e-14)
            # The quadrature cap is active at these distances. Exercise a
            # target directly under a node and one between quadrature nodes.
            close = [(x, height((x,))-1e-10) for x in (0.0, 0.1)]
            near = W.subsurface_kinematics(p, y, close)
            compare_fields(grid, phi, chi, offset, close, near, 3e-14)
        else
            @test maximum(eta) > 0 > minimum(eta)
            @test_throws "below the minimum trough" W.subsurface_velocity(p, y, [(0.0,π,0.0)])
        end
    end
end

@testset "Bernoulli constant and double frequency on a flat graph" begin
    for D in 1:2, h in (Inf, 0.71, 0.11)
        line = D == 1
        grid = CG.Grid(line ? (16,) : (12,12); depth=h, density=2.5)
        # The shortest waves place the second harmonic beyond the native
        # cutoff while it is still resolved on the padded grid.
        k = h == 0.11 ? (line ? (5,) : (4,-1)) : (line ? (1,) : (1,-1))
        K = sqrt(sum(abs2,k))
        A = sqrt(5.0) / K
        τ = tanh(K*h)
        phase = 0.23
        phi = ((k, A, phase),)
        chi = ((2 .* k, 5(1-τ^2)/4, 2phase),)
        offset = -5(1+τ^2)/4
        y = CG.state(grid, 0, (X...) -> A*cos(sum(k .* X) + phase))
        bed = isinf(h) ? -800.0 : -h
        points = line ? [(0.3,-0.04), (2.3,bed)] : [(0.3,0.5,-0.04), (2.3,-0.15,bed)]
        results = W.subsurface_kinematics(grid, y, points)
        compare_fields(grid, phi, chi, offset, points, results, 3e-13)
        b = -0.0125
        still = CG.state(grid, b, 2.0)
        r = only(W.subsurface_kinematics(grid, still, points[1:1]))
        @test all(iszero, r.velocity) && all(iszero, r.acceleration)
        @test r.pressure ≈ grid.density * grid.g * b
    end
end

@testset "Physical trace when evolution extends the high modes" begin
    grid = CG.Grid(32)
    x = CG.nodes(grid)
    eta = 0.16cos.(x) .+ 0.06cos.(2x .+ 0.4) .+ 0.02sin.(10x)
    psi = 0.18sin.(x) .- 0.05sin.(2x .- 0.2) .+ 0.015cos.(10x)
    y = CG.state(grid, eta, psi)
    opts = (; kernel=:cached, tol=1e-12)
    p = CG.ClamondGrueProblem(grid; opts..., projection=:balanced)
    @test maximum(abs, CG.normal(p, y).flux .- W.dirichlet_neumann(p, y)) > 1e-8
    points = [(0.41, -0.45), (1.13, -0.6)]
    expected = W.subsurface_kinematics(grid, y, points; opts...)
    @test W.subsurface_kinematics(p, y, points) == expected
    @test W.subsurface_velocity(p, y, points; projection=:good) == getproperty.(expected, :velocity)
    @test_throws CG.FluxFailure W.subsurface_velocity(p, y, points; maxiter=1, tol=eps())
end

@testset "A vanishing ripple preserves the plane pressure harmonic" begin
    h, z = 0.11, -0.04
    point = (0.0, 0.0, z)
    # At the origin Φ = cos(4x) cosh(4(z+h))/(4cosh(4h)) has zero
    # horizontal gradient. Its Bernoulli trace contains the eighth mode.
    τ = tanh(4h)
    w = sinh(4(z+h)) / cosh(4h)
    zz = 4cosh(4(z+h)) / cosh(4h)
    c = (1 - τ^2) / 4
    p0 = (1 + τ^2)/4 - c*cosh(8(z+h))/cosh(8h) - w^2/2
    az0 = 8c*sinh(8(z+h))/cosh(8h) + zz*w
    amplitudes = (0.0, 1e-12, 1e-9, 1e-6)
    results = map((12,20)) do n
        grid = CG.Grid((n,8); depth=h)
        map(amplitudes) do a
            y = CG.state(grid, (x,y) -> a*cos(x), (x,y) -> cos(4x)/4)
            r = only(W.subsurface_kinematics(grid, y, [point]))
            @test r.velocity == only(W.subsurface_velocity(grid, y, [point]))
            @test abs(r.acceleration[3] - az0) < 3e-13 + 12a
            @test abs(r.pressure - p0) < 3e-13 + 5a
            if a == 1e-6
                other = only(W.subsurface_kinematics(grid, y, [point]; bed=:series))
                @test maximum(abs, r.acceleration .- other.acceleration) < 2e-12
                @test abs(r.pressure - other.pressure) < 2e-12
            end
            r
        end
    end
    for run in results
        @test maximum(abs, run[2].acceleration .- run[1].acceleration) < 1e-10
        @test abs(run[2].pressure - run[1].pressure) < 1e-10
    end
    for (coarse, fine) in zip(results...)
        @test maximum(abs, coarse.acceleration .- fine.acceleration) < 1e-10
        @test abs(coarse.pressure - fine.pressure) < 1e-10
    end
end

# A single mode with trace sin(x) on z=b. Evaluate Bernoulli in higher
# precision so pressure differences of order depth squared are resolved.
function flat_reference(x, z, h, b)
    setprecision(BigFloat, 256) do
        X, Z, H, B = BigFloat.((x,z,h,b))
        _, v, Hessian = harmonic((((1,), one(X), -BigFloat(π)/2),), (X,), Z-B, H+B)
        τ = tanh(H+B)
        c = -(1 - τ^2)/4
        χ, grad, _ = harmonic((((2,), c, zero(X)),), (X,), Z-B, H+B, -B-(1+τ^2)/4)
        return v, grad + Hessian*v, -(χ + sum(abs2, v)/2)
    end
end

@testset "Thin flat layers and shifted vertical datum" begin
    for (h,b) in ((1e-12,0.0), (1e-17,0.0), (1f-6,0f0), (1.0, -1.0+2.0^-30))
        T = typeof(h)
        x = T(0.7)
        grid = CG.Grid(T, 16; depth=h)
        wave = CG.state(grid, b, sin)
        points = [(x, (b-h)/2), (x,-h)]
        r = W.subsurface_kinematics(grid, wave, points)
        @test W.subsurface_velocity(grid, wave, points) == getproperty.(r, :velocity)
        @test first(r).velocity[2] > 0
        @test iszero(last(r).velocity[2]) && iszero(last(r).acceleration[2])
        for ((_,z), sample) in zip(points, r)
            v, a, p = flat_reference(x,z,h,b)
            @test sample.velocity isa NTuple{2,T}
            @test sample.pressure isa T
            for d in 1:2
                @test sample.velocity[d] ≈ T(v[d]) rtol=128eps(T)
                @test sample.acceleration[d] ≈ T(a[d]) rtol=1024eps(T)
            end
            @test sample.pressure ≈ T(p) rtol=1024eps(T)
        end
    end
end

@testset "Paired reflected kernels in thin non-flat layers" begin
    for h in (1e-12, 1e-17, 1f-6)
        T = typeof(h)
        grid = CG.Grid(T, 16; depth=h)
        top(x) = T(0.2)*h*cos(x)
        wave = CG.state(grid, top, x -> sin(x)*cosh(h+top(x))/cosh(h))
        points = [(T(x),z) for x in (0.1,0.7,1.0) for z in (-h/2, -h)]
        result = W.subsurface_velocity(grid, wave, points)
        @test result == getproperty.(W.subsurface_kinematics(grid, wave, points), :velocity)
        for ((x,z), (u,w)) in zip(points, result)
            @test u ≈ cos(x)*cosh(h+z)/cosh(h) rtol=128eps(T)
            @test w ≈ sin(x)*sinh(h+z)/cosh(h) rtol=2048eps(T)
            @test z == -h ? iszero(w) : w > 0
        end
    end
end

@testset "Point validation, local surface and empty iterables" begin
    grid = CG.Grid(16)
    wave = CG.state(grid, 0, sin)
    limit = only(W.subsurface_kinematics(grid, wave, [(0.0, -nextfloat(0.0))]))
    @test maximum(abs, limit.velocity .- (1.0, 0.0)) < 1e-14
    @test maximum(abs, limit.acceleration .- (0.0, 1.0)) < 1e-14
    @test abs(limit.pressure) < 1e-14
    for D in 1:2
        grid = CG.Grid(D == 1 ? (16,) : (8,8); depth=1)
        y = CG.state(grid, (x, rest...) -> 0.1cos(x), 0)
        X = D == 1 ? (0.37,) : (0.37, 0.2)
        @test W.subsurface_velocity(grid, y, ()) isa Vector{NTuple{D+1,Float64}}
        empty = W.subsurface_kinematics(grid, y, (p for p in ()))
        @test isempty(empty) && isconcretetype(eltype(empty)) && eltype(empty) <: NamedTuple
        for f in (W.subsurface_velocity, W.subsurface_kinematics)
            @test_throws ArgumentError f(grid, y, [(true, X...)])
            @test_throws ArgumentError f(grid, y, [(X..., false)])
            for kw in ((; projection=:bad), (; kernel=:bad), (; maxiter=0),
                       (; tol=-1), (; approximation=:bad), (; method=:bad), (; method=true))
                @test_throws ArgumentError f(grid, y, (); kw...)
                @test_throws ArgumentError f(grid, y, [(X..., -0.5)]; kw...)
            end
            @test_throws ArgumentError f(grid, y, [(X..., NaN)])
            @test_throws ArgumentError f(grid, y, [(Inf, X...)])
            @test_throws ArgumentError f(grid, y, [X])
            @test_throws DomainError f(grid, y, [(X..., -1.01)])
            @test_throws DomainError f(grid, y, [(X..., 0.1cos(X[1]) + 1e-5)])
            @test_throws DomainError f(grid, CG.state(grid, 0, 0), [(X..., 0)])
        end
        if D == 2
            @test_throws "separated periodic Green" W.subsurface_kinematics(grid, y, [(X..., 0)])
        end
    end
end

end
