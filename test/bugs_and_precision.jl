# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module RegressionAndPrecisionTests

import Aqua
import ClamondGrue as CG
import ExplicitImports
import WaterWaveBase as W
using DoubleFloats: Double64
using Test: @test, @testset, @test_throws

@testset "The depth of a shifted wet graph" begin
    for n in ((16,), (16,8))
        h, b, k = 1.0, -0.99, 3
        grid = CG.Grid(n; depth=h)
        x = 2π .* (0:15) ./ 16 .+ zeros(n)
        psi = cos.(k .* x)
        y = CG.state(grid, b, psi)
        expected = k*tanh(k*(h+b)) .* psi
        for opts in ((;), (; kernel=:cached, tol=1e-12))
            sol = CG.normal(grid, y; opts...)
            @test sol.iterations == 0
            @test sol.flux ≈ expected rtol=5e-13
            v = CG.velocity(grid, y; opts...)
            @test v.vertical ≈ expected rtol=5e-13
            @test v.horizontal[1] ≈ -k .* sin.(k .* x) atol=5e-14
        end
        # The laboratory gravity datum survives the shift of the integral kernel.
        rest = CG.state(grid, b, 0)
        @test CG.fields(grid, CG.rhs(grid, rest)).psi ≈ fill(-grid.g*b, n)
    end
end

@testset "A spectral mean one spacing above the bed" begin
    for n in ((10,),(10,8))
        g = CG.Grid(n; depth=10)
        b = nextfloat(-10.0)
        u = CG.state(g,b,(x,y...)->cos(x))
        @test real(u.eta[1])/length(u.eta) == b
        @test all(==(b),CG.fields(g,u).eta)
        @test CG.diagnose(g,u).min_clearance == b + 10
        r = CG.normal(g,u)
        @test iszero(r.iterations)
        @test r.flux ≈ (b+10) .* CG.fields(g,u).psi rtol=1e-13
        @test_throws DomainError CG.normal(g,CG.state(g,-10,0))
        # A positive mean clearance does not guarantee a wet trough.
        low = copy(u)
        low.eta[2] = low.eta[size(low.eta,1)] = length(u.eta)*(b+10)
        @test_throws DomainError CG.normal(g,low)
    end
end

@testset "Small bed corrections and tall wet crests" begin
    opts = (; quadrature=:expanded, terms=2, tol=1e-12, radius=(π/2,π/2))
    for h in (1e-17, 1e-18, 1e-10)
        grid = CG.Grid((16,8); depth=h)
        x = first(CG.nodes(grid)) .+ zeros(grid.n)
        flat = h == 1e-17
        eta = flat ? fill(h, grid.n) : 0.4h .* cos.(x)
        psi = flat ? cos.(3 .* x) : sin.(x)
        y = CG.state(grid, eta, psi)
        ref = CG.normal(grid, y; opts..., bed=:fourier).flux
        if flat
            @test ref ≈ 3tanh(6h) .* psi rtol=1e-12
        else
            order = CG.plane_image_order(eta, h, maximum(grid.K[grid.keep]), Float64)
            @test !isnothing(order) && order >= 1
            # In the thin-layer limit the leading flux is -∂x((h+η) ∂xψ).
            @test ref ≈ h .* (sin.(x) .+ 0.4 .* sin.(2 .* x)) rtol=2e-12
        end
        for bed in (:series, :auto)
            @test CG.normal(grid, y; opts..., bed).flux ≈ ref rtol=2e-12
        end
    end
    @test CG.plane_image_order(zeros(3), 1.0, 1.0, Float64) == 0
    heights = [-0.05, 1.1]
    # This crest is taller than the reference depth. The symmetric bound
    # exceeds the degree cap, whereas the wet-depth bound just fits.
    kmax = 2.25
    order = CG.plane_image_order(heights, 1.0, kmax, Float64)
    @test order == 24
    if !isnothing(order)
        j = order + 1
        remainder = (kmax * 1.1)^j / factorial(big(j))
        @test exp(-0.95kmax) * remainder <= eps(Float64) < exp(0.1kmax) * remainder
        @test remainder / (kmax * 1.1) <= eps(Float64)
    end
    @test isnothing(CG.plane_image_order(heights, 1.0, 100.0, Float64))
end

@testset "A spectral gauge shift leaves energy and momentum unchanged" begin
    for n in ((16,), (8,8))
        grid = CG.Grid(n; depth=0.8, g=2.7, density=3)
        x = length(n) == 1 ? CG.nodes(grid) : broadcast(+, CG.nodes(grid)...)
        y = CG.state(grid, 0.04 .* cos.(x), 0.11 .* sin.(x))
        q = copy(y)
        q.psi[1] += length(q.psi) * 1e16
        @test CG.invariants(grid, y) == CG.invariants(grid, q)
        a, b = CG.diagnose(grid, y), CG.diagnose(grid, q)
        @test a.energy == b.energy
        @test a.momentum == b.momentum
        @test first(a.momentum) ≈ 0.04 * 0.11 / 2
        @test W.kinetic_energy(grid, y) == W.kinetic_energy(grid, q)
        @test W.momentum(grid, y) == W.momentum(grid, q)
        @test all(==(1e16), CG.fields(grid, q).psi)
        @test q.psi[1] != y.psi[1]
    end
end

@testset "Remove a sampled potential offset before the native transform" begin
    for n in ((34,),(34,8)), offset in (1e14,-1e14)
        g = CG.Grid(n)
        x = length(n)==1 ? CG.nodes(g) : first(CG.nodes(g)) .+ zeros(n)
        wave = cos.(x) ./ 8
        samples = offset .+ wave
        # The input has already been rounded to multiples of 1/64.
        # Subtraction is exact here and isolates errors introduced by the FFT.
        centered = samples .- offset
        @test maximum(abs,centered .- wave) <= eps(abs(offset))/2
        u,v = CG.state(g,0,samples),CG.state(g,0,centered)
        @test real(u.psi[1])/length(u.psi) == offset
        @test CG.normal(g,u).flux ≈ CG.normal(g,v).flux rtol=128eps()
        @test W.energy(g,u) ≈ W.energy(g,v) rtol=128eps()
        @test CG.invariants(g,u).energy ≈ CG.invariants(g,v).energy rtol=128eps()
    end
    # A higher precision input preserves the wave even beside the same gauge.
    g = CG.Grid(34)
    f = cos.(CG.nodes(g)) ./ 8
    u = CG.state(g,0,big"1e14" .+ BigFloat.(f))
    v = CG.state(g,0,f)
    @test CG.normal(g,u).flux ≈ CG.normal(g,v).flux rtol=128eps()
    @test W.energy(g,u) ≈ W.energy(g,v) rtol=128eps()
end

@testset "Phase reduction, diagonal limits and representable grids" begin
    grid = CG.Grid(32)
    y = CG.state(grid, 0, cos)
    for dt in (1e16, -1e16, 1e-10)
        r = CG.linear(grid, y, dt)
        @test real(r.eta[2] / y.psi[2]) ≈ sin(dt) rtol=8eps()
        @test real(r.psi[2] / y.psi[2]) ≈ cos(dt) rtol=8eps()
    end
    mean = CG.state(grid, 0.125, 0.5)
    @test CG.linear(grid, mean, -2).psi[1] == mean.psi[1] + 2mean.eta[1]
    A, B = CG.periodic_pair(1.0, 800.0, 1.0, 2π, false)
    @test A ≈ (cot(0.5) - 1) / 2
    @test B ≈ 200 / sin(0.5)^2 - (1 + cot(0.5)) / 2
    R, P = CG.image_pair(0.0, 2e-180, 2π)
    @test iszero(R)
    @test P ≈ 5e179
    @test_throws Union{OverflowError,ArgumentError} CG.Grid(8; pad=2^61+1)
    @test_throws ArgumentError CG.Grid(Float64, 8; g=big"1e500")
    @test_throws ArgumentError CG.Grid(Float64, 8; length=big"1e-500")
    for n in ((8,), (8,8))
        g = CG.Grid(n; depth=1e308)
        @test all(isfinite, g.G) && iszero(first(g.G))
        @test all(iszero, CG.normal(g, CG.state(g, 0, 0)).flux)
        wide = CG.Grid(n; lengths=map(_ -> 1e200, n))
        @test wide.K[2] ≈ 2π / 1e200
    end
end

@testset "Endpoint handling and validation before the first step" begin
    grid = CG.Grid(8)
    y = CG.state(grid, 0, 0)
    δ = nextfloat(0.0)
    for duration in (δ, -δ)
        r = CG.advance(grid, y, duration; dt=8δ)
        @test r.accepted == 1 && r.largest == δ
    end
    @test CG.advance(grid, y, 0.25; dt=0.25, dtmax=big"0.12").accepted == 3
    @test_throws ArgumentError CG.advance(grid, y, big"1e-400"; dt=0.1)
    for opts in ((; bed=:bad), (; projection=:bad), (; iterations=-1), (; method=:bad),
                 (; maxsteps=true), (; maxsteps=1.1), (; iterations=true), (; maxiter=true))
        @test_throws ArgumentError CG.advance(grid, y, 0.0; dt=0.1, opts...)
    end
    @test_throws ArgumentError CG.advance(grid, y, 1.0; dt=true)
    @test_throws ArgumentError CG.Grid(8; pad=true)
    @test_throws ArgumentError CG.Grid(8; depth=true)
    @test_throws ArgumentError CG.Grid(8; g=true)
end

function precision_check(T, n)
    grid = CG.Grid(T, n; depth=T(3)/4, g=T(7)/4, density=T(5)/4)
    D = length(n)
    @test grid isa CG.Grid{D,T}
    @test eltype(grid.K) === T
    @test grid.lengths == ntuple(_ -> 2T(π), D)
    x = (2T(π)/first(n)) .* (0:first(n)-1) .+ zeros(T, n)
    psi = sin.(x)
    y = CG.state(grid, zero(T), psi)
    @test y isa CG.State{D,T}
    @test eltype(y.psi) === Complex{T}
    @test CG.fields(grid, y).psi ≈ psi rtol=128eps(T)
    flux = CG.normal(grid, y).flux
    @test eltype(flux) === T
    @test flux ≈ tanh(grid.depth) .* psi rtol=256eps(T)
    @test CG.linear(grid, y, T(1)/10) isa CG.State{D,T}
    @test CG.invariants(grid, y).energy ≈ tanh(grid.depth)/4 rtol=256eps(T)
    target = (ntuple(_ -> zero(T), D)..., -grid.depth)
    r = only(W.subsurface_kinematics(grid, y, (target,)))
    @test r.velocity isa NTuple{D+1,T}
    @test r.acceleration isa NTuple{D+1,T}
    @test r.pressure isa T
    @test first(r.velocity) ≈ inv(cosh(grid.depth)) rtol=512eps(T)
    @test iszero(last(r.velocity))
end

@testset "Precision of transforms, boundary data and observables" begin
    setprecision(BigFloat, 128) do
        for T in (Float32, Float64, Double64, BigFloat), n in ((8,), (8,8))
            precision_check(T, n)
        end
    end
end

@testset "Package and import checks" begin
    Aqua.test_all(CG)
    @test isnothing(ExplicitImports.check_no_implicit_imports(CG))
    @test isnothing(ExplicitImports.check_no_stale_explicit_imports(CG))
    @test isnothing(ExplicitImports.check_all_explicit_imports_via_owners(CG))
    @test isnothing(ExplicitImports.check_all_qualified_accesses_via_owners(CG))
end

end
