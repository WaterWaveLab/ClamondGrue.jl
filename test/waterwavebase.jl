# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)

module WaterWaveBaseTests

import ClamondGrue as CG
import WaterWaveBase as W
import WaterWaveTestSuite as Suite
import WaveTimeSteppers as TS
using Test: @test, @testset, @test_throws

function fixture(D)
    lengths = D == 1 ? (4.5,) : (4.5, 3.25)
    n = D == 1 ? (16,) : (8,8)
    dom = W.PeriodicBoxDomain(lengths, n; depth=0.9, gravity=2.75, density=997.0)
    grid = CG.Grid(dom)
    X = D == 1 ? (CG.nodes(grid),) : CG.nodes(grid)
    k = D == 1 ? (2π/lengths[1],) : (2π/lengths[1], -2π/lengths[2])
    phase = sum(map((a,b) -> a .* b .+ zeros(n), k, X))
    return (; dom, grid, X, k, phase)
end

@testset "WaterWaveBase domains, traces and dimensional integrals" begin
    for D in 1:2
        (; dom, grid, X, k, phase) = fixture(D)
        A, g, ρ, h = prod(dom.lengths), dom.gravity, dom.density, dom.depth
        b, c = 0.125, 0.025
        K = sqrt(sum(abs2, k))
        G = K*tanh(K*h)
        p = CG.ClamondGrueProblem(dom)
        named = CG.ClamondGrueProblem(grid.n; lengths=dom.lengths, gravity=g, density=ρ, depth=h)
        @test W.domain(named) == dom
        @test CG.nodes(p) == CG.nodes(grid)
        for prob in (grid, p)
            @test prob isa W.AbstractWaveProblem{D,Float64}
            @test W.domain(prob) == dom
            @test W.horizontal_dimension(prob) == D
            @test W.bathymetry(prob) == W.bathymetry(prob, first.(X)...) == h
            @test W.surface_representation(prob) isa W.GraphSurface
            caps = W.capabilities(prob)
            @test caps.horizontal_dimension == D && caps.domain_type == W.PeriodicBoxDomain
            @test caps.surface isa W.GraphSurface
            @test caps.time_reversible && caps.arbitrary_precision
            @test caps.conserves_energy && caps.conserves_momentum

            y = CG.state(prob, 0, c .* cos.(phase))
            @test y isa W.AbstractWaveState{D,Float64}
            @test TS.components(y) === (y.eta, y.psi)
            z = copyto!(similar(y), y)
            @test z == y && z ≈ y && z.eta !== y.eta && z.psi !== y.psi
            @test W.surface_nodes(prob) == CG.nodes(prob)
            coords = W.surface_nodes(prob, y)
            @test length(coords) == D + 1 && all(a -> size(a) == grid.n, coords)
            @test all(d -> coords[d] == X[d] .+ zeros(grid.n), 1:D)
            @test last(coords) == W.surface_elevation(prob, y) == zeros(grid.n)
            @test W.surface_potential(prob, y) ≈ c .* cos.(phase)
            @test W.dirichlet_neumann(prob, y) ≈ c * G .* cos.(phase)
            @test W.normal_velocity(prob, y) ≈ c * G .* cos.(phase)
            @test W.kinetic_energy(prob, y) ≈ ρ * A * c^2 * G / 4
            @test iszero(W.potential_energy(prob, y))
            @test W.energy(prob, y) ≈ W.kinetic_energy(prob, y)
            @test W.energy(prob, y) ≈ ρ * A * CG.invariants(prob, y).energy
            @test W.momentum(prob, y) == (D == 1 ? 0.0 : (0.0, 0.0))
            @test isequal(W.diagnostics(prob, y), CG.diagnose(prob, y))
            @test W.residual(prob, y) ≈ CG.rhs(prob, y)

            still = CG.state(prob, b, 0)
            @test W.volume(prob, still) ≈ A * (h+b)
            @test W.excess_volume(prob, still) ≈ A * b
            @test W.potential_energy(prob, still) ≈ ρ * A * g * b^2 / 2
            q = W.conserved_quantities(prob, still)
            @test q.volume ≈ W.volume(prob, still)
            @test q.excess_volume ≈ W.excess_volume(prob, still)
            @test keys(q) == (:volume, :excess_volume, :momentum, :energy)
            @test iszero(W.kinetic_energy(prob, still))
            @test q.energy == W.potential_energy(prob, still)
            @test q.momentum == W.momentum(prob, still)
            point = (first.(X)..., -h)
            @test all(iszero, only(W.subsurface_velocity(prob, still, (point,))))
            @test only(W.subsurface_kinematics(prob, still, (point,))).pressure ≈ ρ*g*b

            a = 0.012
            wave = CG.state(prob, a .* cos.(phase), c .* sin.(phase))
            normal = W.dirichlet_neumann(prob, wave)
            @test W.normal_velocity(prob, wave) ≈ normal ./ sqrt.(1 .+ (a*K .* sin.(phase)).^2)
            P = W.momentum(prob, wave)
            expected = (ρ*A*a*c/2) .* k
            @test D == 1 ? P ≈ only(expected) : all(isapprox.(P, expected))
        end
        deep = CG.Grid(grid.n; lengths=dom.lengths, g, density=ρ)
        y = CG.state(deep, b, 0)
        @test isinf(W.volume(deep, y))
        @test keys(W.conserved_quantities(deep, y)) == (:excess_volume, :momentum, :energy)
        @test W.excess_volume(deep, y) ≈ A*b
    end
end

@testset "Symmetries, generators and precision changes" begin
    for D in 1:2
        (; grid, k, phase) = fixture(D)
        p = CG.ClamondGrueProblem(grid; iterations=2)
        a, c = 0.014, 0.021
        y = CG.state(p, a .* cos.(phase), c .* sin.(phase))
        baseline = copy(y)
        group = W.symmetries(p)
        translation = D == 1 ? W.Translation1D() : W.Translation2D()
        shift = D == 1 ? (0.17,) : (0.17,-0.32)
        @test translation in group
        moved = W.apply_symmetry(p, translation, y, D == 1 ? only(shift) : shift)
        expected = phase .- sum(k .* shift)
        @test W.surface_elevation(p, moved) ≈ a .* cos.(expected)
        @test W.surface_potential(p, moved) ≈ c .* sin.(expected)
        gen = W.symmetry_generator(p, translation, y)
        derivs = D == 1 ? (gen,) : gen
        for d in 1:D
            @test W.surface_elevation(p, derivs[d]) ≈ a*k[d] .* sin.(phase)
            @test W.surface_potential(p, derivs[d]) ≈ -c*k[d] .* cos.(phase)
            for reflection in (W.SpatialReflection(d), W.ShiftReflect(1,d))
                @test reflection in group
                r = W.apply_symmetry(p, reflection, y)
                @test r != y
                @test W.apply_symmetry(p, reflection, r) == y
            end
        end
        @test_throws ArgumentError W.apply_symmetry(p, W.SpatialReflection(D+1), y)
        timeflip = W.TimeReversal()
        @test timeflip in group
        flipped = W.apply_symmetry(p, timeflip, y)
        @test flipped.eta == y.eta && flipped.psi == -y.psi
        @test W.reverse_flow!(flipped, p) === flipped
        @test flipped == y == baseline
        @test W.residual(p, y) ≈ CG.rhs(grid, y; iterations=2)
        wide, z = W.escalate_precision(p, y, BigFloat)
        @test wide isa CG.ClamondGrueProblem{D,BigFloat}
        @test wide.options.iterations == 2 && wide.grid.pad == grid.pad
        @test W.domain(wide).lengths == BigFloat.(grid.lengths)
        @test z isa CG.State{D,BigFloat}
        @test z.eta == y.eta && z.psi == y.psi
    end
end

# Compare raw words, including the signs of zeros in both complex components.
same_bits(a, b) = all(reinterpret(UInt64, x) == reinterpret(UInt64, y)
                      for (x,y) in zip(TS.components(a), TS.components(b)))

@testset "Shared time methods and exact restart" begin
    for D in 1:2
        (; grid, phase) = fixture(D)
        p = CG.ClamondGrueProblem(grid)
        y = CG.state(p, 0.003 .* cos.(phase), 0.005 .* sin.(phase))
        start = copy(y)
        dt = 1/256
        stepper = TS.TimeStepper(p, y; method=TS.LawsonDP54())
        @test stepper isa TS.TimeStepper
        left, right = copy(y), copy(y)
        W.step!(left, stepper, dt)
        @test W.step!(right, p, dt) === right
        @test same_bits(left, right)
        @test right != y
        @test W.time_reversal_check(y, p, 2dt; step=dt) < 1e-11
        reference = CG.advance(grid, y, 3dt; dt=dt/2, method=:lawson_ck).state
        for method in (TS.ETDRK43(), TS.LawsonDP54(), TS.LawsonCashKarp54(),
                       TS.Relaxation(TS.LawsonDP54()))
            u = copy(y)
            result = W.evolve!(u, p, 3dt; step=dt, method)
            @test result.time ≈ 3dt
            @test maximum(abs, W.surface_elevation(p,u) .- W.surface_elevation(p,reference)) < 1e-10
            @test maximum(abs, W.surface_potential(p,u) .- W.surface_potential(p,reference)) < 1e-10
            @test abs(W.energy(p,u) / W.energy(p,y) - 1) < 1e-7
        end
        whole, parts = copy(y), copy(y)
        settings = (; step=dt, saveat=0:dt/2:4dt)
        run = W.evolve!(whole, p, 4dt; settings...)
        pause = W.evolve!(parts, p, 4dt; settings..., stop_after=2)
        @test pause.restart isa TS.EvolutionRestart
        @test pause.accepted == 2 && same_bits(pause.restart.state, parts)
        finish = W.evolve!(parts, p, pause.restart)
        @test finish.time == run.time == 4dt
        @test same_bits(parts, whole)
        @test [pause.sample_times; finish.sample_times] == run.sample_times
        @test all(same_bits.([pause.samples; finish.samples], run.samples))
        @test same_bits(y, start)
    end
end

@testset "Check the completed duration of both legs" begin
    p = CG.Grid(16; depth=1)
    y = CG.state(p,x->0.04cos(x),0)
    initial = copy(y)
    @test_throws ArgumentError W.time_reversal_check(y,p,1.; step=0.125,stop_after=1)
    @test_throws ArgumentError W.time_reversal_check(y,p,true; step=0.125)
    times = Float64[]
    err = W.time_reversal_check(y,p,0.25; step=0.125,start_time=2,
                                observe=(_,t)->push!(times,t))
    @test times == [2,2.125,2.25,2,2.125,2.25]
    @test err < 1e-9
    for t in (true,false,(0,true),(false,1))
        @test_throws ArgumentError W.evolve!(y,p,t;step=1/16)
    end
    for dt in (true,false)
        @test_throws ArgumentError W.evolve!(y,p,0;step=dt)
        @test_throws ArgumentError W.evolve!(y,p,1;first_step=dt)
        @test_throws ArgumentError W.step!(y,p,dt)
    end
    @test same_bits(y,initial)
end

@testset "A dry trial never reaches the state or the observer" begin
    for (h,amp,dt,method) in ((0.2,1.,1.25,TS.LawsonCashKarp54()),
                              (0.7,2.,0.8,TS.LawsonVerner(8)))
        p = CG.Grid(8;depth=h)
        y = CG.state(p,0,x->amp*cos(x))
        u = copy(y)
        s = TS.TimeStepper(p,u;method)
        @test_throws DomainError W.step!(u,s,dt)
        @test same_bits(u,y) && iszero(TS.current_time(s))
        @test_throws ArgumentError W.step!(u,s,true)
        @test_throws DomainError W.step!(u,p,dt;method)
        @test same_bits(u,y)
        seen = Float64[]
        observe = (v,t)->push!(seen,minimum(CG.fields(p,v).eta)+h)
        @test_throws DomainError W.evolve!(u,p,dt;step=dt,method,observe)
        @test seen == [h] && same_bits(u,y)

        # Use loose error tolerances so only the depth rejects this trial.
        empty!(seen)
        r = W.evolve!(u,p,dt;first_step=dt,method,rtol=0.1,atol=0.1,stop_after=1,observe)
        @test r.rejected >= 1 && r.accepted == 1
        @test 0 < r.time < dt
        @test length(seen)==2 && all(>(0),seen)
        # A failed fixed step leaves its stepper usable at the old time.
        w = copy(y)
        W.step!(w,s,r.time)
        @test w ≈ u
        @test TS.current_time(s) == r.time

        # The next failed step must preserve the last wet endpoint, even
        # when the initial data are no longer the last accepted state.
        h1 = h == 0.2 ? 0.575 : 0.4
        previous = W.step!(copy(y),p,h1;method)
        u = copy(y)
        empty!(seen)
        @test_throws DomainError W.evolve!(u,p,2h1;step=h1,method,observe)
        @test same_bits(u,previous)
        @test length(seen)==2 && all(>(0),seen)
    end
end

@testset "Energy exchange on a moving wave" begin
    function make(T)
        g = CG.Grid(T,16;depth=1)
        g, CG.state(g,x->cos(x)/25,0)
    end
    # Supply a finer reference to exercise both the solution and precision
    # checks. Halve the spatial mesh and use a separate fixed-step pair.
    function reference(T,t)
        g = CG.Grid(32;depth=1)
        u = CG.state(g,x->cos(x)/25,0)
        z = CG.advance(g,u,Float64(t);method=:lawson_ck,dt=1/128).state
        T.(CG.fields(g,z).eta[1:2:end])
    end
    p,u = make(Float64)
    initial = W.conserved_quantities(p,u)
    @test iszero(W.kinetic_energy(p,u))
    W.evolve!(u,p,0.25)
    @test W.kinetic_energy(p,u) > 1e-5
    @test W.energy(p,u) ≈ W.potential_energy(p,u) + W.kinetic_energy(p,u)
    @test W.energy(p,u) ≈ initial.energy atol=1e-7
    report = Suite.check_solver(make;times=(0.125,0.25),atol=1e-7,
                                exact=reference,precision_types=(Float32,Float64))
    @test Suite.passed(report)
end

@testset "Independent solver checks for the exact mean mode" begin
    for n in ((8,), (8,8))
        # The constant elevation is a stationary graph. Its potential has a
        # nonzero, exactly known time derivative in the laboratory gauge.
        function make(T)
            grid = CG.Grid(T, n; lengths=map(_ -> T(4), n), g=T(5)/2, density=T(3), depth=T(2))
            return grid, CG.state(grid, T(1)/7, T(1)/3)
        end
        observe(p,u) = W.surface_potential(p,u)
        solution(T,t) = fill(T(1)/3 - (T(5)/2)*(T(1)/7)*t, n)
        report = Suite.check_solver(make; times=(1/64, 1/32), observe, exact=solution,
                                    precision_types=(Float32,Float64), atol=1e-11)
        @test Suite.passed(report)
    end
end

end
