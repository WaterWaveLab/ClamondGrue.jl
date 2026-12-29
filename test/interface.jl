# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
@testset "Compact show, docstrings and exported types" begin
    g1 = Grid(64; length=2π, depth=1.0)
    x1 = nodes(g1)
    y1 = state(g1, 0.04 .* cos.(x1), 0.03 .* sin.(x1))
    g2 = Grid((32, 24); lengths=(2π, 3π), depth=0.8)
    x2, y2 = nodes(g2)
    u2 = state(g2, 0.02 .* cos.(x2 .+ (2/3) .* y2), 0.02 .* sin.(x2 .+ (2/3) .* y2))

    @test y1 isa State{1}
    @test u2 isa State{2}
    for obj in (g1, y1, g2, u2)
        compact = sprint(show, obj)
        plain = sprint(show, MIME("text/plain"), obj)
        @test length(compact) < 160
        @test length(plain) < 260
    end
    @test occursin("Grid{2}", sprint(show, g2))
    @test occursin("State{2}", sprint(show, u2))

    meta = Base.Docs.meta(ClamondGrue)
    for sym in names(ClamondGrue; all=false)
        binding = Base.Docs.Binding(ClamondGrue, sym)
        @test haskey(meta, binding)
        doc_len = sum(length(join(d.text)) for d in values(meta[binding].docs))
        @test doc_len > 60
    end

    @test_throws FluxFailure normal(g1, y1; tol=1e-15, maxiter=1)
    bad = State(fill(NaN + 0im, size(g1.K)), zero(y1.psi))
    @test_throws StageFailure normal(g1, bad)
end

@testset "Periodic nodes and actionable error messages" begin
    g1 = Grid(16; length=4.0)
    x1 = nodes(g1)
    @test length(x1) == 16 && x1[1] == 0.0 && isapprox(x1[end], 4.0 * 15 / 16)

    g2 = Grid((16, 12); lengths=(2π, 3π))
    x, y = nodes(g2)
    @test size(x) == (16,) && size(y) == (1, 12)
    @test x[1] == 0.0 && y[1] == 0.0
    @test isapprox(x[end], 2π * 15 / 16) && isapprox(y[end], 3π * 11 / 12)
    field = cos.(x .+ (2/3) .* y)
    @test size(field) == (16, 12)

    msg(f) = try f(); "" catch e; sprint(showerror, e) end
    @test occursin("depth = 0", msg(() -> Grid(8; depth=0)))
    @test occursin(":staggered", msg(() -> normal(g2, state(g2, zero(field), zero(field)); quadrature=:bogus)))
    @test occursin(":lawson_dp6", msg(() -> advance(g1, state(g1, zeros(16), zeros(16)), 1.0; dt=0.1, method=:rk45)))
    @test occursin("dx =", msg(() -> normal(g1, state(g1, zeros(16), zeros(16)); radius=0.01)))
    @test occursin("nearest valid", msg(() -> normal(g2, state(g2, zero(field), zero(field)); radius=0.01)))
    @test occursin("FluxFailure", msg(() -> normal(g1, state(g1, 0.05 .* cos.(x1 .* (π/2)), 0.05 .* sin.(x1 .* (π/2))); tol=1e-15, maxiter=1)))
end

@testset "Single-call diagnose helper in 1D and 2D" begin
    # 1D moderate wave and outer-quarter harmonic amplitude
    g1 = Grid(64; depth=1.0)
    x1 = nodes(g1)
    y1 = state(g1, 0.05 .* cos.(x1) .+ 1e-4 .* cos.(28 .* x1), 0.04 .* sin.(x1))
    kw1 = (; kernel=:cached, tol=1e-12)
    d1 = diagnose(g1, y1; kw1...)
    inv1 = invariants(g1, y1; kw1...)
    q1 = normal(g1, y1; kw1...)
    @test d1.energy == inv1.energy
    @test d1.volume == inv1.volume
    @test d1.momentum == inv1.momentum
    @test d1.flux_iterations == q1.iterations
    @test d1.flux_residual == q1.residual
    @test isapprox(d1.top_quarter_eta, 1e-4; rtol=1e-12)
    @test d1.top_quarter_psi < 1e-15
    @test d1.nyquist_leak == 0.0
    @test d1.bed_strategy == :pairs
    @test isnothing(d1.bed_order)
    @test !d1.wide_precision && !d1.streaming
    @test d1.pair_storage_bytes == 8 * (2 * 64)^2

    # 1D thin-layer automatic Fourier bed switch and :good energy parity
    g_thin = Grid(64; depth=0.01)
    y_thin = state(g_thin, 0.001 .* cos.(nodes(g_thin)), 0.001 .* sin.(nodes(g_thin)))
    d_thin = diagnose(g_thin, y_thin; tol=1e-12)
    @test d_thin.bed_strategy == :fourier
    @test d_thin.min_clearance > 0.008

    d_good = diagnose(g1, y1; projection=:good, kw1...)
    @test d_good.energy == invariants(g1, y1; projection=:good, kw1...).energy
    @test d_good.pair_storage_bytes == 16 * (2 * 64)^2

    # 2D crossing wave: separated bed series, outer-quarter 2D mode, streaming detection
    g2 = Grid((16, 16); lengths=(2π, 3π), depth=0.8)
    x2, y2 = nodes(g2)
    eta2 = 0.02 .* cos.(x2 .+ 0 .* y2) .+ 2e-4 .* cos.(6 .* x2 .+ (2/3) .* y2)
    psi2 = 0.02 .* sin.(x2 .+ 0 .* y2)
    u2 = state(g2, eta2, psi2)
    opt2 = (; quadrature=:expanded, terms=2, radius=g2.lengths ./ 4, tol=1e-12)
    d2 = diagnose(g2, u2; opt2...)
    inv2 = invariants(g2, u2; opt2...)
    @test isapprox(d2.energy, inv2.energy; rtol=1e-14)
    @test isapprox(d2.top_quarter_eta, 2e-4; rtol=1e-12)
    @test d2.nyquist_leak == 0.0
    @test d2.bed_strategy == :series && d2.bed_order isa Int && d2.bed_order >= 1
    @test !d2.streaming
    @test d2.pair_storage_bytes == 8 * (32 * 32) * (16 * 16)

    d2_stream = diagnose(g2, u2; opt2..., cache_bytes=0)
    @test d2_stream.streaming

    # Nyquist leak detection on manually perturbed State
    dirty = State(copy(u2.eta), copy(u2.psi))
    idx = findfirst(.!g2.keep)
    dirty.eta[idx] = 1e-3 * length(dirty.eta)
    @test diagnose(g2, dirty; opt2...).nyquist_leak >= 1e-3 - 1e-15

    # Steep plane wide-precision guard detection
    st = stokes("table35", 64)
    g_steep = Grid((64, 8); lengths=(2π, 2π), depth=Inf)
    u_steep = state(g_steep, repeat(st.eta, 1, 8), repeat(st.psi, 1, 8))
    d_steep = diagnose(g_steep, u_steep; quadrature=:expanded, terms=2,
                       radius=g_steep.lengths ./ 2, tol=1e-12)
    @test d_steep.wide_precision
    @test d_steep.bed_strategy == :none
end
