# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ClamondGrue, WaterWaveBase

function tut3_crossing_ic(g)
    x, y = nodes(g)
    eta, psi = zeros(g.n), zeros(g.n)
    modes = ((1, 0, 0.025, 0.2), (0, 2, 0.018, -0.7),
             (1, -1, 0.012, 1.1), (-2, 1, 0.006, 0.5))
    for (j, l, a, phase) in modes
        kx = 2π * j / g.lengths[1]
        ky = 2π * l / g.lengths[2]
        K = hypot(kx, ky)
        omega = sqrt(g.g * K * tanh(K * g.depth))
        theta = kx .* x .+ ky .* y .+ phase
        eta .+= a .* cos.(theta)
        psi .+= (g.g * a / omega) .* sin.(theta)
    end
    k1 = 2π / g.lengths[1]
    P = 2π / sqrt(g.g * k1 * tanh(k1 * g.depth))
    return (; eta, psi, P)
end

# Part 1: Hand prediction of reference period and rectangular spacing on 2pi x 3pi
function tut3_part1()
    g = Grid((16, 16); lengths = (2π, 3π), depth = 0.8)
    ic = tut3_crossing_ic(g)
    dx, dy = g.lengths ./ size(g.K)
    P_hand = 2π / sqrt(tanh(0.8))
    @assert isapprox(ic.P, P_hand; rtol = 1e-14)
    y0 = state(g, ic.eta, ic.psi)
    opt = (; quadrature = :expanded, terms = 2, radius = g.lengths ./ 4, tol = 1e-12)
    d0 = diagnose(g, y0; opt...)
    @assert d0.flux_residual <= 1e-12
    @assert d0.bed_strategy == :series
    println("Reference period P: ", round(ic.P; sigdigits = 6),
            ", working spacing (dx, dy): (", round(dx; sigdigits = 4), ", ", round(dy; sigdigits = 4), ")")
    println("Initial bed strategy: ", d0.bed_strategy, " (order ", d0.bed_order,
            "), pair storage (MiB): ", round(d0.pair_storage_bytes / 1024^2; sigdigits = 3))
    return (; g, ic, y0)
end

tut3_setup = tut3_part1()
##
# Part 2: Compare :staggered, :subtracted, and :expanded quadratures on an exact crossed harmonic
function tut3_part2()
    g = Grid((24, 24); lengths = (2π, 3π), depth = 0.8)
    x, y = nodes(g)
    kx0, ky0 = 2π ./ g.lengths
    t1 = kx0 .* x .- ky0 .* y .+ 0.3
    t2 = 2kx0 .* x .+ ky0 .* y .- 0.2
    eta = 0.04 .* (cos.(t1) .+ 0.4 .* sin.(t2))
    sx = 0.04 .* (-kx0 .* sin.(t1) .+ 0.8kx0 .* cos.(t2))
    sy = 0.04 .* (ky0 .* sin.(t1) .+ 0.4ky0 .* cos.(t2))
    phi, ux, uy, w = zeros(g.n), zeros(g.n), zeros(g.n), zeros(g.n)
    for (j, r, amp) in ((1, 1, 0.4), (2, -1, 0.1))
        kx, ky = j * kx0, r * ky0
        K = hypot(kx, ky)
        e = exp(-2 * K * g.depth)
        up, dn = exp.(K .* eta), e .* exp.(-K .* eta)
        ph = kx .* x .+ ky .* y .+ 0.6
        f = amp .* cos.(ph)
        df = -amp .* sin.(ph) .* (up .+ dn) ./ (1 + e)
        phi .+= (up .+ dn) .* f ./ (1 + e)
        ux .+= kx .* df
        uy .+= ky .* df
        w .+= K .* (up .- dn) .* f ./ (1 + e)
    end
    exact_flux = w .- sx .* ux .- sy .* uy
    u0 = state(g, eta, phi)
    e_stag = maximum(abs, normal(g, u0; quadrature = :staggered, tol = 1e-12).flux .- exact_flux)
    e_sub  = maximum(abs, normal(g, u0; quadrature = :subtracted, tol = 1e-12).flux .- exact_flux)
    e_exp1 = maximum(abs, normal(g, u0; quadrature = :expanded, terms = 1, radius = g.lengths ./ 4, tol = 1e-12).flux .- exact_flux)
    e_exp2 = maximum(abs, normal(g, u0; quadrature = :expanded, terms = 2, radius = g.lengths ./ 4, tol = 1e-12).flux .- exact_flux)
    @assert e_sub < e_stag / 5
    @assert e_exp2 < e_exp1 / 10
    println("Crossed harmonic max flux error:")
    println("  staggered (full): ", round(e_stag; sigdigits = 3),
            ", subtracted (full): ", round(e_sub; sigdigits = 3))
    println("  expanded terms=1 (L/4): ", round(e_exp1; sigdigits = 3),
            ", expanded terms=2 (L/4): ", round(e_exp2; sigdigits = 3))
    return (; g, u0, exact_flux)
end

tut3_harm = tut3_part2()
##
# Part 3: Controlled breakdown — a truncated local window without Fourier pairs stalls accuracy
function tut3_part3(h)
    short_r = h.g.lengths ./ 4
    e_short_sub = maximum(abs, normal(h.g, h.u0; quadrature = :subtracted, radius = short_r, tol = 1e-12).flux .- h.exact_flux)
    e_short_exp = maximum(abs, normal(h.g, h.u0; quadrature = :expanded, terms = 2, radius = short_r, tol = 1e-12).flux .- h.exact_flux)
    @assert e_short_sub > 1e-5
    @assert e_short_exp < e_short_sub / 1000
    println("At short half-width L/4 -> :subtracted error: ", round(e_short_sub; sigdigits = 3),
            " vs :expanded (terms=2): ", round(e_short_exp; sigdigits = 3))
end

tut3_part3(tut3_harm)
##
# Part 4: Principled recovery — validate four-component crossing sea against independent reference
function tut3_part4(s)
    path = joinpath(pkgdir(ClamondGrue), "test", "data", "crossing.csv")
    ref = fill(NaN, 16, 16, 2, 4)
    for line in readlines(path)[2:end]
        d_s, q_s, i_s, j_s, e_s, p_s = split(line, ',')
        parse(Float64, d_s) == 0.8 || continue
        ref[parse(Int, i_s) + 1, parse(Int, j_s) + 1, :, parse(Int, q_s)] = [parse(Float64, e_s), parse(Float64, p_s)]
    end
    opt = (; quadrature = :expanded, terms = 2, radius = s.g.lengths ./ 4, tol = 1e-12)
    E0 = invariants(s.g, s.y0; opt...).energy
    centre(v) = v .- sum(v) / length(v)
    rel(a, b) = maximum(abs, a .- b) / maximum(abs, b)
    z = s.y0
    worst_eta = 0.0
    worst_psi = 0.0
    for q in 1:4
        z = advance(s.g, z, s.ic.P / 4; dt = s.ic.P / 64, method = :lawson_ck, opt...).state
        f = fields(s.g, z)
        worst_eta = max(worst_eta, rel(f.eta, ref[:, :, 1, q]))
        worst_psi = max(worst_psi, rel(centre(f.psi), centre(ref[:, :, 2, q])))
    end
    E1 = invariants(s.g, z; opt...).energy
    dE = abs(E1 / E0 - 1)
    @assert worst_eta < 1.1e-4 && worst_psi < 7e-5 && dE < 1e-8
    println("Four-quarter worst error vs independent reference -> eta: ", round(worst_eta; sigdigits = 3),
            ", centred psi: ", round(worst_psi; sigdigits = 3))
    println("Relative energy drift over 1P: ", round(dE; sigdigits = 3))
    return z
end

tut3_end = tut3_part4(tut3_setup)
##
# Part 5: Doubled-window tail check and streaming fallback parity
function tut3_part5(s, z)
    opt_q = (; quadrature = :expanded, terms = 2, radius = s.g.lengths ./ 4, tol = 1e-12)
    opt_h = (; quadrature = :expanded, terms = 2, radius = s.g.lengths ./ 2, tol = 1e-12)
    fq = normal(s.g, z; opt_q...).flux
    fh = normal(s.g, z; opt_h...).flux
    tail_diff = maximum(abs, fq .- fh) / maximum(abs, fh)
    fs = normal(s.g, z; opt_q..., cache_bytes = 0).flux
    stream_diff = maximum(abs, fq .- fs)
    d_stream = diagnose(s.g, z; opt_q..., cache_bytes = 0)
    @assert tail_diff < 1e-7
    @assert stream_diff < 1e-12
    @assert d_stream.streaming
    println("Doubling window L/4 -> L/2 relative flux change: ", round(tail_diff; sigdigits = 3))
    println("Streaming vs cached flux difference: ", round(stream_diff; sigdigits = 3),
            ", streaming flag: ", d_stream.streaming)
end

tut3_part5(tut3_setup, tut3_end)
