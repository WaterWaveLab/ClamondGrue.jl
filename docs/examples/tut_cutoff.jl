# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ClamondGrue, WaterWaveBase, WaveTimeSteppers

function tut2_load_stokes(name, n)
    path = joinpath(pkgdir(ClamondGrue), "test", "data", name * ".csv")
    lines = readlines(path)[2:end]
    stride = length(lines) ÷ n
    cols = reduce(hcat, [parse.(Float64, split(s, ',')) for s in lines[1:stride:end]])
    return (; depth = cols[1, 1], steepness = cols[2, 1], c = cols[3, 1],
              eta = cols[4, :], psi = cols[5, :], flux = cols[6, :], slope = cols[9, :])
end

# Part 1: Stationary residual check on a steep deep-water Stokes wave (kH/2 = 0.2985)
function tut2_part1()
    w = tut2_load_stokes("fructus", 64)
    g = Grid(64)
    y0 = state(g, w.eta, w.psi)
    kw = (; kernel = :cached, tol = 1e-12)
    q = normal(g, y0; kw...)
    rel_flux = maximum(abs, q.flux .- w.flux) / maximum(abs, w.flux)
    d0 = diagnose(g, y0; kw...)
    @assert rel_flux < 1e-9
    @assert d0.flux_residual <= 1e-12
    @assert d0.top_quarter_eta < 1e-8
    println("Steepness kH/2: ", w.steepness, ", phase speed c: ", round(w.c; sigdigits = 6))
    println("Stationary relative flux error: ", round(rel_flux; sigdigits = 3))
    println("Initial top-quarter |eta| amplitude: ", round(d0.top_quarter_eta; sigdigits = 3))
    return (; w, g, y0, P = 2π / w.c, E0 = d0.energy)
end

tut2_base = tut2_part1()
##
# Part 2: Baseline propagation over one period looks clean under sharp projection
function tut2_part2(base)
    kw = (; kernel = :cached, tol = 1e-12)
    r1 = advance(base.g, base.y0, base.P; dt = base.P / 128, method = :lawson_ck, projection = :padded, kw...)
    f1 = fields(base.g, r1.state)
    d1 = diagnose(base.g, r1.state; projection = :padded, kw...)
    err1 = maximum(abs, f1.eta .- base.w.eta) / maximum(abs, base.w.eta)
    dE1 = abs(d1.energy / base.E0 - 1)
    @assert err1 < 1e-7 && dE1 < 1e-8
    println("After 1 period (:padded) -> rel eta: ", round(err1; sigdigits = 3),
            ", rel E drift: ", round(dE1; sigdigits = 3),
            ", top-quarter eta: ", round(d1.top_quarter_eta; sigdigits = 3))
end

tut2_part2(tut2_base)
##
# Part 3: Controlled breakdown — 15 periods expose sharp-cutoff instability hidden by energy
function tut2_part3(base)
    kw = (; kernel = :cached, tol = 1e-12)
    z = base.y0
    for _ in 1:15
        z = advance(base.g, z, base.P; dt = base.P / 128, method = :lawson_ck, projection = :padded, kw...).state
    end
    f = fields(base.g, z)
    d = diagnose(base.g, z; projection = :padded, kw...)
    err15 = maximum(abs, f.eta .- base.w.eta) / maximum(abs, base.w.eta)
    dE15 = abs(d.energy / base.E0 - 1)
    @assert err15 > 0.05
    @assert dE15 < 1e-4
    @assert d.top_quarter_eta > 1e-3
    println("After 15 periods (:padded) -> rel eta: ", round(err15; sigdigits = 3),
            ", rel E drift: ", round(dE15; sigdigits = 3),
            ", top-quarter eta: ", round(d.top_quarter_eta; sigdigits = 3))
end

tut2_part3(tut2_base)
##
# Part 4: Principled recovery — extended potential trace (:good) restores 15-period accuracy
function tut2_part4(base)
    kw = (; kernel = :cached, tol = 1e-12)
    z = base.y0
    for _ in 1:15
        z = advance(base.g, z, base.P; dt = base.P / 128, method = :lawson_ck, projection = :good, kw...).state
    end
    f = fields(base.g, z)
    d = diagnose(base.g, z; projection = :good, kw...)
    err15 = maximum(abs, f.eta .- base.w.eta) / maximum(abs, base.w.eta)
    dE15 = abs(d.energy / base.E0 - 1)
    @assert err15 < 1e-6
    @assert d.top_quarter_eta < 1e-8
    println("After 15 periods (:good)   -> rel eta: ", round(err15; sigdigits = 3),
            ", rel E drift: ", round(dE15; sigdigits = 3),
            ", top-quarter eta: ", round(d.top_quarter_eta; sigdigits = 3))
end

tut2_part4(tut2_base)
##
# Part 5: Adverse mixed-mode control — energy projection never substitutes for resolution
function tut2_part5()
    g = Grid(32)
    x = nodes(g)
    eta0 = 0.16 .* cos.(x) .+ 0.06 .* cos.(2 .* x .+ 0.4) .+ 0.02 .* sin.(10 .* x)
    psi0 = 0.18 .* sin.(x) .- 0.05 .* sin.(2 .* x .- 0.2) .+ 0.015 .* cos.(10 .* x)
    y0 = state(g, eta0, psi0)
    kw = (; kernel = :cached, tol = 1e-12)
    E0 = invariants(g, y0; kw...).energy
    drifts = Dict{Symbol, Float64}()
    for proj in (:padded, :good, :balanced)
        r = advance(g, y0, 2.0; dt = 1 / 256, method = :lawson_ck, projection = proj, kw...)
        E1 = invariants(g, r.state; kw...).energy
        drifts[proj] = abs(E1 / E0 - 1)
    end
    @assert drifts[:good] > 10 * drifts[:padded]
    @assert drifts[:balanced] < drifts[:good] / 10
    # On a resolved wave, WaveTimeSteppers Relaxation enforces discrete energy conservation
    prob_res = ClamondGrueProblem(Grid(64; depth = 1.0); kernel = :cached, tol = 1e-12)
    xr = nodes(prob_res)
    y_rel0 = state(prob_res, 0.05 .* cos.(xr), 0.04 .* sin.(xr))
    y_rel = copy(y_rel0)
    evolve!(y_rel, prob_res, 1.0; step = 1 / 32, method = Relaxation(LawsonDP54()))
    dE_rel = abs(energy(prob_res, y_rel) / energy(prob_res, y_rel0) - 1)
    @assert dE_rel < 1e-12
    println("Adverse 32-node relative energy drift -> :padded ", round(drifts[:padded]; sigdigits = 3),
            ", :good ", round(drifts[:good]; sigdigits = 3),
            ", :balanced ", round(drifts[:balanced]; sigdigits = 3))
    println("Resolved 64-node Relaxation(LawsonDP54()) relative energy drift: ", round(dE_rel; sigdigits = 3))
end

tut2_part5()
