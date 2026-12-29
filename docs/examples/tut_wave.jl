# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ClamondGrue, WaterWaveBase

# Part 1: Hand prediction of linear dispersion, quarter-period phase, and zero-mode drift
function tut1_part1()
    L = 20.0
    d = 2.5
    g = standard_gravity()
    box = PeriodicBoxDomain(L, 32; depth = d, gravity = g, density = fresh_water_density())
    prob = ClamondGrueProblem(box; kernel = :cached, tol = 1e-12)
    k1 = 2π / L
    omega_hand = sqrt(g * k1 * tanh(k1 * d))
    @assert isapprox(omega_hand, linear_dispersion(k1, d, g); rtol = 1e-14)
    T1 = 2π / omega_hand
    x = nodes(prob)
    a0 = 0.05
    y0 = state(prob, a0 .* cos.(k1 .* x), (g * a0 / omega_hand) .* sin.(k1 .* x))
    yq = linear(prob, y0, T1 / 4)
    eta_q = surface_elevation(prob, yq)
    eta_exact = a0 .* sin.(k1 .* x)
    err_lin = maximum(abs, eta_q .- eta_exact)
    @assert err_lin < 1e-14
    y_mean = state(prob, 0.1, 0.0)
    ym = linear(prob, y_mean, 2.0)
    psi_drift = surface_potential(prob, ym)[1]
    @assert isapprox(psi_drift, -2.0 * g * 0.1; rtol = 1e-14)
    println("Linear frequency (rad/s): ", round(omega_hand; sigdigits = 6))
    println("Quarter-period error (m): ", round(err_lin; sigdigits = 3))
    println("Zero-mode drift at 2 s (m^2/s): ", round(psi_drift; sigdigits = 6))
    return prob
end

tut1_prob = tut1_part1()
##
# Part 2: Exact finite-depth Stokes wave propagation and domain-integrated invariants
function tut1_load_stokes(name, n)
    path = joinpath(pkgdir(ClamondGrue), "test", "data", name * ".csv")
    lines = readlines(path)[2:end]
    stride = length(lines) ÷ n
    cols = reduce(hcat, [parse.(Float64, split(s, ',')) for s in lines[1:stride:end]])
    return (; depth = cols[1, 1], steepness = cols[2, 1], c = cols[3, 1],
              eta = cols[4, :], psi = cols[5, :], flux = cols[6, :])
end

function tut1_part2()
    w = tut1_load_stokes("finite", 64)
    g = Grid(64; depth = w.depth)
    y0 = state(g, w.eta, w.psi)
    P = 2π / w.c
    kw = (; kernel = :cached, tol = 1e-12)
    run = advance(g, y0, P; dt = P / 32, dtmax = P / 8, method = :lawson_ck, rtol = 1e-7, kw...)
    f1 = fields(g, run.state)
    centre(v) = v .- sum(v) / length(v)
    rel(a, b) = maximum(abs, a .- b) / maximum(abs, b)
    e_eta = rel(f1.eta, w.eta)
    e_psi = rel(centre(f1.psi), centre(w.psi))
    q0 = conserved_quantities(g, y0)
    q1 = conserved_quantities(g, run.state)
    dE = abs(q1.energy - q0.energy) / q0.energy
    @assert e_eta < 1e-7 && e_psi < 1e-7 && dE < 1e-7
    println("Stokes period P: ", round(P; sigdigits = 6))
    println("Relative elevation error: ", round(e_eta; sigdigits = 3))
    println("Relative centred potential error: ", round(e_psi; sigdigits = 3))
    println("Relative energy drift: ", round(dE; sigdigits = 3), ", stages: ", run.evaluations)
    return w
end

tut1_stokes = tut1_part2()
##
# Part 3: Controlled breakdown — native Nyquist erasure and dry-bed guard
function tut1_part3()
    g = Grid(16; length = 2π, depth = 1.0)
    nyq = [isodd(j) ? 1.0 : -1.0 for j in 1:16]
    y_nyq = state(g, nyq, zeros(16))
    recovered = maximum(abs, fields(g, y_nyq).eta)
    @assert recovered < 1e-14
    dry_caught = try
        normal(g, state(g, fill(-1.05, 16), zeros(16)))
        false
    catch err
        err isa DomainError
    end
    @assert dry_caught
    println("Peak recovered from Nyquist-only signal: ", round(recovered; sigdigits = 3))
    println("Dry-bed DomainError caught: ", dry_caught)
end

tut1_part3()
##
# Part 4: Principled recovery — refining the native band and verifying a shifted wet surface
function tut1_part4()
    g32 = Grid(32; length = 2π, depth = 1.0)
    x32 = nodes(g32)
    wave8 = cos.(8 .* x32)
    y32 = state(g32, wave8, zeros(32))
    err32 = maximum(abs, fields(g32, y32).eta .- wave8)
    @assert err32 < 1e-14
    # Wet flat surface shifted very close to the bed: h = 1.0, eta = -0.99 => h_eff = 0.01
    g_shift = Grid(16; length = 2π, depth = 1.0)
    xs = nodes(g_shift)
    psi_s = cos.(3 .* xs)
    y_shift = state(g_shift, fill(-0.99, 16), psi_s)
    exact_flux = (3 * tanh(3 * 0.01)) .* psi_s
    sol = normal(g_shift, y_shift)
    err_shift = maximum(abs, sol.flux .- exact_flux) / maximum(abs, exact_flux)
    @assert err_shift < 1e-12
    println("Mode-8 recovery error on 32 nodes: ", round(err32; sigdigits = 3))
    println("Shifted flat surface (d_eff = 0.01) relative flux error: ", round(err_shift; sigdigits = 3))
end

tut1_part4()
##
# Part 5: Potential gauge invariance and dimensional WaterWaveBase invariants
function tut1_part5()
    box = PeriodicBoxDomain(20.0, 32; depth = 3.0, gravity = 9.81, density = 1025.0)
    prob = ClamondGrueProblem(box; kernel = :cached, tol = 1e-12)
    x = nodes(prob)
    k = 2π / 20.0
    c_amp = 0.5
    y_flat = state(prob, zeros(32), c_amp .* cos.(k .* x))
    ke_exact = 1025.0 * 20.0 * c_amp^2 * (k * tanh(k * 3.0)) / 4
    ke_got = kinetic_energy(prob, y_flat)
    @assert isapprox(ke_got, ke_exact; rtol = 1e-12)
    y_shifted = copy(y_flat)
    y_shifted.psi[1] += length(y_shifted.psi) * 1e14
    @assert isapprox(kinetic_energy(prob, y_shifted), ke_got; rtol = 1e-12)
    @assert abs(momentum(prob, y_shifted)) < 1e-10
    rev = time_reversal_check(state(prob, 0.05 .* cos.(k .* x), 0.04 .* sin.(k .* x)), prob, 0.5)
    @assert rev < 1e-8
    println("Dimensional kinetic energy (J/m): ", round(ke_got; sigdigits = 6))
    println("Gauge-shifted kinetic energy matches: ", isapprox(kinetic_energy(prob, y_shifted), ke_got; rtol = 1e-12))
    println("Time-reversal discrepancy: ", round(rev; sigdigits = 3))
end

tut1_part5()
