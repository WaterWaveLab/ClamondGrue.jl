# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ClamondGrue, WaterWaveBase
using DoubleFloats: Double64

# Part 1: Generic-precision ladder from Float32 through Double64 on an exact harmonic graph
function tut4_harmonic_1d(::Type{T}, n, h) where {T<:AbstractFloat}
    g = Grid(T, n; length = 2 * T(π), depth = T(h), g = one(T))
    x = nodes(g)
    a = T(8) / T(100)
    eta = a .* (cos.(2 .* x .+ T(2) / T(10)) .+ (T(1) / T(4)) .* sin.(x))
    s = a .* (-2 .* sin.(2 .* x .+ T(2) / T(10)) .+ (T(1) / T(4)) .* cos.(x))
    phi, u, w = zero(x), zero(x), zero(x)
    for (k, c, d) in ((1, T(1) / T(3), T(1) / T(7)), (3, -T(1) / T(5), T(2) / T(9)))
        f = c .* cos.(k .* x) .+ d .* sin.(k .* x)
        fx = k .* (d .* cos.(k .* x) .- c .* sin.(k .* x))
        e = isinf(g.depth) ? zero(T) : exp(-2 * k * g.depth)
        up = exp.(k .* eta)
        dn = isinf(g.depth) ? zero(x) : e .* exp.(-k .* eta)
        phi .+= (up .+ dn) .* f ./ (one(T) + e)
        u .+= (up .+ dn) .* fx ./ (one(T) + e)
        w .+= k .* (up .- dn) .* f ./ (one(T) + e)
    end
    return (; g, y = state(g, eta, phi), flux = w .- s .* u)
end

function tut4_part1()
    e32 = let c = tut4_harmonic_1d(Float32, 64, 0.8)
        maximum(abs, normal(c.g, c.y; tol = Float32(1e-5)).flux .- c.flux)
    end
    e64 = let c = tut4_harmonic_1d(Float64, 64, 0.8)
        maximum(abs, normal(c.g, c.y; tol = 1e-13).flux .- c.flux)
    end
    edd = let c = tut4_harmonic_1d(Double64, 64, 0.8)
        maximum(abs, normal(c.g, c.y; tol = Double64(1e-24)).flux .- c.flux)
    end
    @assert Float64(e64) < Float64(e32) / 1e4
    @assert Float64(edd) < Float64(e64) / 1e4
    println("Harmonic flux error -> Float32: ", round(Float64(e32); sigdigits = 3),
            ", Float64: ", round(Float64(e64); sigdigits = 3),
            ", Double64: ", round(Float64(edd); sigdigits = 3))
end

tut4_part1()
##
# Part 2: Ultra-thin shallow layer — Fourier bed cancellation vs separated series
function tut4_part2()
    g = Grid((16, 16); lengths = (2π, 3π), depth = 1e-7)
    x, y = nodes(g)
    kx0, ky0 = 2π ./ g.lengths
    eta = 0.4e-7 .* (cos.(kx0 .* x .- ky0 .* y .+ 0.3) .+ 0.4 .* sin.(2kx0 .* x .+ ky0 .* y .- 0.2))
    sx = 0.4e-7 .* (-kx0 .* sin.(kx0 .* x .- ky0 .* y .+ 0.3) .+ 0.8kx0 .* cos.(2kx0 .* x .+ ky0 .* y .- 0.2))
    sy = 0.4e-7 .* (ky0 .* sin.(kx0 .* x .- ky0 .* y .+ 0.3) .+ 0.4ky0 .* cos.(2kx0 .* x .+ ky0 .* y .- 0.2))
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
    opt = (; quadrature = :expanded, terms = 2, radius = g.lengths ./ 4, tol = 1e-12)
    sol = normal(g, u0; opt..., bed = :fourier)
    err = maximum(abs, sol.flux .- exact_flux)
    @assert sol.residual <= 1e-12 && err < 1e-14
    println("Ultra-thin layer (d = 1e-7) defect: ", round(sol.residual; sigdigits = 3),
            ", max abs flux error: ", round(err; sigdigits = 3))
end

tut4_part2()
##
# Part 3: Controlled breakdown — steep plane cancellation in Float64 vs selective Double64
function tut4_part3()
    path = joinpath(pkgdir(ClamondGrue), "test", "data", "table35.csv")
    lines = readlines(path)[2:end]
    cols = reduce(hcat, [parse.(Float64, split(s, ',')) for s in lines[1:2:end]])
    g = Grid((128, 4); lengths = (2π, 2π), depth = Inf)
    y0 = state(g, repeat(cols[4, :], 1, 4), repeat(cols[5, :], 1, 4))
    kw = (; quadrature = :expanded, terms = 2, radius = g.lengths ./ 2, tol = 1e-12)
    f64_failed = try
        normal(g, y0; kw..., convolution = :float64)
        false
    catch err
        err isa FluxFailure
    end
    sol_auto = normal(g, y0; kw...)
    d_auto = diagnose(g, y0; kw...)
    @assert f64_failed
    @assert d_auto.wide_precision
    @assert sol_auto.residual <= 1e-12 && sol_auto.iterations <= 12
    println("Float64 steep plane stalled with FluxFailure: ", f64_failed)
    println("Automatic Double64 guard triggered: ", d_auto.wide_precision,
            ", iterations: ", sol_auto.iterations,
            ", defect: ", round(sol_auto.residual; sigdigits = 3))
end

tut4_part3()
##
# Part 4: Exact subsurface velocity, material acceleration, and dynamic pressure in 1D and 2D
function tut4_part4()
    # Independent 1D Bernoulli-graph solution: harmonic phi and chi = dphi/dt
    d1, g1, rho1 = 1.25, 9.81, 1025.0
    box1 = PeriodicBoxDomain(2π, 64; depth = d1, gravity = g1, density = rho1)
    prob1 = ClamondGrueProblem(box1; kernel = :cached, tol = 1e-13)
    x1 = nodes(prob1)
    F(K, z, d) = cosh(K * (z + d)) / cosh(K * d)
    Fp(K, z, d) = K * sinh(K * (z + d)) / cosh(K * d)
    phi1(x, z) = 0.16 * sin(x) * F(1.0, z, d1)
    u1(x, z) = 0.16 * cos(x) * F(1.0, z, d1)
    w1(x, z) = 0.16 * sin(x) * Fp(1.0, z, d1)
    chi1(x, z) = -0.65 * cos(x) * F(1.0, z, d1)
    chix1(x, z) = 0.65 * sin(x) * F(1.0, z, d1)
    chiz1(x, z) = -0.65 * cos(x) * Fp(1.0, z, d1)
    # Solve g*eta + chi(x, eta) + (u^2 + w^2)/2 = 0 pointwise by bisection
    eta1 = map(x1) do xi
        lo, hi = -0.15, 0.15
        for _ in 1:64
            mid = (lo + hi) / 2
            res = g1 * mid + chi1(xi, mid) + (u1(xi, mid)^2 + w1(xi, mid)^2) / 2
            res > 0 ? (hi = mid) : (lo = mid)
        end
        (lo + hi) / 2
    end
    y1 = state(prob1, eta1, phi1.(x1, eta1))
    # Query under crest (above lowest trough), mid-depth, and directly on the bed
    pts1 = [(0.0, 0.03), (1.1, -0.625), (2.3, -d1)]
    kin1 = subsurface_kinematics(prob1, y1, pts1)
    errs_v1 = [hypot(r.velocity[1] - u1(p[1], p[2]), r.velocity[2] - w1(p[1], p[2])) for (r, p) in zip(kin1, pts1)]
    errs_p1 = [abs(r.pressure + rho1 * (chi1(p[1], p[2]) + (u1(p[1], p[2])^2 + w1(p[1], p[2])^2) / 2)) for (r, p) in zip(kin1, pts1)]
    @assert maximum(errs_v1) < 1e-12 && maximum(errs_p1) < 1e-9 && abs(kin1[3].velocity[2]) < 1e-14
    # Independent 2D below-trough subsurface kinematics verification
    box2 = PeriodicBoxDomain((2π, 3π), (16, 16); depth = d1, gravity = g1, density = rho1)
    prob2 = ClamondGrueProblem(box2; quadrature = :expanded, terms = 2, radius = (π / 2, 3π / 4), tol = 1e-12)
    x2, y2 = nodes(prob2)
    kx, ky = 1.0, 2.0 / 3.0
    K2 = hypot(kx, ky)
    phi2(x, y, z) = 0.16 * sin(kx * x + ky * y) * F(K2, z, d1)
    u2x(x, y, z) = 0.16 * kx * cos(kx * x + ky * y) * F(K2, z, d1)
    u2y(x, y, z) = 0.16 * ky * cos(kx * x + ky * y) * F(K2, z, d1)
    w2(x, y, z) = 0.16 * sin(kx * x + ky * y) * Fp(K2, z, d1)
    chi2(x, y, z) = -0.65 * cos(kx * x + ky * y) * F(K2, z, d1)
    eta2 = [let lo = -0.15, hi = 0.15
                for _ in 1:64
                    mid = (lo + hi) / 2
                    res = g1 * mid + chi2(xi, yj, mid) + (u2x(xi, yj, mid)^2 + u2y(xi, yj, mid)^2 + w2(xi, yj, mid)^2) / 2
                    res > 0 ? (hi = mid) : (lo = mid)
                end
                (lo + hi) / 2
            end for xi in x2, yj in vec(y2)]
    st2 = state(prob2, eta2, [phi2(xi, yj, eta2[i, j]) for (i, xi) in enumerate(x2), (j, yj) in enumerate(vec(y2))])
    p2 = (0.7, 0.9, -0.7)
    r2 = only(subsurface_kinematics(prob2, st2, [p2]))
    err_v2 = max(abs(r2.velocity[1] - u2x(p2...)), abs(r2.velocity[2] - u2y(p2...)), abs(r2.velocity[3] - w2(p2...)))
    err_p2 = abs(r2.pressure + rho1 * (chi2(p2...) + (u2x(p2...)^2 + u2y(p2...)^2 + w2(p2...)^2) / 2))
    @assert err_v2 < 1e-10 && err_p2 < 1e-7
    exterior_caught = try
        subsurface_velocity(prob1, y1, [(0.0, 0.20)])
        false
    catch err
        err isa DomainError
    end
    @assert exterior_caught
    println("1D max subsurface errors -> velocity (m/s): ", round(maximum(errs_v1); sigdigits = 3),
            ", pressure (Pa): ", round(maximum(errs_p1); sigdigits = 3))
    println("2D below-trough errors -> velocity (m/s): ", round(err_v2; sigdigits = 3),
            ", pressure (Pa): ", round(err_p2; sigdigits = 3),
            ", exterior caught: ", exterior_caught)
end

tut4_part4()
##
# Part 5: Escalating precision cleanly via WaterWaveBase.escalate_precision
function tut4_part5()
    box = PeriodicBoxDomain(2π, 32; depth = 1.0, gravity = 1.0, density = 1.0)
    prob64 = ClamondGrueProblem(box; kernel = :cached, tol = 1e-12)
    x = nodes(prob64)
    y64 = state(prob64, 0.05 .* cos.(x), 0.04 .* sin.(x))
    prob_dd, y_dd = escalate_precision(prob64, y64, Double64)
    @assert eltype(prob_dd) === Double64 && eltype(y_dd) === Double64
    f64 = dirichlet_neumann(prob64, y64)
    fdd = dirichlet_neumann(prob_dd, y_dd)
    gap = maximum(abs, Float64.(fdd) .- f64)
    @assert gap < 1e-12
    println("Escalated problem type: ", eltype(prob_dd), ", max flux diff vs Float64: ", round(gap; sigdigits = 3))
end

tut4_part5()
