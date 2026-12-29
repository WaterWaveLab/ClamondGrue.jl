# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
# Keep the initial data, reference solutions and numerical settings in the tutorial scripts.
using ClamondGrue, WaterWaveBase, FFTW

const data = joinpath(@__DIR__, "..", "data", "frames")
mkpath(data)
function table(f, name, header)
    open(joinpath(data, name * ".csv"), "w") do io
        println(io, "# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)")
        println(io, header)
        f((args...) -> println(io, join(args, ',')))
    end
end

# Run the same complete example blocks as the web pages, including their assertions.
function examples(name, count)
    path = joinpath(@__DIR__, "..", "examples", "tut_" * name * ".jl")
    blocks = split(read(path, String), r"(?m)^##\s*$")
    @assert length(blocks) == 5
    include_string(Main, join(blocks[1:count], "\n"), path)
end

examples("wave", 1)
function channel(p)
    x = nodes(p)
    k, g, a = 2π/20, standard_gravity(), 0.05
    ω = linear_dispersion(k, 2.5, g)
    y = state(p, a .* cos.(k .* x), (g*a/ω) .* sin.(k .* x))
    table("channel", "t_s,x_m,eta_m,psi_m2_s") do row
        for j in 0:47
            t = (2π/ω) * j/48
            f = fields(p, linear(p, y, t))
            @assert maximum(abs, f.eta .- a .* cos.(k .* x .- ω*t)) < 1e-14
            for i in eachindex(x)
                row(t, x[i], f.eta[i], f.psi[i])
            end
        end
    end
    table("sampling", "nodes,x,input,stored") do row
        for n in (16, 32)
            g = Grid(n; depth=1.0)
            x = nodes(g)
            v = cos.(8 .* x)
            w = fields(g, state(g, v, zeros(n))).eta
            @assert maximum(abs, w .- (n == 16 ? zero(v) : v)) < 1e-14
            for i in eachindex(x)
                row(n, x[i], v[i], w[i])
            end
        end
    end
end
channel(tut1_prob)

examples("cutoff", 1)
function cutoff(b)
    # At intervals of P/8 the reference translates by exactly eight native nodes.
    # Keep the unaligned measured phase and compare in this prescribed moving frame.
    table("cutoff", "period,x,reference,padded,extended") do profile
        table("defects", "period,profile_padded,energy_padded,tail_padded,profile_good,energy_good,tail_good") do row
            opt = (; kernel=:cached, tol=1e-12)
            states = [copy(b.y0), copy(b.y0)]
            x = nodes(b.g)
            for j in 0:120
                results = map(enumerate((:padded, :good))) do (i, projection)
                    if j > 0
                        run = advance(b.g, states[i], b.P/8; dt=b.P/128, method=:lawson_ck, projection, opt...)
                        @assert run.accepted == 16
                        states[i] = run.state
                    end
                    d = diagnose(b.g, states[i]; projection, opt...)
                    eta = circshift(fields(b.g, states[i]).eta, -8j)
                    error = maximum(abs, eta .- b.w.eta) / maximum(abs, b.w.eta)
                    (; eta, stats=(error, abs(d.energy/b.E0-1), d.top_quarter_eta))
                end
                a, c = results
                row(j/8, a.stats..., c.stats...)
                for i in eachindex(x)
                    profile(j/8, x[i], b.w.eta[i], a.eta[i], c.eta[i])
                end
                if j == 120
                    @assert 0.11 < a.stats[1] < 0.12 && a.stats[2] < 1e-4
                    @assert c.stats[1] < 1e-6 && c.stats[3] < 1e-8
                    @info "Relative surface errors at fifteen periods" padded=a.stats[1] good=c.stats[1]
                end
            end
        end
    end
end
cutoff(tut2_base)

examples("crossing", 2)
function crossing(s, h)
    g, y = s.g, s.y0
    # Read directions from the elevation and potential together. The conjugate
    # of a right-running Fourier coefficient has the opposite quadrature sign.
    e, p = fft(s.ic.eta) ./ prod(g.n), fft(s.ic.psi) ./ prod(g.n)
    table("directions", "kx,ky,amplitude") do row
        for j in -7:7, l in -7:7
            i = CartesianIndex(mod(j, 16)+1, mod(l, 16)+1)
            if abs(e[i]) > 1e-10 && imag(p[i] * conj(e[i])) < 0
                row(2π*j/g.lengths[1], 2π*l/g.lengths[2], 2abs(e[i]))
            end
        end
    end
    table("window", "rule,absolute_error") do row
        for (name, q, terms) in (("Subtracted", :subtracted, 1), ("One pair", :expanded, 1),
                                  ("Two pairs", :expanded, 2))
            v = normal(h.g, h.u0; quadrature=q, terms, radius=h.g.lengths ./ 4, tol=1e-12)
            row(name, maximum(abs, v.flux .- h.exact_flux))
        end
    end
    ref = zeros(16, 16, 4)
    for line in eachline(joinpath(pkgdir(ClamondGrue), "test", "data", "crossing.csv"))
        d, q, i, j, η, _ = split(line, ',')
        tryparse(Float64, d) == 0.8 || continue
        ref[parse(Int,i)+1,parse(Int,j)+1,parse(Int,q)] = parse(Float64,η)
    end
    opt = (; quadrature=:expanded, terms=2, radius=g.lengths ./ 4, tol=1e-12)
    dt = s.ic.P/64
    table("sea", "period,x,y,eta") do row
        x, z = nodes(g)
        for n in 0:64
            if n > 0
                y = advance(g, y, dt; dt, method=:lawson_ck, opt...).state
            end
            eta = fields(g, y).eta
            if n > 0 && n % 16 == 0
                exact = ref[:,:,n÷16]
                @assert maximum(abs, eta .- exact)/maximum(abs, exact) < 1.1e-4
            end
            for j in eachindex(z), i in eachindex(x)
                row(n/64, x[i], z[j], eta[i,j])
            end
        end
    end
end
crossing(tut3_setup, tut3_harm)

examples("precision", 1)
function depth_scan()
    c = tut4_harmonic_1d(Float64, 64, 0.8)
    x, f = nodes(c.g), fields(c.g, c.y)
    table("graph", "x,eta,psi,flux") do row
        for i in eachindex(x)
            row(x[i], f.eta[i], f.psi[i], c.flux[i])
        end
    end
    # Differentiate the two harmonic potentials in Step 1 independently.
    function velocity(x, z)
        u = w = 0.0
        for (k, a, b) in ((1, 1/3, 1/7), (3, -1/5, 2/9))
            u += k * (b*cos(k*x)-a*sin(k*x)) * cosh(k*(z+0.8))/cosh(k*0.8)
            w += k * (a*cos(k*x)+b*sin(k*x)) * sinh(k*(z+0.8))/cosh(k*0.8)
        end
        u, w
    end
    levels = range(-0.16, -0.8; length=41)
    @assert first(levels) < minimum(f.eta)
    points = [(xi, z) for z in levels for xi in x]
    v = subsurface_velocity(c.g, c.y, points; kernel=:cached, tol=1e-13)
    err = maximum(hypot((r .- velocity(p...))...) for (r,p) in zip(v,points))
    @info "Maximum velocity error over the depth scan" err
    @assert err < 1e-9
    table("scan", "z,x,u,w") do row
        for ((xi,z), (u,w)) in zip(points,v)
            row(z, xi, u, w)
        end
    end
end
depth_scan()
