# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
using ClamondGrue, WaterWaveBase

function first_run_demo()
    box = PeriodicBoxDomain(2π, 64; depth = 1.0, gravity = 1.0, density = 1.0)
    prob = ClamondGrueProblem(box; kernel = :cached, tol = 1e-12)
    x = nodes(prob)
    y0 = state(prob, 0.04 .* cos.(x), 0.03 .* sin.(x))
    q0 = conserved_quantities(prob, y0)
    y = copy(y0)
    run = evolve!(y, prob, 1.0; rtol = 1e-8)
    q1 = conserved_quantities(prob, y)
    eta = surface_elevation(prob, y)
    d = diagnose(prob, y)
    @assert abs(q1.excess_volume - q0.excess_volume) < 1e-14
    @assert abs(q1.energy - q0.energy) / q0.energy < 1e-8
    @assert d.flux_residual <= 1e-12
    println("Accepted steps: ", run.accepted, ", evaluations: ", run.evaluations)
    println("Peak |eta|: ", round(maximum(abs, eta); sigdigits = 5))
    println("Relative energy drift: ", round(abs(q1.energy - q0.energy) / q0.energy; sigdigits = 3))
    println("Bed strategy: ", d.bed_strategy, ", flux residual: ", round(d.flux_residual; sigdigits = 3))
end

first_run_demo()
