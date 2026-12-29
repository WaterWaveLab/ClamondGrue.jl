<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Working with ClamondGrue

This guide collects the exact mathematical conventions, solver options,
ecosystem hooks, and verification commands needed by human contributors and
software agents working with ClamondGrue.

## State representation, signs, and invariants

A `Grid{D, T}` of even native size `N` (or `(N₁, N₂)`) stores a padded
working mesh of size `M = pad * N` (default `pad = 2`) in concrete precision
`T <: AbstractFloat` (`Float32`, `Float64`, `Double64`, `BigFloat`). A
`State{D, T}` holds unnormalised FFT arrays `eta` and `psi` on the working
mesh, zeroing both the native Nyquist frequency `±N/2` and every padded mode
so spectral derivatives stay skew-symmetric. Always use `state(p, eta, psi)`
and `fields(p, y)` (or `surface_elevation` and `surface_potential`) to move
between nodal values and spectral states.

The vertical flux returned by `normal` and `dirichlet_neumann` is the
unnormalised Dirichlet–Neumann operator `V = φ_z − ∇η · ∇φ` evaluated on
`z = η` with `z` pointing upward and flat impermeable bed at `z = −d` (or
`d = ∞` in deep water). Inside finite-depth flux solves, ClamondGrue shifts
any nonzero spatial mean elevation `b = ⟨η⟩` into the effective depth
`d_eff = d + b` automatically while keeping laboratory gravity `−g η` exact.
All potential-dependent invariants (`invariants`, `diagnose`,
`kinetic_energy`, `momentum`) zero the constant spectral mode of `psi`
before forming physical products so arbitrary potential offsets never cause
roundoff drift. Note that `invariants(p, y)` reports cell averages per unit
density, whereas `WaterWaveBase` verbs (`excess_volume`, `momentum`,
`kinetic_energy`, `potential_energy`, `energy`) multiply by fluid density
`ρ` and periodic cell measure `|Ω|`.

## Reusable time steppers and solver controls

Wrap a `PeriodicBoxDomain` or `Grid` inside `ClamondGrueProblem` to bind
solver options once and connect to `WaterWaveBase` and `WaveTimeSteppers`.

```julia
using ClamondGrue, WaterWaveBase, WaveTimeSteppers

box = PeriodicBoxDomain(2π, 64; depth = 1.0, gravity = 1.0, density = 1.0)
prob = ClamondGrueProblem(box; kernel = :cached, tol = 1e-12, projection = :good)
x = nodes(prob)
y = state(prob, 0.04 .* cos.(x), 0.03 .* sin.(x))
s = TimeStepper(prob, y; method = LawsonDP54())
for _ in 1:16
    step!(y, s, 1 / 16)
end
@assert current_time(s) ≈ 1
```

Key solver options:

- One-dimensional flux: `approximation` (`:full`, `:quadratic`, `:cubic`,
  `:quartic`), `kernel` (`:direct`, `:cached`), `bed` (`:auto`, `:pairs`,
  `:fourier`), `radius` (finite integer multiple of working spacing or `Inf`).
- Two-dimensional flux: `quadrature` (`:staggered`, `:subtracted`,
  `:expanded`), `terms` (`1` or `2` paired Fourier convolutions), `radius`
  (tuple of half-widths, e.g. `g.lengths ./ 4`, or `nothing` for one full
  period on each side), `kernel` (`:cached`, `:direct`), `cache_bytes`
  (plane only; default 256 MiB, `0` forces streaming), `bed` (`:auto`,
  `:series`, `:fourier`), `convolution` (`:auto`, `:float64`, `:extended`).
- Time evolution and cutoff control: `projection` (`:padded`, `:split`,
  `:good`, `:balanced` on a line; `:padded` on a plane), built-in `method`
  (`:rk4`, `:dp6`, `:ck`, `:lawson4`, `:lawson_dp6`, `:lawson_ck`), or any
  `WaveTimeSteppers` method passed to `evolve!` or `TimeStepper`.
- Subsurface kinematics: `subsurface_velocity` and `subsurface_kinematics`
  accept targets in `-d ⩽ Z < η(X)` in 1D (including beneath crests above
  the lowest trough) and `-d ⩽ Z < min(η)` in 2D; exterior queries raise
  `DomainError`.

## Checks and documentation builds

Set single-threaded BLAS and FFTW variables before running tests and
tutorials for clean reproducibility:

```sh
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  julia --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 \
  julia --project=test test/runtests.jl
make tutorials
```

To rebuild both the mathematical PDF manual and the searchable online pages
with `WaterWaveDocs`, run `make docs check` (passing `TOOL=/path/to/WaterWaveDocs`
if not located beside the repository). Inspect `docs/README.md` for figure
and dataset regeneration commands.
