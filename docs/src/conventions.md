<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Conventions, units, and ecosystem interface

Check the coordinate axes, sign conventions, discrete Fourier normalisation, retained spectral bands, unit-consistent invariants, and shared `WaterWaveBase` interface before passing measured fields or comparing numbers with another code.

## Domain, signs, and units

Horizontal coordinates `x ∈ [0, L)` on a line or `(x, y) ∈ [0, L₁) × [0, L₂)` on a plane are periodic, and the vertical coordinate ``z`` points upward with ``z = 0`` at still water and the flat impermeable bed at ``z = -d`` (or ``d = \infty`` in deep water), following [Zakharov1968](@cite) and [Lannes2013](@cite), pp. 4–6. All equations are unit-homogeneous: choosing metres, seconds, and kg/m³ returns elevations in m, potentials in m²/s, velocities in m/s, pressures in Pa, and energies in J/m (1D) or J (2D) per periodic cell; choosing dimensionless `L = 2π`, `g = 1`, `ρ = 1` keeps every quantity dimensionless.

[Periodic fluid domain geometry showing the free surface, flat impermeable bed at depth d, upward vertical coordinate, and an independent steady finite-depth Stokes wave profile.](@drawing:geometry)

With surface slope ``s = \nabla\eta`` and surface potential gradient ``u = \nabla\psi``, the vertical flux variable stored by ClamondGrue is the unnormalised Dirichlet–Neumann flux

```math
V = \frac{\partial\phi}{\partial z} - s \cdot \nabla_x\phi = \sqrt{1 + \lvert s \rvert^2}\,\frac{\partial\phi}{\partial n}, \label{eq-flux-def}
```

which differs in sign from the along-graph stream-function derivative used in [Clamond2001](@cite), p. 339, Eq. (2.2), and matches [Zakharov1968](@cite), [Craig1993](@cite), and [Fructus2005](@cite), p. 668, Eq. (1). Surface velocity components follow algebraically from ``w = (V + s \cdot u)/(1 + \lvert s \rvert^2)`` and ``U = u - w s`` via [`velocity`](@ref), see [eq-trace-vel](@manual).

## Fourier normalisation and retained band

A [`Grid`](@ref) of even native size `N` (or `(N₁, N₂)`) allocates a padded working grid of size `M = pad * N` in 1D (or `(M₁, M₂) = (pad * N₁, pad * N₂)` with total point count `M = M₁ M₂` in 2D, default `pad = 2`) and uses the unnormalised negative-exponent discrete Fourier transform of [Frigo2005](@cite):

```math
\hat{f}_j = \sum_{m=0}^{M-1} f(x_m)\, e^{-i k_j \cdot x_m}, \quad f(x_m) = \frac{1}{M} \sum_{j} \hat{f}_j\, e^{i k_j \cdot x_m}. \label{eq-dft-norm}
```

Only native modes satisfying ``\lvert j_{\alpha} \rvert \leqslant N_{\alpha} / 2 - 1`` along every axis are retained in [`State`](@ref); both the native Nyquist frequency ``\pm N_{\alpha} / 2`` and every padded mode above it are set to zero so that real spectral differentiation remains skew-symmetric. Consequently, a pure Nyquist signal ``(-1)^m`` projects to zero inside [`state`](@ref), and Parseval's identity scales the physical root-mean-square error by the total number of working points ``M`` (not ``\sqrt{M}``), see [sec-conventions](@manual).

## Invariants, gauge freedom, and units

The continuous periodic pure-gravity system conserves total fluid volume (and excess displacement ``\int \eta\,dx``), horizontal impulse ``-\rho \int \psi \nabla\eta\,dx``, and total mechanical energy ``E = (\rho/2) \int (g\eta^2 + \psi V)\,dx``, proved in [thm-hamiltonian](@manual). Native [`invariants`](@ref) returns the named tuple `(; volume, momentum, energy)` as cell averages at unit density (`momentum` is a 1-tuple in 1D or 2-tuple in 2D), and [`diagnose`](@ref) uses the same cell-averaged energy; by contrast, the `WaterWaveBase` verbs integrate over the periodic cell measure `area(Ω)` (`L` in 1D, `L₁ L₂` in 2D) and multiply by fluid density ``\rho``:

| Quantity | `invariants(p, y)` (cell mean, `ρ = 1`) | `WaterWaveBase` verbs (domain integral, density `ρ`) |
| --- | --- | --- |
| Total fluid volume | Not returned separately | `volume(p, y) = area(Ω) (d + ⟨η⟩)` (`Inf` in deep water) |
| Excess displacement | `volume = ⟨η⟩` | `excess_volume(p, y) = area(Ω) ⟨η⟩` |
| Horizontal momentum | `momentum` (tuple of ``-\langle\psi\partial_i\eta\rangle``) | `momentum(p, y)` (scalar in 1D, 2-tuple in 2D; factor ``\rho\,\mathrm{area}(\Omega)``) |
| Kinetic energy | Included in `energy` | `kinetic_energy(p, y) = (ρ/2) area(Ω) ⟨ψ V⟩` |
| Potential energy | Included in `energy` | `potential_energy(p, y) = (ρg/2) area(Ω) ⟨η²⟩` |
| Total energy | `energy = ⟨gη² + ψV⟩/2` | `energy(p, y) = kinetic_energy + potential_energy` |

Calling `conserved_quantities(p, y)` returns only the conserved integrals (`volume` at finite depth, `excess_volume`, `momentum`, and `energy`), since kinetic and potential energy exchange during a wave cycle. Because the physical flux ``V`` has zero spatial mean, shifting ``\psi`` by any constant leaves all physical observables invariant for a resolved state; ClamondGrue explicitly subtracts a representative offset before the FFT inside [`state`](@ref) and zeroes the spectral mean of ``\psi`` inside [`invariants`](@ref), [`diagnose`](@ref), `kinetic_energy`, and `momentum` (note that roundoff already lost inside pre-rounded `Float64` samples before calling `state` cannot be recovered afterwards).

## Shared WaterWaveBase and WaveTimeSteppers interface

Wrapping a `PeriodicBoxDomain` or [`Grid`](@ref) inside [`ClamondGrueProblem`](@ref) binds solver defaults (`kernel`, `quadrature`, `terms`, `radius`, `tol`, `projection`, `method`) once; both [`Grid`](@ref) and [`ClamondGrueProblem`](@ref) implement the shared verbs below (import `WaterWaveBase` for these verbs, and `WaveTimeSteppers` when building a reusable `TimeStepper` or selecting a shared method object).

| Verb | Signature | Returned value and notes |
| --- | --- | --- |
| Geometry | `domain(p)`, `bathymetry(p)`, `surface_representation(p)`, `capabilities(p)` | `PeriodicBoxDomain`, depth `d`, `GraphSurface()`, `SolverCapabilities` |
| Surface traces | `surface_nodes(p[, y])`, `surface_elevation(p, y)`, `surface_potential(p, y)` | Native coordinate grid and physical elevation/potential arrays |
| Flux and normal | `dirichlet_neumann(p, y; kw...)`, `normal_velocity(p, y; kw...)` | Graph flux `V` (`normal(p, y).flux`) and unit-normal speed `V/√(1 + |∇η|²)` |
| Subsurface flow | `subsurface_velocity(p, y, points; kw...)`, `subsurface_kinematics(p, y, points; kw...)` | Vector of `(U, w)` tuples or `(; velocity, acceleration, pressure)` records |
| Conserved integrals | `volume`, `excess_volume`, `momentum`, `kinetic_energy`, `potential_energy`, `energy`, `conserved_quantities` | Domain-integrated SI quantities (see table above) |
| Rates and checks | `residual(p, y; kw...)`, `diagnostics(p, y; kw...)` | Same `State` rate as `rhs(p, y)` and same diagnostic record as `diagnose(p, y)` |
| Time stepping | `step!(y, p, dt; kw...)`, `evolve!(y, p, tspan; kw...)`, `TimeStepper(p, y; method=...)` | Mutates `y` in place; `evolve!` returns a `WaveTimeSteppers.Evolution` |
| Reversal | `reverse_flow!(y, p)`, `time_reversal_check(y, p, duration; kw...)` | Negates `y.psi` in place; returns scalar max discrepancy after round trip |
| Symmetries | `symmetries(p)`, `apply_symmetry(p, sym, y[, δ])`, `symmetry_generator(p, sym, y)` | Translations (parameter `δ`), reflections, shift-reflections, and time reversal |
| Precision | `escalate_precision(p, y, T)` | Returns `(p_T, y_T)` promoted to concrete `T <: AbstractFloat` |

## Notation

[waves](@notation)
