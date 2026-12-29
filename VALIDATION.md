<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Verification matrix

ClamondGrue is verified across analytical harmonic potentials, independent
192-bit conformal steady Stokes waves, independent high-order surface
expansion crossing seas, thousand-period trajectories, subsurface interior
flow reconstructions, multi-precision ladders, and ecosystem contract
checks.

## Automated test suite

Run the complete test suite on Julia 1.10 and current stable Julia via
`julia --project=test test/runtests.jl`, or run individual groups by name.
The test battery covers:

- One-dimensional Cauchy boundary integral operator: exact periodic
  cotangent summation, diagonal limits, finite-depth bed reflection,
  explicit quadratic/cubic/quartic approximations, cached/direct/split
  kernels, thin-layer automatic Fourier bed switch down to relative depth
  one thousandth, and shifted wet flat surfaces (`d_eff = d + ⟨η⟩`).
- Two-dimensional Green boundary integral operator: staggered, angularly
  subtracted, and Fourier-expanded (`terms = 1, 2`) quadratures, local
  windows, streaming fallback (`cache_bytes = 0`), selective `Double64`
  convolution promotion under steep cancellation, sharper separated bed
  series remainder (`d_min = d_eff + min(0, min η₀)`), ultra-thin layers
  (`d = 10⁻¹⁷`), and exact crossed harmonic potentials.
- Time integration and cutoff control: exact flat linear propagator and
  zero-mode Jordan block, large-angle `sincos` stability, six classical and
  Lawson Runge–Kutta schemes, adaptive PI step control, zero-duration
  validation, sharp-cutoff instability versus `:good` and `:balanced`
  projections, and discrete energy conservation via `WaveTimeSteppers`
  `Relaxation`.
- Subsurface kinematics: exact 1D periodic Cauchy + Schwarz reflection
  velocities (including under crests above the lowest trough and directly on
  the impermeable bed), exact 2D below-trough gauge-free Green velocities,
  spatial velocity gradients, material accelerations, dynamic pressures, and
  strict `DomainError` rejection outside the valid fluid region.
- Generic floating-point precision and hygiene: `Float32`, `Float64`,
  `Double64`, and `BigFloat` grids and solves, `WaterWaveBase.escalate_precision`,
  complete `WaterWaveBase` and `WaterWaveTestSuite` contract verification,
  `Aqua.test_all`, and `ExplicitImports` hygiene.

## Independent numerical references and tutorials

All four five-act tutorials (`docs/examples/tut_wave.jl`, `tut_cutoff.jl`,
`tut_crossing.jl`, `tut_precision.jl`) plus `docs/examples/first.jl` run
both standalone (`make tutorials`) and concatenated in a single Julia
session during `make docs check`. Shipped steady wave CSV profiles in
`test/data/` come from independent 192-bit conformal Stokes computations
(Clamond and Dutykh 2018, with the corrected trough argument `π/k̃` in Eq.
(5.5)), and `test/data/crossing.csv` comes from independent high-order
surface expansions (West et al. 1987 and Craig and Sulem 1993, with their
corrected recursions documented in the mathematical manual).
