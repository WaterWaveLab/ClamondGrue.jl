<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# ClamondGrue.jl

Solve the exact periodic surface gravity-wave equations in one and two horizontal dimensions across deep and finite water, compute interior wave velocities and dynamic pressures, and track spatial, cutoff, and time-stepping errors separately.

## Install

Use Julia 1.10 or later. Start Julia in any folder and run these lines once.

```text
using Pkg
Pkg.Registry.add("General")
Pkg.Registry.add(Pkg.RegistrySpec(
    url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
Pkg.activate("clamondgrue"; shared = true)
Pkg.add(["ClamondGrue", "WaterWaveBase"])
```

Start a fresh session with `julia --project=@clamondgrue`. To paste all four guided tutorials directly into that environment (rather than running `make tutorials` inside a source checkout), also add `WaveTimeSteppers` and `DoubleFloats` via `Pkg.add(["WaveTimeSteppers", "DoubleFloats"])`. Each example runs on its own, and each tutorial runs in a fresh session with its five parts in order.

## Follow a first surface wave

The solver advances the canonical surface elevation ``\eta`` and surface velocity potential ``\psi`` of [Zakharov1968](@cite), p. 190, Eq. (1.6), using the fast periodic boundary integral methods of [Clamond2001](@cite) on a line and [Fructus2005](@cite) on a plane, extended by the paired surface convolutions of [Wang2015c](@cite). Starting from a smooth wave in unit depth, the program below advances one time unit with adaptive Lawson integration, checks volume and energy conservation, and reports the selected bed strategy and fixed-point flux defect.

[first](@example)

A sharp spectral projection can look clean for one period while hiding a short-wave instability on steep waves. On a deep Stokes wave of steepness `kH/2 = 0.2985`, standard double-padded truncation loses accuracy starting at period fourteen and reaches eleven per cent profile error by period fifteen while relative energy drift remains near `1.03 × 10⁻⁵`, whereas extending the potential trace through the good unknown of [Lannes2005](@cite) carries the same wave through one thousand periods and back to its initial profile.

[Steep deep-water Stokes wave propagation over fifteen and one thousand periods comparing sharp double-padded truncation against the extended potential trace.](@drawing:return)

After fourteen periods the sharp truncation has relative elevation error [steepPadded14](@number), growing to [steepPadded15](@number) at period fifteen. With the extended potential trace the error at period fifteen drops to [steepGood15](@number), reaching [steepGood1000Turn](@number) after one thousand periods forward and returning within [steepGood1000Return](@number) after reversing back to the start. See [sec-cutoff](@manual) for the shape-derivative analysis behind this behaviour.

## Work through four guided tutorials

Four progressive tutorials walk through exact hand predictions, controlled failures, principled recoveries, and verification checks for numerical benchmarks and wave records. Start with [Tutorial 1 on linear dispersion, Stokes waves, Nyquist erasure, and shifted depth](tutorial-wave.md), continue to [Tutorial 2 on sharp-cutoff instability and energy relaxation](tutorial-cutoff.md), move to [Tutorial 3 on two-dimensional crossing seas, windows, and streaming](tutorial-crossing.md), and finish with [Tutorial 4 on arbitrary precision, cancellation guards, and subsurface kinematics](tutorial-precision.md).

## Choose a model

Read the [models](models.md) page for the governing surface equations, the exact flat-surface linear propagator, and the explicit deep-water one-dimensional surface-flux formulas, together with their units, assumptions, conserved integrals, and exact checks.

[models](@models)

## Navigate the methods and evidence

Read [conventions and units](conventions.md) for the discrete Fourier scaling, signs, band limits, and `WaterWaveBase` interface. Study the [one-dimensional Cauchy solver](line.md) for periodic cotangent summation, mean-depth shifting, finite-depth bed images, and thin-layer switching. Study the [two-dimensional Green solver](plane.md) for staggered, subtracted, and Fourier-expanded quadratures, local windows, selective double-double convolutions, and separated bed series. Read [subsurface kinematics](subsurface.md) to reconstruct interior velocities, material accelerations, and dynamic pressures beneath the free surface. Explore [time integration and cutoff control](time.md) for exact flat-wave propagation, Lawson Runge–Kutta integrators, `WaveTimeSteppers` interoperability, and the good-unknown projection. Inspect [numerical evidence](evidence.md) for full benchmark tables, consult [unexpected results](problems.md) when a run surprises you, and look up every exported symbol in [public names](reference.md).
