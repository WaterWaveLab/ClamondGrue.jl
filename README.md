<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# ClamondGrue.jl

Solve the exact periodic surface gravity-wave equations in one and two
horizontal dimensions across deep and finite water, without steepness or
bandwidth truncations. ClamondGrue implements the fast periodic Cauchy
boundary integral solver of Clamond and Grue (2001) on a line and the split
periodic Green solver of Fructus, Clamond, Grue, and Kristiansen (2005) and
Wang and Ma (2015) on a plane, extended to arbitrary floating-point
precision, exact subsurface velocity and dynamic pressure reconstruction,
sharp-cutoff control via the extended potential trace of Lannes (2005), and
full interoperability with `WaterWaveBase` and `WaveTimeSteppers`.

The [mathematical manual](https://waterwavelab.org/docs/ClamondGrue/manual.pdf)
proves every boundary integral identity, Fourier finite-part multiplier,
sharper separated bed-image remainder bound, subsurface formula, and
sharp-cutoff mechanism in full. The
[online pages](https://waterwavelab.org/docs/ClamondGrue/) add four
progressive tutorials and runnable examples for every public name.

## Install

Use Julia 1.10 or later. Run this command once from any folder.

```sh
julia --project=@clamondgrue -e '
  using Pkg
  Pkg.Registry.add("General")
  Pkg.Registry.add(Pkg.RegistrySpec(
      url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
  Pkg.add(["ClamondGrue", "WaterWaveBase"])'
```

Start Julia with `julia --project=@clamondgrue`. Add `WaveTimeSteppers` and
`DoubleFloats` as well when running Tutorials 2 and 4 outside a source checkout.

## Follow a surface wave and inspect subsurface flow

Wrap a `PeriodicBoxDomain` from `WaterWaveBase` inside `ClamondGrueProblem`
to evolve a finite-depth periodic wave, check exact volume and energy
conservation, and evaluate interior fluid velocity and dynamic pressure
beneath the crest and on the impermeable bed.

```julia
using ClamondGrue, WaterWaveBase

box = PeriodicBoxDomain(2π, 64; depth = 1.0, gravity = 1.0, density = 1000.0)
prob = ClamondGrueProblem(box; kernel = :cached, tol = 1e-12)
x = nodes(prob)
y = state(prob, 0.04 .* cos.(x), 0.03 .* sin.(x))
q0 = conserved_quantities(prob, y)
run = evolve!(y, prob, 1.0; rtol = 1e-8)
q1 = conserved_quantities(prob, y)
@assert abs(q1.energy - q0.energy) / q0.energy < 1e-8

kin = subsurface_kinematics(prob, y, [(0.0, -0.5), (0.0, -1.0)])
@assert abs(kin[2].velocity[2]) < 1e-13
(run.accepted, kin[1].pressure)
```

For two-dimensional crossing seas choose `Grid((nx, ny); lengths = (Lx, Ly), depth = d)`
with `quadrature = :expanded, terms = 2, radius = (Lx / 4, Ly / 4)` and
automatic selective `Double64` convolution guarding (`convolution = :auto`).
For steep one-dimensional waves evolved over hundreds or thousands of
periods, set `projection = :good` to eliminate sharp-cutoff instability, or
pair `ClamondGrueProblem` with `Relaxation(LawsonDP54())` from
`WaveTimeSteppers` for exact discrete energy preservation.

## Work through four guided tutorials

Four progressive five-act tutorials cover linear dispersion and shifted
finite depth, steep-wave cutoff instability and relaxation, two-dimensional
crossing seas and local windows, and arbitrary precision with subsurface
kinematics. Run all four standalone with:

```sh
make tutorials
```

## Checks and licence

From the ClamondGrue directory prepare the test environment and run the
complete test suite (see [working guide](AGENTS.md) and
[verification matrix](VALIDATION.md)):

```sh
julia --project=test -e 'using Pkg; Pkg.develop(path="."); Pkg.instantiate()'
julia --project=test test/runtests.jl
```

Dr. Denys Dutykh releases ClamondGrue under the
[GNU Affero General Public License, version 3 only](LICENSE). See
[contributors](CONTRIBUTORS.md), [contributing](CONTRIBUTING.md),
[voluntary support](SUPPORT.md), and [commercial licences](COMMERCIAL.md).
