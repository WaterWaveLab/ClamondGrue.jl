<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Public names

Look up the signatures, options, units, and runnable examples for every exported type, exception, and function in ClamondGrue, together with the extended `WaterWaveBase` and `WaveTimeSteppers` interface.

## Module overview

```@docs
ClamondGrue.ClamondGrue
```

## Grids, problems, states, and exceptions

Define periodic one-dimensional and two-dimensional domains in arbitrary floating-point precision, construct spectral wave states, bind reusable solver options through `ClamondGrueProblem`, and catch explicit solver failure types.

```@docs
Grid
State
ClamondGrueProblem
FluxFailure
StageFailure
```

## Nodes, fields, surface flux, and kinematics

Inspect physical collocation points, transform between spectral and nodal representations, solve the exact periodic Dirichlet–Neumann operator of [Clamond2001](@cite), [Fructus2005](@cite), and [Wang2015c](@cite), and compute surface velocities.

```@docs
nodes
state
fields
normal
velocity
```

## Dynamics, invariants, and diagnostics

Evaluate the nonlinear right-hand side with optional extended-trace or balanced cutoff control following [Lannes2005](@cite), compute gauge-invariant conserved quantities, and inspect residuals, spectral tails, bed strategies, and memory usage.

```@docs
rhs
invariants
diagnose
```

## Linear propagation and time integration

Advance small-amplitude waves analytically with exact zero-mode drift, take single classical or Lawson Runge–Kutta steps following [Lawson1967](@cite), [Dormand1980](@cite), [Cash1990](@cite), and [Clamond2007](@cite), and integrate trajectories adaptively or at fixed step size.

```@docs
linear
timestep
advance
```

## Shared WaterWaveBase and WaveTimeSteppers verbs

Both [`Grid`](@ref) and [`ClamondGrueProblem`](@ref) also implement the shared ecosystem verbs (`domain`, `bathymetry`, `surface_representation`, `surface_nodes`, `surface_elevation`, `surface_potential`, `dirichlet_neumann`, `normal_velocity`, `subsurface_velocity`, `subsurface_kinematics`, `volume`, `excess_volume`, `momentum`, `kinetic_energy`, `potential_energy`, `energy`, `conserved_quantities`, `diagnostics`, `residual`, `capabilities`, `step!`, `evolve!`, `reverse_flow!`, `time_reversal_check`, `symmetries`, `apply_symmetry`, `symmetry_generator`, `escalate_precision`, and `WaveTimeSteppers.TimeStepper`). See the complete signature and unit summary in [conventions and units](conventions.md) and the interior reconstruction rules in [subsurface kinematics](subsurface.md).
