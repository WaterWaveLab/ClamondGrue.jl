<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Time integration and sharp-cutoff control

Propagate surface waves over hundreds or thousands of periods using exact flat-surface linear propagation, Lawson exponential integrators, `WaveTimeSteppers` interoperability, and the extended-trace good-unknown projection.

## Exact flat-surface propagator and zero-mode Jordan block

Splitting the surface equations around the still flat state isolates the stiff dispersive linear operator `L = [0 G₀; −g 0]` on every retained Fourier mode ``k``, with ``G_0 = K \tanh(Kd)`` (or ``K`` in deep water) and ``\omega^2 = g G_0``. Because ``L^2 = -\omega^2 I``, its exact matrix exponential evaluated by [`linear`](@ref) is

```math
e^{t L} = \cos(\omega t)\, I + \frac{\sin(\omega t)}{\omega}\, L \quad (\omega > 0), \quad e^{t L} = I + t L \quad (k = 0), \label{eq-lin-prop}
```

proved in [thm-linear-prop](@manual). At ``k = 0``, the nilpotent Jordan block preserves mean elevation identically and advances the zero potential mode by ``\hat{\psi}_0(t) = \hat{\psi}_0(0) - g t \hat{\eta}_0(0)``. Evaluating ``\cos(\omega t)`` and ``\sin(\omega t)`` through `sincos` with a Taylor guard near ``\omega t = 0`` preserves phase accuracy even at huge time steps.

## Lawson Runge–Kutta integrators and WaveTimeSteppers

Applying the integrating factor of [Lawson1967](@cite) transforms out the linear oscillation across all high wavenumbers, eliminating the severe CFL time-step barrier of explicit gravity-wave integration following [Fructus2005](@cite), pp. 673–674, and [Clamond2007](@cite), pp. 150–152. Built-in [`advance`](@ref) and [`timestep`](@ref) ship six classical and Lawson schemes: four-stage classical Runge–Kutta (`:rk4`, `:lawson4`, see [Hairer1993a](@cite), p. 138, Table 1.2), six-stage Dormand–Prince RK5(4)6M (`:dp6`, `:lawson_dp6`, see [Dormand1980](@cite), p. 24, Table 4), and six-stage Cash–Karp (`:ck`, `:lawson_ck`, see [Cash1990](@cite), p. 206, Eq. (5)). Embedded pairs (`:dp6`, `:lawson_dp6`, `:ck`, `:lawson_ck`; passing a positive `rtol` requires an embedded method and is rejected by `:rk4` and `:lawson4`) drive the PI step controller of [Hairer1996](@cite), pp. 28–31, and [Clamond2007](@cite), p. 152, using the physical RMS scaling factor ``M`` proved in [sec-adaptive](@manual).

[Work versus error comparison of the three Lawson integrators (Lawson RK4, Dormand–Prince RK5(4)6M, and Cash–Karp) on steep one-dimensional waves.](@drawing:work)

Through [`ClamondGrueProblem`](@ref) and `WaveTimeSteppers.components`, the exact flat linear operator `PairLinear(0, G, -g, 0)` connects directly to every integrator in `WaveTimeSteppers`, including `LawsonDP54()`, `LawsonVerner(8)`, `ETDRK4()` following [Cox2002](@cite), [Krogstad2005](@cite), and [Hochbruck2010](@cite), and energy-conserving `Relaxation(...)` following [Ketcheson2019](@cite) and [Ranocha2020](@cite).

## Sharp-cutoff instability and the extended potential trace

Truncating a nonlinear wave on a sharp Fourier cutoff creates an unphysical high-wavenumber instability on steep waves even when products are dealiased (`projection = :padded`). By the shape-derivative identity of [Lannes2005](@cite), pp. 629–630, Theorem 3.20, proved in [thm-shape-deriv](@manual), the Fréchet derivative of the Dirichlet–Neumann operator couples variations of ``\eta`` and ``\psi`` through the good unknown ``\delta\psi - w\,\delta\eta`` rather than ``\delta\psi`` alone.

Selecting `projection = :good` forms the extended trace ``\psi^{\star} = \psi + Q(w_{\mathrm{low}}\,\eta)`` from the lower half-band ``w_{\mathrm{low}}`` of the first surface vertical velocity, runs a second Dirichlet–Neumann solve for ``V^{\star}``, and subtracts ``w_{\mathrm{low}}\, Q V^{\star}`` from the dynamic rate before final projection, following [sec-cutoff](@manual). On the steep Stokes wave of steepness `0.2985`, this doubles the flux evaluations per stage but eliminates the sharp-cutoff loss of accuracy starting at period fourteen and reaching eleven per cent by period fifteen, carrying the wave cleanly through one thousand periods and back ([fig-return](@manual)). Selecting `projection = :balanced` additionally damps instantaneous impulse and energy drift rates along the mean-free discrete Hamiltonian gradients `(g η − Π B, Π V_pred)` proved in [eq-balanced-grad](@manual), which is a continuous-rate projection rather than a fully discrete relaxation step.
