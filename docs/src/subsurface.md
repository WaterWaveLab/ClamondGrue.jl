<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Subsurface velocities, accelerations, and pressure

Reconstruct interior fluid velocities, material accelerations, and dynamic pressures beneath the free surface directly from solved periodic boundary fields using `WaterWaveBase.subsurface_velocity` and `WaterWaveBase.subsurface_kinematics`.

## Calling conventions and valid region

Load both `ClamondGrue` and `WaterWaveBase`. Both `subsurface_velocity(p, y, points; kwargs...)` and `subsurface_kinematics(p, y, points; kwargs...)` accept any iterable collection of target tuples or vectors (pass `[(x, z)]` in 1D or `[(x, y, z)]` in 2D, even for a single query point; horizontal coordinates always precede the upward vertical coordinate ``z``). Horizontal coordinates wrap periodically onto `[0, L)` or `[0, L₁) × [0, L₂)`. Call `subsurface_velocity` for a vector of velocity tuples `(U, w)` (1D) or `(U_x, U_y, w)` (2D), and `subsurface_kinematics` for a vector of named tuples `(; velocity, acceleration, pressure)` (spatial velocity gradients are formed internally for the convective acceleration rather than returned as a separate field). Dynamic pressure ``p_d`` excludes the still-water hydrostatic head ``-\rho g z`` and may therefore be negative beneath wave troughs.

Every query must lie inside the fluid interior or on the impermeable bed: `-d ⩽ Z < η(X)` strictly below the local free surface in one dimension (including beneath crests above the lowest trough), and `-d ⩽ Z < min(η)` strictly below the lowest sampled trough in two dimensions so the separated periodic Green sum stays inside its region of exponential convergence. Points on or above the free surface, below the bed, or above the lowest trough in two dimensions raise `DomainError`.

## One-dimensional Cauchy and Schwarz reflection

Given a periodic surface state ``(\eta, \psi)``, horizontal potential gradient ``u = \partial_x\psi``, and solved Dirichlet–Neumann flux ``V``, the boundary trace ``q(x) = u(x) - i V(x) = (1 + i s(x))(U(x) - i w(x))`` (with complex conjugate written with a bar, or a trailing star in plain text) determines the exact interior velocity at every fluid point ``\zeta = X + i Z`` with ``-d \leqslant Z < \eta(X)``. By the periodic Cauchy integral formula and Schwarz reflection across ``z = -d`` (omitting the reflected term in deep water),

```math
U(X, Z) - i w(X, Z) = \frac{1}{2\pi i} \int_0^L \left[\overline{q(x)}\, C(\gamma_b(x) - \zeta) - q(x)\, C(\gamma(x) - \zeta)\right] dx, \label{eq-subsurface-1d}
```

where ``\gamma(x) = x + i\eta(x)``, ``\gamma_b(x) = x - i(\eta(x) + 2d)``, and ``C(v) = (\pi/L)\,\mathrm{cot}(\pi v / L)``, proved in [thm-subsurface-1d](@manual). For targets very close to the free surface, `subsurface_velocity` oversamples the band-limited boundary fields and applies barycentric pole compensation, while identically flat lines use exact hyperbolic Fourier synthesis without contour subtraction; on the bed ``Z = -d``, impermeability ``w = 0`` holds identically.

## Two-dimensional periodic Green reconstruction

In two horizontal dimensions, denoting cell averages by angle brackets and ``u = (\partial_x\psi, \partial_y\psi)``, Green's second identity for the periodic fundamental solution yields the gauge-free Fourier–Green representation for every target ``(X, Y, Z)`` strictly below the lowest trough ``-d \leqslant Z < \min \eta``:

```math
(U, w) = \sum_{k \neq 0} e^{i k \cdot X}\, C_k\, \left(i k\, T_{+}(K, Z),\, K\, T_{-}(K, Z)\right), \quad C_k = \frac{1}{2K}\left\langle e^{-i k \cdot x - K\eta}\left(V - \frac{i k \cdot u}{K}\right) \right\rangle, \label{eq-subsurface-2d}
```

where ``T_{\pm}(K, Z) = e^{KZ} \pm e^{-K(2d + Z)}`` (or ``e^{KZ}`` in deep water), proved in [thm-subsurface-2d](@manual). Integrating by parts removes raw ``\psi`` from ``C_k``, making the reconstructed interior field strictly invariant under any constant potential shift and ensuring ``w = 0`` on ``Z = -d``. Note that while these integral identities are exact analytically, finite-mesh and finite-window two-dimensional solves incur quadrature and window-tail errors; widen `radius` as well as grid resolution when high-accuracy 2D interior pressures are needed.

## Material acceleration and dynamic pressure

Evaluating `subsurface_kinematics` solves a second linear Dirichlet–Neumann problem on the same surface for the fixed-point Eulerian time derivative ``\chi = \partial_t\phi``, whose boundary trace follows from the unsteady Bernoulli equation ``\chi(x, \eta) = -g\eta - (\lvert U \rvert^2 + w^2)/2`` (where ``\lvert U \rvert^2 = U_x^2 + U_y^2`` on a plane). Differentiating the interior representations with respect to all spatial coordinates gives the local Eulerian acceleration ``\nabla\chi`` and the convective acceleration, combining into the material acceleration, while the scalar potential rate ``\chi`` (retaining its exact zero-mode constant ``\langle\chi - \eta V_{\chi}\rangle``) yields the dynamic pressure ``p_d = -\rho(\chi + (\lvert U \rvert^2 + w^2)/2)``, proved in [eq-subsurface-accel](@manual) and [eq-subsurface-pressure](@manual). See [Tutorial 4](tutorial-precision.md) for a complete runnable 1D and 2D verification example.
