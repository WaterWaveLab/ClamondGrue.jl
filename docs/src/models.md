<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Models

Inspect the governing water-wave equations, linear propagator, and explicit surface-flux approximations implemented in ClamondGrue together with their assumptions, conserved quantities, and exact tests.

Every model below describes irrotational, inviscid, incompressible pure-gravity surface waves over a flat impermeable bed at depth `d` (or infinitely deep water `d = ∞`) in a periodic one-dimensional interval or two-dimensional rectangular cell, with zero surface tension and zero atmospheric pressure forcing. Means denoted by angle brackets are period or cell averages. Complete derivations and proofs appear in [sec-models](@manual).

[surface](@model)

Read [conventions and units](conventions.md), [the one-dimensional Cauchy solver](line.md), and [the two-dimensional Green solver](plane.md) for how the Dirichlet–Neumann operator ``V = G(\eta)\psi`` is solved without perturbation truncation.

[small](@model)

The exact matrix exponential of the flat-surface linear operator handles both dispersive nonzero modes and the nilpotent zero-wavenumber drift ``\hat{\psi}_0(t) = \hat{\psi}_0(0) - g t \hat{\eta}_0`` cleanly, see [thm-linear-prop](@manual).

[clamond-grue-explicit](@model)

These three non-iterative deep-water one-dimensional formulas from [Clamond2001](@cite), p. 341, Eqs. (3.1)–(3.3), evaluate the surface normal flux directly without fixed-point iteration and serve as fast low-steepness checks against the full integral operator.

## How can one test each model?

Every exact harmonic velocity potential ``\phi(x, z) = \sum A_k \cos(k \cdot x + \theta_k) F_K(z)`` with ``F_K(z) = \exp(Kz)`` in deep water or ``\cosh(K(z+d))/\cosh(Kd)`` at finite depth satisfies Laplace's equation and the flat-bed condition identically, providing an exact Dirichlet–Neumann check for arbitrary smooth surface shapes ``\eta(x)``. For steady nonlinear travelling waves in one horizontal dimension, independent conformal Stokes profiles computed by the method of [Clamond2018b](@cite), pp. 502–503, Eqs. (5.2)–(5.12), check instantaneous flux to fourteen digits and full-period propagation to eight digits. On the plane, four-component crossing seas compared against independent high-order surface expansions verify two-dimensional evolution without phase alignment, see [sec-models-tests](@manual).
