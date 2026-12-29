<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# One-dimensional periodic Cauchy solver

Solve the exact periodic Dirichlet–Neumann operator on a line in deep or finite water using the split Cauchy integral identity of Clamond and Grue, periodic cotangent summation, mean-depth shifting, and thin-layer bed switching.

## Periodic Cauchy integral and split operator

In one horizontal dimension, holomorphic function theory applied to the complex velocity ``U - i w`` on the periodic fluid domain yields the exact integral equation derived in [Clamond2001](@cite), pp. 339–341, Eqs. (2.1)–(2.6), and proved with full periodic summation in [sec-line](@manual). Letting ``r = x' - x``, ``\Delta\eta = \eta(x') - \eta(x)``, ``s = \eta_x(x)``, ``u = \psi_x(x)``, and denoting the periodic Hilbert transform by ``H`` with Fourier symbol ``+i\,\mathrm{sgn}(k)``, the deep-water flux satisfies

```math
V = Q_0 - \frac{1}{\pi}H\int_0^L \left(A_{\mathrm{per}}\, V(x') + B_{\mathrm{per}}\, u(x')\right) dx', \quad Q_0 = K\psi - \partial_x(\eta u) - K(\eta K\psi), \label{eq-line-cauchy}
```

where ``A_{\mathrm{per}}`` and ``B_{\mathrm{per}}`` are the smooth periodic cotangent kernels summed analytically over all horizontal period copies in [thm-cotangent-sum](@manual), with finite diagonal limits ``A(0) = s\eta_{xx}/(2(1+s^2))`` and ``B(0) = s A(0)`` proved in [prop-line-diag](@manual). Because the periodic image sum is computed through exponentially scaled hyperbolic ratios ``\exp(-2\lvert \alpha \Delta\eta \rvert)``, large elevations or aspect ratios never overflow to `NaN`.

## Explicit deep-water approximations

Setting `approximation` to `:quadratic`, `:cubic`, or `:quartic` selects the three non-iterative deep-water Dirichlet–Neumann approximations of [Clamond2001](@cite), p. 341, Eqs. (3.1)–(3.3): `:quadratic` returns ``Q_0``, `:cubic` adds one pass of the leading cubic kernel ``A_{\mathrm{cubic}}`` applied to ``K\psi``, and `:quartic` applies the full periodic kernels ``A_{\mathrm{per}} Q_0 + B_{\mathrm{per}} u`` once. Each explicit mode bypasses fixed-point iteration, accepts `tol = nothing`, and rejects any positive tolerance keyword, see [eq-line-explicit](@manual).

## Finite depth, mean-depth shifting, and thin-layer switching

Over a flat bed at ``z = -d``, reflecting the fluid across ``z = -d`` adds the smooth bed-image kernel ``C(r - 2 i d) - (1 + i s) C(r - i(2d + \eta + \eta'))``, while the linear symbol becomes ``G_0 = K \tanh(Kd)`` and the nonlinear correction is divided by ``1 + \exp(-2Kd)``, following [Clamond2001](@cite), pp. 352–353, Eqs. (B1)–(B4), and proved in [thm-line-bed](@manual). Whenever the surface carries a nonzero spatial mean elevation ``b = \langle \eta \rangle`` with positive clearance ``d_{\mathrm{eff}} = d + b > 0``, ClamondGrue shifts ``b`` into ``d_{\mathrm{eff}}`` inside the flux solver and solves on zero-mean ``\eta_0 = \eta - b``, so any shifted wet flat surface converges exactly in zero nonlinear iterations, see [thm-shifted-mean](@manual).

In very shallow water, direct periodic-cotangent quadrature of the reflected bed kernel suffers spectral aliasing once the reflected pole approaches the working grid spacing. Under `bed = :auto`, ClamondGrue monitors the dimensionless pole distance ``4\pi d_{\min} M / L`` where ``d_{\min} = d_{\mathrm{eff}} + \min(0, \min \eta_0)``, automatically switching from the spatial pair kernel (`bed = :pairs`) to the algebraically cancelled modal bed sum (`bed = :fourier`) below threshold 42, see [sec-line-thin](@manual).

[Angular singularity subtraction error reduction on the plane and one-dimensional thin-layer Fourier bed switch down to relative depth one thousandth.](@drawing:quadrature)

## Kernel modes, windows, and split quotient

Choose `kernel = :direct` for minimal memory or `kernel = :cached` to reuse factored geometric matrices across iterations when ``\pi(\max \eta - \min \eta) \leqslant 2 L``. Separately, setting `projection = :split` evaluates the projected rational Bernoulli quotient discussed in [Clamond2001](@cite), p. 344, §4.2, see [sec-line-split](@manual). Restricting `radius` to a finite positive integer multiple of the working spacing applies endpoint half-weights to the periodic trapezoidal rule, while a positive `tol` enforces relative fixed-point convergence ``\max\lvert w - v \rvert / \max(\max\lvert v \rvert, \max\lvert w \rvert, \mathrm{floatmin}) \leqslant \mathrm{tol}`` up to `maxiter` evaluations, raising [`FluxFailure`](@ref) if exhausted. (Note that `cache_bytes` is a two-dimensional option and is rejected on a one-dimensional grid.)
