<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Two-dimensional periodic Green solver

Evaluate the exact doubly periodic Dirichlet–Neumann operator on a rectangular plane using staggered Green quadrature, angular singularity subtraction, Fourier-paired convolutions up to degree seven, local spatial windows, selective double-double arithmetic, and separated bed-image series.

## Split periodic Green identity

On a rectangular cell `[0, L₁) × [0, L₂)`, Green's second identity for the periodic fundamental solution yields the two-dimensional integral equation of [Fructus2005](@cite), pp. 668–671, Eqs. (4)–(18), and [Grue2007](@cite), pp. 175–179, splitting the vertical flux into a fast spectral part (linear ``K\psi`` plus quadratic ``V_2`` and low-order difference convolutions) and a short-range spatial correction integrated over relative displacements ``r = x' - x`` on the working mesh, see [sec-plane](@manual).

[Working staggered mesh showing the quarter-domain integration window, local angular subtraction disk of radius rho, and shifted quadrature cell.](@drawing:stencil)

## Staggered, subtracted, and Fourier-expanded quadratures

Three spatial quadrature rules trade arithmetic work against steepness and window size, controlled by `quadrature` (default `:staggered`) and `terms` (default `1`). Selecting `quadrature = :staggered` applies the half-cell shifted trapezoidal rule of [Fructus2005](@cite), pp. 672–673, §§3.1–3.2, skipping the singular diagonal point cleanly without extra precomputation. Selecting `quadrature = :subtracted` isolates the local ``O(R^{-1})`` angular singularity inside a disk of radius ``\rho_d = \min(\lambda_1, \lambda_2, L_1/2, L_2/2)`` weighted by the smooth radial taper ``(1 - (R/\rho_d)^2)^4`` whose exact radial integral is ``128\rho_d/315``, see [prop-angular-taper](@manual), evaluating the angular average over 64 azimuths. Selecting `quadrature = :expanded` moves the higher singular powers of ``\Delta\eta/R`` into fast FFT binomial convolutions ``C_p(T, f)`` following [Wang2015c](@cite), §§2.4 and Appendix A, using `terms = 1` (signed Fourier pair `−1/6, −1/24`, degrees four and five) or `terms = 2` (adding `−1/120, −1/720`, degrees six and seven). Complete proofs of the finite-part Fourier multipliers via the Poisson kernel of [Stein2003b](@cite), p. 210, and the six rationalised cancellation-free remainders stand in [thm-fourier-pairs](@manual) and [prop-angular-remainders](@manual).

## Local spatial windows and memory budgets

Removing higher singular powers steepens the far-field decay of the residual spatial integrand from ``R^{-4}`` (`:staggered` and `:subtracted`) to ``R^{-6}`` (`terms = 1`) and ``R^{-8}`` in ``I_3`` (``R^{-9}`` in ``I_4``) at `terms = 2`. By default (`radius = nothing`), the plane integrates one full period on each side (`radius = g.lengths`); shrinking the half-width tuple to `radius = g.lengths ./ 4` preserves ten-digit flux accuracy while cutting pairwise work by an order of magnitude.

[Flux error versus local window half-width on oblique and crossed harmonic fields comparing staggered, subtracted, one-pair, and two-pair quadratures.](@drawing:window)

Under `kernel = :cached`, pair geometry tables are cached up to `cache_bytes` (default 256 MiB); exceeding the budget or passing `cache_bytes = 0` switches automatically to cache-free streaming evaluation with matching flux accuracy, reported by `diagnose(g, y).streaming`.

## Selective double-double convolutions and separated bed images

In steep waves, forming degree-five or degree-six binomial differences in ordinary `Float64` loses digits to catastrophic cancellation whenever ``\epsilon (A_{\eta} K_{\mathrm{max}})^{2J+2}`` exceeds the tolerance threshold ``\tau (2J+2)!/2``. Under `convolution = :auto`, ClamondGrue promotes only those paired convolutions to `Double64` via `GenericFFT`, restoring rapid convergence without paying double-double cost across the spatial loops, see [sec-plane-cancellation](@manual).

Over a finite flat bed of effective depth ``d_{\mathrm{eff}} = d + \langle\eta\rangle``, the reflected bed operator is evaluated either by the algebraically cancelled Fourier modal sum (`bed = :fourier`) or, when `kernel = :cached` and `quadrature = :expanded`, by the separated Taylor series ``\exp(-K(d_{\mathrm{eff}} + \eta_0)) = \exp(-K d_{\mathrm{eff}}) \sum_{j=0}^q (-K\eta_0)^j / j! + R_{q+1}``. ClamondGrue selects the smallest degree ``q \leqslant 24`` (up to 25 total terms) satisfying both a relative accuracy criterion and the sharper Lagrange remainder bound ``\lvert R_{q+1} \rvert \leqslant \exp(-K d_{\min}) (K A)^{q+1}/(q+1)!`` with ``d_{\min} = d_{\mathrm{eff}} + \min(0, \min \eta_0)`` proved in [thm-bed-remainder](@manual), falling back cleanly to `:fourier` whenever steepness or shallow depth makes the series inadequate.
