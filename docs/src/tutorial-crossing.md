<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 3: Two-dimensional crossing seas, windows, and streaming

Configure a rectangular finite-depth periodic plane, compare staggered, subtracted, and Fourier-expanded quadratures, expose tail truncation failure on a short window, verify a four-component crossing sea against an independent reference, and check window doubling and streaming parity.

This tutorial uses `ClamondGrue` and `WaterWaveBase`. Run all five parts in order in a fresh Julia session, or execute the full script standalone via `make tutorials`. Complete two-dimensional derivations stand in [sec-plane](@manual).

## Predict reference period, working spacing, and bed strategy

Construct a `16 × 16` rectangular periodic domain of side lengths `(2π, 3π)` and finite depth `d = 0.8` carrying a four-component directional sea. The linear reference period of the first mode along `x` is ``P = 2\pi / \sqrt{g k_1 \tanh(k_1 d)}`` with `k₁ = 1`, while the working grid doubles each axis (`pad = 2`). Calling [`diagnose`](@ref) before time stepping inspects the fixed-point defect, confirms that the finite-depth bed switches cleanly to the separated series strategy ([thm-bed-remainder](@manual)), and reports the cached pair-table footprint in bytes.

[tut_crossing-1](@example)

[Each arrow ends at a wavevector. The horizontal and vertical components equal the first integer index and two thirds of the second. The strongest component sets the reference period.](@drawing:sea_directions)

## Compare staggered, subtracted, and Fourier-expanded quadratures

On an exact two-dimensional crossed harmonic velocity potential over a doubly periodic elevation, compare the three plane quadrature rules of [Fructus2005](@cite) and [Wang2015c](@cite): standard half-cell staggered trapezoidal quadrature (`:staggered`), local angular singularity subtraction inside the disk of radius `ρ` (`:subtracted`, [prop-angular-taper](@manual)), and paired spectral convolutions of orders four through seven (`:expanded` with `terms = 1` and `terms = 2`, [thm-fourier-pairs](@manual)). Each stage sharpens the accuracy by an order of magnitude or more.

[tut_crossing-2](@example)

## Expose tail error from a short window without Fourier pairs

Shortening the local spatial integration window to half-widths `(L₁/4, L₂/4)` cuts pairwise arithmetic dramatically, but only when the decaying kernel tail is steep enough. Under `:subtracted`, the residual integrand decays too slowly for a quarter-cell half-width, leaving an error above `10⁻⁵`. Moving the fourth-through-seventh-order singular terms into FFT convolutions via `:expanded` with `terms = 2` increases the tail decay to `R⁻⁸` in `I₃` and `R⁻⁹` in `I₄` ([prop-angular-remainders](@manual)) and cuts the error on the exact same short window by more than three orders of magnitude.

[tut_crossing-3](@example)

[The same short window gives very different flux errors on the crossed harmonic. Moving two pairs into Fourier space reduces the largest absolute error by more than five orders of magnitude compared with subtraction alone.](@drawing:window_pairs)

## Verify a four-component crossing sea against independent data

Advance the four-component sea at depth `d = 0.8` over one reference period `P`, checking both elevation and zero-mean potential at all four quarter-period snapshots against an independent high-order surface-expansion reference without phase alignment. Remember that `P` is the linear period of the first component rather than an exact nonlinear recurrence time, so comparing against the initial condition would measure physical dispersion rather than solver error.

[tut_crossing-4](@example)

[The four components on sixteen nodes per direction drift out of phase over one reference period. Navy marks crests and wine marks troughs. The online trace records elevation at the lower left corner.](@animation:crossing_motion)

[A separate calculation on twenty-four native nodes per direction shows the same sea at quarter periods. All five maps share one elevation scale.](@drawing:crossing)

## Check tail convergence and streaming parity

Before trusting a two-dimensional run on a new spectrum or aspect ratio, double the window half-width from `L/4` to `L/2` to measure the spatial tail error directly, and verify that forcing `cache_bytes = 0` switches cleanly into streaming evaluation with bit-compatible flux accuracy whenever pair tables exceed available memory. Always check the two-dimensional axis order `(nx, ny)`, confirm positive bed clearance everywhere, and verify both spatial resolution and window size independently.

[tut_crossing-5](@example)
