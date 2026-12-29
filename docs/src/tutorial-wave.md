<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 1: First waves, Nyquist erasure, and shifted depth

Verify exact linear dispersion and finite-depth Stokes wave propagation, see how a Nyquist-only mode vanishes silently on an even grid, recover full accuracy by widening the native band and shifting the mean depth, and verify gauge-invariant physical invariants.

This tutorial uses only `ClamondGrue` and `WaterWaveBase`. Run all five parts in order in a single fresh Julia session, or execute the complete file standalone via `make tutorials`. Every mathematical claim links directly to its proof in the manual.

## Predict linear dispersion and zero-mode drift by hand

Start with a 20 m periodic channel of water depth 2.5 m under standard gravity `g = 9.80665` m/s² and fresh-water density `1000` kg/m³. For the fundamental mode `k₁ = 2π/L`, linear water-wave theory from [Stokes1847](@cite) and [Lannes2013](@cite) predicts the angular frequency ``\omega_1 = \sqrt{g k_1 \tanh(k_1 d)}``. Advancing a right-going cosine elevation and matching sine potential by one quarter of a period through [`linear`](@ref) shifts the crest to a sine wave to machine precision, while a uniform mean elevation shift `b` leaves elevation stationary and drifts the uniform potential linearly at rate `-g b` as proved in [thm-linear-prop](@manual).

[tut_wave-1](@example)

[The crest starts at the periodic seam. The surface potential reaches its maximum five metres farther along the channel. This quarter-wavelength offset sets the direction of travel.](@drawing:channel_start)

[The crest moves five metres to the right in a quarter period. The dashed line marks the mean surface. The vertical scale shows only the uppermost part of the water column.](@animation:channel_crest)

## Propagate an exact finite-depth Stokes wave

Switch to a channel of length `2π` and load the independent 64-node finite-depth steady Stokes wave computed via the conformal method of [Clamond2018b](@cite), pp. 502–503, and advance it through one exact travelling period `P = 2π/c` using adaptive Lawson Cash–Karp integration following [Lawson1967](@cite), [Cash1990](@cite), and [Clamond2007](@cite). Removing only the arbitrary spatial mean of the potential before comparison, elevation returns within `2.96 × 10⁻⁸` and centred potential within `1.97 × 10⁻⁸`, while total energy drift stays near `1.17 × 10⁻⁸`.

[tut_wave-2](@example)

## Trigger Nyquist erasure and the dry-bed guard

Two silent pitfalls catch newcomers importing measured or synthetic data into a periodic spectral solver. First, on an even grid of `N` nodes, [`Grid`](@ref) retains only modes `|j| ⩽ N/2 - 1` and discards the unmatched Nyquist frequency `±N/2` so that real derivatives remain skew-symmetric; an alternating `+1, -1` signal therefore projects identically to zero inside [`state`](@ref), see [sec-conventions](@manual). Second, any node where `d + η ⩽ 0` violates positive fluid clearance over the bed and immediately raises a `DomainError`.

[tut_wave-3](@example)

## Refine the native band and verify a shifted wet surface

Doubling the native grid to 32 nodes moves mode 8 strictly inside the retained band `|j| ⩽ 15` and recovers the cosine signal to machine precision. For a wet surface whose mean elevation lies near the bed (`d = 1.0`, `η = -0.99`, leaving an effective water layer `d_eff = 0.01`), ClamondGrue shifts the spatial mean elevation directly into the effective finite depth inside the boundary integral solver ([thm-shifted-mean](@manual)), recovering the exact flat-layer flux `k tanh(k d_eff) ψ` in zero nonlinear iterations to machine precision.

[tut_wave-4](@example)

[Squares show samples of the same cosine on two grids. The stored values marked by circles vanish on sixteen nodes and recover all eight oscillations on thirty-two nodes.](@drawing:mode_eight)

## Check potential gauge invariance and physical invariants

Adding an arbitrary constant to the velocity potential changes no fluid velocity, kinetic energy, or horizontal momentum. Because ClamondGrue removes the zero Fourier mode of ``\psi`` before forming physical products inside [`invariants`](@ref), `kinetic_energy`, and `momentum`, shifting the spectral potential mean by `10¹⁴` leaves kinetic energy and zero momentum completely unchanged, while `time_reversal_check` verifies reversibility of the nonlinear flow. Before running a real wave-basin record, verify consistent length and time units, confirm that every physical mode lies strictly below the Nyquist index `N/2`, confirm positive clearance `d + min(η) > 0`, and check both `conserved_quantities` and `time_reversal_check`.

[tut_wave-5](@example)
