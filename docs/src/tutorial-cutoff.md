<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 2: Steep waves, sharp-cutoff instability, and relaxation

Diagnose why a steep Stokes wave breaks down under sharp spectral truncation while total energy still appears well conserved, restore multi-hundred-period stability with the extended potential trace, and separate true spatial resolution from energy-conserving projections.

This tutorial uses `ClamondGrue`, `WaterWaveBase`, and `WaveTimeSteppers`. Run all five parts in order in a fresh Julia session, or execute the full script standalone via `make tutorials`. Every mathematical claim links to its derivation in [sec-cutoff](@manual).

## Verify the stationary steep Stokes wave

Load the deep-water steep Stokes wave of steepness `kH/2 = 0.2985` studied in [Fructus2005](@cite) and [Wang2015c](@cite) on 64 native nodes. Evaluating [`normal`](@ref) and [`diagnose`](@ref) confirms that the boundary integral solver reproduces the independent conformal flux to better than ten digits, that the fixed-point defect sits below `10⁻¹²`, and that the top-quarter spectral tail `top_quarter_eta` starts below `10⁻⁸`.

[tut_cutoff-1](@example)

[The wave should recover its initial shape after fifteen periods. Short ripples then cover the sharply truncated surface even though the gross crest height still looks plausible. Symbols mark alternate nodes.](@drawing:steep_profile)

## Confirm clean single-period propagation under sharp projection

Advancing the steep wave through a single travelling period with standard double-padded truncation (`projection = :padded`) and 128 Lawson Cash–Karp steps produces an elevation error near `3 × 10⁻⁹` and relative energy drift below `10⁻⁸`. Looking only at one period gives no hint of the high-wavenumber instability waiting just beyond the truncation cutoff.

[tut_cutoff-2](@example)

## Expose fifteen-period sharp-cutoff breakdown hidden by energy

Continuing the exact same `:padded` integration to fifteen periods exposes the sharp-cutoff failure analysed through the shape derivative of [Lannes2005](@cite), Theorem 3.20, in [thm-shape-deriv](@manual). The relative elevation error jumps past eleven per cent ([steepPadded15](@number)) and the top-quarter spectral tail surges above `10⁻³`, yet relative energy drift remains near `10⁻⁵`. Total energy conservation alone is therefore an unreliable guard against cutoff instability.

[tut_cutoff-3](@example)

[The shaded band contains modes 24 through 31. Twice the largest Fourier modulus in this band gives the reported tail amplitude. The tail grows under sharp projection and stays small with the extended trace.](@animation:cutoff_growth)

## Restore accuracy with the extended potential trace

Switching to `projection = :good` evaluates the good unknown `ψ* = ψ + Q(w_low η)` of [Lannes2005](@cite), Remark 3.21, where `w_low` is the lower half-band of the surface vertical velocity, before solving the second boundary integral step. Over the exact same fifteen periods and time step, relative elevation error falls back to [steepGood15](@number) and the top-quarter spectral tail remains below `10⁻⁸`. In the long-time experiment shown in [fig-return](@manual), this extended trace carries the same wave through one thousand periods forward and back to the start.

[tut_cutoff-4](@example)

[The surface errors use the translating reference with no fitted phase shift. After fifteen periods the sharp projection misses the profile by almost twelve per cent while the energy changes by only about one part in a hundred thousand.](@drawing:cutoff_errors)

## Distinguish energy projection from true spatial resolution

Energy conservation must never be mistaken for spatial accuracy. On an intentionally under-resolved 32-node mixed-mode field carrying energetic tenth-harmonic content, `:good` suffers noticeable energy drift because its lower-half-band splitting loses exact Hamiltonian symmetry on an under-resolved tail, whereas `:balanced` damps instantaneous energy and impulse rates directly ([eq-balanced-grad](@manual)) and `Relaxation(LawsonDP54())` from `WaveTimeSteppers` enforces exact discrete energy conservation following [Ketcheson2019](@cite) and [Ranocha2020](@cite). Always verify convergence by refining both native grid resolution `N` and time step `dt` independently while monitoring `top_quarter_eta` and `flux_residual`, rather than trusting energy drift alone.

[tut_cutoff-5](@example)
