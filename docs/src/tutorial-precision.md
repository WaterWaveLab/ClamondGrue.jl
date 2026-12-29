<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Tutorial 4: Arbitrary precision, cancellation guards, and subsurface flow

Climb the floating-point precision ladder from `Float32` to `Double64`, solve ultra-thin shallow layers without cancellation, trigger the steep-plane double-double guard, reconstruct exact interior velocities and dynamic pressures, and escalate precision through `WaterWaveBase`.

This tutorial uses `ClamondGrue`, `WaterWaveBase`, and `DoubleFloats`. Run all five parts in order in a fresh Julia session, or execute the full script standalone via `make tutorials`. Mathematical proofs appear in [sec-plane-cancellation](@manual) and [sec-subsurface](@manual).

## Climb the floating-point precision ladder

Because [`Grid`](@ref), [`State`](@ref), and [`ClamondGrueProblem`](@ref) are parameterised by any concrete `T <: AbstractFloat`, evaluating an exact finite-depth harmonic graph in `Float32`, `Float64`, and `Double64` drops the Dirichlet–Neumann error cleanly across twenty orders of magnitude using the exact same source routines (with `GenericFFT` handling extended-precision transforms automatically).

[tut_precision-1](@example)

[The left panel locates the surface, the first sampling line and the flat bed. The right panel gives the potential prescribed on the curved surface. Both plots use the same horizontal coordinate.](@drawing:harmonic_graph)

## Solve an ultra-thin two-dimensional layer without bed-series overflow

When the water layer becomes extremely shallow (`d = 10⁻⁷`, wave amplitude `0.4 × 10⁻⁷`), naive absolute cutoffs on the separated bed series can silently drop nonzero corrections. ClamondGrue enforces a sharpened relative-and-absolute Lagrange remainder test around the effective mean depth ([thm-bed-remainder](@manual)) and switches automatically to the algebraically cancelled Fourier bed operator (`bed = :fourier`), achieving `10⁻¹⁴` flux accuracy even at `d = 10⁻⁷`.

[tut_precision-2](@example)

## Trigger steep-plane cancellation and automatic double-double recovery

On a steep two-dimensional profile (`kH/2 = 0.35`) with two paired Fourier convolutions (`terms = 2`), the binomial combinations `C_p(T, f) = Σ_j C(p,j) (−η)^(p−j) T(η^j f)` of powers of ``\eta`` up to degree six experience catastrophic cancellation in ordinary `Float64` when ``(A_{\eta} K_{\mathrm{max}})^6 \epsilon`` exceeds the target tolerance, see [sec-plane-cancellation](@manual). Forcing `convolution = :float64` stalls and raises [`FluxFailure`](@ref), whereas the default `convolution = :auto` promotes only those paired convolutions to `Double64` and converges cleanly in under a dozen iterations.

[tut_precision-3](@example)

[Steep two-dimensional flux convergence showing ordinary Float64 cancellation stalling versus selective Double64 paired convolutions restoring full accuracy.](@drawing:conditioning)

## Check subsurface velocity and dynamic pressure

Once the surface flux ``V`` is solved, `subsurface_velocity` and `subsurface_kinematics` evaluate the interior velocity ``(U, w)``, material acceleration ``(a_x, a_z)``, and dynamic pressure ``p_d = -\rho(\phi_t + (U^2 + w^2)/2)`` at arbitrary interior query points using the exact periodic Cauchy integral and Schwarz reflection in one dimension, see [thm-subsurface-1d](@manual), and the gauge-free periodic Green expansion below the lowest trough in two dimensions, see [thm-subsurface-2d](@manual). Points lying directly on the impermeable bed satisfy `w = 0` to machine precision, while any target strictly above the free surface raises a `DomainError`.

[tut_precision-4](@example)

[The scan returns to the fixed field of Step 1, with depth 0.8. Each frame shows both velocity components along one horizontal line. As the line descends to the bed, the vertical motion vanishes while the horizontal motion persists.](@animation:depth_scan)

[Each point gives the largest absolute value of one velocity component along a horizontal line. Only the vertical velocity vanishes everywhere at depth 0.8.](@drawing:bed_velocity)

## Escalate precision through WaterWaveBase

Any `Float64` problem and state can be promoted cleanly to `Double64` or `BigFloat` in one call through `escalate_precision` to confirm whether an observed residual stems from floating-point roundoff or spatial truncation. In production work, always check `diagnose(prob, y).wide_precision`, verify transverse resolution independently of padding (`pad` never cures an under-resolved native transverse band), and inspect both `flux_residual` and a refined grid before reporting extreme wave kinematics.

[tut_precision-5](@example)
