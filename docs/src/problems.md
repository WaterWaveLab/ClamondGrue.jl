<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# When a calculation surprises you

Diagnose unexpected flux failures, vanished Nyquist modes, steep-wave blowups hidden by energy conservation, slow plane runs, transverse aliasing, and subsurface domain errors.

## Why did my input wave vanish or change amplitude?

On an even grid of `N` nodes, [`state`](@ref) removes both the native Nyquist frequency `±N/2` and all padded modes above it so spectral derivatives remain skew-symmetric. An alternating signal `(-1)^j` therefore projects identically to zero, and any component near `N/2` is truncated silently. Double `N` so all energetic physical modes lie well below `N/2`, and inspect `diagnose(g, y).top_quarter_eta` before evolving, see [sec-conventions](@manual).

## Why did a steep wave blow up while energy stayed small?

Standard double-padded projection (`projection = :padded`) exhibits a sharp-cutoff short-wave instability on steep waves (`kH/2 ≳ 0.25`) that can corrupt the profile by more than ten per cent while energy still agrees to five digits, as demonstrated in [Tutorial 2](tutorial-cutoff.md). Switch to `projection = :good` (the extended trace of [Lannes2005](@cite)) and check both `top_quarter_eta` and independent grid refinement rather than relying on energy drift alone.

## Why did the flux iteration fail with FluxFailure?

Three mechanisms trigger [`FluxFailure`](@ref). First, on a steep two-dimensional profile with `quadrature = :expanded`, forcing `convolution = :float64` causes catastrophic cancellation in degree-five and degree-six binomial differences; leave `convolution = :auto` so selective `Double64` promotion activates automatically, see [Tutorial 4](tutorial-precision.md). Second, an under-resolved grid with steep unresolved gradients can make fixed-point iteration diverge; increase `N` or check `top_quarter_eta`. Third, demanding `tol` below the floating-point floor of `Float64` or `Float32` stalls on roundoff; raise `tol` or escalate precision via `escalate_precision`.

## Why is the residual tiny while the physical error is large?

A small fixed-point defect `flux_residual` proves only that the discrete integral operator reached its fixed point on the chosen mesh and window, never that the continuous PDE is resolved. On an anisotropic two-dimensional grid (for instance `256 × 4`), quadrupling `pad` can shrink the defect to `10⁻¹⁴` while leaving a nine per cent physical error from transverse aliasing; refine the native transverse node count instead of `pad`. Likewise, using a short spatial window `radius = L/4` with `:subtracted` leaves large far-field tail errors; switch to `quadrature = :expanded, terms = 2` and verify convergence by doubling `radius`, see [Tutorial 3](tutorial-crossing.md).

## Why did subsurface velocity or bed clearance throw DomainError?

Every finite-depth surface solve requires strictly positive fluid clearance `d + η > 0` at every working node; an elevation touching or dipping below `-d` immediately throws `DomainError`. Inside `subsurface_velocity` and `subsurface_kinematics`, every target point must satisfy `-d ⩽ Z < η(X)` in one dimension, and `-d ⩽ Z < min(η)` (strictly below the lowest trough) in two dimensions so the separated periodic Green sum never leaves its region of absolute convergence, see [sec-subsurface](@manual).

## Why is a two-dimensional run slow or memory-heavy?

With default `radius = nothing`, the plane solver integrates one full period on each side (`radius = g.lengths`), storing `O(M₁² M₂²)` geometric pair entries when cached. Switching to `quadrature = :expanded, terms = 2` with `radius = g.lengths ./ 4` shrinks the stencil to a quarter-period half-width and reduces single-flux cost by an order of magnitude while maintaining high accuracy (note that `cache_bytes` applies to two-dimensional grids only). When pair tables exceed `cache_bytes`, ClamondGrue streams automatically; inspect `diagnose(g, y).pair_storage_bytes` and `diagnose(g, y).streaming` to tune memory usage.
