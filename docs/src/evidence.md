<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->
# Numerical evidence and benchmarks

Review the quantitative measurements verifying ClamondGrue across steady Stokes waves from shallow to steep deep water, one-thousand-period wave returns, two-dimensional crossing seas, long square-domain runs, selective extended precision, and integrator cost.

## One-dimensional Stokes waves and explicit approximations

Steady travelling gravity waves spanning shallow, intermediate, and steep deep water (computed independently to 192-bit accuracy via the conformal method of [Clamond2018b](@cite), pp. 502–503, using the corrected trough argument noted in [sec-evidence-stokes](@manual)) test both instantaneous flux accuracy and full-period nonlinear propagation. The table below reports maximum-norm relative flux errors and one-period elevation errors across six steady waves (note that the published percentages in [Clamond2001](@cite), p. 345, Table 1, use the root-mean-square norm, see [sec-evidence-stokes](@manual)) alongside the one-period finite-depth propagation benchmark (`periodEta` = [periodEta](@number), `periodPsi` = [periodPsi](@number), signed relative energy drift [periodEnergy](@number) in [periodStages](@number) stages).

[stokesTable](@table)

On the steep deep-water wave of steepness `kH/2 = 0.2985`, sharp `:padded` truncation reaches relative elevation error [steepPadded14](@number) at period 14 and [steepPadded15](@number) at period 15, whereas `:good` stays at [steepGood15](@number) at period 15, reaches [steepGood1000Turn](@number) after one thousand periods forward, and returns within [steepGood1000Return](@number) after reversing back to `t = 0`, see [fig-return](@manual).

## Two-dimensional crossing seas and harmonic convergence

Two-dimensional spatial accuracy is verified first on exact manufactured harmonic potentials across oblique and crossed elevations, and second on a four-component directional crossing sea at both infinite depth and finite depth `d = 0.8` compared without phase alignment against an independent high-order surface-expansion solver following [West1987](@cite) and [Craig1993](@cite), with the corrected recursions documented in [sec-evidence-crossing](@manual).

[Two-dimensional verification showing crossed harmonic quadrature convergence and four-component crossing sea errors against the independent high-order reference.](@drawing:plane)

At `24 × 24` native nodes and 64 steps per period, the worst relative field error across four quarter periods is [crossing24Deep1P](@number) in deep water and [crossing24Fin1P](@number) at depth `0.8` (reaching [crossing24Fin10P](@number) over ten periods); refining to `32 × 32` lowers the one-period errors to [crossing32Deep1P](@number) deep and [crossing32Fin1P](@number) at depth `0.8`.

[crossingTable](@table)

## Restricted square propagation and quadrature cost

On the two-wavelength `4π × 4π` square domain propagating the steep wave `kH/2 = 0.2985` studied in [Fructus2005](@cite), pp. 674–676, and [Wang2015c](@cite), Table II, one thousand periods at relative tolerance `10⁻⁸` give a phase shift of [squareStaggered](@number) degrees under `:staggered` quadrature and [squareExpanded](@number) degrees under two-pair `:expanded` quadrature, see [sec-evidence-square](@manual). The quadrature timing and accuracy summary compares full and quarter-window plane evaluations in deep and finite water, while the precision table documents steep-plane `Float64` cancellation versus automatic `Double64` recovery.

[quadratureTable](@table)

[precisionTable](@table)

## Time-integrator efficiency

Comparing classical and Lawson forms of RK4, Dormand–Prince RK5(4)6M, and Cash–Karp at matched final elevation error shows why adaptive Lawson Cash–Karp and Dormand–Prince serve as the default workhorses for nonlinear surface-wave evolution, see [sec-evidence-work](@manual).

[workTable](@table)
