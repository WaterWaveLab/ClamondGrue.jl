<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Which errors can a wave trajectory hide?

The first test asks whether the instantaneous normal flux is correct. Only then does a phase error after propagation say much about the time step. Use both elevation and surface potential, removing only the arbitrary constant in the latter. Define the normal flux as the upward velocity minus the horizontal velocity dotted with the surface gradient. In two space dimensions it is the negative surface derivative of the streamfunction.

## Tests before timing

| Check | Independent comparison and failure criterion |
|---|---|
| Flat surface | Use single Fourier modes on unequal sides, including a negative transverse index. Check the depth multiplier and a linear period, including zero frequency and the near-shallow limit. Reject errors above 2 × 10⁻¹² at unit scales. |
| Geometry and gauge | A constant displacement changes depth to h plus the displacement. Adding constant potential leaves both rates unchanged. Check Nyquist rejection, mean elevation rate, horizontal translation and reflection. |
| Harmonic traces | Prescribe a sum of exact harmonic potentials satisfying the bed condition and take their traces on a non-flat graph. Compare flux, horizontal and vertical velocities. Refine separately in spacing, local radius, iteration count and padding. Require 10⁻⁹ absolute flux accuracy for a resolved periodic line. Test convergence of the staggered plane independently. |
| Cauchy solver | Distinguish the quadratic, cubic, rational one-update and converged equations. Check the small-amplitude powers, the diagonal limit, the iteration residual, exhaustion and the error from a finite integration window. |
| Travelling wave | Compare against conformal data at zero current. Check the stationary flux and Bernoulli residual before advancing. Compare both profiles, phase, volume, momentum and energy at fixed physical times. Include the steepnesses from the original tables. |
| Time | Check observed global orders on nonlinear data, embedded differences, forced rejection, clipping, forward and reverse propagation and the zero solution. Reject nonfinite input, dry points and failed solves. |
| Cost | Exclude warm-up, use identical initial states and final times, record evaluations including retries, accepted and rejected steps, actual errors and drift. Compare medians at common error targets. Preserve failures and unresolved cases. |

The tests draw on standard linear, normal-flux, Stokes, reversal, and performance wave benchmarks. Refining a grid at fixed integration radius need not recover the periodic answer. A finite time-step scan cannot establish a stability boundary.

## Two horizontal directions

Use prescribed harmonic fields with nonparallel wave vectors, including a graph that varies in both directions. Compare all three velocity components and the flux against their exact values. Compare compact and streaming quadratures on a rectangle. Cross-check the direct and separated bed evaluations in very shallow layers. Independently test the angular coefficients against high-precision arithmetic.

The [propagation tests](directional.jl) use the [bundled crossing data](data/crossing.csv) at four quarter periods. Measure elevation and centred trace against the independent solution in deep water and at depth 0.8. Record forward error, energy drift and reversal separately. See the evidence page in `docs/src/evidence.md` for the larger grid, ten-period evolution, and steep-wave conditioning tables.

The [precision tests](precision.jl) compare the paired Fourier differences with direct 192-bit sums of height differences. The four straight-crested cases that reached the evaluation limit with ordinary arithmetic must now meet the original defect test and agree with the line solution within the measured spatial errors. A deliberately insufficient iteration budget must still fail. The directional test includes a finite bed. In deep water adding a constant elevation must leave the flux unchanged even for a steep wave.

## Longer challenges

Require independent spatial convergence before ranking integrators on crossing or random seas. Extend the reference set to the solitary wave, the two families of sideband instability, wave groups approaching focus, and long propagation and reversal including the thousand-period experiment in Part I. Test the mean and high modes during evolution. Keep bottom forcing, damping and breaking outside the unforced comparisons.
