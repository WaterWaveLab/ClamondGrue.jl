// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#pagebreak(weak: true)
= Four worked tutorials <sec-tutorials>

Each tutorial below centres on one concrete physical or numerical decision. Start Julia in an environment containing `ClamondGrue` and `WaterWaveBase` (adding `WaveTimeSteppers` for Tutorial 2 and `DoubleFloats` for Tutorial 4) and run the five parts of any tutorial in order within a single fresh session. Every numerical assertion checks an exact theoretical law, an independent reference profile, or a deliberate failure mode and its recovery. Tutorials switch purposefully between configured #name("ClamondGrueProblem") objects (when using `WaterWaveBase` verbs and reusable solver defaults) and lightweight #name("Grid") objects (when varying options directly across benchmark calls, see @tab-grid-vs-problem).

== First waves, Nyquist erasure, and shifted depth <sec-tut-wave>

*Predict linear dispersion and zero-mode drift by hand.* Create a twenty-metre periodic channel of depth two and a half metres under standard gravity and fresh-water density. The fundamental angular frequency $omega_1 = sqrt(g k_1 tanh (k_1 d))$ of @Stokes1847 and @Lannes2013 agrees with `linear_dispersion`, #name("linear") shifts a cosine wave by a quarter period to machine precision, and a uniform mean elevation shift $b$ produces the exact drift $-g b t$ in the mean potential of @thm-linear-prop.

#example("tut_wave-1")

#drawing("channel_start", placement:none, width:98%, caption:[The crest starts at the periodic seam. The surface potential reaches its maximum five metres farther along the channel. This quarter-wavelength offset sets the direction of travel.]) <fig-channel_start>

#animation("channel_crest", placement:none, width:98%, caption:[The crest moves five metres to the right in a quarter period. The dashed line marks the mean surface. The vertical scale shows only the uppermost part of the water column. (Animated on the online tutorial page.)]) <fig-channel_crest>

*Propagate an exact finite-depth Stokes wave.* Switch to a channel of length $2 pi$ and load the independent sixty-four-node finite-depth steady profile of @Clamond2018b and advance one travelling period $P = 2 pi / c$ at wave speed $c$ using adaptive Lawson Cash–Karp integration (@Lawson1967; @Cash1990; @Clamond2007). Comparing elevation and zero-mean potential confirms elevation error below $3 times 10^(-8)$ and relative energy drift magnitude $1.17 times 10^(-8)$ across 258 stages.

#example("tut_wave-2")

*Trigger Nyquist erasure and the dry-bed guard.* An alternating signal $(-1)^j$ sits strictly at the dropped native Nyquist mode and projects identically to zero inside #name("state") (@sec-conventions), while any nonpositive clearance $d + eta lt.eq.slant 0$ raises `DomainError` immediately.

#example("tut_wave-3")

*Refine the native band and verify a shifted wet surface.* Doubling to thirty-two nodes resolves mode eight to machine precision. For a wet surface shifted to $eta = -0.99$ in nominal depth $d = 1$ (effective depth $d_"eff" = 0.01$), @thm-shifted-mean shifts the mean into $d_"eff"$ and recovers the exact flat-layer flux in zero nonlinear iterations.

#example("tut_wave-4")

#drawing("mode_eight", placement:none, width:98%, caption:[Squares show samples of the same cosine on two grids. The stored values marked by circles vanish on sixteen nodes and recover all eight oscillations on thirty-two nodes.]) <fig-mode_eight>

*Check potential gauge invariance and physical invariants.* Shifting the constant spectral mode of $psi$ by $10^(14)$ leaves dimensional `kinetic_energy` and `momentum` unchanged (@thm-hamiltonian), and `time_reversal_check` verifies nonlinear flow reversibility.

#example("tut_wave-5")

*Checklist before running a real wave-basin record.* Verify consistent metres-and-seconds units, confirm each occupied mode index has magnitude strictly below $N / 2$, verify positive bed clearance $d + min eta > 0$, and check both conserved quantities and time reversal before production runs.

#pagebreak(weak: true)
== Steep waves, sharp-cutoff instability, and relaxation <sec-tut-cutoff>

*Verify the stationary steep Stokes wave.* Load the deep-water Stokes wave of steepness $k H / 2 = 0.2985$ from @Fructus2005 on sixty-four native nodes and check stationary flux error, fixed-point defect, and initial top-quarter spectral amplitude.

#example("tut_cutoff-1")

#drawing("steep_profile", placement:none, width:98%, caption:[The wave should recover its initial shape after fifteen periods. Short ripples then cover the sharply truncated surface even though the gross crest height still looks plausible. Symbols mark alternate nodes.]) <fig-steep_profile>

*Confirm clean single-period propagation under sharp projection.* Over a single period, ordinary double-padded truncation (`projection = :padded`) shows tiny elevation error ($3.19 times 10^(-9)$) and eight-digit energy conservation ($1.74 times 10^(-9)$), giving no warning of long-time cutoff instability.

#example("tut_cutoff-2")

*Expose fifteen-period sharp-cutoff breakdown hidden by energy.* Continuing to fifteen periods exposes the sharp-cutoff failure analysed through @thm-shape-deriv: relative elevation error exceeds eleven per cent while relative energy drift remains near $1.03 times 10^(-5)$.

#example("tut_cutoff-3")

#animation("cutoff_growth", placement:none, width:98%, caption:[The shaded band contains modes 24 through 31. Twice the largest Fourier modulus in this band gives the reported tail amplitude. The tail grows under sharp projection and stays small with the extended trace. (Animated on the online tutorial page.)]) <fig-cutoff_growth>

*Restore accuracy with the extended potential trace.* Switching to `projection = :good` evaluates the extended trace $psi^* = psi + Q (w_"low" eta)$ of @Lannes2005 (@eq-good-rates) and restores seven-digit fifteen-period accuracy while holding the spectral tail below $10^(-8)$.

#example("tut_cutoff-4")

#drawing("cutoff_errors", placement:none, width:98%, caption:[The surface errors use the translating reference with no fitted phase shift. After fifteen periods the sharp projection misses the profile by almost twelve per cent while the energy changes by only about one part in a hundred thousand.]) <fig-cutoff_errors>

*Distinguish energy projection from true spatial resolution.* On an intentionally under-resolved thirty-two-node mixed field, compare `:padded`, `:good`, and `:balanced` (@eq-balanced-grad), and on a resolved sixty-four-node wave verify exact discrete energy conservation with `Relaxation(LawsonDP54())` (@Ketcheson2019; @Ranocha2020). Energy conservation never cures an under-resolved spectrum; always refine native resolution $N$ and time step $Delta t$ independently while tracking `top_quarter_eta`.

#example("tut_cutoff-5")

#pagebreak(weak: true)
== Two-dimensional crossing seas, windows, and streaming <sec-tut-crossing>

*Predict reference period, working spacing, and bed strategy.* Build a four-component sea on $16 times 16$ nodes in a periodic box of sides $(2 pi, 3 pi)$ and depth $d = 0.8$. The working mesh doubles each count to thirty-two. Verify the linear first-component period $P$ and inspect the separated bed series degree and pair-table footprint via #name("diagnose").

#example("tut_crossing-1")

#drawing("sea_directions", placement:none, width:98%, caption:[Each arrow ends at a wavevector. The horizontal and vertical components equal the first integer index and two thirds of the second. The strongest component sets the reference period.]) <fig-sea_directions>

*Compare staggered, subtracted, and Fourier-expanded quadratures.* On an exact crossed harmonic potential on $24 times 24$ nodes, measure the progressive accuracy gain from `:staggered` (@Fructus2005) to `:subtracted` (@prop-angular-taper) to `:expanded` with `terms = 1` and `terms = 2` (@Wang2015c; @thm-fourier-pairs).

#example("tut_crossing-2")

*Expose tail error from a short window without Fourier pairs.* At half-width $L / 4$, `:subtracted` stalls above $10^(-5)$ due to its $R^(-4)$ integrand tail, whereas two-pair `:expanded` steepens decay to $R^(-8)$ in $I_3$ and $R^(-9)$ in $I_4$ (@prop-angular-remainders) and cuts error by over three orders of magnitude.

#example("tut_crossing-3")

#drawing("window_pairs", placement:none, width:98%, caption:[The same short window gives very different flux errors on the crossed harmonic. Moving two pairs into Fourier space reduces the largest absolute error by more than five orders of magnitude compared with subtraction alone.]) <fig-window_pairs>

*Verify a four-component crossing sea against independent data.* Advance over one period $P$ and compare elevation and zero-mean potential at all four quarter-period snapshots against the independent high-order surface-expansion reference without phase alignment (@fig-crossing).

#example("tut_crossing-4")

#animation("crossing_motion", placement:none, width:98%, caption:[The four components on sixteen nodes per direction drift out of phase over one reference period. Navy marks crests and wine marks troughs. The online trace records elevation at the lower left corner. (Animated on the online tutorial page.)]) <fig-crossing_motion>

*Check tail convergence and streaming parity.* Double the window half-width from $L / 4$ to $L / 2$ to verify tail convergence directly, and confirm that forcing `cache_bytes = 0` matches the cached flux to twelve digits while setting `streaming = true`.

#example("tut_crossing-5")

#pagebreak(weak: true)
== Arbitrary precision, cancellation guards, and subsurface flow <sec-tut-precision>

*Climb the floating-point precision ladder.* Solve the exact finite-depth harmonic Dirichlet–Neumann problem in `Float32`, `Float64`, and `Double64` using the exact same generic routines, observing error drop smoothly across twenty orders of magnitude.

#example("tut_precision-1")

#drawing("harmonic_graph", placement:none, width:98%, caption:[The left panel locates the surface, the first sampling line and the flat bed. The right panel gives the potential prescribed on the curved surface. Both plots use the same horizontal coordinate.]) <fig-harmonic_graph>

*Solve an ultra-thin two-dimensional layer without bed-series overflow.* At depth $d = 10^(-7)$, the algebraically cancelled Fourier bed operator (`bed = :fourier`) achieves sixteen-digit flux accuracy where naive absolute series cutoffs would fail (@thm-bed-remainder).

#example("tut_precision-2")

*Trigger steep-plane cancellation and automatic double-double recovery.* On a steep planar Stokes profile ($k H / 2 = 0.35$) with two Fourier pairs, forcing `convolution = :float64` stalls with #name("FluxFailure"), whereas `convolution = :auto` activates selective `Double64` convolutions and converges rapidly (@fig-conditioning).

#example("tut_precision-3")

*Check subsurface velocity and dynamic pressure.* Construct an independent instantaneous harmonic velocity potential $phi$ and Eulerian rate $chi = phi_t$, solve the unsteady Bernoulli equation for the exact non-flat free surface, and check `subsurface_velocity` and `subsurface_kinematics` under a crest (above the lowest trough), at mid-depth, directly on the bed in one dimension (@thm-subsurface-1d), and below the trough in two dimensions (@thm-subsurface-2d), together with immediate `DomainError` rejection above the free surface.

#example("tut_precision-4")

#animation("depth_scan", placement:none, width:98%, caption:[The scan returns to the fixed field of Step 1, with depth 0.8. Each frame shows both velocity components along one horizontal line. As the line descends to the bed, the vertical motion vanishes while the horizontal motion persists. (Animated on the online tutorial page.)]) <fig-depth_scan>

#drawing("bed_velocity", placement:none, width:98%, caption:[Each point gives the largest absolute value of one velocity component along a horizontal line. Only the vertical velocity vanishes everywhere at depth 0.8.]) <fig-bed_velocity>

*Escalate precision through WaterWaveBase.* Promote a `Float64` #name("ClamondGrueProblem") and #name("State") cleanly to `Double64` via `escalate_precision` to distinguish floating-point roundoff from spatial truncation error.

#example("tut_precision-5")
