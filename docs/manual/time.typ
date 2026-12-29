// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Time integration and sharp-cutoff control <sec-time>

High-wavenumber gravity waves oscillate rapidly with frequency $omega tilde.op sqrt(g K)$, imposing a restrictive stability ceiling on ordinary explicit Runge–Kutta integrators. This chapter derives the exact flat-surface linear propagator including its zero-mode Jordan block, presents the Lawson exponential integrators and adaptive step controller, connects them to `WaveTimeSteppers`, and proves the shape-derivative mechanism behind sharp-cutoff instability and the extended potential trace.

== Exact flat-surface propagator and zero-mode Jordan block

Linearising @eq-kinematic and @eq-dynamic around the still flat state $(eta, psi) = (0, 0)$ yields, for each retained Fourier mode $k$, the constant-coefficient $2 times 2$ system
$ dif / (dif t) mat(hat(eta)_k; hat(psi)_k) = L_k mat(hat(eta)_k; hat(psi)_k), quad L_k = mat(0, G_0 (k); -g, 0), $
where $G_0 (k) = K tanh (K d)$ in finite depth (or $K$ in deep water) and $omega_k = sqrt(g G_0 (k))$.

#theorem[For every retained wavevector $k$ and every real step $t in bb(R)$, the exact matrix exponential of $L_k$ is
$ e^(t L_k) = cases(
  cos (omega_k t) I_"id" + (sin (omega_k t)) / omega_k L_k \, & quad k != 0,
  I_"id" + t L_0 = mat(1, 0; -g t, 1) \, & quad k = 0.
) $
In particular, at $k = 0$ the linear flow preserves mean elevation $hat(eta)_0 (t) = hat(eta)_0 (0)$ and shifts the uniform velocity potential linearly by $hat(psi)_0 (t) = hat(psi)_0 (0) - g t hat(eta)_0 (0)$.] <thm-linear-prop>

#proof[
  Compute $L_k^2$ directly:
  $ L_k^2 = mat(0, G_0 (k); -g, 0) mat(0, G_0 (k); -g, 0) = mat(-g G_0 (k), 0; 0, -g G_0 (k)) = -omega_k^2 I_"id". $
  Consequently, for every integer $m gt.eq.slant 0$, $L_k^(2 m) = (-1)^m omega_k^(2 m) I_"id"$ and $L_k^(2 m + 1) = (-1)^m omega_k^(2 m) L_k$. Substituting into the power series $e^(t L_k) = sum_(n = 0)^infinity (t^n / n!) L_k^n$ separates even and odd powers cleanly:
  $ e^(t L_k) = (sum_(m = 0)^infinity ((-1)^m (omega_k t)^(2 m)) / (2 m)!) I_"id" + t (sum_(m = 0)^infinity ((-1)^m (omega_k t)^(2 m)) / (2 m + 1)!) L_k. $
  For $k != 0$ ($omega_k > 0$), the two series sum identically to $cos (omega_k t)$ and $(sin (omega_k t)) / (omega_k t)$, yielding $cos (omega_k t) I_"id" + (sin (omega_k t) / omega_k) L_k$. For $k = 0$, $G_0 (0) = 0$ and $omega_0 = 0$, so $L_0^2 = 0$ is nilpotent and the exponential series terminates at $n = 1$, giving $I_"id" + t L_0$.
]

To avoid both division by zero when $omega_k t$ is tiny and phase loss at huge angles $abs(omega_k t) >> 1$, #name("linear") evaluates `sincos(omega_k * t)` directly for nonzero modes and switches to the five-term Taylor polynomial $t (1 - (omega_k t)^2 / 6 + (omega_k t)^4 / 120)$ whenever $abs(omega_k t) < "cbrt"(epsilon_"mach")$.

== Lawson exponential Runge–Kutta integrators <sec-lawson>

Writing the nonlinear system as $dot(y) = L y + N (y)$ and introducing the integrating-factor variable $z (t) = e^(-t L) y (t)$ following #cite(<Lawson1967>, supplement: [pp. 372–374, Eqs. (2.2)–(3.3)]), #cite(<Fructus2005>, supplement: [pp. 673–674, Eqs. (19)–(25)]), and #cite(<Clamond2007>, supplement: [pp. 150–152, Eqs. (10)–(14)]) transforms the stiff dispersive equation into
$ dot(z) = e^(-t L) N (e^(t L) z). $
Applying any explicit Runge–Kutta tableau to $z$ and transforming back to $y$ integrates every linear dispersive wave mode exactly regardless of step size. ClamondGrue ships six built-in methods in #name("timestep") and #name("advance"): classical four-stage RK4 (`:rk4`, `:lawson4`; #cite(<Hairer1993a>, supplement: [p. 138, Table 1.2])), six-stage fifth-order Dormand–Prince RK5(4)6M (`:dp6`, `:lawson_dp6`; #cite(<Dormand1980>, supplement: [p. 24, Table 4])), and six-stage fifth-order Cash–Karp (`:ck`, `:lawson_ck`; #cite(<Cash1990>, supplement: [p. 206, Eq. (5)])). All fifty-eight rooted-tree order conditions up to order five (with exact nonzero next-order chain defects $-1 / 120$, $-1 / 7200$, and $-1 / 7200$) hold identically in exact rational arithmetic.

#drawing("work", caption: [Work versus error comparison of the three Lawson integrators (Lawson RK4, Lawson Dormand–Prince RK5(4)6M, and Lawson Cash–Karp) on a steep Stokes wave and a modulated wave packet.]) <fig-work>

Through #name("ClamondGrueProblem") and `WaveTimeSteppers.components`, the exact flat linear operator `PairLinear(0, G, -g, 0)` connects directly to every method in `WaveTimeSteppers` (such as `LawsonDP54()`, `LawsonVerner(8)`, `ETDRK4()` following @Cox2002, @Krogstad2005, and @Hochbruck2010, and discrete energy-conserving `Relaxation(...)` following @Ketcheson2019 and @Ranocha2020).

=== Adaptive PI step control and error norm <sec-adaptive>

For embedded pairs (`:dp6`, `:lawson_dp6`, `:ck`, `:lawson_ck`; passing a positive `rtol` requires an embedded method and is rejected by `:rk4` and `:lawson4`), the error estimator compares the fifth- and fourth-order spectral states across both fields separately, taking the maximum of the two fieldwise relative error ratios:
$ e = max (norm(hat(eta)_5 - hat(eta)_4)_2 / (a_"tol" M + r_"tol" max (norm(hat(eta)_"old")_2, norm(hat(eta)_5)_2)), quad norm(hat(psi)_5^((0)) - hat(psi)_4^((0)))_2 / (a_"tol" M + r_"tol" max (norm(hat(psi)_"old"^((0)))_2, norm(hat(psi)_5^((0)))_2))). $
Here the superscript $(0)$ omits the arbitrary zero Fourier mode of $psi$, and the factor $M$ (total working grid size) converts the physical root-mean-square tolerance $a_"tol"$ into the unnormalised DFT $ell_2$ scale by Parseval's identity (@sec-conventions). A step is accepted when $e lt.eq.slant 1$, driving the proportional–integral step controller of #cite(<Hairer1996>, supplement: [pp. 28–31, Eqs. (2.42)–(2.48)]) and #cite(<Clamond2007>, supplement: [p. 152]) with safety factor $0.9$, accepted exponents $-0.14$ and $+0.08$, step factor clamp $[0.2, 4]$, and ordinary rejection factor clamp $[0.1, 0.9]$ with exponent $-1 / 5$. Any later-stage domain, flux, or stage failure inside an adaptive step counts as a retry with halved step size, whereas a first-stage failure propagates immediately to the caller.

== Sharp-cutoff instability and the extended potential trace <sec-cutoff>

On steep waves ($k H / 2 gt.eq.slant 0.25$), standard double-padded Fourier projection (`projection = :padded`) suffers a high-wavenumber numerical instability that ruins the wave profile in fourteen to fifteen periods while leaving total energy nearly unchanged (@fig-return). Its mechanism follows directly from the shape derivative of the Dirichlet–Neumann operator.

#theorem[Let $(eta, psi)$ be a smooth periodic surface state with surface velocity $(U, w)$ given by @eq-trace-vel. Under smooth periodic perturbations $(delta eta, delta psi)$, the Fréchet derivative of the Dirichlet–Neumann operator $V = G (eta) psi$ is given by the shape-derivative formula of #cite(<Lannes2005>, supplement: [pp. 629–630, Theorem 3.20]):
$ dif G (eta) [delta eta] psi + G (eta) delta psi = G (eta) (delta psi - w delta eta) - nabla dot (U delta eta). $
Consequently, the natural variable entering the principal elliptic operator $G (eta)$ is Alinhac's good unknown $delta psi - w delta eta$ rather than $delta psi$ alone.] <thm-shape-deriv>

#proof[
  Let $phi_epsilon$ solve Laplace's equation on $-d < z < eta + epsilon delta eta$ with flat-bed condition $partial_z phi_epsilon = 0$ at $z = -d$ and surface Dirichlet trace $phi_epsilon (x, eta + epsilon delta eta) = psi + epsilon delta psi$. Differentiating $phi_epsilon$ with respect to $epsilon$ at $epsilon = 0$ defines the harmonic Eulerian variation $dot(phi) = partial_epsilon phi_epsilon |_(epsilon = 0)$, which satisfies $Delta dot(phi) + dot(phi)_(z z) = 0$ inside $Omega_t$ and $dot(phi)_z = 0$ on $z = -d$. Differentiating the boundary trace identity $phi_epsilon (x, eta + epsilon delta eta) = psi + epsilon delta psi$ by the chain rule gives the Dirichlet value of $dot(phi)$ on $z = eta$:
  $ dot(phi) (x, eta) = delta psi - phi_z (x, eta) delta eta = delta psi - w delta eta. $
  Therefore the normal flux of $dot(phi)$ on $z = eta$ is $dot(phi)_z (x, eta) - s dot nabla dot(phi) (x, eta) = G (eta) (delta psi - w delta eta)$.

  Now differentiate the flux $V_epsilon = partial_z phi_epsilon (x, eta_epsilon) - nabla eta_epsilon dot nabla phi_epsilon (x, eta_epsilon)$ at $epsilon = 0$:
  $ delta V = (dot(phi)_z - s dot nabla dot(phi)) + (phi_(z z) - s dot nabla phi_z) delta eta - nabla (delta eta) dot nabla phi. $
  Inside the fluid, Laplace's equation gives $phi_(z z) = -Delta phi$ up to the smooth boundary $z = eta$. Differentiating $U (x) = nabla phi (x, eta (x))$ horizontally by the chain rule yields $nabla dot U = Delta phi + s dot nabla phi_z$, so $phi_(z z) - s dot nabla phi_z = -nabla dot U$. Substituting this identity and $nabla phi (x, eta) = U$ into the expression for $delta V$ yields
  $ delta V = G (eta) (delta psi - w delta eta) - (nabla dot U) delta eta - nabla (delta eta) dot U = G (eta) (delta psi - w delta eta) - nabla dot (U delta eta), $
  completing the proof.
]

When a sharp Fourier cutoff $Pi$ truncates $(eta, psi)$ independently at wavenumber $k_c$, high-frequency variations of $psi$ and $w eta$ fall out of balance across the cutoff boundary, exciting spurious growth in the top quarter of the spectrum. Selecting `projection = :good` restores this coupling following #cite(<Lannes2005>, supplement: [Remark 3.21]): after a first flux solve gives the predictor flux $V_"pred" = G (eta) psi$ and vertical velocity $w = (V_"pred" + s u) / (1 + s^2)$, ClamondGrue extracts its lower half-band $w_"low"$ (modes $K < pi N / (2 L)$) and forms the extended trace $psi^* = psi + Q (w_"low" eta)$, where $Q = I_"id" - Pi$ holds the padded complementary modes. A second Dirichlet–Neumann solve computes $V^* = G (eta) psi^*$ with gradient $u^* = partial_x psi^*$, and the discrete projected evolution rates are
$ eta_t = Pi_0 V^*, quad psi_t = -g eta + Pi ((V^* + s u^*)^2 / (2 (1 + s^2)) - 1 / 2 (u^*)^2 - w_"low" Q V^*), $ <eq-good-rates>
where $Pi_0$ projects onto the retained band with zero mean. Each stage performs two flux solves, and on the steep Stokes wave of steepness $0.2985$ this completely removes the sharp-cutoff blowup through one thousand periods and back (@fig-return).

=== Balanced Hamiltonian rate projection <sec-balanced>

Because splitting $w_"low"$ at half the cutoff breaks exact Hamiltonian symmetry on under-resolved tails, ClamondGrue also provides `projection = :balanced`, which projects the laboratory rate $r = (eta_t, psi_t)$ from @eq-good-rates onto the tangent space of the impulse and energy invariants using the inverse flat-wave energy metric $W_0$: for mean-free Fourier pairs $(x, y)$ and $(u, v)$, $W_0 (x, y) = (x / g, G_0^(-1) y)$ (zero at $k = 0$) and $chevron.l (x, y), W_0 (u, v) chevron.r = "Re" (chevron.l x, u / g chevron.r + chevron.l y, G_0^(-1) v chevron.r)$. Letting $B_"pred" = -(1 / 2) u^2 + (V_"pred" + s u)^2 / (2 (1 + s^2))$ be the Bernoulli term of the retained trace $(eta, psi)$ and predictor flux $V_"pred"$, the exact mean-free energy and impulse gradients on the retained band are
$ g_E = (g eta - Pi B_"pred", Pi V_"pred"), quad g_I = (psi_x, -eta_x), $ <eq-balanced-grad>
both with zero mean. Subtracting $alpha W_0 g_I$ with $alpha = chevron.l g_I, r chevron.r / chevron.l g_I, W_0 g_I chevron.r$ removes instantaneous impulse drift completely whenever $chevron.l g_I, W_0 g_I chevron.r > 0$. Orthogonalising $g_E$ against $g_I$ to form $d_E = g_E - (chevron.l g_E, W_0 g_I chevron.r / chevron.l g_I, W_0 g_I chevron.r) g_I$ and subtracting $beta W_0 d_E$ with damped coefficient $beta = chevron.l d_E, r' chevron.r / (a + 10^(-8) s_E)$ (where $a = chevron.l d_E, W_0 d_E chevron.r$ and $s_E = chevron.l g_E, W_0 g_E chevron.r$) attenuates instantaneous energy drift while remaining regular on travelling waves where $g_E$ and $g_I$ are collinear. Note that `:balanced` modifies the continuous right-hand side rate (so `fields(g, rhs(g, y)).eta` differs slightly from `normal(g, y).flux`) and is a rate-level damper rather than a fully discrete relaxation step of @Ketcheson2019; for exact discrete energy preservation at each step, pair #name("ClamondGrueProblem") with `WaveTimeSteppers.Relaxation`.
