// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= One-dimensional periodic Cauchy solver <sec-line>

In one horizontal dimension, conformal analyticity of the complex fluid velocity turns Laplace's equation inside the moving wave domain into an exact boundary integral equation along the periodic free surface. This chapter derives the deep-water split Cauchy equation of @Clamond2001, proves the periodic cotangent summation and its finite diagonal limits, documents the explicit deep-water approximations, derives the finite-depth bed reflection and thin-layer modal switch, and explains kernel caching, local windows, and the split Bernoulli quotient.

== Split periodic Cauchy integral in deep water

Let $zeta = x + i z$ be the complex coordinate in the fluid domain $z < eta (x)$ and define the complex conjugate velocity $W (zeta) = U (x, z) - i w (x, z)$. Because $phi$ is harmonic, $U_x + w_z = 0$ and $U_z - w_x = 0$, so $W (zeta)$ is holomorphic throughout the fluid interior and decays as $z -> -infinity$. Along the smooth periodic free surface $gamma (x) = x + i eta (x)$, the differential is $dif gamma = (1 + i s) dif x$ with $s = eta_x$, and multiplying by $W (gamma (x))$ gives the exact boundary trace
$ W (gamma (x)) dif gamma = (U - i w) (1 + i s) dif x = ((U + w s) - i (w - s U)) dif x = (u - i V) dif x. $

Apply Cauchy's integral formula to the holomorphic function $W (zeta)$ on the periodic strip below $gamma$, oriented negatively along the upper boundary from $x = L$ to $x = 0$ so the fluid lies to the left of the contour. Taking the principal-value boundary limit $zeta -> gamma (x)$ via the Sokhotski–Plemelj formula gives
$ (u (x) - i V (x)) / (1 + i s (x)) = 1 / (pi i) "p.v." integral_(-infinity)^(infinity) (u (x') - i V (x')) / (gamma (x') - gamma (x)) dif x'. $
Throughout this chapter, write the horizontal separation $r = x' - x$, the vertical surface rise $Delta eta = eta (x') - eta (x)$ (distinct from the water depth $d$), and the chord slope $D = Delta eta / r$, so that $gamma (x') - gamma (x) = r + i Delta eta = r (1 + i D)$. Multiplying both sides by $1 + i s$ and taking complex conjugates maps $1 / (r + i Delta eta)$ to $1 / (r - i Delta eta)$, separating real and imaginary parts into the real integral system of #cite(<Clamond2001>, supplement: [pp. 339–340, Eqs. (2.4)–(2.6)]). Subtracting the flat-surface Hilbert identity $1 / (r (1 - i D)) = 1 / r + i D / r - D^2 / (r (1 - i D))$ isolates the leading linear and quadratic parts into fast Fourier multipliers:
$ V (x) = Q_0 (x) - 1 / pi cal(H)_x integral_0^L (A_"per" (x, x') V (x') + B_"per" (x, x') u (x')) dif x'. $ <eq-cauchy-line>
Here the periodic Hilbert transform $cal(H)_x$ carries Fourier multiplier $+i "sgn"(k)$ (zero at $k = 0$ and the working Nyquist mode) so that $cal(H)_x partial_x = -K$ with $K = abs(k)$, and the quadratic operator is
$ Q_0 = K psi - partial_x (eta u) - K (eta K psi). $

To sum the non-periodic rational kernel over all horizontal period copies $x' + n L$ ($n in bb(Z)$) without truncating infinite tails, we use the exact partial-fraction expansion of the cotangent.

#theorem[Let $L > 0$, $alpha = pi / L$, $r in bb(R)$, and $beta in bb(R) without {0}$, and denote $C (v) = alpha cot (alpha v)$. Writing $C (r - i beta) = R_beta (r) + i P_beta (r)$ with real functions $R_beta$ and $P_beta$, the symmetric periodic image sum satisfies
$ lim_(N -> infinity) sum_(n = -N)^N 1 / (r + n L - i beta) = C (r - i beta) = R_beta (r) + i P_beta (r), $
where the real and imaginary parts admit the overflow-safe exponentially scaled representation
$ R_beta (r) = (4 alpha tau sin (alpha r) cos (alpha r)) / (nu^2 + 4 tau sin^2 (alpha r)), quad P_beta (r) = "sgn"(beta) (alpha (1 - tau^2)) / (nu^2 + 4 tau sin^2 (alpha r)), $
with $tau = exp (-2 abs(alpha beta)) in (0, 1)$ and $nu = 1 - tau = -"expm1" (-2 abs(alpha beta))$. Consequently, with $M_"per" (r, Delta eta) = C (r) - R_(Delta eta) (r)$, the periodic kernels in @eq-cauchy-line are
$ A_"per" = M_"per" - s P_(Delta eta), quad B_"per" = Delta eta alpha^2 csc^2 (alpha r) - P_(Delta eta) - s M_"per". $] <thm-cotangent-sum>

#proof[
  *Partial-fraction sum.* By the Mittag-Leffler partial-fraction expansion of the cotangent (NIST DLMF 4.22.3), for every complex $w in bb(C) without bb(Z)$,
  $ pi cot (pi w) = 1 / w + sum_(n = 1)^infinity (1 / (w + n) + 1 / (w - n)) = lim_(N -> infinity) sum_(n = -N)^N 1 / (w + n). $
  Setting $w = (r - i beta) / L$ and dividing both sides by $L$ gives $sum_(n = -N)^N (r + n L - i beta)^(-1) -> (pi / L) cot (pi (r - i beta) / L) = C (r - i beta)$.

  *Real and imaginary separation without overflow.* Let $x_0 = alpha r$ and $y_0 = alpha beta$. Expanding $cot (x_0 - i y_0) = cos (x_0 - i y_0) / sin (x_0 - i y_0)$ and multiplying numerator and denominator by $sin (x_0 + i y_0)$ yields
  $ cot (x_0 - i y_0) = (sin (2 x_0) + i sinh (2 y_0)) / (cosh (2 y_0) - cos (2 x_0)) = (2 sin x_0 cos x_0 + i sinh (2 y_0)) / (2 sinh^2 y_0 + 2 sin^2 x_0). $
  Multiply numerator and denominator by $2 tau = 2 exp (-2 abs(y_0))$ so every hyperbolic function reduces to bounded powers of $tau in (0, 1)$. Using $2 tau sinh^2 y_0 = (1 - tau)^2 / 2 = nu^2 / 2$ and $2 tau sinh (2 y_0) = "sgn"(y_0) (1 - tau^2)$, dividing numerator and denominator by $1 / 2$ produces
  $ R_beta (r) = (4 alpha tau sin x_0 cos x_0) / (nu^2 + 4 tau sin^2 x_0), quad P_beta (r) = "sgn"(beta) (alpha (1 - tau^2)) / (nu^2 + 4 tau sin^2 x_0). $
  Because $0 < tau < 1$ and $nu = -"expm1" (-2 abs(y_0)) > 0$ for all finite $beta != 0$, every intermediate term stays strictly bounded even when $abs(y_0) = 10^3$, preventing floating-point overflow to `NaN`.

  *Periodic difference kernels.* Comparing the conjugated non-periodic remainder $1 / (r + n L) + i Delta eta / (r + n L)^2 - 1 / (r + n L - i Delta eta)$ term by term against the summed series $C (r) + i Delta eta alpha^2 csc^2 (alpha r) - C (r - i Delta eta)$ (using $dif / (dif r) C (r) = -alpha^2 csc^2 (alpha r) = -sum_n (r + n L)^(-2)$) yields real part $M_"per" = C (r) - R_(Delta eta)$ and imaginary part $Delta eta alpha^2 csc^2 (alpha r) - P_(Delta eta)$. Multiplying by $(1 - i s)$ separates cleanly into $A_"per" = M_"per" - s P_(Delta eta)$ and $B_"per" = Delta eta alpha^2 csc^2 (alpha r) - P_(Delta eta) - s M_"per"$, noting that the $s Delta eta alpha^2 csc^2 (alpha r)$ term is absorbed into $Q_0$ via $partial_x (eta u)$.
]

Although each individual term in $A_"per"$ and $B_"per"$ diverges at coincidence $r -> 0$, the cancellations make both kernels smooth across the diagonal.

#proposition[Along a twice continuously differentiable surface $eta$, the periodic kernels $A_"per"$ and $B_"per"$ extend continuously across the diagonal $r = x' - x = 0$ with exact limits
$ lim_(r -> 0) A_"per" (x, x + r) = (s eta_(x x)) / (2 (1 + s^2)), quad lim_(r -> 0) B_"per" (x, x + r) = s A_"per" (x, x) = (s^2 eta_(x x)) / (2 (1 + s^2)). $] <prop-line-diag>

#proof[
  Expand $Delta eta = eta (x + r) - eta (x) = s r + (1 / 2) eta_(x x) r^2 + O (r^3)$ as $r -> 0$, so that $D = Delta eta / r = s + (1 / 2) eta_(x x) r + O (r^2)$. For every nonzero period copy $n != 0$, the factor $Delta eta$ vanishes as $O (r)$ while $r + n L$ stays bounded away from zero, so every $n != 0$ summand in $1 / (r + n L) + i Delta eta / (r + n L)^2 - 1 / (r + n L - i Delta eta) = -(Delta eta)^2 / ((r + n L)^2 (r + n L - i Delta eta))$ vanishes as $O (r^2)$. Hence the diagonal limit equals that of the $n = 0$ term alone.
  Compute the $n = 0$ difference explicitly:
  $ A_0 (r) = 1 / r (1 - 1 / (1 + D^2) - (s D) / (1 + D^2)) = (D (D - s)) / (r (1 + D^2)), $
  $ B_0 (r) = (Delta eta) / r^2 - D / (r (1 + D^2)) - s / r (1 - 1 / (1 + D^2)) = (D^2 (D - s)) / (r (1 + D^2)) = D A_0 (r). $
  Substituting $D - s = (1 / 2) eta_(x x) r + O (r^2)$ cancels the factor $r$ in the denominator, giving
  $ lim_(r -> 0) A_0 (r) = (s eta_(x x)) / (2 (1 + s^2)), quad lim_(r -> 0) B_0 (r) = s lim_(r -> 0) A_0 (r) = (s^2 eta_(x x)) / (2 (1 + s^2)). $
]

== Explicit deep-water approximations

For small and moderate deep-water steepness, #cite(<Clamond2001>, supplement: [p. 341, Eqs. (3.1)–(3.3)]) derive three non-iterative approximations by expanding the integral identity @eq-cauchy-line in powers of the surface slope:
$ V_"quad" &= Q_0, \
  V_"cubic" &= Q_0 - 1 / pi cal(H)_x integral_0^L A_"cubic" (x, x') (K psi) (x') dif x', \
  V_"quartic" &= Q_0 - 1 / pi cal(H)_x integral_0^L (A_"per" (x, x') Q_0 (x') + B_"per" (x, x') u (x')) dif x', $ <eq-line-explicit>
where $A_"cubic" (x, x') = Delta eta alpha^2 csc^2 (alpha r) (Delta eta C (r) - s)$ has diagonal limit $lim_(r -> 0) A_"cubic" = s eta_(x x) / 2$ (obtained directly from $(Delta eta)^2 / r^3 - s Delta eta / r^2 = D (D - s) / r -> s eta_(x x) / 2$). In ClamondGrue these correspond to `approximation = :quadratic`, `:cubic`, and `:quartic` (the third is called "almost-quartic" in #cite(<Clamond2001>, supplement: [p. 341]) because it retains higher slope powers through the rational kernel); they bypass fixed-point iteration and reject a positive `tol` argument (`tol = nothing`).

== Finite-depth bed reflection and thin-layer modal switching

Over a flat impermeable bed at $z = -d$, Schwarz reflection extends the holomorphic complex velocity $W (zeta)$ analytically across $z = -d$ by setting $W (overline(zeta) - 2 i d) = overline(W (zeta))$. On the reflected surface $gamma_b (x) = x - i (2 d + eta (x))$, the normal impermeability $w (x, -d) = 0$ holds identically.

#theorem[Let $d_"eff" = d + chevron.l eta chevron.r > 0$ be the shifted effective depth of @thm-shifted-mean and let $eta_0 = eta - chevron.l eta chevron.r$ satisfy $d_"eff" + eta_0 > 0$. Define the vertical reflected sum $beta_b (x, x') = 2 d_"eff" + eta_0 (x) + eta_0 (x') > 0$ and the bed decay multiplier $E (k) = exp (-2 d_"eff" K)$. Then the finite-depth periodic Dirichlet–Neumann flux satisfies
$ (1 + E) hat(V) = (1 - E) K hat(psi) + hat(N)_"quad" - cal(H)_x (hat(N)_"surf" + hat(N)_"bed"), $
where $hat(N)_"quad" = -i k cal(F) [eta_0 u] - K cal(F) [eta_0 K psi]$, the free-surface kernel produces $N_"surf" (x) = pi^(-1) integral_0^L (A_"per" V (x') + B_"per" u (x')) dif x'$, and the reflected bed image produces $N_"bed" (x) = pi^(-1) integral_0^L (A_"bed" V (x') + B_"bed" u (x')) dif x'$ with smooth kernel $C (r - 2 i d_"eff") - (1 + i s) C (r - i beta_b)$, whose real and imaginary components are
$ A_"bed" = R_(2 d_"eff") (r) - R_(beta_b) (r) + s P_(beta_b) (r), quad B_"bed" = P_(2 d_"eff") (r) - P_(beta_b) (r) - s R_(beta_b) (r). $
At coincidence $r = 0$, the exact diagonal values are $R_beta (0) = 0$ and $P_beta (0) = alpha coth (alpha beta)$ (expanding as $1 / beta + alpha^2 beta / 3$ when $alpha beta$ is tiny).] <thm-line-bed>

#proof[
  *Schwarz reflection contour.* Apply Cauchy's integral formula on the reflected periodic strip $-2 d_"eff" - eta_0 (x) < z < eta_0 (x)$. The upper boundary contributes the deep-water Cauchy integral along $gamma (x') = x' + i eta_0 (x')$, while the reflected lower boundary $gamma_b (x') = x' - i (2 d_"eff" + eta_0 (x'))$ (traversed left to right) carries the conjugate boundary trace $overline(W (gamma (x')) dif gamma) = (u (x') + i V (x')) dif x'$. Subtracting the flat-bed reflected integral along $z = -2 d_"eff"$ (which in Fourier space multiplies $hat(V)$ and $K hat(psi)$ by $E (k) = exp (-2 d_"eff" K)$ and yields the leading symbol $G_0 = K (1 - E) / (1 + E) = K tanh (d_"eff" K)$, matching #cite(<Clamond2001>, supplement: [pp. 352–353, Eqs. (B1)–(B4)])) leaves the difference kernel $C (r - 2 i d_"eff") - (1 + i s) C (r - i beta_b)$.

  *Component separation and exact diagonal.* Substituting $C (r - i beta) = R_beta (r) + i P_beta (r)$ from @thm-cotangent-sum gives
  $ C (r - 2 i d_"eff") - (1 + i s) C (r - i beta_b) = (R_(2 d_"eff") - R_(beta_b) + s P_(beta_b)) + i (P_(2 d_"eff") - P_(beta_b) - s R_(beta_b)), $
  identifying $A_"bed"$ and $B_"bed"$. At $r = 0$, $sin (alpha r) = 0$ makes $R_beta (0) = 0$ identically, while $P_beta (0) = alpha (1 - tau^2) / (1 - tau)^2 = alpha (1 + tau) / (1 - tau) = alpha coth (alpha beta)$ with $tau = exp (-2 alpha beta)$ since $beta > 0$. Expanding $alpha coth (alpha beta) = 1 / beta + alpha^2 beta / 3 + O (alpha^4 beta^3)$ avoids $0 / 0$ cancellation when $alpha beta$ is tiny.
]

=== Thin-layer Fourier bed switch <sec-line-thin>

When the minimum clearance $d_min = d_"eff" + min (0, min eta_0)$ becomes small relative to the working grid spacing $L / M$, the reflected pole at distance $2 d_min$ from the real axis produces trapezoidal aliasing error scaling as $exp (-4 pi d_min M / L)$. Under `bed = :auto`, ClamondGrue switches automatically from the spatial pair kernel (`bed = :pairs`) to the exact modal Fourier bed operator (`bed = :fourier`) whenever $4 pi d_min M / L < 42$. Forming $B_k (x) = exp (i k x - K (d_"eff" + eta_0 (x)))$, $B_(0, k) (x) = exp (i k x - K d_"eff")$, and $delta B_k = B_k - B_(0, k) = exp (i k x - K (d_"eff" + min (eta_0, 0))) "sgn"(eta_0) "expm1" (-K abs(eta_0))$, the modal operator evaluates the difference against the flat bed over positive modes $k > 0$ using the exact cancellation-free algebraic identity
$ N_"bed"^("modal") (x) = 2 / M "Re" sum_(k > 0) 1 / K (delta B_k (x) chevron.l B_k, f chevron.r + B_(0, k) (x) chevron.l delta B_k, f chevron.r), quad f = i u - V, $
which adds $K (1 + E)^(-1) cal(F) [N_"bed"^("modal")]$ to $hat(V)$. Every term vanishes identically when $eta_0 equiv 0$, eliminating catastrophic cancellation in ultra-thin layers down to $k d = 10^(-7)$ (illustrated alongside two-dimensional angular subtraction in @fig-quadrature).

== Kernel caching, local windows, and split Bernoulli quotient <sec-line-split>

Evaluating @eq-cauchy-line on the working grid supports two kernel paths: `kernel = :direct` computes pairwise cotangent differences on the fly with minimal memory, while `kernel = :cached` factors the periodic hyperbolic terms whenever $pi (max eta - min eta) lt.eq.slant 2 L$ and reuses the cached matrices across iterations. Restricting `radius` to a finite integer multiple of the working spacing $Delta x = L / M$ truncates the periodic stencil with endpoint half-weights on the trapezoidal rule. Separately, setting `projection = :split` evaluates the dynamic Bernoulli quotient by projecting numerator and denominator onto the retained band $Pi$ following #cite(<Clamond2001>, supplement: [p. 344, §4.2]):
$ B_"split" = Pi (Pi (V_"ret"^2 - u^2 + 2 V_"ret" s u) / (2 Pi (1 + s^2))), $
verifying strict positivity of the projected denominator $Pi (1 + s^2) > 0$ before dividing.
