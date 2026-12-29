// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Two-dimensional periodic Green solver <sec-plane>

In two horizontal dimensions, conformal analyticity is no longer available and the boundary integral formulation relies on Green's second identity for the three-dimensional Laplacian. This chapter derives the split periodic Green operator of @Fructus2005 and @Wang2015c, proves the general finite-part Fourier-pair multipliers using the half-space Poisson kernel, establishes all six rationalised angular remainders and the exact radial taper integral, proves the sharper separated bed-image remainder bound, and explains local spatial windows and selective double-double convolutions.

== Split periodic Green identity on a rectangular torus

Let $x = (x_1, x_2) in [0, L_1) times [0, L_2)$ and denote source minus target horizontal separation by $r = x' - x$, distance $R = abs(r)$, vertical surface rise $Delta eta = eta (x') - eta (x)$ (distinct from the water depth $d$), and chord slope $D = Delta eta / R$. Define the $n$-th binomial spectral commutator for any Fourier multiplier $T$ and smooth periodic field $f$:
$ C_n (T, f) (x) = sum_(j = 0)^n binom(n, j) (-eta (x))^(n - j) T (eta^j f) (x). $ <eq-binomial-comm>
Applying Green's second identity to the harmonic potential $phi$ and the three-dimensional fundamental solution $(4 pi sqrt(R^2 + (Delta eta)^2))^(-1)$ (plus its flat-bed reflection across $z = -d_"eff"$ at finite depth) on the periodic cell yields the surface boundary integral equation of #cite(<Fructus2005>, supplement: [pp. 668–671, Eqs. (4)–(18)]) and #cite(<Grue2007>, supplement: [pp. 175–179, Eqs. (3.6)–(3.7)]):
$ V = K psi + V_2 + K (I_3 + I_4) + V_"bed", $ <eq-green-plane>
where $V_2 = -nabla dot (eta nabla psi) - K (eta K psi)$ is the quadratic Dirichlet–Neumann term, and the remaining non-local free-surface integrals carry the differences between the curved-surface kernel and its flat expansion:
$ I_3 (x) = 1 / (2 pi) integral_(bb(R)^2) (1 - (1 + D^2)^(-3 / 2)) (Delta eta - r dot s') / R^3 psi (x') dif x', $
$ I_4 (x) = 1 / (2 pi) integral_(bb(R)^2) (1 - (1 + D^2)^(-1 / 2) - 1 / 2 D^2) (V (x')) / R dif x' - 1 / 2 C_2 (K, V) (x), $
where the leading quadratic term $(1 / 2) D^2$ of $I_4$ enters the fast spectral convolution $-(1 / 2) C_2 (K, V)$ of #cite(<Fructus2005>, supplement: [p. 670, display after Eq. (17)]).

#drawing("stencil", caption: [Sixteen-by-twelve working staggered mesh showing the quarter-domain local integration window of forty-eight selected sources, the angular subtraction disk of radius $rho_d$, and a magnified shifted quadrature cell.]) <fig-stencil>

Evaluating $I_3$ and the remaining integral of $I_4$ directly by half-cell staggered trapezoidal quadrature (`quadrature = :staggered`, following #cite(<Fructus2005>, supplement: [pp. 672–673, §§3.1–3.2])) avoids the $R = 0$ singularity cleanly, but the integrand of $I_3$ retains an $O (R^(-1))$ angular singularity near the origin and decays only as $R^(-4)$ in the far field.

== Fourier-paired convolutions and finite-part multipliers

Expanding $(1 + D^2)^(-3 / 2)$ and $(1 + D^2)^(-1 / 2)$ in powers of $D^2 = (Delta eta)^2 / R^2$ splits off polynomial powers of $Delta eta$ convolved with homogeneous inverse powers $R^(-2 m - 1)$. Following #cite(<Wang2015c>, supplement: [accepted text, §§2.4 and Appendix A, Eqs. (28)–(31), (A.4)–(A.5), (A.14)–(A.15)]), moving the first $J in {1, 2}$ pairs of these terms into the spectral binomial convolutions @eq-binomial-comm accelerates both local accuracy and far-field decay. We prove the exact signed Fourier multipliers for arbitrary order $ell gt.eq.slant 1$ from first principles.

#theorem[Let $m gt.eq.slant 0$ be an integer and let $K = abs(k) > 0$. The Hadamard finite-part Fourier multiplier of the homogeneous distribution $(2 pi R^(2 m + 1))^(-1)$ on $bb(R)^2$ is
$ cal(F) ["p.f." 1 / (2 pi R^(2 m + 1))] (k) = sigma_m K^(2 m - 1), quad sigma_m = (-1)^m / ((2 m - 1)!!)^2, $
with $(-1)!! = 1$. For any real smooth periodic fields $(eta, psi, V)$ and any integer $ell gt.eq.slant 1$, setting $p = 2 ell + 1$ and $q = 2 ell + 2$, the $ell$-th extracted pair from $I_3$ and $I_4$ equals
$ Delta I_3^((ell)) = -1 / p! sum_(i = 1)^2 C_p (partial_i K^(p - 2), u_i), quad Delta I_4^((ell)) = -1 / q! C_q (K^(q - 1), V), $
where $u_i = partial_i psi$. In particular, before applying the outer operator $K$, the first two signed convolution pairs carry exact coefficients $(-1 / 6, -1 / 24)$ for $ell = 1$ (degrees four and five) and $(-1 / 120, -1 / 720)$ for $ell = 2$ (degrees six and seven).] <thm-fourier-pairs>

#proof[
  *Poisson kernel base case ($m = 0$).* Following #cite(<Stein2003b>, supplement: [p. 210, Chapter 6, Exercise 8(b)]), substituting $k = 2 pi xi$ into the two-dimensional half-space Poisson kernel gives the exact Fourier transform for every $delta > 0$:
  $ integral_(bb(R)^2) delta / (2 pi (R^2 + delta^2)^(3 / 2)) e^(-i k dot r) dif r = e^(-delta K). $
  Integrating both sides with respect to $delta$ from $delta_0 > 0$ to $infinity$ yields the regularised $m = 0$ transform
  $ integral_(bb(R)^2) 1 / (2 pi (R^2 + delta_0^2)^(1 / 2)) e^(-i k dot r) dif r = e^(-delta_0 K) / K, $
  whose limit as $delta_0 -> 0^+$ gives $sigma_0 K^(-1) = K^(-1)$.

  *Induction in $m$ via the horizontal Laplacian.* For any $R > 0$ and any exponent $s > 0$, a direct radial computation in polar coordinates gives
  $ Delta (R^(-s)) = 1 / R partial_R (R partial_R (R^(-s))) = 1 / R partial_R (-s R^(-s)) = s^2 R^(-s - 2). $
  Taking $s = 2 m - 1$ yields $R^(-2 m - 1) = (2 m - 1)^(-2) Delta (R^(-2 m + 1))$ away from the origin. On the regularised kernel $g_m (R; delta) = (2 pi)^(-1) (R^2 + delta^2)^(-m - 1 / 2)$, the finite part extracted as $delta -> 0^+$ obeys the same distributional recurrence: applying $Delta$ multiplies the Fourier transform by $-K^2$ and divides by $(2 m - 1)^2$. By induction from $sigma_0 = 1$,
  $ sigma_m = (-1) / (2 m - 1)^2 sigma_(m - 1) = (-1)^m / ((2 m - 1)!!)^2. $

  *Series expansion and $I_4$ multiplier.* Expand the binomial series
  $ 1 - (1 + D^2)^(-3 / 2) = sum_(ell = 1)^infinity (2 ell + 1) b_ell D^(2 ell), quad 1 - (1 + D^2)^(-1 / 2) = sum_(ell = 1)^infinity b_ell D^(2 ell), $
  with $b_ell = (-1)^(ell + 1) binom(2 ell, ell) / 4^ell = (-1)^(ell + 1) (2 ell - 1)!! / (2^ell ell!)$. Because the $ell = 1$ ($D^2$) term of $I_4$ is already extracted into the leading convolution $-(1 / 2) C_2 (K, V)$, the $ell$-th higher pair in $I_4$ carries order $q = 2 ell + 2$ with binomial coefficient $b_(ell + 1)$ and singular kernel $(2 pi R^(2 ell + 3))^(-1)$ ($m = ell + 1$). Since $(Delta eta)^q = O (R^q)$ vanishes to order $q = 2 ell + 2 gt.eq.slant 2 m$ at coincidence $R = 0$, every divergent delta-derivative term of order $lt.eq.slant 2 m - 2$ vanishes identically, leaving the exact finite-part product
  $ b_(ell + 1) sigma_(ell + 1) = ((-1)^(ell + 2) (2 ell + 1)!! / (2^(ell + 1) (ell + 1)!)) ((-1)^(ell + 1) / ((2 ell + 1)!!)^2) = -1 / (2^(ell + 1) (ell + 1)! (2 ell + 1)!!) = -1 / (2 ell + 2)! = -1 / q!. $
  Expanding $(eta (x') - eta (x))^q = sum_(j = 0)^q binom(q, j) (-eta (x))^(q - j) (eta (x'))^j$ yields $Delta I_4^((ell)) = -(1 / q!) C_q (K^(q - 1), V)$.

  *Integration by parts and $I_3$ multiplier.* For $p = 2 ell + 1$, observe the exact source-variable divergence identity (where $nabla' r = I_"id"$ and $nabla' (Delta eta) = s'$):
  $ nabla' dot ((r (Delta eta)^p) / R^(p + 2)) = (Delta eta)^p (2 / R^(p + 2) - (p + 2) / R^(p + 2)) + (p (Delta eta)^(p - 1) (r dot s')) / R^(p + 2) = -p ((Delta eta)^(p - 1) (Delta eta - r dot s')) / R^(p + 2). $
  Thus $(Delta eta)^(2 ell) (Delta eta - r dot s') / R^(2 ell + 3) = -(1 / p) nabla' dot (r (Delta eta)^p / R^(p + 2))$. Integrating by parts over the punctured plane $R > epsilon$ moves $nabla'$ onto $psi'$ (producing $u' = nabla' psi'$ with a sign flip); the inner boundary integral on $R = epsilon$ is $O (epsilon^0)$ times an odd angular power of $r / R$ and vanishes by odd parity, while the outer boundary decays as $R -> infinity$. Next substitute $r / R^(p + 2) = (1 / p) nabla_x (R^(-p))$ (since $nabla_x R = -r / R$) and apply the finite-part multiplier $sigma_ell K^(2 ell - 1)$ with $m = ell$ (justified because $(Delta eta)^p = O (R^(2 ell + 1))$ cancels every singularity through order $2 ell - 1$). Multiplying the numerical factors gives
  $ (2 ell + 1) b_ell dot 1 / p^2 dot sigma_ell = (2 ell + 1) ((-1)^(ell + 1) (2 ell - 1)!! / (2^ell ell!)) dot 1 / (2 ell + 1)^2 dot (-1)^ell / ((2 ell - 1)!!)^2 = -1 / (2^ell ell! (2 ell + 1)!!) = -1 / (2 ell + 1)! = -1 / p!. $
  Hence $Delta I_3^((ell)) = -(1 / p!) sum_(i = 1)^2 C_p (partial_i K^(p - 2), u_i)$. Setting $ell = 1$ ($p = 3, q = 4$) yields $(-1 / 6, -1 / 24)$, and setting $ell = 2$ ($p = 5, q = 6$) yields $(-1 / 120, -1 / 720)$.
]

== Rationalised remainders and angular singularity subtraction

Evaluating the subtracted kernels $Gamma_J (z) = 1 - (1 + z)^(-3 / 2) - sum_(ell = 1)^J (2 ell + 1) b_ell z^ell$ and $Upsilon_J (z) = 1 - (1 + z)^(-1 / 2) - sum_(ell = 1)^(J + 1) b_ell z^ell$ directly by subtraction loses all significant digits when $z = D^2$ is small. Rationalising in terms of $t = sqrt(1 + z)$ eliminates cancellation identically.

#proposition[Let $z = D^2 gt.eq.slant 0$ and $t = sqrt(1 + z) gt.eq.slant 1$. The six residual kernel factors for $J = 0, 1, 2$ satisfy the exact cancellation-free rational identities
$ Gamma_0 (z) = (z (t^2 + t + 1)) / (t^3 (t + 1)), quad Gamma_1 (z) = -(z^2 (3 t^3 + 6 t^2 + 4 t + 2)) / (2 t^3 (t + 1)^2), $
$ Gamma_2 (z) = (z^3 (15 t^4 + 45 t^3 + 48 t^2 + 24 t + 8)) / (8 t^3 (t + 1)^3), $
$ Upsilon_0 (z) = -(z^2 (t + 2)) / (2 t (t + 1)^2), quad Upsilon_1 (z) = (z^3 (3 t^2 + 9 t + 8)) / (8 t (t + 1)^3), $
$ Upsilon_2 (z) = -(z^4 (5 t^3 + 20 t^2 + 29 t + 16)) / (16 t (t + 1)^4). $
Every numerator polynomial in $t$ has strictly positive coefficients, so no cancellation occurs at any $z gt.eq.slant 0$. Moreover, as $R -> infinity$, the residual integrands of $I_3$ and $I_4$ decay as $R^(-2 J - 4)$ and $R^(-2 J - 5)$, so the integrated exterior tails outside any cutoff radius $R_0 > 0$ scale as $R_0^(-2 J - 2)$ and $R_0^(-2 J - 3)$.] <prop-angular-remainders>

#proof[
  Write $z = t^2 - 1 = (t - 1) (t + 1)$, so that $z / (t + 1) = t - 1$. We verify each identity by expanding the polynomial product in $t$.
  For $Gamma_0$, multiplying $(t - 1)$ by $(t^2 + t + 1)$ yields $t^3 - 1$, and dividing by $t^3$ gives $1 - t^(-3) = Gamma_0 (z)$.
  For $Gamma_1$, expanding $(t - 1)^2 (3 t^3 + 6 t^2 + 4 t + 2) = (t^2 - 2 t + 1) (3 t^3 + 6 t^2 + 4 t + 2)$ gives $3 t^5 - 5 t^3 + 2$, hence dividing by $-2 t^3$ yields $(2 t^3 - 2 - 3 t^3 (t^2 - 1)) / (2 t^3) = 1 - t^(-3) - (3 / 2) z = Gamma_1 (z)$.
  For $Gamma_2$, expanding $(t - 1)^3 (15 t^4 + 45 t^3 + 48 t^2 + 24 t + 8) = (t^3 - 3 t^2 + 3 t - 1) (15 t^4 + 45 t^3 + 48 t^2 + 24 t + 8)$ gives $15 t^7 - 42 t^5 + 35 t^3 - 8$, and dividing by $8 t^3$ yields $1 - t^(-3) - (3 / 2) (t^2 - 1) + (15 / 8) (t^2 - 1)^2 = Gamma_2 (z)$.
  For $Upsilon_0$, expanding $(t - 1)^2 (t + 2)$ gives $t^3 - 3 t + 2$, so dividing by $-2 t$ yields $1 - t^(-1) - (1 / 2) (t^2 - 1) = Upsilon_0 (z)$.
  For $Upsilon_1$, expanding $(t - 1)^3 (3 t^2 + 9 t + 8)$ gives $3 t^5 - 10 t^3 + 15 t - 8$, so dividing by $8 t$ yields $1 - t^(-1) - (1 / 2) z + (3 / 8) z^2 = Upsilon_1 (z)$.
  For $Upsilon_2$, expanding $(t - 1)^4 (5 t^3 + 20 t^2 + 29 t + 16) = (t^4 - 4 t^3 + 6 t^2 - 4 t + 1) (5 t^3 + 20 t^2 + 29 t + 16)$ gives $5 t^7 - 21 t^5 + 35 t^3 - 35 t + 16$, and dividing by $-16 t$ yields $1 - t^(-1) - (1 / 2) z + (3 / 8) z^2 - (5 / 16) z^3 = Upsilon_2 (z)$.
  Finally, since $Delta eta = O (1)$ and $s' = O (1)$ for bounded periodic surfaces as $R -> infinity$, we have $z = D^2 = O (R^(-2))$, whence $Gamma_J (z) = O (R^(-2 J - 2))$ and $Upsilon_J (z) = O (R^(-2 J - 4))$. Multiplying by $(Delta eta - r dot s') / R^3 = O (R^(-2))$ for $I_3$ and by $1 / R$ for $I_4$ gives integrand decay $O (R^(-2 J - 4))$ and $O (R^(-2 J - 5))$; integrating against $R dif R$ over $R > R_0$ yields exterior tail bounds $O (R_0^(-2 J - 2))$ and $O (R_0^(-2 J - 3))$.
]

Even after rationalisation, the $I_3$ integrand behaves near coincidence $r = R e_theta$ ($e_theta = (cos theta, sin theta)$) as $O (R^(-1))$ multiplied by an angular function of the directional slope $eta_theta = e_theta dot s$ and curvature $eta_(theta theta) = e_theta^top (nabla^2 eta) e_theta$, because $Delta eta - r dot s' = -(1 / 2) R^2 eta_(theta theta) + O (R^3)$ while $Gamma_J (eta_theta^2) = O (1)$. Under `quadrature = :subtracted` and `quadrature = :expanded`, ClamondGrue subtracts the local angular model
$ S_J (x, r) = -w_(rho_d) (R) / (4 pi R) Gamma_J (eta_theta^2) eta_(theta theta) psi (x) $
inside the disk $R lt.eq.slant rho_d = min (lambda_1, lambda_2, L_1 / 2, L_2 / 2)$ with smooth compactly supported radial taper $w_(rho_d) (R) = (1 - (R / rho_d)^2)^4$, and restores its exact polar integral analytically in $R$ and by 64-point periodic trapezoidal quadrature in $theta$.

#proposition[For any disk radius $rho_d > 0$, the exact radial integral of the smooth angular-subtraction weight $w_(rho_d) (R) = (1 - (R / rho_d)^2)^4$ over $[0, rho_d]$ is
$ integral_0^(rho_d) (1 - (R / rho_d)^2)^4 dif R = 128 / 315 rho_d. $] <prop-angular-taper>

#proof[
  Substitute $u = R / rho_d$ ($dif R = rho_d dif u$) and expand $(1 - u^2)^4 = 1 - 4 u^2 + 6 u^4 - 4 u^6 + u^8$ term by term:
  $ integral_0^1 (1 - u^2)^4 dif u = 1 - 4 / 3 + 6 / 5 - 4 / 7 + 1 / 9 = (315 - 420 + 378 - 180 + 35) / 315 = 128 / 315. $
  Multiplying by $rho_d$ gives $128 rho_d / 315$.
]

#drawing("quadrature", caption: [Left: two-dimensional angular singularity subtraction error reduction against staggered quadrature on oblique deep-water harmonics. Right: one-dimensional thin-layer Fourier bed switch preserving accuracy down to $k d = 10^(-3)$ where sampled pair quadrature aliases.]) <fig-quadrature>

== Sharper separated bed-image remainder theorem

Over a finite flat bed at effective depth $d_"eff" = d + chevron.l eta chevron.r > 0$ with zero-mean $eta_0 = eta - chevron.l eta chevron.r$, the reflected bed contribution in @eq-green-plane evaluates $V_"bed" = K (1 + E)^(-1) N_"bed"^("plane")$ where each nonzero Fourier mode carries the factor $exp (-K (d_"eff" + eta_0 (x)))$. As in one dimension, the modal Fourier evaluation (`bed = :fourier`) cancels the flat-bed part algebraically via $B_k B_k^* - B_(0, k) B_(0, k)^* = (delta B_k) B_k^* + B_(0, k) (delta B_k)^*$. Under `kernel = :cached` and `quadrature = :expanded`, separating the spatial dependence via the Taylor polynomial
$ exp (-K (d_"eff" + eta_0 (x))) = exp (-K d_"eff") sum_(j = 0)^q ((-K eta_0 (x))^j) / j! + R_(q + 1) (K, eta_0 (x)) $
reduces the two-dimensional finite-depth bed evaluation (`bed = :series`) to $q + 1$ fast Fourier transforms. Choosing $q$ safely requires bounding $R_(q + 1)$ tightly without rejecting wet waves whose crest height exceeds $d_"eff"$.

#theorem[Let $d_"eff" > 0$, let $eta_0$ be a real periodic field with $d_"eff" + eta_0 (x) > 0$ everywhere, and set $A = max abs(eta_0)$ and $d_min = d_"eff" + min (0, min eta_0) > 0$. Then for every $K gt.eq.slant 0$, every $x in bb(T)_L$, and every integer $q gt.eq.slant 0$, the Lagrange remainder of the separated bed expansion satisfies the sharp bound
$ abs(R_(q + 1) (K, eta_0 (x))) lt.eq.slant exp (-K d_min) ((K A)^(q + 1)) / (q + 1)! lt.eq.slant exp (-K (d_"eff" - A)) ((K A)^(q + 1)) / (q + 1)!. $
Moreover, the zero cutoff inside $d_min = d_"eff" + min (0, min eta_0)$ is essential: dropping it fails on raised graphs, as shown by the counterexample $d_"eff" = 1$, $eta_0 = 1$, $K = 2$, $q = 0$, where $abs(R_1) = e^(-2) - e^(-4) approx 0.11702 > 2 e^(-4) approx 0.03663$.] <thm-bed-remainder>

#proof[
  *Integral and Lagrange remainder.* For fixed $K gt.eq.slant 0$ and $x$, apply Taylor's theorem with integral remainder to the smooth function $f (s) = exp (-K (d_"eff" + s))$ expanded about $s = 0$ up to degree $q$ and evaluated at $s = eta_0 (x)$:
  $ R_(q + 1) (K, eta_0 (x)) = ((-K)^(q + 1)) / q! integral_0^(eta_0 (x)) (eta_0 (x) - s)^q exp (-K (d_"eff" + s)) dif s. $
  As $s$ ranges over the closed segment joining $0$ and $eta_0 (x)$, its minimum value is $min (0, eta_0 (x)) gt.eq.slant min (0, min eta_0)$, so $d_"eff" + s gt.eq.slant d_min > 0$ uniformly along the integration path. Because $K gt.eq.slant 0$, the exponential obeys $0 < exp (-K (d_"eff" + s)) lt.eq.slant exp (-K d_min)$ everywhere on the segment. Taking absolute values therefore yields
  $ abs(R_(q + 1)) &lt.eq.slant exp (-K d_min) (K^(q + 1)) / q! abs(integral_0^(eta_0 (x)) (eta_0 (x) - s)^q dif s) \
    &= exp (-K d_min) ((K abs(eta_0 (x)))^(q + 1)) / (q + 1)! lt.eq.slant exp (-K d_min) ((K A)^(q + 1)) / (q + 1)!. $
  Since $min (0, min eta_0) gt.eq.slant -A$, we have $d_min gt.eq.slant d_"eff" - A$, so the bound using $d_min$ is strictly sharper whenever $max eta_0 > -min eta_0$ (and remains valid with $d_min > 0$ even for steep wet crests having $max eta_0 gt.eq.slant d_"eff"$ where $d_"eff" - A lt.eq.slant 0$).

  *Maximiser over $K in [0, K_max]$.* Differentiating $log (exp (-K d_min) K^(q + 1)) = -K d_min + (q + 1) log K$ gives $(q + 1) / K - d_min$, which vanishes at $K_* = (q + 1) / d_min > 0$. Since the second derivative $-(q + 1) / K^2$ is strictly negative, the unique maximum over $[0, K_max]$ occurs at $min (K_max, (q + 1) / d_min)$.

  *Raised-graph counterexample.* Suppose one omitted the zero cutoff and replaced $d_min$ by $d_"eff" + min eta_0$. Take $d_"eff" = 1$, constant raised graph $eta_0 = 1$ (so $d_"eff" + min eta_0 = 2$ and $A = 1$), $K = 2$, and $q = 0$. The true remainder is $R_1 = exp (-2 (1 + 1)) - exp (-2) = e^(-4) - e^(-2)$, whose modulus is $e^(-2) - e^(-4) > 0.117$, whereas the invalid formula $exp (-K (d_"eff" + min eta_0)) K A = 2 e^(-4) < 0.037$ underestimates the error by more than a factor of three because the segment $[0, 1]$ passes through $s = 0$ where $exp (-K (d_"eff" + s)) = e^(-2)$ is larger than at $s = 1$.
]

In ultra-thin shallow layers where $K A$ is tiny (for example $d = 10^(-17)$ and $A = d$), checking only the absolute remainder $abs(R_1) lt.eq.slant epsilon_"mach"$ would falsely accept $q = 0$ and drop the entire nonlinear bed variation, yielding fifty per cent flux error with zero reported defect. ClamondGrue therefore reserves $q = 0$ strictly for identically flat surfaces ($A = 0$). Whenever $A > 0$, it enforces $q gt.eq.slant 1$ together with both the absolute bound of @thm-bed-remainder and a relative accuracy criterion against the leading non-constant term $exp (-K d_"eff") K A$. Up to $q lt.eq.slant 24$ (twenty-five included terms) are tested before falling back automatically to the algebraically cancelled Fourier bed sum (`bed = :fourier`) under `bed = :auto`.

== Local windows, memory budgets, and selective double-double convolutions <sec-plane-window>

Removing singular terms up to degree seven sharpens the tail decay in @prop-angular-remainders enough that restricting the spatial window half-width from its default full-period span `radius = (L_1, L_2)` (one period on each side) to `radius = (L_1 / 4, L_2 / 4)` retains ten-digit accuracy while slashing pairwise work by an order of magnitude.

#drawing("window", placement: none, caption: [Flux error versus local window half-width on oblique and crossed harmonic fields comparing staggered, subtracted, one-pair, and two-pair quadratures. The local dip near $lambda_i / L_i = 3 / 4$ in panel (a) reflects oscillatory sign cancellation of the oblique kernel tail on the discrete stencil.]) <fig-window>

=== Selective double-double cancellation guard <sec-plane-cancellation>

In steep two-dimensional waves, evaluating the binomial operator $C_p (T, f) = sum_(j = 0)^p binom(p, j) (-eta)^(p - j) T (eta^j f)$ for $p = 5$ or $p = 6$ subtracts terms of magnitude $(A_eta K_max)^p$ whose true sum is far smaller. Whenever working-precision machine epsilon $epsilon_"mach"$ satisfies $epsilon_"mach" (A_eta K_max)^(2 J + 2) > tau (2 J + 2)! / 2$ (with target tolerance $tau$, or nominal $10^(-12)$ under fixed iteration counts), `convolution = :auto` promotes solely those paired spectral convolutions to `Double64` via `GenericFFT`, leaving the surrounding spatial loops in `Float64` while eliminating catastrophic stalling at the default cap `maxiter = 40`.

#drawing("conditioning", placement: none, caption: [Steep plane fixed-point convergence across steepnesses $0.2985$ and $0.35$ where ordinary `Float64` exhausts the default `maxiter = 40` cap, compared against selective `Double64` paired convolutions reaching the $10^(-12)$ defect target in eight or nine calls.]) <fig-conditioning>
#pagebreak(weak: true)
