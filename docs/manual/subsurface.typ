// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Subsurface velocities, accelerations, and dynamic pressure <sec-subsurface>

Knowing the free-surface elevation $eta$, surface potential $psi$, and solved Dirichlet–Neumann flux $V$ determines the harmonic velocity potential everywhere inside the fluid domain uniquely. This chapter derives the exact boundary-integral reconstructions of interior fluid velocity, spatial velocity gradient, material acceleration, and dynamic pressure in both one and two horizontal dimensions.

== One-dimensional Cauchy contour and Schwarz reflection

In one horizontal dimension, the complex conjugate velocity $W (zeta) = U (X, Z) - i w (X, Z)$ is holomorphic throughout the periodic fluid strip $-d < Z < eta (X)$ and extends continuously across the flat impermeable bed $Z = -d$ via Schwarz reflection $W (overline(zeta) - 2 i d) = overline(W (zeta))$.

#theorem[Let $(eta, psi)$ be a smooth periodic state with solved normal flux $V = G (eta) psi$, surface potential gradient $u = psi_x$, and complex boundary trace $q (x) = u (x) - i V (x)$. Denote the free-surface curve by $gamma (x) = x + i eta (x)$, its bed reflection by $gamma_b (x) = x - i (eta (x) + 2 d)$, and $C (v) = (pi / L) cot (pi v / L)$. Then for every interior fluid point $zeta = X + i Z$ with $-d lt.eq.slant Z < eta (X)$ (omitting the reflected term when $d = infinity$), the exact interior velocity is
$ U (X, Z) - i w (X, Z) = 1 / (2 pi i) integral_0^L (overline(q (x)) C (gamma_b (x) - zeta) - q (x) C (gamma (x) - zeta)) dif x. $
In particular, this representation holds everywhere beneath the free surface including above the lowest trough level ($min eta < Z < eta (X)$), satisfies $w (X, -d) = 0$ identically on the finite bed, and differentiates analytically with respect to $zeta$ to give
$ partial_X U - i partial_X w = 1 / (2 pi i) integral_0^L (q (x) C' (gamma (x) - zeta) - overline(q (x)) C' (gamma_b (x) - zeta)) dif x, $
where $C' (v) = -(pi / L)^2 csc^2 (pi v / L)$.] <thm-subsurface-1d>

#proof[
  *Deep water.* Consider the holomorphic function $W (zeta) = U - i w$ on the periodic region below $gamma$ bounded below by a deep horizontal line $z = -Z_0$. Summing Cauchy's integral formula over all periodic copies $gamma (x) + n L$ via the cotangent partial-fraction identity of @thm-cotangent-sum and letting $Z_0 -> infinity$ (where $W -> 0$) gives, since the upper boundary runs right to left in positive orientation,
  $ W (zeta) = -1 / (2 pi i) integral_0^L W (gamma (x)) C (gamma (x) - zeta) gamma' (x) dif x = -1 / (2 pi i) integral_0^L q (x) C (gamma (x) - zeta) dif x, $
  using $W (gamma (x)) gamma' (x) = (U - i w) (1 + i s) = u - i V = q (x)$.

  *Finite depth and exact bed impermeability.* Extend $W$ by Schwarz reflection to the doubled strip $-2 d - eta (x) < Z < eta (x)$ via $W (overline(zeta) - 2 i d) = overline(W (zeta))$. Along the lower reflected contour $gamma_b (x) = x - i (eta (x) + 2 d)$ traversed left to right in positive orientation, $gamma_b' (x) = 1 - i s = overline(gamma' (x))$ and $W (gamma_b (x)) gamma_b' (x) = overline(W (gamma (x)) gamma' (x)) = overline(q (x))$. Cauchy's integral formula on the doubled periodic strip yields the stated formula directly. Evaluating on the bed $zeta = X - i d$ satisfies $gamma_b (x) - zeta = overline(gamma (x) - zeta)$, hence $C (gamma_b - zeta) = overline(C (gamma - zeta))$. Taking the complex conjugate of the integrand shows
  $ overline(1 / (2 pi i) (overline(q) C (gamma_b - zeta) - q C (gamma - zeta))) = -1 / (2 pi i) (q C (gamma - zeta) - overline(q) C (gamma_b - zeta)) = 1 / (2 pi i) (overline(q) C (gamma_b - zeta) - q C (gamma - zeta)), $
  so $W (X - i d)$ is purely real and $w (X, -d) = 0$ identically.

  *Analytic differentiation.* For $Z < eta (X)$, the pole distances $abs(gamma (x) - zeta)$ and $abs(gamma_b (x) - zeta)$ stay strictly bounded below by a positive constant uniformly in $x in [0, L]$, so differentiation under the integral sign with respect to $zeta$ is justified and replaces $C (v)$ by $-C' (v) = (pi / L)^2 csc^2 (pi v / L)$. Since $W$ is holomorphic, the Cauchy–Riemann equations give $partial_Z U = -partial_X w$ and $partial_Z w = -partial_X U$.
]

When an interior target lies very close to the free surface ($eta (X) - Z$ comparable to the working node spacing), the periodic trapezoidal quadrature experiences near-singular pole amplification. Because the periodic fields $eta$, $u$, and $V$ are band-limited trigonometric polynomials, zero-padded Fourier oversampling refines the boundary quadrature, and for targets within the near-pole layer ClamondGrue normalises by the exact discrete Cauchy integral of unity (barycentric pole compensation) so that accuracy stays near machine precision right up to the free surface. On an identically flat one-dimensional surface, direct hyperbolic Fourier synthesis evaluates the exact interior velocity without contour subtraction, preserving full accuracy even in ultra-thin layers down to $d = 10^(-17)$.

== Two-dimensional periodic Green reconstruction below the trough

In two horizontal dimensions, Green's second identity for the periodic fundamental solution of the negative Laplacian yields an explicit spectral reconstruction below the lowest surface trough.

#theorem[Let $(eta, psi)$ be a smooth periodic state on $bb(T)_L = [0, L_1) times [0, L_2)$ with solved normal flux $V = G (eta) psi$ and surface potential gradient $u = nabla psi$. For every interior query point $P = (X, Z)$ satisfying $-d lt.eq.slant Z < min_(x in bb(T)_L) eta (x)$, the exact interior velocity vector $(U, w)$ is given by the gauge-free Fourier–Green series
$ (U (X, Z), w (X, Z)) = sum_(k != 0) e^(i k dot X) C_k (i k T_+ (K, Z), K T_- (K, Z)), $
where $T_(plus.minus) (K, Z) = e^(K Z) plus.minus e^(-K (2 d + Z))$ at finite depth (or $T_(plus.minus) (K, Z) = e^(K Z)$ in deep water) and the spectral source amplitudes are
$ C_k = 1 / (2 K) chevron.l e^(-i k dot x - K eta (x)) (V (x) - (i k dot u (x)) / K) chevron.r. $
This representation is strictly invariant under any constant shift of $psi$, satisfies $w (X, -d) = 0$ identically on the bed, and converges exponentially for all $Z < min eta$.] <thm-subsurface-2d>

#proof[
  *Periodic Green function.* For target $P = (X, Z)$ and source $Q = (x, z')$, the periodic fundamental solution of $-Delta_(x, z) G_"per" = delta (P - Q) - abs(bb(T)_L)^(-1)$ in free space is
  $ G_"per" (P, Q) = -abs(Z - z') / 2 + sum_(k != 0) e^(i k dot (X - x) - K abs(Z - z')) / (2 K), $
  and the flat-bed Green function satisfying $partial_(z') G_d^("per") (P, (x, -d)) = 0$ is $G_d^("per") (P, Q) = G_"per" (P, Q) + G_"per" ((X, -2 d - Z), Q)$ (omitting the reflected term when $d = infinity$). Applying Green's second identity to $phi$ and $G_d^("per")$ on $Omega_t$ gives
  $ phi (X, Z) = chevron.l G_d^("per") (P, Q) V (x) - psi (x) (-s (x), 1) dot nabla_Q G_d^("per") (P, Q) chevron.r_(z' = eta (x)) + "const". $

  *Separated sign below the lowest trough.* Because $Z < min eta$, we have $Z - eta (x) < 0$ uniformly for all $x in bb(T)_L$, so $abs(Z - eta (x)) = eta (x) - Z$ without sign changes, and likewise for the reflected target $-2 d - Z < -d < eta (x)$ we have $abs(-2 d - Z - eta (x)) = eta (x) + 2 d + Z$. Consequently, for every nonzero mode $k != 0$, the vertical factor separates cleanly:
  $ e^(-K abs(Z - eta)) + e^(-K abs(-2 d - Z - eta)) = e^(-K eta) T_+ (K, Z). $
  At $k = 0$, the linear terms contribute $-(eta - Z) / 2 - (eta + 2 d + Z) / 2 = -eta - d$, which is independent of $Z$ and vanishes upon taking $nabla_P$ (and in deep water $-(eta - Z) / 2$ multiplies $V$ whose mean $chevron.l V chevron.r = 0$ vanishes by @thm-hamiltonian). Evaluating $(-s, 1) dot nabla_Q (e^(-i k dot x - K z'))$ at $z' = eta$ yields $(i k dot s - K) e^(-i k dot x - K eta)$, so the $k$-th modal amplitude of $phi$ is
  $ C_k = 1 / (2 K) chevron.l e^(-i k dot x - K eta) (V + (K - i k dot s) psi) chevron.r. $

  *Gauge-free integration by parts.* Observe the exact horizontal divergence identity
  $ nabla_x dot (i k e^(-i k dot x - K eta) psi) = (K^2 - i K (k dot s)) e^(-i k dot x - K eta) psi + i (k dot u) e^(-i k dot x - K eta). $
  Taking the periodic cell average eliminates the total divergence on the left-hand side, and dividing by $K$ gives
  $ chevron.l e^(-i k dot x - K eta) (K - i k dot s) psi chevron.r = -chevron.l e^(-i k dot x - K eta) (i k dot u) / K chevron.r, $
  which removes $psi$ completely in favour of $u = nabla psi$ and proves strict gauge invariance. Finally, differentiating $e^(i k dot X) T_+ (K, Z)$ with respect to $X$ and $Z$ gives $i k e^(i k dot X) T_+ (K, Z)$ and $K e^(i k dot X) T_- (K, Z)$, and at $Z = -d$ we have $T_- (K, -d) = e^(-K d) - e^(-K d) = 0$, confirming exact bed impermeability.
]

Attempting to evaluate the separated Fourier sum above the lowest trough ($Z gt.eq.slant min eta$) breaks the sign condition $Z < eta (x)$ and creates exponential amplification $e^(K (Z - min eta))$ of high-wavenumber roundoff; ClamondGrue therefore restricts two-dimensional separated subsurface evaluation strictly to $-d lt.eq.slant Z < min eta$ and raises `DomainError` for queries above the lowest trough.

== Eulerian time derivative, material acceleration, and dynamic pressure

To obtain fluid accelerations and hydrodynamic pressures at interior points without finite-differencing in time, note that the Eulerian time derivative $chi (x, z, t) = phi_t (x, z, t)$ is itself harmonic throughout $Omega_t$ and satisfies $chi_z (x, -d, t) = 0$ on the flat bed. Evaluating the unsteady Bernoulli equation on the free surface gives the exact Dirichlet boundary value of $chi$:
$ chi_"surf" (x, t) = chi (x, eta (x, t), t) = -g eta (x, t) - 1 / 2 (abs(U (x, t))^2 + w (x, t)^2), $ <eq-chi-bc>
where $(U, w)$ are the surface velocities from @eq-trace-vel. Solving the exact same linear periodic Dirichlet–Neumann operator $V_chi = G (eta) chi_"surf"$ on the instantaneous surface $eta$ (retaining the full product band of the quadratic Bernoulli trace on the working grid so no second harmonic is clipped) provides the Neumann boundary trace of $chi$.

Applying @thm-subsurface-1d in one dimension or @thm-subsurface-2d in two dimensions to the boundary pair $(chi_"surf", V_chi)$ yields the interior local Eulerian acceleration $nabla_(x, z) phi_t = (chi_X, chi_Z)$. The scalar potential rate $chi (X, Z)$ carries the exact datum constant $c_chi = chevron.l chi_"surf" - eta V_chi chevron.r$ obtained from Green's identity with $z$:
- In one dimension, for targets away from the surface, Green's identity with the periodic logarithmic kernel $G_"log" (r, z) = -(2 pi)^(-1) log abs(2 sin (alpha (gamma (x) - zeta)))$ plus its bed image yields
  $ chi (X, Z) = c_chi + 1 / (2 pi) integral_0^L (G_"1D" (x, zeta) V_chi (x) - D_"1D" (x, zeta) chi_"surf" (x)) dif x, $
  where $G_"1D"$ and $D_"1D"$ are the periodic single- and double-layer kernels with their flat zero-mode parts removed; near the surface, ClamondGrue constructs the harmonic conjugate streamfunction $tilde(chi)$ satisfying $partial_x tilde(chi) = -V_chi$ and evaluates the holomorphic potential $F_chi = (chi_"surf" - c_chi) + i tilde(chi)$ through the same pole-compensated Cauchy quotient as @thm-subsurface-1d.
- In two dimensions below the trough, $chi (X, Z) = c_chi + sum_(k != 0) e^(i k dot X) C_k^((chi)) T_+ (K, Z)$.

Combining the local acceleration with the convective acceleration formed from the exact interior velocity and its spatial gradient gives the material acceleration
$ a_x = chi_X + U dot nabla_X U + w U_Z, quad a_z = chi_Z + U dot nabla_X w + w w_Z, $ <eq-subsurface-accel>
and the unsteady Bernoulli equation determines the exact interior dynamic pressure (excess over hydrostatic pressure $-rho g Z$, which may be negative beneath troughs):
$ p_d (X, Z, t) = -rho (chi (X, Z, t) + 1 / 2 (abs(U (X, Z, t))^2 + w (X, Z, t)^2)). $ <eq-subsurface-pressure>
On a stationary wave or flat rest state, $p_d$ satisfies the exact free-surface condition $p_d (x, eta) = rho g eta (x)$ to the solver's spatial accuracy.
