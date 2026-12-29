// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Governing equations, conventions, and first wave <sec-surface>

To simulate nonlinear surface gravity waves without asymptotic steepness or bandwidth approximations, we cast the free-boundary Euler equations strictly on the moving free surface in canonical variables. This chapter states the physical equations, proves their Hamiltonian structure, conserved integrals, and exact invariance under mean-depth shifting, fixes the discrete Fourier conventions and shared ecosystem interface, and runs a first verified wave.

== Surface formulation and kinematic relations

Consider an incompressible, inviscid, irrotational fluid of constant density $rho > 0$ under uniform downward gravitational acceleration $g > 0$, occupying the periodic domain
$ Omega_t = { (x, z) in bb(T)_L times bb(R) : -d < z < eta (x, t) }. $
Here $bb(T)_L$ denotes either the one-dimensional periodic interval $[0, L)$ or the two-dimensional rectangular torus $[0, L_1) times [0, L_2)$, and the vertical coordinate $z$ points upward with still water at $z = 0$. The flat impermeable bed sits at $z = -d$ (with $d = infinity$ in deep water), and the smooth single-valued free surface $z = eta (x, t)$ maintains positive fluid clearance $d + eta (x, t) > 0$ everywhere. Zero atmospheric pressure forcing and zero surface tension are assumed throughout.

#drawing("geometry", caption: [Periodic fluid domain showing the upward vertical coordinate, flat impermeable bed at depth $d$, free surface elevation $eta$, full Laplacian $nabla^2 phi = Delta phi + phi_(z z) = 0$, and an independent finite-depth Stokes wave sampled on native nodes together with the interleaved working (interpolated) nodes added by double padding.]) <fig-geometry>

Inside $Omega_t$, the velocity potential $phi (x, z, t)$ satisfies Laplace's equation $Delta phi + phi_(z z) = 0$, where $nabla$ and $Delta$ act solely on the horizontal coordinates $x$ (so the full Laplacian marked $nabla^2 phi = 0$ in @fig-geometry equals $Delta phi + phi_(z z)$). At the impermeable bed, the vertical velocity vanishes: $phi_z (x, -d, t) = 0$ when $d < infinity$, or $abs(nabla_(x, z) phi) -> 0$ as $z -> -infinity$ in deep water. Following the canonical surface formulation of #cite(<Zakharov1968>, supplement: [pp. 190–191, Eqs. (1.1)–(1.7)]), the formulation of #cite(<Craig1993>, supplement: [p. 75, Eqs. (2.5a)–(2.5b)]), and the book of #cite(<Lannes2013>, supplement: [pp. 4–6, Eqs. (1.1)–(1.4)]), define the surface velocity potential trace $psi (x, t) = phi (x, eta (x, t), t)$, the surface slope $s = nabla eta$, the surface potential gradient $u = nabla psi$, and the unnormalised Dirichlet–Neumann vertical flux
$ V (x, t) = phi_z (x, eta (x, t), t) - s (x, t) dot nabla phi (x, eta (x, t), t) = G (eta) psi. $ <eq-flux>

Let $U = nabla phi (x, eta, t)$ and $w = phi_z (x, eta, t)$ denote the horizontal and vertical components of the fluid velocity evaluated on the free surface. Differentiating the trace identity $psi (x, t) = phi (x, eta (x, t), t)$ horizontally by the chain rule yields $u = U + w s$. Combining $u = U + w s$ with the flux definition $V = w - s dot U$ eliminates $U = u - w s$ to give $V = w - s dot (u - w s) = (1 + abs(s)^2) w - s dot u$. Solving for $w$ and substituting back into $U$ recovers the exact surface velocity vector algebraically from $(s, u, V)$:
$ w = (V + s dot u) / (1 + abs(s)^2), quad U = u - w s. $ <eq-trace-vel>

On the free surface, the kinematic condition requires fluid particles on the surface to remain on the surface, giving
$ eta_t = V. $ <eq-kinematic>
Differentiating the trace $psi (x, t) = phi (x, eta (x, t), t)$ in time gives $psi_t = phi_t + w eta_t = phi_t + w V$. Substituting $phi_t = -g eta - (abs(U)^2 + w^2) / 2$ from the unsteady Bernoulli equation and noting that
$ abs(U)^2 + w^2 - 2 w V = abs(u - w s)^2 + w^2 - 2 w (w - s dot (u - w s)) = abs(u)^2 - w^2 (1 + abs(s)^2) $
produces the exact dynamic surface evolution relation
$ psi_t = -g eta - 1 / 2 abs(u)^2 + (V + s dot u)^2 / (2 (1 + abs(s)^2)). $ <eq-dynamic>

To verify the algebraic simplification above line by line, expand $abs(u - w s)^2 = abs(u)^2 - 2 w (s dot u) + w^2 abs(s)^2$, substitute $V = w (1 + abs(s)^2) - s dot u$ into $-2 w V = -2 w^2 (1 + abs(s)^2) + 2 w (s dot u)$, and add $+w^2$: the cross terms $plus.minus 2 w (s dot u)$ cancel identically and the $w^2$ terms collect to $w^2 (abs(s)^2 + 1 - 2 - 2 abs(s)^2) = -w^2 (1 + abs(s)^2)$. Substituting $w = (V + s dot u) / (1 + abs(s)^2)$ yields $-w^2 (1 + abs(s)^2) = -(V + s dot u)^2 / (1 + abs(s)^2)$, and dividing by $-2$ gives @eq-dynamic.

== Hamiltonian structure, conserved invariants, and mean-depth shifting

The periodic pure-gravity system preserves three fundamental integrals: excess volume, horizontal impulse, and total mechanical energy. Let angle brackets denote the periodic cell average $chevron.l f chevron.r = abs(bb(T)_L)^(-1) integral_(bb(T)_L) f (x) dif x$.

#theorem[Let $(eta, psi)$ be a smooth periodic solution of @eq-kinematic and @eq-dynamic with positive fluid clearance $d + eta > 0$. Define the cell-averaged potential energy $cal(V) = (g / 2) chevron.l eta^2 chevron.r$, kinetic energy $cal(K) = (1 / 2) chevron.l psi V chevron.r$, total energy $cal(H) = cal(K) + cal(V)$, excess volume $cal(M) = chevron.l eta chevron.r$, and horizontal impulse $cal(I) = -chevron.l psi nabla eta chevron.r = chevron.l eta nabla psi chevron.r$. Then the Dirichlet–Neumann operator $G (eta)$ is symmetric and positive semidefinite with kernel consisting of constant potentials, the mean flux vanishes identically ($chevron.l V chevron.r = 0$), and the three integrals satisfy
$ (dif cal(M)) / (dif t) = 0, quad (dif cal(I)) / (dif t) = 0, quad (dif cal(H)) / (dif t) = 0. $ <eq-invariants>
Furthermore, adding any spatially uniform constant $c (t)$ to $psi$ leaves $V$, $U$, $w$, $cal(K)$, and $cal(I)$ invariant.] <thm-hamiltonian>

#proof[
  *Symmetry and zero mean flux.* Let $phi_1$ and $phi_2$ be harmonic in $Omega_t$ with zero normal flux on the flat bed (or vanishing gradient as $z -> -infinity$) and surface traces $psi_1$ and $psi_2$. By Green's first identity on $Omega_t$, the horizontal periodic boundaries cancel in pairs and the impermeable bed contributes zero, leaving
  $ integral_(bb(T)_L) psi_1 G (eta) psi_2 dif x = integral_(Omega_t) (nabla phi_1 dot nabla phi_2 + phi_(1, z) phi_(2, z)) dif x dif z. $
  The right-hand side is symmetric in $(psi_1, psi_2)$ and non-negative when $psi_1 = psi_2$, vanishing if and only if $nabla_(x, z) phi_1 equiv 0$, that is, when $psi_1$ is constant. Setting $psi_1 equiv 1$ gives $G (eta) 1 = 0$ and by symmetry $integral_(bb(T)_L) G (eta) psi_2 dif x = integral_(bb(T)_L) psi_2 G (eta) 1 dif x = 0$, hence $chevron.l V chevron.r = 0$.

  *Volume and gauge invariance.* Integrating @eq-kinematic over $bb(T)_L$ gives $(dif cal(M)) / (dif t) = chevron.l V chevron.r = 0$. Because $G (eta) 1 = 0$ and $nabla (psi + c) = nabla psi$, shifting $psi$ by a constant $c$ leaves $V$, $u$, $U$, and $w$ unchanged; moreover $chevron.l (psi + c) V chevron.r = chevron.l psi V chevron.r + c chevron.l V chevron.r = chevron.l psi V chevron.r$ and $-chevron.l (psi + c) nabla eta chevron.r = -chevron.l psi nabla eta chevron.r - c chevron.l nabla eta chevron.r = -chevron.l psi nabla eta chevron.r$ by periodicity of $eta$.

  *Energy variation and conservation.* Following #cite(<Zakharov1968>, supplement: [p. 190, Eqs. (1.4)–(1.6)]) and #cite(<Craig1993>, supplement: [p. 75]), the first variation of $cal(K) = (1 / 2) abs(bb(T)_L)^(-1) integral_(Omega_t) abs(nabla_(x, z) phi)^2 dif x dif z$ under independent periodic variations $delta eta$ and $delta psi$ is computed by Reynolds transport on the moving upper boundary $z = eta$:
  $ delta cal(K) = chevron.l V delta psi chevron.r + chevron.l (1 / 2 abs(nabla phi)^2 + 1 / 2 phi_z^2 - w V) delta eta chevron.r. $
  Substituting the algebraic identity $abs(U)^2 + w^2 - 2 w V = abs(u)^2 - (V + s dot u)^2 / (1 + abs(s)^2)$ established below @eq-dynamic yields the functional derivatives
  $ (delta cal(H)) / (delta psi) = V = eta_t, quad (delta cal(H)) / (delta eta) = g eta + 1 / 2 abs(u)^2 - (V + s dot u)^2 / (2 (1 + abs(s)^2)) = -psi_t. $
  Therefore the time derivative of $cal(H)$ vanishes identically:
  $ (dif cal(H)) / (dif t) = chevron.l (delta cal(H)) / (delta eta) eta_t + (delta cal(H)) / (delta psi) psi_t chevron.r = chevron.l (-psi_t) eta_t + eta_t psi_t chevron.r = 0. $

  *Horizontal impulse conservation.* Periodic integration by parts gives $-chevron.l psi nabla eta chevron.r = chevron.l eta nabla psi chevron.r$. Because the Hamiltonian $cal(H) [eta, psi]$ is invariant under arbitrary horizontal translations $x mapsto x + a$ over a flat bed, differentiating $cal(H) [eta (dot + a), psi (dot + a)]$ at $a = 0$ gives the Noether identity
  $ 0 = chevron.l (delta cal(H)) / (delta eta) nabla eta + (delta cal(H)) / (delta psi) nabla psi chevron.r = chevron.l -psi_t nabla eta + eta_t nabla psi chevron.r. $
  Differentiating $cal(I) = -chevron.l psi nabla eta chevron.r$ in time and integrating the second term by parts over the periodic torus yields
  $ (dif cal(I)) / (dif t) = -chevron.l psi_t nabla eta + psi nabla eta_t chevron.r = chevron.l -psi_t nabla eta + eta_t nabla psi chevron.r = 0, $
  completing the proof.
]

A subtle numerical pitfall occurs in finite depth whenever the initial surface carries a large negative mean elevation $b = chevron.l eta chevron.r$ so that the effective depth $d_"eff" = d + b$ is much smaller than the nominal bed depth $d$. Expanding the boundary integral operator around $z = 0$ forces the nonlinear iteration to bridge the large offset $b$ perturbatively and can fail to converge even on a flat surface $eta equiv b$. Shifting the vertical origin to the instantaneous mean level resolves this exactly.

#theorem[Let $d < infinity$ and suppose $eta (x) = b + eta_0 (x)$ where $b = chevron.l eta chevron.r$ is constant and $d_"eff" = d + b > 0$, so that $chevron.l eta_0 chevron.r = 0$ and $d_"eff" + eta_0 (x) = d + eta (x) > 0$. Define the vertically shifted coordinate $macron(z) = z - b$ and let $K$ denote the Fourier multiplier with symbol $abs(k)$. Then the Dirichlet–Neumann operator satisfies the exact identity
$ G_d (b + eta_0) psi = G_(d_"eff") (eta_0) psi. $
In particular, on any shifted wet flat surface $eta equiv b$ with $d + b > 0$, the exact flux is $G_(d_"eff") (0) psi = K tanh (K d_"eff") psi$ with zero nonlinear correction, while the laboratory dynamic relation @eq-dynamic keeps the unshifted gravity term $-g eta = -g b - g eta_0$.] <thm-shifted-mean>

#proof[
  Let $phi (x, z)$ solve Laplace's equation on $-d < z < b + eta_0 (x)$ with $phi (x, b + eta_0 (x)) = psi (x)$ and $phi_z (x, -d) = 0$. Define the shifted potential $tilde(phi) (x, macron(z)) = phi (x, macron(z) + b)$ on the domain $-d_"eff" < macron(z) < eta_0 (x)$. Because translation by the constant $b$ commutes with both horizontal and vertical partial derivatives, $tilde(phi)$ satisfies $Delta tilde(phi) + tilde(phi)_(macron(z) macron(z)) = 0$ inside the shifted domain, $tilde(phi)_(macron(z)) (x, -d_"eff") = phi_z (x, -d) = 0$ on the shifted bed, and $tilde(phi) (x, eta_0 (x)) = phi (x, b + eta_0 (x)) = psi (x)$ on the shifted surface. Since $nabla eta = nabla eta_0$, evaluating the normal flux on the shifted surface gives
  $ G_(d_"eff") (eta_0) psi = tilde(phi)_(macron(z)) (x, eta_0) - nabla eta_0 dot nabla tilde(phi) (x, eta_0) = phi_z (x, b + eta_0) - nabla eta dot nabla phi (x, b + eta_0) = G_d (b + eta_0) psi. $
  When $eta_0 equiv 0$, separation of variables on the flat strip $-d_"eff" < macron(z) < 0$ gives the unique periodic harmonic extension of $hat(psi)_k e^(i k dot x)$ as $hat(psi)_k (cosh (K (macron(z) + d_"eff")) / cosh (K d_"eff")) e^(i k dot x)$, whose vertical derivative at $macron(z) = 0$ is $K tanh (K d_"eff") hat(psi)_k e^(i k dot x)$. Finally, because $b$ is independent of $t$ by @thm-hamiltonian, shifting the vertical datum inside the spatial flux operator leaves the laboratory Bernoulli gravity potential $g eta$ in @eq-dynamic untouched, so the constant elevation shift $b$ produces the exact uniform potential drift $-g b t$ on the zero mode.
]

== Discrete Fourier conventions, retained band, and shared interface <sec-conventions>

For an even native grid size $N$ in one dimension (or $(N_1, N_2)$ in two dimensions) and integer padding factor $p gt.eq.slant 1$ (default $p = 2$), ClamondGrue builds a working grid of $M = p N$ (or $M_1 times M_2$ with total count $M = M_1 M_2$) uniformly spaced points. Fields transform via the unnormalised negative-exponent discrete Fourier transform of @Frigo2005:
$ hat(f)_j = sum_(m = 0)^(M - 1) f (x_m) e^(-i k_j dot x_m), quad f (x_m) = 1 / M sum_j hat(f)_j e^(i k_j dot x_m). $

On every axis, the retained spectral band keeps strictly the modes satisfying $abs(j_alpha) lt.eq.slant N_alpha / 2 - 1$, discarding both the native Nyquist mode $plus.minus N_alpha / 2$ and every padded frequency above it. Dropping the unmatched Nyquist line ensures that spectral differentiation $i k_j$ maps real periodic signals to real periodic signals without losing skew-symmetry. Two practical consequences follow: first, a pure Nyquist signal $(-1)^m$ on $N$ native nodes projects identically to zero; second, by Parseval's identity $sum_j abs(hat(f)_j)^2 = M sum_m abs(f (x_m))^2 = M^2 "RMS"(f)^2$, the unnormalised spectral $ell_2$ norm equals $M$ times the physical root-mean-square norm (and not $sqrt(M)$). For a retained cutoff $b_alpha = N_alpha / 2 - 1$, any polynomial product of degree $r$ is free of aliasing on axis $alpha$ whenever $(r + 1) b_alpha < M_alpha$; default double padding ($p = 2$) therefore dealiases all quadratic and cubic products of retained fields cleanly, while higher-order rational or sevenfold products still require independent resolution checks.

ClamondGrue exposes both a lightweight #name("Grid") constructor (passing solver options per call) and #name("ClamondGrueProblem") (which wraps a `WaterWaveBase.PeriodicBoxDomain` or #name("Grid") together with reusable default options). Both satisfy the shared `WaterWaveBase` interface. Note the consistent unit convention: the native helper #name("invariants") reports cell averages at unit density (`volume`, `momentum`, `energy`), whereas the `WaterWaveBase` verbs multiply by fluid density $rho$ and periodic cell measure $abs(bb(T)_L)$ (`volume` gives total fluid volume $abs(bb(T)_L) (d + chevron.l eta chevron.r)$, `excess_volume` gives integrated displacement $abs(bb(T)_L) chevron.l eta chevron.r$, `momentum` gives a scalar on a line or a 2-tuple on a plane, and `conserved_quantities` returns the conserved integrals `volume` at finite depth, `excess_volume`, `momentum`, and `energy`).

#figure(placement: none, {
  set text(size: 9pt)
  set par(justify: false)
  table(columns: (1.0fr, 1.3fr, 1.3fr), align: left,
    table.header([*Feature*], [*`Grid` (stateless)*], [*`ClamondGrueProblem` (configured)*]),
    [Construction], [`Grid(n; length, depth, g, density, pad)`], [`ClamondGrueProblem(box; kernel, tol, ...)`],
    [Option handling], [Pass `kernel`, `tol`, `quadrature`, `projection` per call], [Stored once; overridable per call],
    [Time integration], [`advance`, `timestep`, or `evolve!`], [`advance`, `timestep`, `evolve!`, `TimeStepper`],
    [Subsurface flow], [`subsurface_velocity`, `subsurface_kinematics`], [`subsurface_velocity`, `subsurface_kinematics`],
    [Invariants], [`invariants` (cell means, $rho = 1$)], [`conserved_quantities`, `energy`, `momentum` (SI)],
  )
}, caption: [Comparison between stateless `Grid` and configured `ClamondGrueProblem` objects. Both accept every native function and every `WaterWaveBase` verb.]) <tab-grid-vs-problem>

#notation()

== A first verified calculation <sec-first-run>

The program below creates a unit-depth periodic channel via `WaterWaveBase.PeriodicBoxDomain`, wraps it in #name("ClamondGrueProblem") with cached one-dimensional kernels and fixed-point tolerance $10^(-12)$, advances a smooth finite-depth wave for one time unit through `evolve!`, and checks excess volume, total energy, and solver diagnostics. In one dimension, `bed_strategy = :pairs` reports that the reflected flat bed is evaluated by the periodic cotangent pair kernel of @thm-line-bed (switching automatically to `:fourier` in thin layers, while two-dimensional finite-depth runs select `:series` or `:fourier`).

#example("first")
