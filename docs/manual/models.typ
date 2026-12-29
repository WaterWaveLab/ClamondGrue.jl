// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *

= Which equation is it? <sec-models>

ClamondGrue covers three model entries: the full periodic pure-gravity surface water-wave equations in one and two horizontal dimensions, the exact flat-surface linear gravity propagator including zero-mode potential drift, and the three explicit deep-water one-dimensional surface-flux approximations. Angle brackets denote periodic cell averages, $d$ denotes the flat bed depth ($d = infinity$ in deep water), and zero surface tension and zero atmospheric pressure forcing hold throughout.

#models()

#model("surface")

The complete derivation of @eq-kinematic and @eq-dynamic, their Hamiltonian structure, conserved volume, impulse, and energy, gauge invariance, and shifted mean-depth invariance stand in @sec-surface. Exact one- and two-dimensional periodic boundary integral solvers are proved in @sec-line and @sec-plane, and interior velocity, material acceleration, and dynamic pressure reconstruction appear in @sec-subsurface.

#model("small")

The exact matrix exponential $e^(t L_k)$ on both dispersive nonzero modes ($omega_k = sqrt(g K tanh (K d))$) and the nilpotent zero-wavenumber Jordan block ($hat(psi)_0 (t) = hat(psi)_0 (0) - g t hat(eta)_0 (0)$) is proved in @thm-linear-prop and tested interactively in @sec-tut-wave.

#model("clamond-grue-explicit")

The three non-iterative deep-water formulas (:quadratic, :cubic, and :quartic) of @Clamond2001 (p. 341, Eqs. (3.1)–(3.3)) appear in @eq-line-explicit and are benchmarked against steady deep Stokes waves in @tab-stokes.

== Exact tests and independent checks <sec-models-tests>

Every harmonic velocity potential $phi (x, z) = c + sum_k A_k cos (k dot x + theta_k) F_K (z)$, with $F_K (z) = e^(K z)$ in deep water or $cosh (K (z + d)) / cosh (K d)$ at finite depth, satisfies Laplace's equation and bed impermeability identically. Evaluating $psi (x) = phi (x, eta (x))$ and $V (x) = phi_z (x, eta (x)) - nabla eta (x) dot nabla phi (x, eta (x))$ on any smooth periodic graph $eta (x)$ provides an exact instantaneous test of the Dirichlet–Neumann operator and interior velocity formulas in arbitrary precision. For full nonlinear evolution, steady travelling Stokes profiles from @Clamond2018b verify one-dimensional propagation over up to one thousand periods (@sec-evidence-stokes), while four-component crossing seas compared against independent high-order surface expansions verify two-dimensional evolution without phase alignment (@sec-evidence-crossing).
