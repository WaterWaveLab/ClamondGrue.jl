// Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
#import "/WaterWaveDocs/manual.typ": *
#set cite(form: "prose")
#show: manual.with(
  subtitle: "Periodic surface gravity waves on a line and a plane",
  opening: [
    A steep periodic gravity wave can advance cleanly for one period while conserving total energy to eight significant digits, and then lose eleven per cent of its profile accuracy by period fifteen under ordinary sharp Fourier truncation even though energy still agrees to five digits. Extending the surface velocity potential through the shape-derivative coupling of the fluid carries the same wave cleanly through one thousand periods and back to its initial crest.

    #drawing("return", placement: none, width: 99%, caption: [Steep deep-water Stokes wave propagation at steepness $k H / 2 = 0.2985$ on sixty-four native nodes. Sharp double-padded truncation reaches relative elevation error #number("steepPadded14") at period fourteen and #number("steepPadded15") at period fifteen, whereas the extended potential trace holds the fifteen-period error at #number("steepGood15"), reaches #number("steepGood1000Turn") after one thousand periods forward, passes through a phase-error zero-crossing cusp near period 1,430 on reversal, and returns within #number("steepGood1000Return").]) <fig-return>

    ClamondGrue solves the exact periodic nonlinear gravity-wave equations in one and two horizontal dimensions across infinitely deep and flat finite-depth water in arbitrary floating-point precision, pairing fast Fourier-accelerated boundary integral operators with interior velocity and dynamic pressure reconstruction and quantitative diagnostics that separate spatial quadrature, spectral cutoff, cancellation, and time-stepping errors.
  ],
  guide: [
    #set text(size: 9.8pt)
    #v(1mm)
    *Four starting points.* Start with @sec-surface for equations, conventions, and a first wave; read @sec-line, @sec-plane, @sec-subsurface, and @sec-time for boundary integrals, interior flow, and time integration; work through four exercises in @sec-tutorials; or inspect @sec-evidence and @sec-models. The #link("https://waterwavelab.org/docs/ClamondGrue/")[web pages] give searchable reference pages and runnable examples.

    *Install in Julia 1.10 or later.* Add General and WaterWaveRegistry once (`Pkg.Registry.add("General")`; `Pkg.Registry.add(Pkg.RegistrySpec(url = "https://github.com/WaterWaveLab/WaterWaveRegistry.git"))`), then run `Pkg.add(["ClamondGrue", "WaterWaveBase"])` (adding `"WaveTimeSteppers"` and `"DoubleFloats"` for Tutorials 2 and 4).
  ],
)
#include "surface.typ"
#include "line.typ"
#include "plane.typ"
#include "subsurface.typ"
#include "time.typ"
#include "evidence.typ"
#include "tutorials.typ"
#pagebreak(weak: true)
#include "models.typ"
#pagebreak()
= Public names and sources <sec-names>
#reference()
#heading(level: 2, numbering: none, outlined: false)[Sources]
#bibliography("/refs.bib", style: "/WaterWaveDocs/references.csl", title: none)
