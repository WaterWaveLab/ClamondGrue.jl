<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## Version 0.1.1

All four worked tutorials (`tutorial-wave`, `tutorial-cutoff`, `tutorial-crossing`, and `tutorial-precision`) now include eight new static SVG illustrations (`channel_start`, `steep_profile`, `cutoff_errors`, `mode_eight`, `sea_directions`, `window_pairs`, `harmonic_graph`, and `bed_velocity`) and four synchronized animations (`channel_crest`, `cutoff_growth`, `crossing_motion`, and `depth_scan`) delivered as looping GIFs on the online pages and paired static multi-panel key-frame SVG montages in the Typst manual.

## Version 0.1.0

The first release follows periodic gravity waves on a line or a horizontal plane, over a flat bed or in deep water. The solver evolves the surface elevation and potential. It recovers the normal flux from a boundary integral equation and can also evaluate three explicit approximations on a deep-water line.

The time integrators propagate the linear waves exactly between nonlinear stages. Users can monitor residuals, spectral tails, energy and horizontal impulse, compare projections on steep waves and refine the quadrature for crossing seas.

The [manual](https://waterwavelab.org/docs/ClamondGrue/manual.pdf) gives the equations, sources and numerical comparisons. The tutorials and the [figure data](docs/README.md) let readers check the calculations.
