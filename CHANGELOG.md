<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Changelog

## Version 0.1.0

The first release follows periodic gravity waves on a line or a horizontal plane, over a flat bed or in deep water. The solver evolves the surface elevation and potential. It recovers the normal flux from a boundary integral equation and can also evaluate three explicit approximations on a deep-water line.

The time integrators propagate the linear waves exactly between nonlinear stages. Users can monitor residuals, spectral tails, energy and horizontal impulse, compare projections on steep waves and refine the quadrature for crossing seas.

The [manual](https://waterwavelab.org/docs/ClamondGrue/manual.pdf) gives the equations, sources and numerical comparisons. The tutorials and the [figure data](docs/README.md) let readers check the calculations.
