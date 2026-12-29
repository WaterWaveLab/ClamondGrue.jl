<!-- Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org) -->

# Reproduce the ClamondGrue manual and figures

Start with the [first tutorial](examples/tut_wave.jl) to check a wave period and the phase of a crest. The [online pages](src/index.md) and the [mathematical manual](manual/manual.typ) share the same example programs, notation, model descriptions, figures and measured errors. The [bibliography](refs.bib) identifies the original equations and algorithms.

## Build the two editions

Run these commands from the package root. Use GNU Make, Julia 1.10 or later and a checkout of [WaterWaveDocs](https://github.com/WaterWaveLab/WaterWaveDocs). Set the environment variable `TOOL` to its absolute directory. The documentation tool specifies the versions of Documenter, Pandoc and Typst in its project file. The versions used here are 1.20.0, 3.7.0.2 and 0.15.1 respectively.

```sh
julia --startup-file=no --project="$TOOL" -e 'using Pkg; Pkg.instantiate()'
julia --startup-file=no --project=. -e '
    using Pkg
    Pkg.Registry.add("General")
    Pkg.Registry.add(Pkg.RegistrySpec(
        url="https://github.com/WaterWaveLab/WaterWaveRegistry.git"))
    Pkg.instantiate()'
make tutorials
make docs
make check
```

Open `docs/build/manual.pdf` or `docs/build/index.html`. Each web page also has a plain Markdown copy. The build runs the examples separately and in reading order. The check compares the pages with their plain-text copies and the shared measurements. The [catalogue](models.json) covers the surface equations, the linear propagator and three explicit deep-water flux approximations. The [coverage program](models.jl) supplies the corresponding public names.

## Regenerate the figures and numbers

The published [drawings](figures/) and [results](numbers.json) are ready to use. To regenerate them from the [saved measurements](data/), run the following command with Python, NumPy and Matplotlib. The tested versions of NumPy and Matplotlib are 2.5.5 and 3.10.7. The drawings use Linux Libertine O with a STIX fallback. The [plotting style](plots/style.py) contains the complete palette and converts all labels to paths.

```sh
python3 -B docs/plots/draw.py
```

The script uses only the local CSV files. The first line of each file is a comment beginning with `#` and the second line gives the column names. Retain the source precision when recomputing the summaries. The reported profile errors are maximum absolute differences divided by the maximum absolute reference value. Centre the potential before comparing it and leave the wave phase unchanged. The flux errors in the harmonic tests are absolute. The calculations use dimensionless variables with unit gravity. The symbol `P` denotes the period of the reference wave.

## Reproduce the tutorial sequences

Run `make figures` to draw the saved measurements and recompute the tutorial figures. The [trajectory program](plots/trajectories.jl) reads the worked examples and writes intermediate tables in `docs/data/frames/`. The [tutorial plots](plots/tutorials.py) use the same samples in each GIF and its printable SVG. The renderer also needs Pillow and uses gifsicle for compression when available. It imports `house_style.py` from the installed WaveTimeSteppers library. Set `HOUSE_STYLE` to the folder containing that module to use a local copy.

## Read the measurements

**Steady waves.** The [profile](data/geometry.csv) gives one period of the finite-depth wave on 256 equally spaced points. The drawing marks a subset of those points to illustrate padding. The [steady cases](data/stokes.csv) use the conformal method of [Clamond and Dutykh](https://doi.org/10.1017/jfm.2018.208). The first four error columns of the Stokes table compare the [explicit approximations](data/explicit.csv) of [Clamond and Grue](https://doi.org/10.1017/S0022112001006000) and the full flux at 128 nodes, summing all periodic images. The full solve uses a relative defect tolerance of `10⁻¹³`. The explicit formulas require deep water. The last column reports the [one-period elevation error](data/period.csv) on 64 nodes. These runs use adaptive Lawson Cash–Karp steps starting at `P/32` with ceiling `P/8`, relative tolerance `10⁻⁷` and flux tolerance `10⁻¹²`. The energy column records the signed relative change.

**Steep-wave return.** The [trajectory](data/return.csv) follows the wave of steepness `kH/2 = 0.2985` on 64 nodes. The short comparison uses 128 steps per period. The padded run lost accuracy by period 14 and its flux iteration failed during period 17. Both extended-trace runs completed 1,000 periods each way. The headline turn and return errors use 256 steps per period. The column `interval` counts periods travelled and `period` decreases after reversal.

**Crossing waves.** The [snapshots](data/crossing.csv) sample a four-component sea on a common 48 by 48 grid at quarter periods. The simulation used 24 native nodes per direction and a depth of 0.8. The [profile differences](data/crossing_errors.csv) compare the two-pair rule at quarter-domain half-widths with an independent high-order surface expansion following [West and colleagues](https://doi.org/10.1029/JC092iC11p11803) and [Craig and Sulem](https://doi.org/10.1006/jcph.1993.1164). The one-period statistic takes the largest error over both fields and all four output times. The ten-period row measures the endpoint alone. The [square-domain run](data/square.csv) restricts the motion to straight crests with a one-wavelength repeat. Multiply `phase_turns` by 360 to obtain degrees at reversal.

**Quadrature.** The [window study](data/window.csv) holds the native grid at 32 by 32 and varies the half-width as a fraction of each period. The [crossed harmonics](data/plane.csv) and [oblique harmonics](data/quadrature.csv) test grid refinement. The staggered rule follows [Fructus and colleagues](https://doi.org/10.1016/j.jcp.2004.11.027). The [bed test](data/bed.csv) compares sampled images with automatic Fourier switching on a 64-node line. The [timings](data/cost.csv) give five interleaved single-threaded trials per configuration. Their median in milliseconds describes the measured machine.

**Cancellation and time stepping.** The [conditioning test](data/conditioning.csv) compares 36 plane calculations at a requested defect of `10⁻¹²`. The four displayed cases used all 40 evaluations in ordinary precision. One met the target at the last evaluation. The automatic calculation widens only selected convolutions. The [work curves](data/work.csv) show fixed steps over 2.25 periods of a wave and two carrier periods of a packet. The [stage table](data/travelling.csv) selects the fewest evaluations among successful fixed and adaptive runs that meet `10⁻⁶` in both fields for the travelling wave. The methods use the integrating factor of [Lawson](https://doi.org/10.1137/0704033) and the embedded pairs of [Dormand and Prince](https://doi.org/10.1016/0771-050X%2880%2990013-3) and [Cash and Karp](https://doi.org/10.1145/79505.79507).
