# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Rebuild the nine drawings and the shared numerical results from the saved CSVs."""
import csv
import json
from statistics import median

import numpy as np
import style as hs
from matplotlib.lines import Line2D
from matplotlib.patches import Circle, Rectangle
from style import DOCS, plt

DESCRIPTIONS = {
    "geometry": "A finite-depth Stokes wave above a horizontal bed. Circles show 32 native nodes and dots show 32 additional working nodes.",
    "stencil": "A quarter-cell window selects 48 of 192 sources around a displaced target. The dashed circle is the subtraction disk. The enlargement shows the half-mesh offsets.",
    "return": "The padded projection exceeds eleven per cent elevation error after fifteen periods. The extended trace completes a thousand periods forward and a thousand backward.",
    "crossing": "Five views of four crossing waves at depth 0.8, separated by a quarter period. Wine marks troughs and navy marks crests on one elevation scale.",
    "window": "Absolute flux error versus integration half-width for oblique and crossed harmonics. Two Fourier pairs reach the lowest error at full width.",
    "work": "Relative profile error versus rate evaluations for three Lawson integrators on a travelling Stokes wave and a wave packet.",
    "conditioning": "Selective double-double convolutions restore convergence in four steep cases. A separate comparison shows the remaining error in the flux.",
    "plane": "Crossed harmonic flux errors and differences against an independent high-order spectral reference after grid refinement on a plane.",
    "quadrature": "Angular subtraction improves the oblique flux. Switching to a Fourier bed representation controls the thin-layer error down to relative depth 0.001.",
}
METHODS = {"rk4": "RK4", "dp6": "DP6M", "ck": "Cash–Karp",
           "lawson4": "Lawson RK4", "lawson_dp6": "Lawson DP6M", "lawson_ck": "Lawson Cash–Karp"}


def data(name):
    with (DOCS / "data" / (name + ".csv")).open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(line for line in stream if not line.startswith("#")))


def sci(x):
    # WaterWaveDocs preserves these significant digits in both publication formats.
    return format(float(x), ".2e")


def worst(rows):
    return max(max(float(r["eta"]), float(r["psi"])) for r in rows)


def crossing_error(depth, n, steps, periods=1):
    # One period uses all four observations. The long test compares only its endpoint.
    sample = [r for r in data("crossing_errors") if r["depth"] == depth and int(r["n"]) == n
              and int(r["steps"]) == steps and (int(r["quarter"]) <= 4 if periods == 1 else
                                               int(r["quarter"]) == 4 * periods)]
    assert len(sample) == (4 if periods == 1 else 1)
    return worst(sample)


def difficult():
    rows = data("conditioning")
    assert len(rows) == 36 and sum(r["extended"] == "true" for r in rows) == 8
    assert all(float(r["defect"]) <= 1e-12 for r in rows)
    cases = [r for r in rows if int(r["calls64"]) == 40]
    assert len(cases) == 4 and sum(float(r["defect64"]) > 1e-12 for r in cases) == 3
    return cases


def numbers():
    result = {}

    def scalar(name, x, digits=None):
        result[name] = {"value": sci(x) if digits is None else x,
                        "digits": 3 if digits is None else digits}

    def table(name, header, digits, rows):
        assert rows and all(len(r) == len(header) == len(digits) for r in rows)
        result[name] = {"header": header, "digits": digits, "rows": rows}

    periods = {r["wave"]: r for r in data("period")}
    period = periods["finite"]
    for field in ("eta", "psi", "energy"):
        scalar("period" + field.title(), period[field])
    scalar("periodStages", int(period["stages"]), 0)
    trips = {(r["projection"], int(r["steps"]), int(r["interval"])): r["eta"] for r in data("return")}
    assert len(trips) == 4016
    scalar("steepPadded14", trips["padded", 128, 14])
    scalar("steepPadded15", trips["padded", 128, 15])
    scalar("steepGood15", trips["good", 128, 15])
    for point, interval in [("Turn", 1000), ("Return", 2000)]:
        scalar("steepGood1000" + point, trips["good", 256, interval])

    for n in (24, 32):
        for depth, tag in [("Inf", "Deep"), ("0.8", "Fin")]:
            scalar(f"crossing{n}{tag}1P", crossing_error(depth, n, 64))
    scalar("crossing24Fin10P", crossing_error("0.8", 24, 64, 10))
    for r in data("square"):
        if r["interval"] == "1000":
            scalar("square" + r["rule"].title(), 360 * float(r["phase_turns"]), 2)

    explicit = {(r["wave"], r["formula"]): sci(r["flux_rel"]) for r in data("explicit")}
    rows = []
    for r in sorted(data("stokes"), key=lambda r: (float(r["depth"]), float(r["steepness"]))):
        errors = [explicit.get((r["wave"], method), "N/A") for method in ("quadratic", "cubic", "quartic")]
        rows.append(["∞" if r["depth"] == "Inf" else r["depth"], r["steepness"], *errors,
                     sci(r["flux_error"]), sci(periods[r["wave"]]["eta"])])
    table("stokesTable", ["kd", "kH/2", "Quadratic", "Cubic", "Almost quartic", "Full", "Elevation at P"], [0]*7, rows)

    rows = []
    for n, steps, periods in [(16, 64, 1), (24, 64, 1), (32, 64, 1), (24, 128, 1), (32, 128, 1), (24, 64, 10)]:
        rows.append([f"{n} × {n}", steps, "Four quarters" if periods == 1 else "At 10 P",
                     *[sci(crossing_error(d, n, steps, periods)) for d in ("Inf", "0.8")]])
    table("crossingTable", ["Grid", "Steps per P", "Samples", "Deep water", "Depth 0.8"], [0]*5, rows)

    rows = []
    for depth in ("Inf", "0.8"):
        for method, width in [("staggered", "1.0"), ("expanded", "1.0"), ("expanded", "0.25")]:
            sample = [r for r in data("cost") if (r["h"], r["method"], r["width"]) == (depth, method, width)]
            assert len(sample) == 5 and len({r["absolute"] for r in sample}) == 1
            rows.append(["∞" if depth == "Inf" else depth,
                         "Staggered" if method == "staggered" else "Two pairs",
                         float(width), sci(sample[0]["absolute"]), 1000 * median(float(r["seconds"]) for r in sample)])
    table("quadratureTable", ["Depth", "Rule", "Half-width ratio", "Flux error", "Median (ms)"], [0, 0, 2, 0, 1], rows)

    rows = []
    # Compare the cheapest tested settings meeting the same goal in both profiles.
    for method, label in METHODS.items():
        trials = [r for r in data("travelling") if r["method"] == method and worst([r]) <= 1e-6]
        best = min(trials, key=lambda r: int(r["evals"]))
        control = "Fixed" if float(best["rtol"]) == 0 else best["rtol"]
        rows.append([label, control, int(best["evals"]), sci(best["eta"]), sci(best["psi"])])
    table("workTable", ["Method", "Step or rtol", "Stages", "Elevation", "Potential"], [0]*5, rows)

    rows = [[r["steepness"], r["nx"], r["pairs"], sci(r["defect64"]), int(r["calls"]),
             sci(r["defect"])] for r in difficult()]
    table("precisionTable", ["kH/2", "Nodes", "Pairs", "Float64 defect", "Auto calls", "Auto defect"], [0]*6, rows)

    assert len(result) == 21
    text = json.dumps(result, indent=2, ensure_ascii=False, allow_nan=False) + "\n"
    target = DOCS / "numbers.json"
    if not target.exists() or target.read_text(encoding="utf-8") != text:
        target.write_text(text, encoding="utf-8")


def series(ax, x, y, i, name, **kwargs):
    # Nested symbols still distinguish observations at coincident points.
    size = kwargs.pop("ms", 4)
    ax.plot(x, y, color=hs.SERIES[i], ls=hs.DASHES[i], marker=hs.MARKERS[i],
            ms=size, mfc="white", label=name, **kwargs)


def save(fig, name):
    hs.save(fig, name, DESCRIPTIONS[name])


def geometry():
    z = data("geometry")
    assert len(z) == 256
    x = np.linspace(0, 2 * np.pi, len(z) + 1)
    y = np.array([float(r["eta"]) for r in z + z[:1]])
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.81), layout="constrained")
    ax.set(xlim=(-0.13, 2 * np.pi + 0.13), ylim=(-1.13, 0.39),
           xlabel=r"Horizontal coordinate $kx$", ylabel=r"Height $kz$",
           xticks=[0, np.pi, 2 * np.pi], xticklabels=["0", r"$\pi$", r"$2\pi$"],
           yticks=[-1, -0.5, 0])
    ax.axhline(0, ls=":", color=hs.MIST, lw=0.65)
    ax.plot([0, 2 * np.pi], [-1, -1], color=hs.INK)
    for i in [0, -1]:
        ax.plot([x[i]] * 2, [-1, y[i]], ls="--", color=hs.SLATE)
    ax.plot(x, y, color=hs.NAVY, lw=1.3)
    ax.plot(x[:-1:8], y[:-1:8], "o", ms=3.4, mec=hs.NAVY, mfc="white", label="Native nodes (32)")
    ax.plot(x[4::8], y[4::8], ".", ms=3.5, color=hs.WINE, label="Interpolated nodes (32)")
    ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.27), ncol=2, frameon=False)
    ax.text(np.pi, 0.20, r"Free surface $z=\eta(x,t)$", ha="center", color=hs.NAVY)
    ax.text(np.pi, -0.49, r"Potential flow $\nabla^2\varphi=0$", ha="center")
    ax.text(np.pi, -0.87, r"Impermeable bed $\varphi_z=0$", ha="center")
    for pos in [0.59, 2 * np.pi - 0.59]:
        ax.text(pos, -0.49, "Periodic", ha="center", color=hs.SLATE)
    ax.set_title(r"Finite-depth Stokes wave at $kd=1$ and $kH/2=0.1$", loc="left")
    save(fig, "geometry")


def dimension(ax, start, end, point, name, angle=0):
    ax.annotate("", xy=end, xytext=start, arrowprops={
        "arrowstyle": "<->", "color": hs.SLATE, "lw": 0.7, "shrinkA": 0, "shrinkB": 0, "mutation_scale": 7})
    ax.text(*point, name, ha="center", va="center", rotation=angle)


def stencil():
    fig = plt.figure(figsize=(hs.WIDTH, 3.17), layout="none")
    left = fig.add_axes((0.005, 0.143, 0.545, 0.747))
    right = fig.add_axes((0.58, 0.143, 0.408, 0.747))
    for ax in (left, right):
        ax.set_aspect("equal")
        ax.set_axis_off()
    left.set(xlim=(-9.7, 8.35), ylim=(-7.65, 6.45))
    left.add_patch(Rectangle((-8, -6), 16, 12, ec=hs.SLATE, fc="none", lw=0.75))
    left.add_patch(Rectangle((-4, -3), 8, 6, ec=hs.NAVY, fc=hs.PAPER, lw=1))
    left.add_patch(Circle((0, 0), 3, ec=hs.TEAL, ls="--", lw=1.1, fill=False))
    x, y = np.meshgrid(np.arange(-7.5, 8), np.arange(-5.5, 6))
    inside = (abs(x) < 4) & (abs(y) < 3)
    assert np.count_nonzero(inside) == x.size // 4
    left.plot(x[~inside], y[~inside], ".", color=hs.MIST, ms=2.7)
    left.plot(x[inside], y[inside], "o", ms=2.65, mfc="white", mec=hs.NAVY, mew=0.8)
    left.add_patch(Rectangle((-0.5, -0.5), 1, 1, ec=hs.NAVY, fill=False, lw=0.65, zorder=1.5))
    left.plot(0, 0, "D", color=hs.WINE, ms=3.35)
    dimension(left, (-8, -6.48), (8, -6.48), (0, -7.18), r"$L_1$")
    dimension(left, (-8.48, -6), (-8.48, 6), (-9.13, 0), r"$L_2$", 90)
    right.set(xlim=(-1.35, 1.55), ylim=(-1.53, 1.37))
    right.plot([-1, -1, 1, 1, -1], [-1, 1, 1, -1, -1], color=hs.NAVY, lw=1)
    right.plot([0, 0], [-1, 1], ls=":", color=hs.SLATE, lw=0.65)
    right.plot([-1, 1], [0, 0], ls=":", color=hs.SLATE, lw=0.65)
    right.plot([-1, -1, 1, 1], [-1, 1, -1, 1], "o", ms=5, mfc="white", mec=hs.NAVY)
    right.annotate("", xy=(1, 1), xytext=(0, 0), arrowprops={
        "arrowstyle": "->", "lw": 1, "color": hs.INK, "shrinkA": 4, "shrinkB": 4})
    right.plot(0, 0, "D", color=hs.WINE, ms=4.9)
    right.text(-0.13, -0.11, r"$\mathbf{x}$", color=hs.WINE, ha="right", va="top")
    right.text(1.08, 1.08, r"$\mathbf{x}'$", color=hs.NAVY)
    right.text(0.24, 0.58, r"$\mathbf{r}=R\mathbf{e}$", ha="center", rotation=45)
    dimension(right, (0, -1.14), (1, -1.14), (0.5, -1.345), r"$\Delta x_1/2$")
    dimension(right, (1.14, 0), (1.14, 1), (1.345, 0.5), r"$\Delta x_2/2$", 90)
    for ax, name in ((left, "(a) One periodic cell"), (right, "(b) One mesh cell")):
        ax.set_title(name, loc="left", fontsize=10, pad=3)
    handles = [Line2D([], [], ls="none", marker="o", ms=4, mec=hs.NAVY, mfc="white", label="Local source"),
               Line2D([], [], ls="none", marker="D", ms=4, color=hs.WINE, label="Target"),
               Line2D([], [], color=hs.NAVY, lw=1, label="Window"),
               Line2D([], [], color=hs.TEAL, ls="--", lw=1.1, label=r"Disk of radius $\rho_d$")]
    fig.legend(handles=handles, loc="lower center", bbox_to_anchor=(0.5, 0.002), ncol=4,
               frameon=False, handlelength=1.8, handletextpad=0.5, columnspacing=1.7)
    save(fig, "stencil")


def return_plot():
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.34), layout="constrained")
    rows = data("return")
    padded = [r for r in rows if r["projection"] == "padded"]
    assert len(padded) == 16
    series(a, [int(r["interval"]) for r in padded], [float(r["eta"]) for r in padded],
           1, r"Padded, $P/128$", markevery=[0, 3, 6, 9, 12, 13, 14, 15], ms=5)
    for i, steps in [(0, 128), (2, 256)]:
        run = [r for r in rows if r["projection"] == "good" and int(r["steps"]) == steps]
        t = [int(z["interval"]) for z in run]
        err = [float(z["eta"]) for z in run]
        assert t == list(range(1, 2001))
        label = rf"Extended trace, $P/{steps}$"
        series(a, t[:24], err[:24], i, label, markevery=(1, 3))
        series(b, t, err, i, label, markevery=[0, 199, 399, 599, 799, 999, 1199, 1399, 1599, 1799, 1999])
    a.set(xlabel="Periods", ylabel="Relative elevation error", yscale="log",
          xticks=[0, 6, 12, 18, 24], ylim=(2e-11, 1), yticks=10.0 ** np.arange(-10, 1, 2))
    a.set_title(r"(a) First 24 periods, $kH/2=0.2985$", loc="left")
    b.axvline(1000, color=hs.SLATE, lw=0.9, ls=":", label="Time reversal", zorder=1)
    b.set(xlabel="Periods travelled", ylabel="Relative elevation error", yscale="log",
          ylim=(2e-11, 1e-3), xticks=[0, 500, 1000, 1500, 2000], yticks=10.0 ** np.arange(-10, -2, 2))
    b.set_title("(b) Reversal after 1,000 periods", loc="left")
    for ax in (a, b):
        hs.grid(ax)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.28))
    save(fig, "return")


def crossings():
    z = np.full((5, 48, 48), np.nan)
    for r in data("crossing"):
        z[int(r["quarter"]), int(r["j"]) - 1, int(r["i"]) - 1] = float(r["eta"])
    assert np.isfinite(z).all() and np.max(abs(z)) < 0.06
    f, axes = plt.subplots(1, 5, figsize=(hs.WIDTH, 3.20))
    f.subplots_adjust(left=.09, right=.985, bottom=.367, top=.835, wspace=.24)
    f.suptitle(r"Crossing gravity waves at depth $0.8$ over one period $P$", fontsize=9.8)
    for j, ax in enumerate(axes):
        u = np.pad(z[j], ((0, 1), (0, 1)), mode="wrap")
        # Close the periodic cell and draw filled contours as paths on the actual grid.
        im = ax.contourf(np.linspace(0, 2, 49), np.linspace(0, 3, 49), u,
                         levels=np.linspace(-0.06, 0.06, 33), cmap="cavity_diverging")
        im.set_edgecolor("face")
        im.set_linewidth(0.12)
        ax.set_aspect("equal")
        ax.set(xlim=(0, 2), ylim=(0, 3), xticks=[0, 1, 2], yticks=[0, 1, 2, 3])
        ax.set_title([r"$t=0$", r"$P/4$", r"$P/2$", r"$3P/4$", r"$P$"][j], fontsize=8.8)
        if j:
            ax.tick_params(labelleft=False)
    axes[0].set_ylabel(r"$y/\pi$")
    axes[2].set_xlabel(r"$x/\pi$")
    cb = f.colorbar(im, cax=f.add_axes([.19, .154, .68, .032]),
                    orientation="horizontal", ticks=[-0.06, -0.03, 0, 0.03, 0.06])
    cb.solids.set_edgecolor("face")
    cb.solids.set_linewidth(0.12)
    cb.set_label(r"Elevation $\eta$")
    save(f, "crossing")


def windows():
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(hs.WIDTH, 3.22))
    fig.subplots_adjust(left=0.106, right=0.98, top=0.88, bottom=0.27, wspace=0.13)
    rows = data("window")
    for ax, name, title in zip(axes, ("oblique", "crossed"), ("(a) Oblique field", "(b) Crossed field")):
        for rule, i, label in [("staggered", 1, "Staggered"), ("subtracted", 3, "Subtracted"),
                               ("one", 2, "One Fourier pair"), ("two", 0, "Two Fourier pairs")]:
            vals = [v for v in rows if v["field"] == name and v["rule"] == rule]
            assert len(vals) == 11
            series(ax, [float(v["half_width"]) for v in vals],
                   [float(v["absolute"]) for v in vals], i, label,
                   ms=5.4 if rule == "staggered" else 3.6)
        ax.set(yscale="log", ylim=(1.0e-13, 1.0e-4), yticks=10.0 ** np.arange(-12, -3, 2),
               xlabel=r"Relative half-width $\lambda_i/L_i$", xlim=(0.075, 1.05))
        ax.set_xticks([0.125, 0.25, 0.50, 0.75, 1], ["1/8", "1/4", "1/2", "3/4", "1"])
        ax.set_title(title, loc="left")
        hs.grid(ax)
    axes[0].set_ylabel("Absolute flux error")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=4)
    save(fig, "window")


def work():
    rows = data("work")
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.28))
    fig.subplots_adjust(left=0.112, right=0.98, top=0.89, bottom=0.27, wspace=0.42)
    for ax, wave, title in zip(axes, ("stokes", "packet"),
                               ("(a) Stokes wave, 2.25 periods", "(b) Packet, two carrier periods")):
        for i, method in enumerate(("lawson4", "lawson_dp6", "lawson_ck")):
            trials = [r for r in rows if r["wave"] == wave and r["method"] == method]
            series(ax, [int(r["evaluations"]) for r in trials], [float(r["error"]) for r in trials],
                   i, METHODS[method])
        ax.set(xlabel="Rate evaluations", ylabel="Relative profile error",
               xscale="log", yscale="log", ylim=(5e-13, 5e-3), yticks=10.0 ** np.arange(-12, -2, 2))
        ticks = [100, 300, 1000, 3000] if wave == "stokes" else [150, 300, 600, 1200]
        ax.set_xticks(ticks, labels=ticks)
        hs.grid(ax)
        ax.set_title(title, loc="left")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="lower center", ncol=3)
    save(fig, "work")


def conditioning():
    fig, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.70), layout="constrained")
    rows = difficult()
    controls = {(r["steepness"], r["nx"], r["ny"], r["pad"]): r for r in data("conditioning")
                if r["pairs"] == "0"}
    ref = [controls[(r["steepness"], r["nx"], r["ny"], r["pad"])] for r in rows]
    pos = np.arange(4)
    for ax, first, second, l1, l2 in [
            (a, [float(r["defect64"]) for r in rows], [float(r["defect"]) for r in rows],
             "Float64", "Selective Double64"),
            (b, [float(r["flux_error"]) for r in ref], [float(r["flux_error"]) for r in rows],
             "Subtraction alone", "Pairs with selective precision")]:
        for j, (v, w) in enumerate(zip(first, second)):
            ax.plot([j - 0.08, j + 0.08], [v, w], color=hs.MIST, lw=1, zorder=0)
        for x, y, i, label in [(pos - 0.08, first, 1, l1), (pos + 0.08, second, 0, l2)]:
            ax.plot(x, y, color=hs.SERIES[i], ls="none", marker=hs.MARKERS[i], ms=5,
                    mfc="white", label=label)
        ax.set(yscale="log", xlim=(-0.45, 3.45), xlabel=r"Steepness and ($N_1$, pairs)")
        ax.set_xticks(pos, [r["steepness"] + "\n(" + r["nx"] + ", " + r["pairs"] + ")" for r in rows])
        hs.grid(ax)
    a.set_title("(a) Cases needing 40 calls in Float64", loc="left")
    a.set(ylabel="Relative iteration defect", ylim=(5e-14, 4e-10))
    a.axhline(1e-12, ls=":", lw=1.0, color=hs.SLATE, label="Target defect", zorder=1)
    b.set_title("(b) Error in the normal flux", loc="left")
    b.set(ylabel="Relative flux error", ylim=(4e-6, 5e-3))
    for ax in (a, b):
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.41), borderaxespad=0.0)
    save(fig, "conditioning")


def plane_validation():
    f, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.65), layout="constrained")
    obs = data("plane")
    for q, k, i, label in [
        ("staggered", 1, 1, "Staggered"),
        ("subtracted", 1, 3, "Subtracted"),
        ("expanded", 1, 2, "One Fourier pair"),
        ("expanded", 2, 0, "Two Fourier pairs"),
    ]:
        rows = [z for z in obs if z["quadrature"] == q and int(z["terms"]) == k]
        assert len(rows) == 3
        series(a, [int(z["nx"]) for z in rows], [float(z["flux"]) for z in rows], i, label,
               ms=5.7 if i == 2 else 3.8)
    a.set_title("(a) Crossed harmonics", loc="left")
    a.set(ylabel="Absolute flux error", ylim=(1e-11, 1e-4))
    for h, i, label in [("Inf", 0, "Deep water"), ("0.8", 1, "Depth 0.8")]:
        nodes = [16, 24, 32]
        series(b, nodes, [crossing_error(h, n, 64) for n in nodes], i, label)
    b.set_title("(b) One period of crossing waves", loc="left")
    b.set(ylabel="Relative profile difference", ylim=(1e-10, 1e-3))
    for ax in (a, b):
        ax.set(xticks=[16, 24, 32], xlabel="Nodes in each direction", yscale="log")
        hs.grid(ax)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.29))
    save(f, "plane")


def quadrature():
    f, (a, b) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.17), layout="constrained")
    obs = data("quadrature")
    for i, method, label in [(1, "staggered", "Staggered"), (0, "subtracted", "Subtracted")]:
        v = [z for z in obs if z["quadrature"] == method]
        series(a, [int(z["nx"]) for z in v], [float(z["absolute"]) for z in v], i, label,
               ms=5.8 if i == 1 else 3.8)
    a.set(xlabel="Nodes in each direction", ylabel="Absolute flux error", yscale="log",
          xticks=[8, 12, 16, 24, 32])
    a.set_title("(a) Oblique harmonics, deep water", loc="left")
    obs = data("bed")
    for i, method, label in [(1, "pairs", "Sampled image"), (0, "auto", "Automatic choice")]:
        v = [z for z in obs if z["bed"] == method]
        series(b, [float(z["depth"]) for z in v], [float(z["absolute"]) for z in v], i, label,
               ms=5.8 if i == 1 else 3.8)
    b.set(xlabel=r"Relative depth $kd$", ylabel="Absolute flux error", xscale="log", yscale="log",
          yticks=10.0 ** np.arange(-16, 1, 4))
    b.set_title("(b) Reflected bed image, 64 nodes", loc="left")
    for ax in (a, b):
        hs.grid(ax)
        ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.29))
    save(f, "quadrature")


if __name__ == "__main__":
    geometry()
    stencil()
    return_plot()
    crossings()
    windows()
    work()
    conditioning()
    plane_validation()
    quadrature()
    numbers()
    print("Wrote nine SVG figures, sixteen scalar results and five tables.")
