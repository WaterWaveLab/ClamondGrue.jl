# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Wave profiles, diagnostic comparisons and synchronized tutorial animations."""
import csv
import numpy as np
from frames import check, curve, data, docs, drawing, encode, fig_to_rgb, hs, movie, plt, stamp


def closed(a):
    return np.r_[a, a[0]]


def wave():
    t, x, eta, psi = data("channel").reshape(-1, 32, 4).transpose(2, 0, 1)
    xx = np.r_[x[0], 20]
    fig, axes = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.35))
    for ax, a, k, name in zip(axes, (eta, psi), (0, 2), ("Elevation (m)", "Potential (m²/s)")):
        ax.axhline(0, color=hs.MIST, lw=.8)
        curve(ax, k, xx, closed(a[0]), None, (1, 2))
        ax.set(xlim=(0, 20), xticks=range(0, 21, 5), ylabel=name, xlabel="Position (m)")
    drawing(fig, "channel_start", "In the 20 m channel the potential peaks five metres to the right of the elevation crest.")

    def surface(ax, j):
        a = closed(eta[j])
        ax.fill_between(xx, -.065, a, color=hs.TEAL, alpha=.15)
        ax.axhline(0, color=hs.SLATE, ls="--", lw=.7)
        curve(ax, 0, xx, a, None, lw=1.6)
        ax.set(xlim=(0, 20), ylim=(-.06, .06), xticks=[0, 10, 20], yticks=[-.05, 0, .05])
    movie("channel_crest", "A right-going cosine travels five metres in a quarter period. The dashed line is the mean surface.",
          range(48), (0, 12, 24), surface, lambda j: f"t = {t[j,0]:.2f} s",
          "Position (m)", "Elevation (m)", title="A wave in 2.5 m of water", periodic=True)

    samples = data("sampling")
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(hs.WIDTH, 2.45), layout="none")
    fig.subplots_adjust(left=.11, right=.97, top=.73, bottom=.24, wspace=.16)
    for n, ax in zip((16, 32), axes):
        _, x, a, b = samples[samples[:, 0] == n].T
        curve(ax, 0, x/np.pi, b, "Stored values", 1)
        ax.plot(x/np.pi, a, marker="s", ms=6.9, mfc="white", mec=hs.WINE, ls="none", zorder=1.9, label="Input samples")
        ax.set(xlim=(-.06, 2.04), ylim=(-1.2, 1.2), xticks=[0, 1, 2], yticks=[-1, 0, 1], xlabel="$x/π$")
        ax.set_title(f"{n} native nodes")
    axes[0].set_ylabel("Mode eight")
    fig.legend(*axes[0].get_legend_handles_labels(), loc="upper center", ncol=2)
    drawing(fig, "mode_eight", "The alternating input vanishes on sixteen nodes. On thirty-two nodes the stored samples coincide with the input.")


def cutoff():
    time, _, ref, padded, good = data("cutoff").reshape(-1, 64, 5).transpose(2, 0, 1)
    x = np.arange(-32, 33)/32
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(hs.WIDTH, 2.45))
    for ax, a, k, title in zip(axes, (ref[0], padded[-1]), (0, 1), ("Initial wave", "Sharp cutoff after 15 periods")):
        y = closed(np.roll(a, 32))
        ax.fill_between(x, -.31, y, color=hs.TEAL, alpha=.14)
        curve(ax, k, x, y, None, (1, 2))
        ax.set(xlim=(-1, 1), ylim=(-.3, .4), xticks=[-1, 0, 1], xlabel="Distance from crest / π")
        ax.set_title(title)
    axes[0].set_ylabel("Elevation")
    drawing(fig, "steep_profile", "The initial smooth wave develops short oscillations on the 64-node grid after fifteen periods.")

    # The zero mode carries the mean and the native Nyquist mode is erased.
    # Show the modulus of each positive Fourier coefficient, not its doubled value.
    spectra = [np.abs(np.fft.rfft(a, axis=1)[:, 1:32])/64 for a in (good, padded)]
    k = np.arange(1, 32)
    def spectrum(ax, j):
        ax.axvspan(23.5, 31.5, color=hs.SAND, alpha=.8)
        for i, name in enumerate(("Extended trace", "Sharp cutoff")):
            curve(ax, i, k, spectra[i][j], name, 4)
        ax.set(yscale="log", xlim=(0, 32), ylim=(1e-14, .4), xticks=[1, 16, 31],
               yticks=[1e-13, 1e-9, 1e-5, 1e-1])
        ax.minorticks_off()
    movie("cutoff_growth", "The high modes rise by many orders of magnitude under sharp projection while the extended trace keeps the original tail.",
          range(0, 121, 3), (0, 90, 120), spectrum, lambda j: f"t/P = {time[j,0]:g}",
          "Positive mode index", "Fourier modulus")

    t, p, energy, _, g, _, _ = data("defects").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.65))
    for i, a, name in ((1, p, "Surface, sharp"), (2, energy, "Energy, sharp"), (0, g, "Surface, extended")):
        curve(ax, i, t[1:], a[1:], name, (7, 8))
    ax.set(yscale="log", xlim=(0, 15.2), xticks=range(0, 16, 3),
           xlabel="Elapsed periods", ylabel="Relative error")
    ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.01), ncol=3, borderaxespad=0)
    drawing(fig, "cutoff_errors", "The elevation error relative to the translating reference exceeds a tenth while the energy drift remains near one part in a hundred thousand.")


def crossing():
    kx, ky, amp = data("directions").T
    assert len(kx) == 4
    fig, (ax, bars) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.6))
    ax.axhline(0, color=hs.MIST, lw=.7)
    ax.axvline(0, color=hs.MIST, lw=.7)
    for j, (u, v) in enumerate(zip(kx, ky)):
        ax.arrow(0, 0, u, v, width=.019, head_width=.13, head_length=.17,
                 color=hs.SERIES[j], length_includes_head=True, zorder=3)
    ax.set(aspect="equal", xlim=(-2.2, 1.3), ylim=(-.92, 1.6),
           xticks=[-2, -1, 0, 1], yticks=[-2/3, 0, 2/3, 4/3],
           yticklabels=["−2/3", "0", "2/3", "4/3"], xlabel="$k_x$", ylabel="$k_y$")
    bars.bar(range(4), amp, color=hs.SERIES[:4], width=.7)
    bars.set(xticks=range(4), xticklabels=["(−2,1)", "(0,2)", "(1,−1)", "(1,0)"],
             xlabel="Integer mode pair", ylabel="Amplitude", ylim=(0, .027))
    drawing(fig, "sea_directions", "The wavevectors include one negative horizontal and one negative vertical component. The strongest mode travels along x.")

    with (docs / "data" / "frames" / "window.csv").open() as stream:
        values = list(csv.reader(stream))[2:]
    names, errors = zip(*values)
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.0))
    ax.set_xscale("log")
    for j, (err, i) in enumerate(zip(map(float, errors), (1, 2, 0))):
        ax.hlines(2-j, 1e-11, err, color=hs.MIST)
        ax.plot(err, 2-j, **hs.series(i), ms=6)
    ax.set(xlim=(1e-11, 1e-4), ylim=(-.45, 2.45), yticks=[2, 1, 0], yticklabels=names,
           xticks=10.**np.arange(-11, -3), xlabel="Maximum absolute flux error")
    ax.minorticks_off()
    drawing(fig, "window_pairs", "At the same quarter-length half-width, two Fourier pairs reduce the worst flux error below ten to the minus ten.")

    sea_movie()


def sea_movie():
    t, x, y, eta = data("sea").reshape(65, 16, 16, 4).transpose(3, 0, 1, 2)
    assert np.allclose(x[0], np.arange(16)*np.pi/8)
    assert np.allclose(y[0], np.arange(16)[:, None]*3*np.pi/16)
    assert np.max(np.abs(eta)) < .07
    # Periodic trigonometric interpolation for display. The projected Nyquist
    # coefficients vanish. Check that the original nodes survive interpolation.
    f = np.fft.fftshift(np.fft.fft2(eta), axes=(1, 2))
    padded = np.pad(f, ((0, 0), (24, 24), (24, 24)))
    fields = np.fft.ifft2(np.fft.ifftshift(padded, axes=(1, 2))).real * 16
    assert np.max(np.abs(fields[:, ::4, ::4]-eta)) < 1e-14
    fields = np.pad(fields, ((0, 0), (0, 1), (0, 1)), mode="wrap")
    levels = np.linspace(-.07, .07, 15)
    key = "crossing_motion"
    desc = "The four finite-depth components interfere. Elevation on the same rectangular domain changes over one reference period."
    def surface(ax, j):
        artist = ax.contourf(np.linspace(0, 2, 65), np.linspace(0, 3, 65), fields[j],
                             levels=levels, cmap="cavity_diverging", vmin=-.07, vmax=.07)
        ax.set(aspect="equal", xticks=[0, 1, 2], yticks=[0, 1, 2, 3], xlabel="$x/π$")
        return artist
    def label(j):
        return f"t/P = {j/64:.3f}"

    fig, axes = plt.subplots(1, 3, sharey=True, figsize=(hs.WIDTH, 3.12), layout="none")
    fig.subplots_adjust(left=.08, bottom=.18, right=.825, top=.88, wspace=.14)
    for ax, j in zip(axes, (0, 32, 64)):
        image = surface(ax, j)
        ax.set_title(label(j), loc="center")
    axes[0].set_ylabel("$y/π$")
    fig.colorbar(image, cax=fig.add_axes([.85, .21, .021, .62]), ticks=[-.06, 0, .06], label="Elevation")
    drawing(fig, key, desc)

    fig, (ax, gauge) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.2), dpi=150, layout="none",
                                     gridspec_kw={"width_ratios": [1, 1.16]})
    fig.subplots_adjust(left=.075, right=.956, bottom=.19, top=.805, wspace=.54)
    fig.patch.set_facecolor(hs.PAPER)
    fig.text(.09, .925, "Crossing sea at depth 0.8", color=hs.NAVY, fontsize=11, va="center")
    stamp(fig, label(0))
    frames = []
    for j in np.rint(np.linspace(0, 64, 41)).astype(int):
        ax.clear()
        gauge.clear()
        for a in (ax, gauge):
            a.set_facecolor(hs.PAPER)
        image = surface(ax, j)
        ax.set_ylabel("$y/π$")
        if not frames:
            cax = fig.add_axes([.39, .205, .017, .585], facecolor=hs.PAPER)
            fig.colorbar(image, cax=cax, ticks=[-.06, 0, .06])
        gauge.axhline(0, color=hs.MIST, lw=.8)
        curve(gauge, 0, t[:j+1,0,0], eta[:j+1,0,0], None, [j])
        gauge.set(xlim=(-.025, 1.025), ylim=(-.07, .07), xticks=[0, .5, 1],
                  yticks=[-.06, 0, .06], xlabel="Time / period", ylabel="Elevation at (0, 0)")
        fig.texts[-1].set_text(label(j))
        check(fig, key, canvas=True)
        frames.append(fig_to_rgb(fig))
    plt.close(fig)
    encode(key, frames, field=True)


def precision():
    _, eta, psi, _ = data("graph").T
    xx = np.arange(65)/32
    fig, (ax, trace) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.5))
    ax.fill_between(xx, -.8, closed(eta), color=hs.TEAL, alpha=.14)
    curve(ax, 0, xx, closed(eta), None)
    ax.axhline(-.8, color=hs.OCHRE, lw=1.6)
    ax.axhline(-.16, color=hs.TEAL, ls="--", lw=1)
    ax.set(xlim=(0, 2), ylim=(-.87, .17), xticks=[0, 1, 2], yticks=[-.8, -.4, 0],
           xlabel="$x/π$", ylabel="Height")
    curve(trace, 0, xx, closed(psi), None, (2, 4))
    trace.set(xlim=(0, 2), xticks=[0, 1, 2], xlabel="$x/π$", ylabel="Surface potential")
    drawing(fig, "harmonic_graph", "Two harmonics prescribe the potential at the free surface. The dashed line is below every trough and the bed is at minus 0.8.")

    z, _, u, w = data("scan").reshape(-1, 64, 4).transpose(2, 0, 1)
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.25))
    for i, a, name in ((0, u, "Horizontal"), (2, w, "Vertical")):
        curve(ax, i, np.max(np.abs(a), axis=1), z[:, 0], name, 5)
    ax.set(xlabel="Largest absolute velocity on each line", ylabel="Height", xlim=(-.025, .85),
           yticks=[-.8, -.6, -.4, -.2], ylim=(-.84, -.12))
    ax.legend(loc="lower center", bbox_to_anchor=(.5, 1.03), ncol=2, borderaxespad=0)
    drawing(fig, "bed_velocity", "The vertical component reaches zero at the impermeable bed while horizontal motion persists.")

    def section(ax, j):
        ax.axhline(0, lw=.7, color=hs.MIST)
        curve(ax, 0, xx, closed(u[j]), "Horizontal")
        curve(ax, 2, xx, closed(w[j]), "Vertical")
        ax.set(xlim=(0, 2), ylim=(-.9, .9), xticks=[0, 1, 2], yticks=[-.8, 0, .8])
    movie("depth_scan", "Horizontal and vertical velocities on forty-one lines descending through one fixed harmonic field to the bed.",
          range(41), (0, 20, 40), section, lambda j: f"z = {z[j,0]:.3f}",
          "Position  $x/π$", "Velocity")


if __name__ == "__main__":
    wave()
    cutoff()
    crossing()
    precision()
