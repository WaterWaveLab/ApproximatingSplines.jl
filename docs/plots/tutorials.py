# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Synthetic measurements and fitted curves from the four worked examples."""
from pathlib import Path
import sys

from anim_helper import draw_sequence
from style import docs, hs, np, plt, save


def read(key):
    return np.loadtxt(Path(sys.argv[1]) / (key + ".csv"), delimiter=",", skiprows=2)


def sweep(key):
    data = read(key)
    return [data[data[:, 0] == p] for p in np.unique(data[:, 0])]


def gauge():
    t, z = read("clean").T
    tx, zx = read("crossings").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.55))
    ax.axhline(0, color=hs.SLATE, lw=.65)
    ax.fill_between(t, 0, z, where=z > 0, color=hs.TEAL, alpha=.16, interpolate=True)
    ax.axhline(.5, color=hs.WINE, ls=hs.DASHES[1], lw=1.1, label="Half a metre")
    ax.plot(t, z, color=hs.NAVY, lw=1.65, label="Fitted cycle")
    ax.plot(tx, zx, "o", color=hs.NAVY, mfc="white", ms=5.5, label="Crossings and crest")
    ax.set(xlabel="Time (s)", ylabel="Elevation (m)", xlim=(0, 6),
           ylim=(-1.08, 1.14), xticks=range(7), yticks=[-1, -.5, 0, .5, 1])
    hs.legend_outside(fig)
    save(fig, "gauge_cycle", "A fitted synthetic cycle crosses half a metre at two and four seconds. The shaded positive lobe peaks between them.")

    def crest(ax, rows):
        ax.axvline(3, color=hs.SLATE, ls=":", lw=.9)
        for i, (j, label) in enumerate(((3, "Weighted Huber"), (2, "Least squares"))):
            k = np.flatnonzero(rows[:, 1] == rows[0, j+2])[0]
            ax.plot(rows[:, 1], rows[:, j], **hs.series(i), markevery=[k], label=label, ms=5)
        ax.set(xlim=(2.4, 3.6), ylim=(.75, 1.09), xticks=[2.5, 3, 3.5], yticks=[.8, .9, 1])

    draw_sequence("gauge_spike", "Peak markers contrast the two fits as a single synthetic spike grows to 0.90 m.",
                  sweep("spikes"), (0, 18, 36), crest, lambda r: f"Spike {r[0, 0]:.3f} m",
                  "Time (s)", "Elevation (m)")


def rating():
    h, law, raw, squared = read("low").T
    fig, ax = plt.subplots(figsize=(hs.WIDTH, 2.55))
    ax.axhline(0, color=hs.SLATE, lw=.65)
    ax.fill_between(h, raw, 0, where=raw < 0, color=hs.WINE, alpha=.12, interpolate=True)
    for i, (values, label) in enumerate(((squared, "Square-root fit"), (raw, "Direct fit"),
                                          (law, "Synthetic law"))):
        ax.plot(h, values, **hs.series(i), markevery=(i*3, 14), label=label, ms=3.6)
    ax.set(xlabel="Stage (m)", ylabel="Discharge (m³/s)", xlim=(.49, .96))
    hs.legend_outside(fig)
    save(fig, "rating_datum", "The direct fit predicts negative flow just above the datum. Squaring the fitted square root keeps the flow nonnegative.")

    stage, free, monotone = read("ratings").T

    def flood(ax, rows):
        q = rows[0, 0]
        ax.plot(stage, monotone, color=hs.NAVY, label="Monotone")
        ax.plot(stage, free, color=hs.WINE, ls=hs.DASHES[1], label="Free")
        ax.axhline(q, color=hs.TEAL, ls=hs.DASHES[2], lw=1.4)
        ax.plot(rows[:, 2], np.full(len(rows), q), "s", color=hs.WINE, mfc="white", ms=5)
        ax.plot(rows[0, 1], q, "o", color=hs.NAVY, mfc="white", ms=5.5)
        ax.set(xlim=(3.2, 4.5), ylim=(31, 104), xticks=[3.3, 3.8, 4.3], yticks=[40, 60, 80, 100])

    draw_sequence("rating_stages", "A rising target discharge can cross the free fit three times but always meets the monotone fit once.",
                  sweep("inverses"), (0, 22, 44), flood, lambda r: f"Q = {r[0, 0]:.1f} m³/s",
                  "Stage (m)", "Discharge (m³/s)")


def shoal():
    fig, axes = plt.subplots(1, 2, sharey=True, figsize=(hs.WIDTH, 2.32))
    for ax, name, title in zip(axes, ("survey", "transfer"), ("Survey cells", "Half-metre cells")):
        west, east, south, north, depth = read(name).T
        x, y = np.unique(np.r_[west, east]), np.unique(np.r_[south, north])
        cells = depth.reshape(len(y)-1, len(x)-1)
        im = ax.pcolormesh(x, y, cells, cmap="cavity", vmin=2.8, vmax=4.6,
                           edgecolors="white", linewidth=.33)
        ax.set(xlabel="East (m)", aspect="equal", xticks=[0, 4, 8, 12], yticks=[0, 4, 8])
        ax.set_title(title)
    axes[0].set_ylabel("North (m)")
    fig.colorbar(im, ax=axes, label="Depth (m)", shrink=.72, ticks=[3, 3.5, 4, 4.5])
    save(fig, "shoal_cells", "Mean depths on the unequal survey cells and the regular receiving grid share one colour scale and one total volume.")

    def section(ax, rows):
        y, x, exact, free, smooth = rows.T
        ax.fill_between(x, -5.7, smooth, color=hs.SAND)
        for i, (z, label) in enumerate(((smooth, "Smoothed"), (free, "Unpenalised"),
                                         (exact, "Exact"))):
            ax.plot(x, z, color=hs.SERIES[i], ls=hs.DASHES[i], label=label, lw=1.5)
        ax.set(xlim=(0, 12), ylim=(-5.7, -2.7), xticks=[0, 6, 12], yticks=[-5, -4, -3])

    draw_sequence("shoal_sections", "Eastward slices of a synthetic shoal compare the known bed with two reconstructions of the same noisy cell means.",
                  sweep("shoal"), (0, 20, 40), section, lambda r: f"North {r[0, 0]:.1f} m",
                  "East (m)", "Bed elevation (m)")


def crest_profile(ax, rows):
    _, x, z, gx, gz, tx, tz, _, width = rows.T
    if width[0] > 0:
        ax.axvspan(x[-1], tx[0], color=hs.SAND)
        ax.plot([tx[0]] * 2, [tz[0] - .15, tz[0] + .15], color=hs.TEAL, lw=1)
        ax.plot(tx[0], tz[0], "o", color=hs.TEAL, mfc="white", ms=5, zorder=5)
    ax.plot(x, z, color=hs.NAVY, lw=1.8, label="Traced curve")
    ax.plot(gx, gz, color=hs.WINE, ls=hs.DASHES[1], lw=1.2, label="Height graph")
    ax.set(aspect="equal", xlim=(-1.08, 1.17), ylim=(-.18, 1.16),
           xticks=[-1, 0, 1], yticks=[0, .5, 1])


def crest_stamp(rows):
    k, width = rows[0, -2:]
    return f"Overhang {1000*width:.1f} mm   ·   κ = {k:.2f} m⁻¹".replace("-", "−")


def overturning():
    frames = sweep("fold")
    fig, (left, right) = plt.subplots(1, 2, figsize=(hs.WIDTH, 2.48))
    final = frames[-1]
    crest_profile(left, final)
    x, high, low, graph = read("heights")
    left.plot([x, x], [low, high], "o:", mfc="white", color=hs.NAVY, lw=.8)
    left.plot(x, graph, "s", color=hs.WINE, mfc="white", ms=4)
    tx, tz = final[0, 5:7]
    for dx, dy, label in ((0, -.42, "T"), (.30, 0, "N")):
        left.annotate("", xy=(tx+dx, tz+dy), xytext=(tx, tz),
                      arrowprops=dict(arrowstyle="-|>", lw=1, color=hs.TEAL))
        left.text(tx+dx+.03, tz+dy, label, va="center", color=hs.TEAL, style="italic")
    left.set(xlabel="Distance (m)", ylabel="Elevation (m)", xlim=(-1.08, 1.55),
             ylim=(-.18, 1.42), title="Two heights at 0.84 m")

    x, z, cx, cz, px, pz = read("jet").T
    _, sx, sz = np.loadtxt(docs / "data/tut_overturning_curve.csv", delimiter=",", skiprows=2).T
    right.plot(x, z, color=hs.TEAL, ls=hs.DASHES[2], lw=2, label="Exact")
    right.plot(cx, cz, color=hs.WINE, ls=hs.DASHES[1], lw=1.4, label="Chord")
    right.plot(px, pz, color=hs.NAVY, lw=1.3, label="Centripetal")
    right.plot(sx, sz, "o", color=hs.SLATE, ms=3.3, mfc="white")
    right.set(xlabel="Distance (m)", xlim=(.59, 1.05), ylim=(.775, 1.055),
              xticks=[.6, .7, .8, .9, 1], yticks=[.8, .9, 1], aspect="equal",
              title="Uneven samples near the lip")
    hs.legend_outside(fig, ncol=5, handlelength=1.7, columnspacing=1.1)
    save(fig, "overturning_fold", "A vertical line meets the traced crest twice and the height graph once. Near the lip, the centripetal fit stays closer to the exact arc than the chord fit.")

    draw_sequence("overturning_crest", "A synthetic crest steepens and folds. The marker follows the vertical tangent and the shaded band grows to 360 mm.",
                  frames, (0, 20, 32, 45), crest_profile, crest_stamp,
                  "Distance (m)", "Elevation (m)", height=4.28, preserve_background=True)


def closed_contour():
    fig, (left, right) = plt.subplots(1, 2, figsize=(hs.WIDTH, 3.15))
    x, y, xc, yc = read("boundary").T
    sx, sy = read("noisy").T
    left.plot(x, y, color=hs.NAVY, lw=1.75, label="Smoothed")
    left.plot(xc, yc, color=hs.WINE, ls=hs.DASHES[1], lw=1, label="Circle")
    left.plot(sx, sy, "o", color=hs.SLATE, mfc="white", ms=3, mew=.7, label="Samples")
    for u, v, nx, ny in read("normals"):
        left.annotate("", xy=(u+.32*nx, v+.32*ny), xytext=(u+.085*nx, v+.085*ny),
                      arrowprops=dict(arrowstyle="-|>", color=hs.TEAL, lw=1))
    left.plot(x[0], y[0], "D", color=hs.NAVY, mfc="white", ms=5)
    left.annotate("Seam", xy=(x[0]-.06, y[0]), xytext=(.04, -.05),
                  arrowprops=dict(arrowstyle="-", color=hs.SLATE, lw=.8))
    left.set(xlim=(-1.4, 1.4), ylim=(-1.4, 1.4), aspect="equal",
             xlabel="East (m)", ylabel="North (m)", xticks=[-1, 0, 1],
             yticks=[-1, 0, 1], title="Close the noisy trace")

    spans, *errors = np.loadtxt(docs / "data/tut_contour.csv", delimiter=",", skiprows=2).T
    right.set_xscale("log", base=2)
    right.set_yscale("log")
    for i, (values, label) in enumerate(zip(errors, ("Position (m)", "Unit tangent", "Area (m²)"))):
        right.plot(spans, values, **hs.series(i), label=label, ms=4.8)
    right.set_xticks(spans, labels=[str(int(n)) for n in spans])
    right.set(xlabel="Periodic spans", ylabel="Absolute error", title="Refine the clean circle",
              ylim=(6e-9, 1e-3))
    right.minorticks_off()
    hs.legend_outside(fig, ncol=3)
    save(fig, "closed_contour_fit", "Outward normals surround a smoothed circular shoal. The diamond marks the seam. On a separate clean circle, position and area errors fall faster than the unit tangent error.")


if __name__ == "__main__":
    gauge()
    rating()
    shoal()
    overturning()
    closed_contour()
