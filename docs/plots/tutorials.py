# Dr. Denys Dutykh (WaterWaveLab, https://waterwavelab.org)
"""Synthetic measurements and fitted curves from the three worked examples."""
from pathlib import Path
import sys

from anim_helper import draw_sequence
from style import hs, np, plt, save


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


if __name__ == "__main__":
    gauge()
    rating()
    shoal()
