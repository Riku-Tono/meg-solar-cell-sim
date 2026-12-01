"""Render the materials design slices and the uncertainty criteria."""

import matplotlib as mpl

mpl.use("Agg")

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.patches import Rectangle

from .interface_map import PRACTICAL_GAIN, TARGET_PCE


INK = "#1a2e41"
MUTED = "#516375"
OUTSIDE_WINDOW = "#e8edf2"
GAIN_MAP = mpl.colormaps["viridis"].with_extremes(bad=OUTSIDE_WINDOW)
PCE_MAP = mpl.colormaps["cividis"].with_extremes(bad=OUTSIDE_WINDOW)


def field(fig, ax, x, y, data, title, label, cmap, vmax, level, *, show_colorbar=True):
    plotted = ax.pcolormesh(x, y, data.T, shading="nearest", cmap=cmap, vmin=0, vmax=vmax, rasterized=True)
    valid = data[np.isfinite(data)]
    if valid.size and valid.min() < level < valid.max():
        ax.contour(x, y, data.T, [level], colors="white", linewidths=2)
        ax.contour(x, y, data.T, [level], colors=INK, linewidths=.8)
    ax.set_title(title, loc="left", pad=9, fontsize=13, fontweight="bold", color=INK)
    ax.spines[:].set_color("#b4bec9")
    ax.tick_params(labelsize=9, colors=INK, length=3)
    ax.set_facecolor(OUTSIDE_WINDOW)
    if show_colorbar:
        colorbar(fig.colorbar(plotted, ax=ax, pad=.025, fraction=.065), label)
    return plotted


def colorbar(cb, label):
    cb.set_label(label, fontsize=9, color=INK)
    cb.ax.tick_params(labelsize=8, colors=INK, length=2)
    cb.outline.set_visible(False)


def band_axis(ax):
    ax.set_xlim(0, .23)
    ax.set_xticks((0, .04, .08, .12, .15, .19, .23))
    ax.set_xlabel("ZnO conduction-band shift (eV)", fontsize=10)


def comparison_box(ax, y_start, y_stop):
    rectangle = Rectangle((0, y_start), .15, y_stop - y_start, fill=False, edgecolor="white",
                          linewidth=2.6, linestyle=(0, (4, 3)))
    ax.add_patch(rectangle)
    rectangle = Rectangle((0, y_start), .15, y_stop - y_start, fill=False, edgecolor=INK,
                          linewidth=1.1, linestyle=(0, (4, 3)))
    ax.add_patch(rectangle)


def annotations(fig, title, subtitle, note):
    fig.text(.10, .95, title, fontsize=22, fontweight="bold", color=INK)
    fig.text(.10, .91, subtitle, fontsize=10, color=MUTED)
    fig.text(.10, .025, note, fontsize=9, color=MUTED, linespacing=1.55)


def write_plots(output, shifts, interface, film, times, central, limits, total, probabilities, sensitivity):
    i = np.argmin(np.abs(interface - .60))
    f = 1  # Middle film-activity slice is the Han proxy scale.
    with mpl.rc_context({"font.family": "DejaVu Sans", "axes.labelcolor": INK}):
        fig, axes = plt.subplots(2, 2, figsize=(13, 9), facecolor="white")
        fig.subplots_adjust(left=.10, right=.96, top=.83, bottom=.12, wspace=.30, hspace=.48)
        mask = limits["all_in_window"][:, i, f, :]
        on = central["pce_on"][:, i, f, :]
        gain = on - central["pce_off"][:, i, f, :]
        pce_max = float(np.ceil(np.max(on)))
        gain_max = float(np.ceil(10 * np.max(gain)) / 10)
        panels = (
            (on, "Central PCE with MEG", "PCE (%)", PCE_MAP, pce_max, TARGET_PCE),
            (gain, "Central paired gain", "PCE gain (pp)", GAIN_MAP, gain_max, PRACTICAL_GAIN),
            (np.where(mask, limits["on_min"][:, i, f, :], np.nan),
             "Lowest PCE with MEG", "PCE (%)", PCE_MAP, 1., TARGET_PCE),
            (np.where(mask, limits["gain_min"][:, i, f, :], np.nan),
             "Lowest paired gain", "PCE gain (pp)", GAIN_MAP, .09, .03),
        )
        for ax, panel in zip(axes.ravel(), panels):
            field(fig, ax, shifts, times, *panel)
            comparison_box(ax, 50, 100)
            ax.set_yscale("log")
            ax.set_yticks((25, 50, 100, 200, 300), labels=("25", "50", "100", "200", "300"))
            ax.yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
            ax.set_ylim(25, 300)
            ax.set_ylabel("Barrier-free transfer time (ps)", fontsize=10)
            band_axis(ax)
        annotations(fig, "PbSe nanorods / ZnO materials design map",
                    f"0.80 eV  |  AM1.5G  |  Interface activity {interface[i]:.2f}  |  PbSe film activity {film[f]:.3f}",
                    "Dashed boxes mark the analogue range. Contours mark 1.61% PCE, +0.10 pp central gain, or +0.03 pp lowest gain.\n"
                    f"Grey marks cells where one or more of the {total} scenarios exceeds its fitted voltage window. pp means percentage points.")
        fig.savefig(output / "materials_design_map.png", dpi=210)
        plt.close(fig)

        fig, axes = plt.subplots(1, 2, figsize=(13, 5.6), facecolor="white")
        fig.subplots_adjust(left=.10, right=.96, top=.77, bottom=.19, wspace=.31)
        for ax, tau in zip(axes, (50, 100)):
            t = np.flatnonzero(times == tau)[0]
            mask = limits["all_in_window"][:, :, f, t]
            data = np.where(mask, limits["gain_min"][:, :, f, t], np.nan)
            field(fig, ax, shifts, interface, data, f"Barrier-free transfer in {tau} ps",
                  "Lowest paired PCE gain (pp)", GAIN_MAP, .06, .03)
            comparison_box(ax, .50, 1.0)
            ax.set_ylim(.10, 1.0)
            ax.set_yticks((.10, .25, .50, .75, 1.0))
            ax.set_ylabel("Interface trap activity relative to Davis", fontsize=10)
            band_axis(ax)
        annotations(fig, "Effect of interface trap activity",
                    f"PbSe film activity {film[f]:.3f}  |  Minimum of {total} paired scenarios",
                    "Dashed boxes mark the analogue range. Contours mark a paired gain of +0.03 pp.\n"
                    "The trap axis includes capture and occupancy effects. Grey cells exceed the voltage window in one or more scenarios.")
        fig.savefig(output / "interface_activity_map.png", dpi=210)
        plt.close(fig)

        fig, axes = plt.subplots(1, 3, figsize=(14, 5.6), sharey=True, facecolor="white")
        fig.subplots_adjust(left=.10, right=.89, top=.77, bottom=.19, wspace=.17)
        maximum = np.ceil(10 * max(np.max(gain[window]) for _, _, gain, window in sensitivity)) / 10
        for ax, (shift, tau2, gain, window) in zip(axes, sensitivity):
            data = np.where(window, gain, np.nan).T
            plotted = field(fig, ax, probabilities * 100, tau2, data, f"ZnO shift +{shift:.2f} eV",
                            "Paired PCE gain (pp)", GAIN_MAP, maximum, PRACTICAL_GAIN, show_colorbar=False)
            ax.set_xlim(0, 100)
            ax.set_xlabel("MEG generation probability (%)", fontsize=10)
        axes[0].set_ylabel("Effective second transfer time (ps)", fontsize=10)
        axes[0].set_yscale("log")
        axes[0].set_yticks((25, 50, 100, 200, 400), labels=("25", "50", "100", "200", "400"))
        axes[0].yaxis.set_minor_formatter(mpl.ticker.NullFormatter())
        axes[0].set_ylim(25, 480)
        colorbar(fig.colorbar(plotted, cax=fig.add_axes((.915, .19, .014, .58))), "Paired PCE gain (pp)")
        annotations(fig, "MEG generation and charge transfer",
                    "Central optical, kinetic and junction model  |  Interface activity 0.60  |  PbSe film activity 0.724",
                    "Contours mark a paired gain of +0.10 pp. Both transfer times vary together with the barrier-free rate.\n"
                    "The simulation varies the generation probability freely above 2.5 Eg. Grey areas lie outside the evaluated range.")
        fig.savefig(output / "generation_transfer_map.png", dpi=210)
        plt.close(fig)
