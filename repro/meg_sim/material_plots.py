"""Same-gap break-even maps for the PbSe quantum-dot and nanorod devices."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import MultipleLocator, PercentFormatter

from .loss import max_external_loss


INK = "#182d3d"
MUTED = "#496174"
SPECTRAL = "#a34a24"
INTERVAL = "#df986e"
LEGACY = (
    ("legacy_loss_35", "Step product 35%", "#648ca5", ":"),
    ("legacy_loss_70", "Step product 70%", "#306380", "--"),
    ("legacy_loss_100", "Step product 100%", "#173954", "-"),
)


def _figure(title, detail, xlabel, ylabel):
    figure = Figure(figsize=(11.0, 7.5), facecolor="white")
    FigureCanvasAgg(figure)
    axes = figure.subplots(2, 3, sharex=True, sharey=True).ravel()
    figure.subplots_adjust(left=0.095, right=0.975, bottom=0.105, top=0.773, wspace=0.15, hspace=0.32)
    figure.text(0.095, 0.955, title, fontsize=18, weight="bold", va="top")
    figure.text(0.095, 0.905, detail, color=MUTED, fontsize=10, va="top")
    figure.supxlabel(xlabel, x=0.535, y=0.028, fontsize=11)
    figure.supylabel(ylabel, x=0.022, y=0.44, fontsize=11)
    for ax in axes:
        ax.grid(color="#d7e3eb", linewidth=0.55, alpha=0.8)
        ax.set_axisbelow(True)
    return figure, axes


def _legend(figure, handles, columns):
    figure.legend(
        handles=handles, loc="upper left", bbox_to_anchor=(0.091, 0.865),
        ncols=columns, frameon=False, handlelength=2.4, columnspacing=1.35,
        handletextpad=0.65, fontsize=9,
    )


def _device_label(summary):
    shape = "Quantum dots" if summary["device"].startswith("QD") else "Nanorods"
    return f"{shape}   {summary['gap_ev']:.2f} eV"


def _threshold_map(output, summaries, boundaries):
    figure, axes = _figure(
        "MEG threshold and allowable electrical loss",
        "ASTM AM1.5G. MEG increases power below each modeled break-even curve. Shaded ranges reflect input scenarios.",
        r"MEG onset threshold $E_{\mathrm{th}}/E_g$",
        r"Relative drop in $V_{\mathrm{oc}}\times FF$",
    )
    boundary_by_device = defaultdict(list)
    for row in boundaries:
        boundary_by_device[row["device"]].append(row)

    loss_limit = max(row["legacy_loss_100"] for row in boundaries)
    loss_limit = max(loss_limit, max(row["break_even_loss_high"] for row in summaries))
    calibrated_losses = [row["calibrated_ramp_loss"] for row in boundaries if row["calibrated_ramp_loss"] is not None]
    if calibrated_losses:
        loss_limit = max(loss_limit, max(calibrated_losses))
    loss_limit = np.clip(0.05 * np.ceil(1.05 * loss_limit / 0.05), 0.05, 1.0)

    for ax, summary in zip(axes, summaries, strict=True):
        rows = sorted(boundary_by_device[summary["device"]], key=lambda row: row["threshold_ratio"])
        thresholds = np.array([row["threshold_ratio"] for row in rows])
        for key, _, color, linestyle in LEGACY:
            ax.plot(thresholds, [row[key] for row in rows], color=color, linestyle=linestyle, linewidth=1.5)

        allowed = [row["calibrated_ramp_loss"] for row in rows]
        if all(value is not None for value in allowed):
            ax.plot(thresholds, allowed, color=SPECTRAL, linewidth=1.5, zorder=3)

        left = summary["threshold_low"]
        right = summary["threshold_high"]
        low = summary["break_even_loss_low"]
        high = summary["break_even_loss_high"]
        ax.add_patch(Rectangle(
            (left, low), right - left, high - low,
            facecolor=mpl.colors.to_rgba(INTERVAL, 0.40), edgecolor=SPECTRAL,
            linewidth=1.0, zorder=4,
        ))
        ax.plot(
            summary["threshold_nominal"], summary["break_even_loss"], marker="D", markersize=5.6,
            markeredgecolor="white", markeredgewidth=0.85, color=SPECTRAL, zorder=5, clip_on=False,
        )
        ax.set(title=_device_label(summary), ylim=(0, loss_limit))
        ax.xaxis.set_major_locator(MultipleLocator(0.5))
        ax.yaxis.set_major_locator(MultipleLocator(0.05 if loss_limit <= 0.30 else 0.10))
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))

    x_min = min(min(row["threshold_ratio"] for row in boundaries), min(row["threshold_low"] for row in summaries))
    x_max = max(max(row["threshold_ratio"] for row in boundaries), max(row["threshold_high"] for row in summaries))
    axes[0].set_xlim(x_min - 0.02, x_max + 0.02)
    handles = [Line2D([], [], color=color, linestyle=style, label=label) for _, label, color, style in LEGACY]
    if calibrated_losses:
        handles.append(Line2D([], [], color=SPECTRAL, label="Calibrated ramp"))
    handles.append(Patch(
        facecolor=mpl.colors.to_rgba(INTERVAL, 0.40), edgecolor=SPECTRAL,
        label="Device scenario range",
    ))
    _legend(figure, handles, len(handles))
    path = output / "material_threshold_vs_loss.png"
    figure.savefig(path, dpi=190)
    return path


def _collection_map(output, summaries):
    figure, axes = _figure(
        "Generation and collection consistent with PbSe device spectra",
        "At the nominal onset, contours give the break-even loss for each generation and collection combination.",
        "Equivalent extra-pair generation probability",
        "Equivalent extra-pair collection probability",
    )
    axis_samples = np.linspace(0.0, 1.0, 250)
    product_grid = axis_samples[None, :] * axis_samples[:, None]
    positive = axis_samples[1:]
    for ax, summary in zip(axes, summaries, strict=True):
        available = summary["optical_availability"]
        loss_grid = max_external_loss(available * product_grid)
        interior_max = max_external_loss(available * 0.94**2)
        contours = [level for level in (0.01, 0.025, 0.05, 0.10, 0.15, 0.20, 0.30) if level < interior_max]
        middle = summary["product"]
        low = summary["product_low"]
        high = summary["product_high"]
        low_curve = low / positive
        high_curve = high / positive
        ax.fill_between(
            positive, np.minimum(low_curve, 1), np.minimum(high_curve, 1),
            where=low_curve <= 1, interpolate=True,
            color=INTERVAL, alpha=0.42, linewidth=0,
        )
        if 0 < middle < 1:
            probability = np.linspace(middle, 1.0, 160)
            ax.plot(probability, middle / probability, color=SPECTRAL, linewidth=1.75, zorder=4)
        if contours:
            lines = ax.contour(
                axis_samples, axis_samples, loss_grid,
                levels=contours, colors=".28", linewidths=0.75,
                linestyles="--", zorder=3,
            )
            # Label on the equal-probability diagonal where all levels intersect.
            diagonal = [np.sqrt(level / (available * (1.0 - level))) for level in contours]
            ax.clabel(
                lines, fmt=lambda x: f"{100 * x:g}%", fontsize=7.6,
                inline_spacing=3, manual=[(value, value) for value in diagonal],
            )
        ax.set(title=_device_label(summary), xlim=(0, 1), ylim=(0, 1))
        for axis in (ax.xaxis, ax.yaxis):
            axis.set_major_locator(MultipleLocator(0.25))
            axis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))

    _legend(figure, [
        Line2D([], [], color=SPECTRAL, label="Nominal spectral product"),
        Patch(facecolor=mpl.colors.to_rgba(INTERVAL, 0.42), linewidth=0, label="Product range from input scenarios"),
        Line2D([], [], color=".28", linestyle="--", label=r"Equal power at labeled $V_{\mathrm{oc}}\times FF$ drop"),
    ], 3)
    path = output / "material_generation_vs_collection.png"
    figure.savefig(path, dpi=190)
    return path


def write_material_plots(output: Path, summaries, boundaries) -> list[Path]:
    """Write the six-device threshold and generation–collection maps."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context({
        "font.family": "DejaVu Sans",
        "font.size": 9,
        "text.color": INK,
        "axes.labelcolor": INK,
        "axes.titlecolor": INK,
        "axes.titleweight": "bold",
        "axes.edgecolor": "#879fae",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": MUTED,
        "ytick.color": MUTED,
    }):
        return [_threshold_map(output, summaries, boundaries), _collection_map(output, summaries)]
