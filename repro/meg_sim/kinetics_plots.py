"""Scientific plots for the PbSe MEG kinetics and break-even scenarios."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FuncFormatter, MultipleLocator, PercentFormatter


INK = "#182d3d"
MUTED = "#496174"
GRID = "#d7e3eb"
STYLE = {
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
}
MODEL_STYLES = {"minimal": ("Minimal", "#197b87"), "extended": ("Extended", "#ac5128")}
LOSS_STYLES = {0.05: "-", 0.10: "--"}
LEVERS = {
    "baseline": "Baseline",
    "extraction": "Double extraction rate",
    "meg": "Double MEG rate",
    "cooling": "Halve cooling rate",
    "auger": "Halve Auger rate",
    "trion": "Halve trion loss rate",
    "trapping": "Halve trapping rate",
    "voltage_loss": r"Halve $V_{\mathrm{oc}}\times FF$ loss",
}


def _figure(title, subtitle, xlabel, ylabel, *, columns, rows):
    figure = Figure(figsize=(11.1, 4.3 + 2.6 * (rows - 1)), facecolor="white")
    FigureCanvasAgg(figure)
    axes = figure.subplots(rows, columns, sharex=True, sharey=True, squeeze=False).ravel()
    figure.subplots_adjust(left=0.085, right=0.974, bottom=0.15 if rows == 1 else 0.10,
                           top=0.71 if rows == 1 else 0.79, wspace=0.16, hspace=0.32)
    figure.text(0.085, 0.960, title, fontsize=18, weight="bold", va="top")
    figure.text(0.085, 0.900 if rows == 1 else 0.920, subtitle, color=MUTED, fontsize=10, va="top")
    figure.supxlabel(xlabel, x=0.528, y=0.032, fontsize=10)
    figure.supylabel(ylabel, x=0.022, y=0.44, fontsize=10)
    for ax in axes:
        ax.grid(color=GRID, linewidth=0.55)
        ax.set_axisbelow(True)
    return figure, axes


def _percentage_axis(axis, spacing=0.25):
    axis.set_major_locator(MultipleLocator(spacing))
    axis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))


def _save(figure, output, name):
    path = Path(output) / name
    figure.savefig(path, dpi=190)
    return path


def _device_gaps(rows):
    return sorted({(row["gap_ev"], row["device"]) for row in rows})


def _positive(values):
    values = np.array(values, dtype=float)
    return np.where(np.isfinite(values) & (values > 0), values, np.nan)


def _extraction_map(output, contours):
    devices = _device_gaps(contours)
    figure, axes = _figure(
        "Extraction and generation needed to break even",
        "MEG raises power below each boundary. In the extended model the extraction time applies to each of two transfers.",
        "MEG generation probability, weighted by above-threshold absorbed photons",
        "Maximum extraction time (ps)",
        columns=len(devices), rows=1,
    )
    grouped = defaultdict(list)
    for row in contours:
        grouped[row["device"], row["model"], row["loss"]].append(row)

    keys = ("tau_extract_max_ps", "tau_extract_low_ps", "tau_extract_high_ps")
    positive_times = _positive([row[key] for row in contours for key in keys] + [100.0])
    lower = max(0.1, 10 ** np.floor(np.log10(np.nanmin(positive_times)) - 0.08))
    upper = 10 ** np.ceil(np.log10(np.nanmax(positive_times)) + 0.08)
    for ax, (gap, device) in zip(axes, devices, strict=True):
        for model, (_, color) in MODEL_STYLES.items():
            for loss, linestyle in LOSS_STYLES.items():
                rows = sorted(grouped[device, model, loss], key=lambda row: row["generation_probability"])
                x = [row["generation_probability"] for row in rows]
                times, lows, highs = [_positive([row[key] for row in rows]) for key in keys]
                ax.fill_between(x, lows, highs, alpha=0.22 if model == "extended" else 0.12,
                                color=color, linewidth=0)
                ax.plot(x, times, color=color, linestyle=linestyle, linewidth=1.85, zorder=3)

        ax.axhline(100.0, color="#576e7d", linestyle=":", linewidth=1.0)
        ax.set(title=f"PbSe nanorods   {gap:.2f} eV", yscale="log", ylim=(lower, upper), xlim=(0, 1))
        _percentage_axis(ax.xaxis, spacing=0.2)

    handles = [Line2D([], [], color=color, linewidth=2, label=name) for name, color in MODEL_STYLES.values()]
    handles.extend(Line2D([], [], color=INK, linestyle=style, label=f"{loss:.0%} electrical loss")
                   for loss, style in LOSS_STYLES.items())
    handles.extend([
        Patch(facecolor="#ba7c60", alpha=0.27, linewidth=0, label="Rate-scenario range"),
        Line2D([], [], color="#576e7d", linestyle=":", label="100 ps scenario"),
    ])
    figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.08, 0.85), ncols=len(handles),
                  frameon=False, handlelength=2.1, columnspacing=1.2, fontsize=8.6)
    if np.nanmin(positive_times) < lower:
        figure.text(0.975, 0.018, f"Axis begins at {lower:g} ps", color=MUTED, fontsize=8, ha="right")
    return _save(figure, output, "kinetics_extraction_vs_generation.png")


def _priority_map(output, priorities, device_metrics):
    devices = _device_gaps(priorities)
    indexed = {(row["loss"], row["lever"], row["device"]): row["relative_pmax_change"] for row in priorities}
    values = {
        loss: np.array([[indexed[loss, lever, device] for _, device in devices] for lever in LEVERS])
        for loss in LOSS_STYLES
    }
    extent = max(0.01, 0.025 * np.ceil(max(np.nanmax(abs(v)) for v in values.values()) / 0.025))
    norm = mpl.colors.TwoSlopeNorm(vmin=-extent, vcenter=0.0, vmax=extent)
    cmap = mpl.colormaps["RdBu"]

    figure = Figure(figsize=(11.1, 6.6), facecolor="white")
    FigureCanvasAgg(figure)
    axes = figure.subplots(1, len(values), sharey=True, squeeze=False).ravel()
    figure.subplots_adjust(left=0.205, right=0.900, bottom=0.245, top=0.73, wspace=0.14)
    figure.text(0.07, 0.958, "Modeled improvement priorities for PbSe nanorods",
                fontsize=18, weight="bold", va="top")
    figure.text(0.07, 0.904, "Cells show the extended model's maximum-power change relative to the same-gap non-MEG reference.",
                color=MUTED, fontsize=10, va="top")
    figure.text(0.07, 0.869, "Each row changes one lever. Outlines mark the largest increase over baseline for each device.",
                color=MUTED, fontsize=10, va="top")

    for ax, (loss, panel) in zip(axes, values.items(), strict=True):
        image = ax.imshow(panel, norm=norm, cmap=cmap, aspect="auto", interpolation="none")
        ax.set_title(f"{loss:.0%} assumed electrical loss", fontsize=12, pad=12)
        ax.set_xticks(range(len(devices)), [f"{gap:.2f} eV" for gap, _ in devices])
        ax.set_yticks(range(len(LEVERS)), list(LEVERS.values()))
        ax.tick_params(axis="both", length=0, pad=6)
        ax.set_xticks(np.arange(-0.5, len(devices), 1), minor=True)
        ax.set_yticks(np.arange(-0.5, len(LEVERS), 1), minor=True)
        ax.tick_params(which="minor", length=0)
        ax.grid(which="minor", color="white", linewidth=1.5)
        ax.axhline(0.5, color="white", linewidth=3)
        ax.spines[["left", "bottom"]].set_visible(False)
        for (i, j), value in np.ndenumerate(panel):
            color = "white" if abs(value) > 0.65 * extent else INK
            label = f"{value:+.2%}" if np.isfinite(value) else "—"
            ax.text(j, i, label, ha="center", va="center", color=color, fontsize=9,
                    weight="bold" if i == 0 else "normal")
        for j in range(len(devices)):
            if not np.any(np.isfinite(panel[1:, j])):
                continue
            best = np.nanmax(panel[1:, j])
            if best <= panel[0, j]:
                continue
            for i in np.flatnonzero(np.isclose(panel[1:, j], best, rtol=1e-8, atol=1e-10)) + 1:
                ax.add_patch(Rectangle((j - 0.46, i - 0.42), 0.92, 0.84,
                                       linewidth=1.15, edgecolor=INK, fill=False))
    bar_axis = figure.add_axes((0.917, 0.245, 0.014, 0.485))
    bar = figure.colorbar(
        image, cax=bar_axis, ticks=np.linspace(-extent, extent, 5),
        format=FuncFormatter(lambda value, _: f"{100 * value:g}%"),
    )
    bar.outline.set_visible(False)

    if device_metrics:
        figure.text(0.07, 0.139, "Measured champion cell characteristics", fontsize=10.2, weight="bold")
        metrics = sorted(device_metrics, key=lambda row: row["gap_ev"])
        for x, row in zip(np.linspace(0.07, 0.68, len(metrics)), metrics, strict=True):
            figure.text(x, 0.099, f"{row['gap_ev']:.2f} eV   |   PCE {row['pce_measured_percent']:.2f}%",
                        fontsize=9.5, weight="bold")
            detail = (
                r"$J_{\mathrm{sc}}$ " f"{row['jsc_measured']:.1f} mA/cm²   ·   "
                r"$V_{\mathrm{oc}}$ " f"{row['voc_v']:.2f} V   ·   FF {row['ff']:.0%}"
            )
            figure.text(x, 0.062, detail, fontsize=8.6, color=MUTED)
    return _save(figure, output, "kinetics_improvement_priorities.png")


def write_kinetics_plots(output, contours, priorities, device_metrics) -> list[Path]:
    """Write the extraction–generation boundaries and improvement comparison."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context(STYLE):
        return [_extraction_map(output, contours), _priority_map(output, priorities, device_metrics)]
