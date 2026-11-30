"""J–V comparisons and voltage/fill-factor targets for Davis's PbSe nanorods."""

from __future__ import annotations

from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, MultipleLocator, PercentFormatter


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
OBSERVED = "#314a5b"
SPREAD = "#93aebe"
SERIES_COLOR = "#197b87"
HIGHLIGHT = "#ac5128"
MODELS = {
    "diode": "Diode",
    "shunt": "Diode + shunt",
    "series_shunt": "Series + shunt",
    "trap_branch": "Trap branch",
    "reverse_leakage": "Reverse leakage",
    "light_effect": "Light-specific electrical terms",
    "full": "Full model",
    "split_junction": "Separate dark and light junctions",
}
TARGET_SCENARIOS = {
    "baseline": ("Baseline", "#173954", "-"),
    "faster_extraction": ("Faster extraction", SERIES_COLOR, "--"),
    "ideal_extra": ("Ideal extra-pair scenario", HIGHLIGHT, "-."),
}


def _page(title, subtitle, *, figsize):
    figure = Figure(figsize=figsize, facecolor="white")
    FigureCanvasAgg(figure)
    figure.text(0.085, 0.96, title, fontsize=18, weight="bold", va="top")
    figure.text(0.085, 0.90, subtitle, fontsize=10, color=MUTED, va="top")
    return figure


def _grid(ax):
    ax.grid(color=GRID, linewidth=0.6)
    ax.set_axisbelow(True)


def _legend(figure, handles):
    figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.080, 0.861),
                  ncols=len(handles), frameon=False, fontsize=8.7, handlelength=2.4,
                  columnspacing=1.35, handletextpad=0.65)


def _save(figure, output: Path, name: str) -> Path:
    path = output / name
    figure.savefig(path, dpi=190)
    return path


def _ordered_xy(rows):
    ordered = sorted(rows, key=lambda row: row["voltage_v"])
    return (
        np.array([row["voltage_v"] for row in ordered]),
        np.array([row["current_ma_cm2"] for row in ordered]),
        ordered,
    )


def _zero_crossing(voltage, current):
    indexes = np.flatnonzero((voltage[:-1] >= 0) & (current[:-1] >= 0) & (current[1:] < 0))
    if not len(indexes):
        return 0.25
    i = indexes[0]
    return voltage[i] + (voltage[i + 1] - voltage[i]) * current[i] / (current[i] - current[i + 1])


def _jv_fits(output, observations, fit_curves):
    device_gaps = sorted({row["gap_ev"] for row in observations})
    figure = _page(
        "Dark and illuminated J–V fits for PbSe nanorods",
        "Points and bands are the published group means and spread. Currents use the photovoltaic output sign convention.",
        figsize=(11.8, 7.1),
    )
    axes = figure.subplots(2, len(device_gaps), sharey="row", squeeze=False)
    figure.subplots_adjust(left=0.088, right=0.975, bottom=0.101, top=0.747, wspace=0.15, hspace=0.33)
    figure.supxlabel("Terminal voltage (V)", x=0.53, y=0.028, fontsize=10)
    figure.text(0.021, 0.604, "Dark current (mA/cm², symmetric log)", rotation=90, va="center", fontsize=10)
    figure.text(0.021, 0.243, "Illuminated current (mA/cm²)", rotation=90, va="center", fontsize=10)
    obs = defaultdict(list)
    curves = defaultdict(list)
    selections = {}
    for row in observations:
        obs[row["gap_ev"], row["condition"]].append(row)
    for row in fit_curves:
        gap, condition, model = row["gap_ev"], row["condition"], row["model"]
        curves[gap, condition, model].append(row)
        if row["selected"]:
            selections[gap] = model

    fit_left = min(row["voltage_v"] for row in fit_curves)
    fit_right = max(row["voltage_v"] for row in fit_curves)
    dark_extent = 1.15 * max(
        abs(row["current_ma_cm2"]) + abs(row["current_spread_halfwidth_ma_cm2"])
        for row in observations if row["condition"] == "dark" and fit_left <= row["voltage_v"] <= fit_right
    )
    for j, gap in enumerate(device_gaps):
        selected = selections.get(gap)
        name = MODELS.get(selected, selected)
        title = f"{gap:.2f} eV  ·  {name}" if name else f"{gap:.2f} eV"
        axes[0, j].set_title(title, fontsize=10.3)
        for i, condition in enumerate(("dark", "light")):
            ax = axes[i, j]
            voltage, current, ordered = _ordered_xy(obs[gap, condition])
            spread = np.array([row["current_spread_halfwidth_ma_cm2"] for row in ordered])
            _grid(ax)
            ax.axhline(0.0, color="#9eb0bc", linewidth=0.8, zorder=1)
            ax.axvline(0.0, color="#b0bfc8", linewidth=0.7, zorder=1)
            ax.fill_between(voltage, current - spread, current + spread, color=SPREAD, alpha=0.27, linewidth=0)
            ax.plot(voltage, current, "o", color=OBSERVED, markersize=3.0, zorder=6)

            settings = {
                "diode": ("#758b9d", ":", 1.35, 3),
                "series_shunt": (SERIES_COLOR, "--", 1.5, 4),
            }
            if selected:
                settings[selected] = (HIGHLIGHT, "-", 1.7, 5)
            for model, (color, linestyle, linewidth, zorder) in settings.items():
                rows = curves[gap, condition, model]
                if rows:
                    fit_v, fit_j, _ = _ordered_xy(rows)
                    ax.plot(fit_v, fit_j, color=color, linestyle=linestyle, linewidth=linewidth, zorder=zorder)

            if condition == "dark":
                ax.set_yscale("symlog", linthresh=0.03)
                ax.set(ylim=(-dark_extent, dark_extent), xlim=(fit_left, fit_right))
                decades = 10.0 ** np.arange(-1, int(np.floor(np.log10(dark_extent))) + 1)
                ax.yaxis.set_major_locator(FixedLocator(np.r_[-decades[::-1], 0.0, decades]))
                ax.xaxis.set_major_locator(MultipleLocator(0.1))
            else:
                light_right = min(fit_right, _zero_crossing(voltage, current) + 0.08)
                ax.set(xlim=(max(fit_left, -0.07), light_right), ylim=(-25, 38))
                ax.xaxis.set_major_locator(MultipleLocator(0.05 if light_right < 0.18 else 0.1))
                ax.yaxis.set_major_locator(MultipleLocator(10))
    _legend(figure, [
        Line2D([], [], color=OBSERVED, marker="o", linewidth=0, label="Observed mean"),
        Patch(facecolor=SPREAD, alpha=0.27, linewidth=0, label="Published spread"),
        Line2D([], [], color="#758b9d", linestyle=":", label="Diode"),
        Line2D([], [], color=SERIES_COLOR, linestyle="--", label="Series + shunt"),
        Line2D([], [], color=HIGHLIGHT, label="Selected model"),
    ])
    return _save(figure, output, "davis_jv_fits.png")


def _voc_ff_targets(output, targets):
    cases = [row for row in targets if np.isclose(row["gap_ev"], 0.80) and row["kinetic_scenario"] in TARGET_SCENARIOS]
    pce_targets = sorted({row["target_pce_percent"] for row in cases})
    champion_voc = cases[0]["champion_voc_v"]
    champion_ff = cases[0]["champion_ff"]
    max_voc = max(0.45, 1.07 * max(row["required_voc_ff_v"] / champion_ff for row in cases))
    figure = _page(
        "Voltage and fill-factor targets for the 0.80 eV nanorod cell",
        "Each curve holds the short-circuit current fixed at its scenario value. PCE meets the target on or above the curve.",
        figsize=(11.8, 4.8),
    )
    axes = figure.subplots(1, len(pce_targets), sharex=True, sharey=True, squeeze=False).ravel()
    figure.subplots_adjust(left=0.089, right=0.975, bottom=0.147, top=0.735, wspace=0.16)
    figure.supxlabel(r"Open-circuit voltage $V_{\mathrm{oc}}$ (V)", x=0.526, y=0.039, fontsize=10)
    figure.supylabel("Fill factor", x=0.024, y=0.43, fontsize=10)
    grid = np.linspace(0.005, max_voc, 700)
    indexed = {(row["target_pce_percent"], row["kinetic_scenario"]): row for row in cases}
    for ax, pce_target in zip(axes, pce_targets, strict=True):
        _grid(ax)
        ax.axvline(champion_voc, color="#9eb0bc", linewidth=0.85, linestyle=":")
        ax.axhline(champion_ff, color="#9eb0bc", linewidth=0.85, linestyle=":")
        for scenario, (_, color, linestyle) in TARGET_SCENARIOS.items():
            case = indexed[pce_target, scenario]
            ax.plot(grid, case["required_voc_ff_v"] / grid, color=color, linestyle=linestyle, linewidth=1.8)
        ax.plot(champion_voc, champion_ff, "D", markersize=6.5, color=INK,
                markeredgecolor="white", markeredgewidth=0.8, zorder=5)
        ax.set(title=f"PCE target  {pce_target:.2f}%", xlim=(0, max_voc), ylim=(0, 1))
        ax.xaxis.set_major_locator(MultipleLocator(0.1))
        ax.yaxis.set_major_locator(MultipleLocator(0.2))
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))

    handles = []
    for scenario, (label, color, linestyle) in TARGET_SCENARIOS.items():
        jsc = indexed[pce_targets[0], scenario]["jsc_ma_cm2"]
        handles.append(Line2D([], [], color=color, linestyle=linestyle, linewidth=1.8,
                              label=f"{label} · {jsc:.1f} mA/cm²"))
    handles.append(Line2D([], [], color=INK, marker="D", linewidth=0, label="Measured champion"))
    _legend(figure, handles)
    return _save(figure, output, "davis_voc_ff_targets.png")


def write_jv_plots(output, observations, fit_curves, targets) -> list[Path]:
    """Render the three-gap J–V comparison and the 0.80 eV design targets."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context(STYLE):
        return [_jv_fits(output, observations, fit_curves), _voc_ff_targets(output, targets)]
