"""Publication figures for the three-axis PbSe nanorod comparison."""

from collections import defaultdict
from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.figure import Figure
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, NullFormatter, PercentFormatter, ScalarFormatter

from .davis_jv_plots import GRID, INK, MUTED, STYLE


MODELS = {"independent": "Independent axes", "coupled": "Coupled junction and kinetics"}
TARGET_COLORS = {1.61: "#147485", 2.52: "#8d386a"}
TIME_TICKS = (5, 10, 20, 50, 100, 200, 500, 1000)


def _figure(size, title, subtitle):
    figure = Figure(figsize=size, facecolor="white")
    FigureCanvasAgg(figure)
    figure.text(0.086, 0.961, title, fontsize=18, weight="bold", va="top")
    figure.text(0.086, 0.915, subtitle, fontsize=10, color=MUTED, va="top")
    return figure


def _time_axis(ax, low, high):
    ax.set(yscale="log", ylim=(low, high))
    ax.yaxis.set_major_locator(FixedLocator([tick for tick in TIME_TICKS if low <= tick <= high]))
    ax.yaxis.set_major_formatter(ScalarFormatter())
    ax.yaxis.set_minor_formatter(NullFormatter())
    ax.grid(color=GRID, linewidth=0.65)
    ax.set_axisbelow(True)


def _save(figure, output, filename):
    path = output / filename
    figure.savefig(path, dpi=190)
    return path


def _target_regions(output, probability, time_ps, slices, analogs, kinetic_reference):
    figure = _figure(
        (12.4, 8.8),
        "PCE target regions for 0.80 eV PbSe nanorods",
        r"Each column fixes the achieved junction performance (axis C), $V_{\mathrm{oc}}\times FF$.",
    )
    values_c = sorted({row["junction_mv"] for row in slices})
    measured_c = {round(row["junction_mv"], 1): row["gap_ev"] for row in analogs}
    indexed = {(row["model"], row["junction_mv"], row["target"]): row for row in slices}
    axes = figure.subplots(2, len(values_c), sharex=True, sharey=True, squeeze=False)
    figure.subplots_adjust(left=0.087, right=0.974, bottom=0.145, top=0.767,
                           wspace=0.145, hspace=0.48)
    figure.supxlabel("A  ·  MEG generation probability among above-threshold absorbed photons",
                      x=0.529, y=0.089)
    figure.supylabel("B  ·  Time per charge-transfer step (ps)", x=0.018, y=0.46)
    x_min, x_max = float(np.min(probability)), float(np.max(probability))
    styles = (("nominal_p_min", "--", 0.12), ("robust_p_min", "-", 0.31))

    for model, row_axes in zip(MODELS, axes, strict=True):
        for c_mv, ax in zip(values_c, row_axes, strict=True):
            _time_axis(ax, float(time_ps[0]), float(time_ps[-1]))
            ax.set_axisbelow("line")
            ax.set_xlim(x_min, x_max)
            ax.xaxis.set_major_locator(FixedLocator(np.linspace(x_min, x_max, 5)))
            ax.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
            if model == "independent":
                gap = measured_c.get(round(c_mv, 1))
                detail = f"Measured at {gap:.2f} eV" if gap is not None else "Design slice"
                ax.set_title(f"{c_mv:.1f} mV\n", fontsize=11, pad=4)
                ax.text(0.5, 1.045, detail, transform=ax.transAxes, ha="center", va="bottom",
                        color=MUTED, fontsize=8)

            for target, color in TARGET_COLORS.items():
                case = indexed[model, c_mv, target]
                for key, _, opacity in styles:
                    limit = np.asarray(case[key], dtype=float)
                    left = np.where(np.isnan(limit), x_max, np.clip(limit, x_min, x_max))
                    fill = 1 - opacity * (1 - np.array(mpl.colors.to_rgb(color)))
                    ax.fill_betweenx(time_ps, left, x_max, color=fill, linewidth=0)

            for target, color in TARGET_COLORS.items():
                case = indexed[model, c_mv, target]
                for key, line_style, _ in styles:
                    limit = np.asarray(case[key], dtype=float)
                    # The axes clip genuine crossings. Hide fully out-of-range tails.
                    visible = (limit >= x_min) & (limit <= x_max)
                    adjacent = np.r_[False, visible[:-1]] | np.r_[visible[1:], False]
                    ax.plot(np.where(visible | adjacent, limit, np.nan), time_ps,
                            color=color, linestyle=line_style, linewidth=1.45, zorder=3)

            ax.plot(*kinetic_reference, "D", color=INK, markeredgecolor="white", markeredgewidth=0.85,
                    markersize=5.5, zorder=4)

        box = row_axes[0].get_position()
        figure.text(0.045, (box.y0 + box.y1) / 2, MODELS[model], ha="center", va="center",
                    fontsize=9.5, weight="bold", rotation="vertical")

    handles = [
        Patch(facecolor=color, edgecolor="none", alpha=0.72, label=f"PCE ≥ {target:.2f}%")
        for target, color in TARGET_COLORS.items()
    ]
    handles.extend([
        Line2D([], [], color=INK, linestyle="--", label="Nominal threshold"),
        Line2D([], [], color=INK, linewidth=1.8, label="All-scenario threshold"),
        Line2D([], [], color=INK, marker="D", linestyle="none", markersize=5,
               label="Conditional kinetic reference"),
    ])
    figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.081, 0.883),
                  ncols=len(handles), frameon=False, fontsize=8.8, columnspacing=1.45)
    figure.text(0.086, 0.054,
                "Shading shows the highest nominal target reached. Its darker shade means that target passes all scenarios.",
                color=MUTED, fontsize=8.7)
    figure.text(0.086, 0.031,
                "The 0.80 eV measured junction is 22.4 mV. Every plotted region projects beyond it, and A and B are unmeasured jointly.",
                color=MUTED, fontsize=8.7)
    return _save(figure, output, "target_regions.png")


def _priority_reversal(output, priorities, analogs):
    figure = _figure(
        (11.0, 5.7),
        "Where the MEG and extraction priorities reverse",
        "The comparison uses equal fractional changes in MEG probability and extraction rate.",
    )
    indexed = {row["model"]: row for row in priorities}
    axes = figure.subplots(1, 2, sharey=True)
    figure.subplots_adjust(left=0.095, right=0.974, bottom=0.205, top=0.744, wspace=0.16)
    figure.supxlabel(r"Axis C at the reference $J_{\mathrm{sc}}$ (mV)", x=0.536, y=0.108)
    figure.supylabel("Time per transfer (ps)", x=0.025, y=0.471)
    extraction_color = "#cde7e7"
    generation_color = "#eee1ec"
    uncertainty_color = "#dce5eb"

    for model, ax in zip(MODELS, axes, strict=True):
        row = indexed[model]
        c_mv = np.asarray(row["junction_mv"])
        nominal = np.asarray(row["nominal_time_ps"])
        low = np.asarray(row["fastest_boundary_ps"])
        high = np.asarray(row["slowest_boundary_ps"])
        y_min, y_max = TIME_TICKS[0], TIME_TICKS[-1]
        _time_axis(ax, y_min, y_max)
        ax.set(xlim=(c_mv[0], c_mv[-1]), title=MODELS[model])
        ax.fill_between(c_mv, y_min, low, color=generation_color, linewidth=0)
        ax.fill_between(c_mv, low, high, color=uncertainty_color, linewidth=0)
        ax.fill_between(c_mv, high, y_max, color=extraction_color, linewidth=0)
        ax.plot(c_mv, nominal, color=INK, linewidth=1.8, zorder=4)
        for analog in analogs:
            value = analog["junction_mv"]
            if c_mv[0] <= value <= c_mv[-1]:
                ax.axvline(value, color=MUTED, linestyle=":", linewidth=0.9)
                fraction = (value - c_mv[0]) / (c_mv[-1] - c_mv[0])
                alignment = "left" if fraction < 0.05 else "right" if fraction > 0.95 else "center"
                ax.annotate(f"{analog['gap_ev']:.2f} eV", (value, 0.98),
                            xycoords=("data", "axes fraction"), ha=alignment, va="top",
                            fontsize=8, color=MUTED)

    handles = [
        Patch(facecolor=generation_color, label="MEG generation leads"),
        Patch(facecolor=extraction_color, label="Faster extraction leads"),
        Patch(facecolor=uncertainty_color, label="Scenario range"),
        Line2D([], [], color=INK, linewidth=1.8, label="Nominal tie"),
        Line2D([], [], color=MUTED, linewidth=1, linestyle=":", label="Measured junction benchmarks"),
    ]
    figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.087, 0.86),
                  ncols=len(handles), frameon=False, fontsize=8.5, columnspacing=1.3)
    figure.text(0.087, 0.046,
                r"The junction remains the strongest lever across the scan. Reference $J_{\mathrm{sc}}$ is fixed at its measured 0.80 eV value.",
                color=MUTED, fontsize=8.6)
    return _save(figure, output, "priority_reversal.png")


def write_evidence(output, calibration, analogs):
    """Show the spectral calibration and the separate electrical measurements."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context(STYLE):
        figure = _figure(
            (11.4, 5.7),
            "What the Davis measurements constrain",
            "The short-circuit spectrum constrains collected MEG. J–V measurements constrain junction performance.",
        )
        spectrum, junction = figure.subplots(1, 2)
        figure.subplots_adjust(left=0.089, right=0.970, bottom=0.213, top=0.745, wspace=0.28)

        calibration_by_time = defaultdict(list)
        nominal = []
        for row in sorted(calibration, key=lambda value: value["tau_ps"]):
            calibration_by_time[row["tau_ps"]].append(row["calibrated_probability"])
            if (np.isclose(row["threshold_over_eg"], 2.5)
                    and np.isclose(row["baseline_iqe"], 0.9)
                    and row["optical_case"] == "nominal" and row["rate_case"] == "central"):
                nominal.append(row)
        time_ps = np.array(list(calibration_by_time))
        scenarios = np.array(list(calibration_by_time.values()))
        bounds = np.clip(np.stack([scenarios.min(axis=1), scenarios.max(axis=1)]), 0, 1)
        _time_axis(spectrum, float(time_ps[0]), float(time_ps[-1]))
        spectrum.set(
            title="0.80 eV spectral calibration",
            xlabel="A  ·  MEG generation probability",
            ylabel="B  ·  Time per transfer (ps)",
            xlim=(0, 1),
        )
        spectrum.xaxis.set_major_locator(FixedLocator(np.linspace(0, 1, 5)))
        spectrum.xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
        spectrum.set_axisbelow("line")
        spectrum.fill_betweenx(time_ps, *bounds, color="#dbe9ee", linewidth=0)
        nominal_p = [row["calibrated_probability"] for row in nominal]
        nominal_t = [row["tau_ps"] for row in nominal]
        spectrum.plot(nominal_p, nominal_t, color="#147485", linewidth=1.75, zorder=3)
        spectrum.plot(np.interp(100, nominal_t, nominal_p), 100, "D", color=INK,
                      markeredgecolor="white", markeredgewidth=0.75, markersize=5.75, zorder=4)
        spectrum.text(0.04, 0.965,
                      f"Nominal generation × collection = {nominal[0]['p_times_collection']:.1%}",
                      transform=spectrum.transAxes, va="top", fontsize=8.6, color=MUTED)

        junction.grid(color=GRID, linewidth=0.65)
        junction.set_axisbelow(True)
        junction.set(
            title="Measured J–V component values",
            xlabel=r"C  ·  $V_{\mathrm{oc}}\times FF$ from reported values (mV)",
            ylabel=r"$J_{\mathrm{sc}}$ (mA/cm²)",
            xlim=(0, 140),
            ylim=(20.35, 24.2),
        )
        for row in analogs:
            gap, c_mv, jsc = row["gap_ev"], row["junction_mv"], row["jsc_ma_cm2"]
            same_gap = np.isclose(gap, 0.8)
            color = INK if same_gap else MUTED
            junction.plot(c_mv, jsc, "o", color=color,
                          markerfacecolor=color if same_gap else "white",
                          markeredgewidth=1.35, markersize=7, zorder=4)
            alignment, dx = ("left", 7) if c_mv < 90 else ("right", -7)
            junction.annotate(
                f"{gap:.2f} eV  ·  {row['reported_pce_percent']:.2f}% PCE",
                (c_mv, jsc), xytext=(dx, 8), textcoords="offset points",
                ha=alignment, va="bottom", fontsize=9, color=color,
                weight="bold" if same_gap else "normal",
            )

        handles = [
            Patch(facecolor="#dbe9ee", label="Calibration scenario envelope"),
            Line2D([], [], color="#147485", linewidth=1.8, label="Nominal calibration"),
            Line2D([], [], color=INK, marker="D", linestyle="none", markersize=5,
                   label="Conditional 100 ps reference"),
        ]
        figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.085, 0.86),
                      ncols=len(handles), frameon=False, fontsize=8.8, columnspacing=1.45)
        figure.text(0.087, 0.079,
                    "The envelope shows scenario bounds on the spectral calibration, clipped to physical probabilities.",
                    color=MUTED, fontsize=8.7)
        figure.text(0.087, 0.046,
                    "The 0.80 eV J–V point constrains C and current. All three axes have yet to be measured on the same cell.",
                    color=MUTED, fontsize=8.7)
        return _save(figure, output, "empirical_constraints.png")


def write_plots(output, probability, time_ps, slices, priorities, analogs, kinetic_reference=(0.50, 100)):
    """Write target cross sections and the kinetic priority reversal."""
    output = Path(output)
    output.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context(STYLE):
        return [
            _target_regions(output, probability, time_ps, slices, analogs, kinetic_reference),
            _priority_reversal(output, priorities, analogs),
        ]
