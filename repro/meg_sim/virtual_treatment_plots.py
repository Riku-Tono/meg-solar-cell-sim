"""Render the virtual intervention curves and MEG design thresholds."""

from collections import defaultdict

import matplotlib as mpl
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, NullFormatter, PercentFormatter, ScalarFormatter

from .davis_jv_plots import INK, MUTED, STYLE, _grid, _page, _save


SCENARIOS = {
    "untreated": ("Davis reference fit", INK),
    "he_f_zno": ("F/Cl–ZnO analog", "#087c7e"),
    "hoye_mg_zno": ("MgZnO analog", "#4779aa"),
    "kolay_nr_edt": ("NR ligand analog", "#a96524"),
    "f_zno_plus_nr_analog": ("F/Cl–ZnO + NR ligand", "#7c417f"),
    "davis_tio2_control_analogy": ("TiO₂ label-ambiguity stress", "#a0464f"),
    "marshall_cd_stress": ("Cd-salt voltage-only stress", "#527348"),
}
STRESSES = {"davis_tio2_control_analogy", "marshall_cd_stress"}


def _curve_uptake(curve, candidates):
    if "uptake" in curve[0]:
        return curve[0]["uptake"]
    voltage = [row["voltage_v"] for row in curve]
    current = [row["j_ma_cm2"] for row in curve]
    jsc = np.interp(0, voltage, current)
    voc = np.interp(0, current[::-1], voltage[::-1])
    # Match the same short-circuit and open-circuit points used to generate the curve.
    return min(candidates, key=lambda row: abs(row["jsc_ma_cm2"] - jsc)
               + 1000 * abs(row["voc_v"] - voc))["uptake"]


def _intervention_figure(output, curves, sweep, summary):
    figure = _page(
        "Virtual treatments of the 0.80 eV PbSe nanorod cell",
        "Published changes in comparable cells are applied to the fitted Davis circuit at an assumed transfer fraction f.",
        figsize=(12.2, 7.0),
    )
    axes = figure.subplots(1, 2)
    figure.subplots_adjust(left=0.085, right=0.971, bottom=0.18, top=0.731, wspace=0.235)
    curve_groups, central_groups, envelopes = (defaultdict(list) for _ in range(3))
    for row in curves:
        if row["process"] == "native_meg":
            curve_groups[row["scenario"]].append(row)
    for row in sweep:
        central_groups[row["scenario"], row["ff_method"]].append(row)
    for row in summary:
        envelopes[row["scenario"]].append(row)

    used = [name for name in SCENARIOS if name in envelopes]
    handles = []
    for scenario in used:
        label, color = SCENARIOS[scenario]
        primary_style = "-." if scenario in STRESSES else "-"
        curve = sorted(curve_groups[scenario], key=lambda row: row["voltage_v"])
        candidates = central_groups[scenario, "unchanged_rs"]
        left_label = f"{label} ({_curve_uptake(curve, candidates):.0%})" if curve and candidates and scenario != "untreated" else label
        handles.append(Line2D([], [], color=color, linestyle=primary_style, linewidth=2, label=left_label))
        if curve:
            voltage = np.array([row["voltage_v"] for row in curve])
            current = np.array([row["j_ma_cm2"] for row in curve])
            window = (voltage >= 0) & (current >= -0.8)
            axes[0].plot(voltage[window], current[window], color=color, linewidth=2.05, linestyle=primary_style)

        bounds = sorted(envelopes[scenario], key=lambda row: row["uptake"])
        if scenario != "untreated":
            axes[1].fill_between([row["uptake"] for row in bounds],
                                 [row["pce_circuit_min"] for row in bounds],
                                 [row["pce_circuit_max"] for row in bounds],
                                 color=color, alpha=0.12, linewidth=0)
        for method, linestyle, linewidth in (("unchanged_rs", primary_style, 1.9),
                                               ("match_donor_ff", (0, (2, 1.6)), 1.2)):
            selected = sorted(central_groups[scenario, method], key=lambda row: row["uptake"])
            if scenario != "untreated" or method == "unchanged_rs":
                axes[1].plot([row["uptake"] for row in selected], [row["pce_percent"] for row in selected],
                             color=color, linewidth=linewidth, linestyle=linestyle)

    for ax in axes:
        _grid(ax)
    axes[0].set(title="Simulated illuminated J–V", xlabel="Voltage (V)", ylabel="Output current density (mA/cm²)",
                xlim=(0, 0.28), ylim=(0, None))
    axes[1].set(title="Efficiency as the transfer assumption changes", xlabel="Fraction of the published change transferred, f",
                ylabel="Power conversion efficiency (%)", xlim=(0, 1), ylim=(0, None))
    axes[1].xaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    for target in (1.61, 2.52):
        axes[1].axhline(target, color=MUTED, linewidth=0.9, linestyle=(0, (5, 4)), zorder=0)
        axes[1].annotate(f"{target:.2f}%", (0.99, target), xycoords=("axes fraction", "data"), xytext=(0, 3),
                         textcoords="offset points", ha="right", va="bottom", color=MUTED, fontsize=8)
    axes[1].set_ylim(0, max(2.75, axes[1].get_ylim()[1]))

    figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.080, 0.86), ncols=3,
                  frameon=False, fontsize=8.7, columnspacing=1.85)
    figure.legend(handles=[
        Patch(facecolor="#ccdbe3", edgecolor="none", label="Circuit, optical and current-transfer scenario range"),
        Line2D([], [], color=INK, linestyle=(0, (2, 1.6)), label="Alternative transfer matching the donor FF change"),
    ], loc="upper left", bbox_to_anchor=(0.080, 0.107), ncols=2, frameon=False, fontsize=8.6, columnspacing=1.7)
    figure.text(0.085, 0.056,
                "J–V curves use the reference MEG current. Percentages in the scenario legend give f for those curves.",
                color=MUTED, fontsize=8.6)
    figure.text(0.085, 0.029,
                "Dotted curves show the range where the transferred FF can be reproduced by the fitted circuit shape.",
                color=MUTED, fontsize=8.6)
    return _save(figure, output, "virtual_interventions.png")


def _sensitivity_figure(output, thresholds, sensitivity):
    figure = _page(
        "When extra MEG current raises the power output",
        "Conditional map at 70% MEG generation. Voltage improvement is defined at the reference short-circuit current.",
        figsize=(11.7, 7.1),
    )
    axes = figure.subplots(1, 2, sharex=True, sharey=True)
    figure.subplots_adjust(left=0.090, right=0.963, bottom=0.22, top=0.80, wspace=0.18)
    decreases = sorted({row["tau_ps"] for row in thresholds})
    shifts = sorted({row["voc_shift_at_reference_current_mv"] for row in thresholds})
    indexed = {(row["tau_ps"], row["voc_shift_at_reference_current_mv"]): row for row in thresholds}

    entries = (
        ("MEG gain over the same modified cell", "meg_gain_at_p70_pp", "MEG gain (percentage points)",
         "GnBu", np.arange(0, 0.71, 0.05), (0.10,)),
        ("Total power conversion efficiency", "pce_at_p70_percent", "PCE (%)",
         "PuBu", np.arange(0, 4.81, 0.4), (1.61, 2.52)),
    )
    for ax, (title, key, scale_label, palette, shades, lines) in zip(axes, entries, strict=True):
        values = np.array([[indexed[tau, voltage][key] for tau in decreases] for voltage in shifts])
        layer = ax.contourf(decreases, shifts, values, levels=shades, cmap=palette, extend="max")
        boundary = ax.contour(decreases, shifts, values, levels=lines, colors=INK, linewidths=1.6)
        ax.clabel(boundary, fmt=lambda value: f"{value:.2f}", fontsize=8.5, inline_spacing=5)
        bar = figure.colorbar(layer, ax=ax, orientation="horizontal", pad=0.17, fraction=0.07, aspect=25,
                             ticks=shades[::2])
        bar.set_label(scale_label, labelpad=3)
        ax.set(title=title, xscale="log", xlim=(decreases[0], decreases[-1]), ylim=(shifts[0], shifts[-1]))
        xticks = (5, 10, 20, 50, 100, 200, 500, 1000)
        ax.xaxis.set_major_locator(FixedLocator([tick for tick in xticks if decreases[0] <= tick <= decreases[-1]]))
        ax.xaxis.set_major_formatter(ScalarFormatter())
        ax.xaxis.set_minor_formatter(NullFormatter())
        ax.axvline(100, color="white", linewidth=0.8, linestyle=(0, (3, 3)), alpha=0.85)
        ax.set_xlabel("Time per transfer (ps)")
    axes[0].set_ylabel(r"Assumed $V_\mathrm{oc}$ improvement at reference $J_\mathrm{sc}$ (mV)")
    figure.text(0.09, 0.113,
                "The left panel toggles MEG while holding the modified circuit and ordinary photocurrent fixed.",
                color=MUTED, fontsize=8.7)
    untreated = {row["knob"]: row for row in sensitivity if row["scenario"] == "untreated"}
    if "baseline" in untreated and "transfer_time_half" in untreated:
        start = untreated["baseline"]["meg_gain_pp"]
        end = untreated["transfer_time_half"]["meg_gain_pp"]
        figure.text(0.09, 0.078,
                    f"At the reference circuit's calibrated probability, halving 100 ps changes the MEG gain from {start:.3f} to {end:.3f} points.",
                    color=MUTED, fontsize=8.7)
    return _save(figure, output, "meg_sensitivity.png")


def write_plots(output, curves, sweep, summary, thresholds, sensitivity):
    with mpl.rc_context(STYLE):
        return (_intervention_figure(output, curves, sweep, summary),
                _sensitivity_figure(output, thresholds, sensitivity))
