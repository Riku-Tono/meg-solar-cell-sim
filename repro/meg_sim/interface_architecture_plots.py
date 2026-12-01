"""Plot fixed-design robustness for PbSe/ZnO interface architectures."""

from itertools import cycle

import matplotlib as mpl
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import LogLocator, NullFormatter, PercentFormatter, ScalarFormatter

from .davis_jv_plots import INK, MUTED, STYLE, _grid, _page, _save


ARCHITECTURE_STYLES = (
    ("#126d78", "o"), ("#9e502c", "s"), ("#655396", "D"),
    ("#366c9f", "^"), ("#447552", "P"), ("#a84c70", "X"),
)
TIER_STYLES = (("#376d91", ""), ("#cf8c5d", "///"))
TARGET_AREA = "#e2eee4"


def _best_designs(axis, groups, tiers, tier_labels, architectures, architecture_labels):
    positions = np.arange(len(architectures))
    width = 0.72 / len(tiers)
    practical_shown = False
    for tier_index, (tier, (color, hatch)) in enumerate(zip(tiers, cycle(TIER_STYLES))):
        offset = (tier_index - (len(tiers) - 1) / 2) * width
        for position, architecture in zip(positions, architectures, strict=True):
            designs = groups.get((tier, architecture), ())
            if not designs:
                axis.text(0.013, position + offset, "—", va="center", color=MUTED, fontsize=8)
                continue
            best = max(designs, key=lambda row: (
                row["joint_pass_count"] / row["case_count"],
                row.get("practical_pass_count", row["joint_pass_count"]) / row["case_count"],
            ))
            passes, cases = best["joint_pass_count"], best["case_count"]
            practical = best.get("practical_pass_count", passes)
            fraction = passes / cases
            if practical > passes:
                practical_shown = True
                axis.barh(position + offset, (practical - passes) / cases, left=fraction,
                          height=0.87 * width, color=color, edgecolor=INK, linewidth=0.45,
                          hatch=hatch, alpha=0.35, zorder=3)
            axis.barh(position + offset, fraction, height=0.87 * width,
                      color=color, edgecolor=INK, linewidth=0.45, hatch=hatch, zorder=3)
            label = f"{passes} → {practical} / {cases}" if practical > passes else f"{passes}/{cases}"
            axis.text(max(practical, passes) / cases + 0.012, position + offset, label, va="center", fontsize=8)

    axis.axvline(1., linestyle=(0, (3, 3)), linewidth=0.85, color=MUTED)
    axis.set_title("Most robust tested design in each group", loc="left")
    axis.set(xlim=(0, 1.16 if practical_shown else 1.11),
             xlabel="Share of scenarios meeting all three targets", yticks=positions,
             yticklabels=[architecture_labels[name] for name in architectures])
    axis.set_xticks(np.linspace(0., 1., 6))
    axis.xaxis.set_major_formatter(PercentFormatter(xmax=1., decimals=0))
    axis.invert_yaxis()
    axis.legend(handles=[Patch(facecolor=color, edgecolor=INK, hatch=hatch, linewidth=0.45,
                               label=tier_labels[tier])
                         for tier, (color, hatch) in zip(tiers, cycle(TIER_STYLES))],
                loc="lower right", bbox_to_anchor=(1., 1.005), ncols=len(tiers), frameon=False,
                fontsize=8.3, handletextpad=0.48, columnspacing=0.9)
    _grid(axis)
    return practical_shown


def _worst_case(axis, groups, tier, tier_label, styles, bounds, thresholds):
    loss_limit, time_limit, generation_limit = thresholds
    x_min, x_max, y_min, y_max = bounds
    axis.add_patch(Rectangle((x_min, y_min), loss_limit - x_min, time_limit - y_min,
                             facecolor=TARGET_AREA, edgecolor="none", zorder=0))
    axis.axvline(loss_limit, linestyle=(0, (3, 3)), linewidth=0.95, color=MUTED, zorder=2)
    axis.axhline(time_limit, linestyle=(0, (3, 3)), linewidth=0.95, color=MUTED, zorder=2)
    _grid(axis)
    for architecture, (color, marker) in styles.items():
        designs = groups.get((tier, architecture), ())
        if not designs:
            continue
        loss = np.asarray([row["loss_ratio_max"] for row in designs])
        time = np.asarray([row["tau2_ps_max"] for row in designs])
        generation = np.asarray([row["meg_retention_min"] for row in designs]) >= generation_limit
        axis.scatter(loss[~generation], time[~generation], color=color, marker=marker,
                     s=13, alpha=0.21, linewidths=0, zorder=3)
        axis.scatter(loss[generation], time[generation], color=color, marker=marker,
                     s=20, alpha=0.76, edgecolors="white", linewidths=0.35, zorder=4)

    axis.set(title=tier_label, xlabel="Maximum retained forward loss", yscale="log",
             xlim=(x_min, x_max), ylim=(y_min, y_max))
    axis.xaxis.set_major_formatter(PercentFormatter(xmax=1., decimals=0))
    axis.yaxis.set_major_locator(LogLocator(subs=(1., 2., 5.), numticks=10))
    axis.yaxis.set_major_formatter(ScalarFormatter())
    axis.yaxis.set_minor_formatter(NullFormatter())


def write_plots(output, rows, *, tier_labels, architecture_labels, loss_limit=0.5,
                time_limit_ps=50., meg_min_retention=1.0, practical_meg_min_retention=0.95):
    """Render one point per fixed design and preserve the scenario denominator."""
    groups = {}
    for row in rows:
        groups.setdefault((row["evidence_tier"], row["architecture"]), []).append(row)
    tiers = [tier for tier in tier_labels if any(key[0] == tier for key in groups)]
    architectures = [name for name in architecture_labels if any(key[1] == name for key in groups)]
    styles = dict(zip(architectures, cycle(ARCHITECTURE_STYLES)))
    bounded = [row for row in rows if np.isfinite(row["loss_ratio_max"]) and np.isfinite(row["tau2_ps_max"])]
    loss = [row["loss_ratio_max"] for row in bounded] + [loss_limit]
    time = [row["tau2_ps_max"] for row in bounded] + [time_limit_ps]
    bounds = (min(0., min(loss) * 1.05), max(1.02, max(loss) * 1.05),
              min(time_limit_ps / 2, min(time) / 1.12), max(2 * time_limit_ps, max(time) * 1.13))

    with mpl.rc_context(STYLE):
        figure = _page(
            "Can the interface meet all three targets?",
            "Each fixed interface is tested under the same model scenarios. The bars show the best tested design in each group.",
            figsize=(12.7, 8.8),
        )
        grid = figure.add_gridspec(2, len(tiers), height_ratios=(0.88, 1.12))
        figure.subplots_adjust(left=0.215, right=0.967, bottom=0.205, top=0.812, wspace=0.29, hspace=0.64)
        bar_axis = figure.add_subplot(grid[0, :])
        practical_shown = _best_designs(bar_axis, groups, tiers, tier_labels, architectures, architecture_labels)
        if practical_shown:
            figure.text(0.215, 0.535,
                        f"Light extensions allow {practical_meg_min_retention:.0%} MEG retention in the same design.",
                        color=MUTED, fontsize=8.5)

        for tier_index, tier in enumerate(tiers):
            axis = figure.add_subplot(grid[1, tier_index])
            _worst_case(axis, groups, tier, tier_labels[tier], styles, bounds,
                        (loss_limit, time_limit_ps, meg_min_retention))
            if tier_index == 0:
                axis.set_ylabel("Maximum second transfer time (ps)")

        handles = [Line2D([], [], color=color, marker=marker, linestyle="none", markersize=6,
                          label=architecture_labels[name]) for name, (color, marker) in styles.items()]
        figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.078, 0.135),
                      frameon=False, ncols=min(len(handles), 3), columnspacing=1.1, handletextpad=0.42)
        figure.text(0.085, 0.057,
                    f"One dot per design. Shading marks ≤{loss_limit:.0%} retained loss and ≤{time_limit_ps:g} ps in every scenario. "
                    f"Faint dots fall below {meg_min_retention:.0%} MEG retention in at least one scenario.",
                    color=MUTED, fontsize=8.5)
        finite_note = ""
        if len(bounded) != len(rows):
            finite_note = f" {len(rows) - len(bounded)} design(s) with nonfinite endpoints appear only in the bar summary."
        figure.text(0.085, 0.034,
                    "Scenario shares describe the tested model set. The joint response of this interface "
                    f"is unmeasured.{finite_note}",
                    color=MUTED, fontsize=8.5)
        return (_save(figure, output, "architecture_robustness.png"),)
