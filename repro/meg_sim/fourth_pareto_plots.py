"""Draw robust MEG target boundaries and five-variable Pareto profiles."""

from collections import defaultdict

import matplotlib as mpl
import numpy as np
from matplotlib.collections import LineCollection
from matplotlib.lines import Line2D
from matplotlib.ticker import MultipleLocator

from .davis_jv_plots import INK, MUTED, STYLE, _grid, _page, _save


MODELS = {"independent": "Independent changes", "linked": "Linked sensitivity"}
ARCHITECTURES = {"uniform": "Uniform interface", "separated": "Function-separated interface"}
RETENTIONS = {
    1.: ("100%", "#126d78", "o", "-"),
    .90: ("90%", "#a34d28", "s", "--"),
    .80: ("80%", "#665396", "D", "-."),
}
TARGET_STYLES = (("#126d78", "-"), ("#a34d28", "--"), ("#665396", "-."), ("#346fa1", ":"))
LEVERS = {
    "gen_increase": ("MEG formation\nrate ↑", 1.),
    "trion_increase": ("Trion\nlifetime ↑", 1.),
    "transfer_reduction": ("Local second\ntransfer time ↓", .40),
    "series_reduction": ("Series\nresistance ↓", .60),
    "diode_reduction": ("Forward loss\nabove floor ↓", .60),
}


def _group_rows(rows):
    grouped = defaultdict(list)
    for row in rows:
        grouped[row["model"], row["architecture"], row["mpp_retention"]].append(row)
    return grouped


def _cost(value):
    return float(value) if value is not None and value != "" else np.nan


def _boundary(output, rows):
    groups = _group_rows(rows)
    targets = sorted({row["target_pp"] for row in rows})
    step = min(np.diff(targets))
    upper = max((cost for row in rows if row["pareto_count"] > 0
                 and np.isfinite(cost := _cost(row["balance_cost"]))), default=1.)
    upper = max(1., upper)
    figure = _page(
        "Minimum intervention needed for each MEG gain target",
        "Each feasible point meets the earlier three constraints and the gain target across all 720 scenarios.",
        figsize=(11.5, 7.0),
    )
    axes = figure.subplots(len(MODELS), len(ARCHITECTURES), sharex=True, sharey=True, squeeze=False)
    figure.subplots_adjust(left=.130, right=.963, top=.765, bottom=.154, hspace=.53, wspace=.22)
    for model_index, (model, model_label) in enumerate(MODELS.items()):
        for architecture_index, (architecture, architecture_label) in enumerate(ARCHITECTURES.items()):
            axis = axes[model_index, architecture_index]
            axis.axhspan(-.145 * upper, -.018 * upper, color="#edf1f3", zorder=0)
            axis.axhline(0., color=MUTED, linewidth=.62, zorder=1)
            for retention_index, (retention, (_, color, marker, linestyle)) in enumerate(RETENTIONS.items()):
                selected = {
                    row["target_pp"]: _cost(row["balance_cost"]) if row["pareto_count"] > 0 else np.nan
                    for row in groups[model, architecture, retention]
                }
                x = np.asarray(targets) + (retention_index - 1) * step * .075
                cost = np.asarray([selected.get(target, np.nan) for target in targets])
                valid = np.isfinite(cost)
                axis.plot(x, np.where(valid, cost, np.nan), color=color, linestyle=linestyle,
                          marker=marker, markerfacecolor="white", markersize=5, linewidth=1.5, zorder=4)
                impossible = ~valid & np.isin(targets, list(selected))
                axis.scatter(x[impossible], np.full(impossible.sum(), -.080 * upper),
                             color=color, marker="x", linewidth=1.3, s=25, zorder=4)

            axis.set_title(f"{model_label} · {architecture_label}", fontsize=10.8)
            axis.set(xlim=(targets[0] - .30 * step, targets[-1] + .30 * step),
                     ylim=(-.14 * upper, 1.075 * upper))
            axis.set_xticks(targets, labels=[f"+{value:.2f}" for value in targets])
            axis.yaxis.set_major_locator(MultipleLocator(.25 if upper <= 1.10 else .5))
            axis.tick_params(labelbottom=True)
            _grid(axis)

    handles = [Line2D([], [], color=color, linestyle=linestyle, marker=marker, markersize=5.5,
                      markerfacecolor="white", label=f"{label} MPP retention")
               for label, color, marker, linestyle in RETENTIONS.values()]
    handles.append(Line2D([], [], color=MUTED, marker="x", linestyle="none", label="No feasible point in the scan"))
    figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(.08, .856), frameon=False,
                  ncols=len(handles), fontsize=8.7, columnspacing=1.32, handletextpad=.65)
    figure.supxlabel("Required worst-case paired MEG gain (percentage points)", x=.546, y=.099, fontsize=10)
    figure.supylabel("Smallest maximum normalized lever change", x=.030, y=.461, fontsize=10)
    figure.text(.085, .061,
                "MPP retention compares extra-pair collection at maximum power with its short-circuit value. Points are horizontally offset at each target.",
                color=MUTED, fontsize=8.5)
    figure.text(.085, .036,
                "A cost of 1 means at least one change reaches its scan cap. A cost of 0 means the design needs no additional change.",
                color=MUTED, fontsize=8.5)
    return _save(figure, output, "pareto_boundaries.png")


def _profiles(output, rows, *, retention=.90):
    groups = _group_rows(rows)
    selected = [row for (_, _, level), group in groups.items() if np.isclose(level, retention) for row in group]
    if not selected:
        return None
    targets = sorted({row["target_pp"] for row in rows})
    lever_labels, caps = zip(*LEVERS.values(), strict=True)
    scales = np.asarray(caps)
    positions = np.arange(len(LEVERS))
    figure = _page(
        f"Pareto trade-offs at {retention:.0%} actual MPP retention",
        "Each profile is one non-dominated lever combination that meets its gain target in all 720 scenarios.",
        figsize=(12.0, 8.1),
    )
    axes = figure.subplots(len(MODELS), len(ARCHITECTURES), sharex=True, sharey=True, squeeze=False)
    figure.subplots_adjust(left=.081, right=.966, top=.764, bottom=.143, hspace=.68, wspace=.27)
    for model_index, (model, model_label) in enumerate(MODELS.items()):
        for architecture_index, (architecture, architecture_label) in enumerate(ARCHITECTURES.items()):
            axis = axes[model_index, architecture_index]
            group = groups[model, architecture, retention]
            for target, (color, linestyle) in zip(targets, TARGET_STYLES, strict=False):
                front = [row for row in group if row["target_pp"] == target]
                if not front:
                    continue
                values = np.asarray([[row[key] for key in LEVERS] for row in front]) / scales
                segments = [np.column_stack((positions, profile)) for profile in values]
                axis.add_collection(LineCollection(segments, colors=color, linewidths=.85,
                                                   linestyles=linestyle, alpha=.12, zorder=2))
                balanced = min(range(len(front)), key=lambda index: (
                    front[index]["balance_cost"], -front[index]["gain_min_pp"],
                ))
                axis.plot(positions, values[balanced], color=color, linestyle=linestyle,
                          marker="o", markersize=3.2, linewidth=1.7, zorder=3)

            axis.set_title(f"{model_label} · {architecture_label}", fontsize=10.8, pad=19)
            axis.set(xlim=(-.22, positions[-1] + .22), ylim=(-.045, 1.10), yticks=[])
            axis.xaxis.set_ticks(positions, labels=lever_labels)
            axis.tick_params(axis="x", labelbottom=True, length=0, pad=5)
            axis.spines[["bottom", "left"]].set_visible(False)
            axis.vlines(positions, 0., 1., color="#bdccd4", linewidth=1.0, zorder=1)
            for index, scale in enumerate(scales):
                axis.text(index, 1.025, f"{scale:.0%}", ha="center", va="bottom", fontsize=8.2, color=MUTED)
            if not group:
                axis.text(.50, .53, "No feasible profile in the scan", ha="center", va="center", transform=axis.transAxes,
                          fontsize=9, color=MUTED, bbox={"facecolor": "white", "edgecolor": "none", "pad": 3})

    handles = [Line2D([], [], color=color, linestyle=linestyle, linewidth=1.65, label=f"+{target:.2f} pp")
               for target, (color, linestyle) in zip(targets, TARGET_STYLES, strict=False)]
    figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(.080, .849), frameon=False,
                  ncols=len(handles), fontsize=8.7, handletextpad=.65, columnspacing=1.40)
    figure.text(.085, .065,
                "Each axis runs from zero to its printed scan cap. In the linked model these are nominal control levels.",
                fontsize=8.5, color=MUTED)
    figure.text(.085, .039,
                "Thick profiles minimize the largest normalized lever change. Thin profiles show other points on the same Pareto boundary.",
                fontsize=8.5, color=MUTED)
    return _save(figure, output, "pareto_lever_tradeoffs.png")


def write_plots(output, summary, pareto):
    """Render the target summary and the 90% MPP-retention front projection."""
    with mpl.rc_context(STYLE):
        boundary = _boundary(output, summary)
        profiles = _profiles(output, pareto)
    return (boundary, profiles) if profiles is not None else (boundary,)
