"""Plot robust paired MEG gain under bias and the contributing kinetic losses."""

from collections import defaultdict

import matplotlib as mpl
from matplotlib.lines import Line2D
from matplotlib.ticker import PercentFormatter

from .davis_jv_plots import INK, MUTED, STYLE, _grid, _page, _save


TARGET_PP = 0.10
ARCHITECTURES = {
    "uniform": ("Uniform combination", "#366c9f", "o", -0.15),
    "separated": ("Function-separated", "#a34d28", "D", 0.15),
}
CATEGORIES = {
    "first_transfer": "First transfer",
    "second_transfer": "Second transfer",
    "neutral_auger": "Neutral biexciton Auger decay",
    "intermediate_decay": "Intermediate-state decay",
    "pbse_capture": "PbSe-side defect capture",
    "oxide_capture": "Oxide-side defect capture",
    "back_transfer": "Back-transfer",
}


def _gain_bounds(axis, rows):
    for architecture, (_, color, marker, _) in ARCHITECTURES.items():
        by_retention = defaultdict(list)
        for row in rows:
            if row["architecture"] == architecture:
                by_retention[row["retention_100mv"]].append(row)

        x = sorted(by_retention)
        low = [min(row["gain_min_pp"] for row in by_retention[value]) for value in x]
        high = [max(row["gain_min_pp"] for row in by_retention[value]) for value in x]
        ideal = [max(row["ideal_kinetic_gain_min_pp"] for row in by_retention[value]) for value in x]
        axis.fill_between(x, low, high, color=color, alpha=0.18, linewidth=0, zorder=2)
        axis.plot(x, high, color=color, marker=marker, markersize=5, linewidth=1.55, zorder=4)
        axis.plot(x, ideal, color=color, marker=marker, markerfacecolor="white", markersize=4.7,
                  linewidth=1.35, linestyle=(0, (4, 2.5)), zorder=4)

    axis.axhline(TARGET_PP, color=INK, linestyle=(0, (1.4, 2.7)), linewidth=1.15, zorder=3)
    axis.annotate(f"+{TARGET_PP:.2f} pp target", (0.025, TARGET_PP), xycoords=("axes fraction", "data"),
                  xytext=(0, 4), textcoords="offset points", color=INK, fontsize=8.5, va="bottom")
    axis.set(title="Worst-case gain under forward bias", ylabel="Minimum paired MEG gain (pp)",
             xlabel="Extra-pair collection retained at +100 mV from short circuit")
    axis.set_xticks(sorted({row["retention_100mv"] for row in rows}))
    axis.xaxis.set_major_formatter(PercentFormatter(xmax=1., decimals=0))
    _grid(axis)


def _kinetic_contributions(axis, rows):
    index = {category: position for position, category in enumerate(CATEGORIES)}
    for row in rows:
        _, color, marker, offset = ARCHITECTURES[row["architecture"]]
        y = index[row["category"]] + offset
        median = row["median_pp"]
        if row.get("p10_pp") is not None and row.get("p90_pp") is not None:
            axis.hlines(y, row["p10_pp"], row["p90_pp"], color=color, linewidth=1.4, alpha=.65, zorder=3)
        axis.scatter(median, y, color=color, marker=marker, s=32, edgecolor="white", linewidth=.4, zorder=4)

    axis.axvline(0., color=MUTED, linewidth=.85, zorder=2)
    axis.set(title="Kinetic contributions at each design’s limiting case",
             xlabel="Share of kinetic ceiling gap (pp)", yticks=range(len(CATEGORIES)),
             yticklabels=list(CATEGORIES.values()), ylim=(len(CATEGORIES) - .54, -.46))
    _grid(axis)


def write_plots(output, sweep_rows, attribution_rows):
    """Write a two-panel comparison of gain bounds and kinetic attribution."""
    with mpl.rc_context(STYLE):
        figure = _page(
            "Can the three-target designs deliver +0.10 pp from MEG?",
            "Each design is evaluated across the same 720 scenarios. The plotted paired gain compares MEG on and off at the same interface.",
            figsize=(13.4, 6.0),
        )
        gain_axis, attribution_axis = figure.subplots(1, 2)
        figure.subplots_adjust(left=.086, right=.972, bottom=.218, top=.752, wspace=.67)
        _gain_bounds(gain_axis, sweep_rows)
        _kinetic_contributions(attribution_axis, attribution_rows)

        handles = [Line2D([], [], color=color, marker=marker, markersize=5, linewidth=1.7, label=label)
                   for label, color, marker, _ in ARCHITECTURES.values()]
        handles.extend((
            Line2D([], [], color=INK, linewidth=1.6, label="Best nominal design"),
            Line2D([], [], color=INK, linestyle=(0, (4, 2.5)), linewidth=1.45,
                   label="Best ideal kinetic bound"),
        ))
        figure.legend(handles=handles, ncols=len(handles), loc="upper left", bbox_to_anchor=(.08, .86),
                      frameon=False, fontsize=8.8, handletextpad=.75, columnspacing=1.5)
        figure.text(.085, .077,
                    "Bands span tested designs. At 100% retention the short-circuit collection model is carried to maximum power.",
                    color=MUTED, fontsize=8.5)
        figure.text(.085, .045,
                    "All-order allocation of the collection deficit is converted to PCE at fixed circuit. "
                    "Points and whiskers show medians and 10th–90th percentiles.",
                    color=MUTED, fontsize=8.5)
        return (_save(figure, output, "fourth_condition_robustness.png"),)
