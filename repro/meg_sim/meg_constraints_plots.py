"""Draw the marginal and worst-case MEG gain comparison."""

import matplotlib as mpl

mpl.use("Agg")

import matplotlib.pyplot as plt
import numpy as np


LABELS = {
    "baseline": "Original model",
    "generation_double": "Double generation probability",
    "auger_lifetime_434ps": "Auger lifetime at least 434 ps",
    "first_transfer_50ps": "First transfer at most 50 ps",
    "second_transfer_50ps": "Second transfer at most 50 ps",
    "interface_capture_to_0p5": "Interface capture only",
    "interface_coupled_to_0p5": "Interface activity with coupling",
    "voltage_add_50mV_arithmetic": "Open-circuit voltage +50 mV",
    "FF_add_0p05_arithmetic": "Fill factor +0.05",
    "forward_branch_half": "Halve forward loss coefficient",
    "series_resistance_half": "Halve series resistance",
    "both_transfers_50ps": "Both transfers at most 50 ps",
    "both_transfers_and_auger": "Both transfers + longer Auger lifetime",
    "both_transfers_with_ligand_tradeoffs": "Both transfers, generation and voltage drop",
    "both_transfers_and_forward": "Both transfers + lower forward loss",
    "both_transfers_interface_and_forward": "Both transfers + interface + forward loss",
    "joint_generation_down_30pct": "Same combined change, generation −30%",
    "joint_generation_double_and_auger": "Combined change + generation and Auger",
}


def write_plot(output, rows):
    sample = [row for row in rows if row["threshold_pp"] == .10]
    ink, muted = "#183044", "#526675"
    colors = ["#bd6939" if row["intervention"] in ("both_transfers_with_ligand_tradeoffs", "joint_generation_down_30pct") else
              "#627c8d" if "arithmetic" in row["intervention"] else "#17847a" for row in sample]
    ypos = np.arange(len(sample))
    fig, (left, right) = plt.subplots(1, 2, figsize=(13, 8), facecolor="white", sharey=True)
    fig.subplots_adjust(left=.32, right=.96, top=.82, bottom=.14, wspace=.24)
    panes = ((left, "Effect in originally failing pairs", "median_gain_change_in_original_failures_pp", (-.032, .27)),
             (right, "Highest gain floor across designs", "largest_all_case_floor_pp", (0., .245)))
    for axis, title, field, limits in panes:
        axis.barh(ypos, [row[field] for row in sample], color=colors, height=.63, zorder=3)
        axis.set_xlim(*limits)
        axis.set_title(title, loc="left", fontsize=13, fontweight="bold", color=ink, pad=10)
        axis.set_xlabel("Paired PCE gain (percentage points)", fontsize=10, color=ink)
        axis.tick_params(length=0, labelcolor=ink, pad=5)
        axis.grid(axis="x", color="#dce5eb", linewidth=.8)
        axis.spines[:].set_visible(False)
    left.axvline(0., color=ink, linewidth=1.)
    for guide in (.1, .2):
        right.axvline(guide, color=ink, linestyle="--", linewidth=.9)
    left.set_yticks(ypos, [LABELS[row["intervention"]] for row in sample], fontsize=9)
    left.set_ylim(len(sample) - .5, -.5)
    right.tick_params(labelleft=False)
    fig.text(.06, .94, "What limits MEG power gains?", color=ink, fontsize=23, fontweight="bold")
    fig.text(.06, .895, "0.80 eV PbSe nanorods / ZnO   |   1,344 designs × 720 model cases",
             color=muted, fontsize=11)
    fig.text(.06, .046, "Left shows change in MEG gain after each intervention. Right shows the highest minimum gain over all 720 cases.\n"
             "Dashed lines mark +0.10 and +0.20 points. Orange flags adverse treatment effects explored as model sensitivities.",
             color=muted, fontsize=9, linespacing=1.55)
    fig.savefig(output / "constraint_comparison.png", dpi=195)
    plt.close(fig)
