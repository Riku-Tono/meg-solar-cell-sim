"""Render modeled PbSe junction tradeoffs and the separate donor comparison."""

from collections import defaultdict

import matplotlib as mpl
import numpy as np
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle
from matplotlib.ticker import FixedLocator, LogLocator, NullFormatter, PercentFormatter, ScalarFormatter

from .davis_jv_plots import INK, MUTED, STYLE, _grid, _page, _save


TARGETS = (1.61, 2.52)
TARGET_COLORS = ("#087a79", "#873a78")
PROFILE_COLORS = ("#15596b", "#b46c22", "#744484", "#69834c")
OFFSET_COMPARISON = 0.15
EXTRAPOLATION = "#e9e5ed"


def _offset_axis(axis, offsets):
    axis.axvspan(OFFSET_COMPARISON, offsets[-1], color=EXTRAPOLATION, zorder=0)
    axis.axvline(OFFSET_COMPARISON, color=MUTED, linewidth=0.8, linestyle=(0, (2, 3)), zorder=2)
    ticks = (0, 0.05, 0.10, 0.15, 0.20, 0.23)
    axis.xaxis.set_major_locator(FixedLocator([tick for tick in ticks if offsets[0] <= tick <= offsets[-1]]))
    axis.tick_params(axis="x", labelsize=8.4)
    axis.set_xlim(offsets[0], offsets[-1])


def _target_layers(axis, offsets, times, field, method):
    field = np.ma.masked_invalid(field)
    if not field.count():
        return
    peak = field.max()
    if peak > TARGETS[0]:
        ceiling = max(peak + 1, TARGETS[-1] + 1)
        if method == "central":
            axis.contourf(offsets, times, field, levels=(*TARGETS, ceiling), colors=TARGET_COLORS, alpha=0.19)
        else:
            axis.contourf(offsets, times, field, levels=(*TARGETS, ceiling), colors="none", hatches=("///", "xxx"),
                          corner_mask=False)
    for target, color in zip(TARGETS, TARGET_COLORS, strict=True):
        if field.min() < target < peak:
            axis.contour(offsets, times, field, levels=(target,), colors=(color,), linewidths=1.5,
                         linestyles="--" if method == "central" else "solid", zorder=4, corner_mask=False)


def _target_regions(output, offsets, times, slices):
    figure = _page(
        "PCE targets across the conduction-band tradeoff",
        "0.80 eV Davis cell model with three pairs of retained interface and film defect strengths.",
        figsize=(12.2, 8.0),
    )
    axes = figure.subplots(2, len(slices), sharex=True, sharey=True, squeeze=False)
    figure.subplots_adjust(left=0.104, right=0.976, bottom=0.17, top=0.77, hspace=0.37, wspace=0.128)
    order = np.argsort(times)
    times = np.asarray(times)[order]
    for row_index, (key, name) in enumerate((("pce_on", "MEG enabled"), ("pce_off", "MEG disabled"))):
        for axis, design in zip(axes[row_index], slices, strict=True):
            _grid(axis)
            _offset_axis(axis, offsets)
            central = np.asarray(design[key])[order, :]
            worst = np.asarray(design[f"{key}_min"])[order, :]
            _target_layers(axis, offsets, times, central, "central")
            _target_layers(axis, offsets, times, worst, "robust")
            axis.set_ylim(times[0], times[-1])
            axis.yaxis.set_major_locator(FixedLocator([time for time in (25, 50, 75, 100) if times[0] <= time <= times[-1]]))
            worst_label = f"{np.nanmax(worst):.3f}% worst case" if np.isfinite(worst).any() else "fit-window limit"
            axis.text(0.045, 0.94, f"Peak PCE  {np.nanmax(central):.3f}% central  ·  {worst_label}",
                      transform=axis.transAxes, ha="left", va="top", fontsize=7.8, color=INK,
                      bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.80, "pad": 2.2}, zorder=5)
            if row_index == 0:
                axis.set_title(design["label"], fontsize=10.6, pad=19)
                axis.text(0.5, 1.025, f"Interface {design['interface_retained']:.3g}  ·  Film {design['film_retained']:.3g}",
                          transform=axis.transAxes, ha="center", va="bottom", color=MUTED, fontsize=8.5)
        box = axes[row_index, 0].get_position()
        figure.text(0.058, (box.y0 + box.y1) / 2, name, rotation=90, ha="center", va="center", weight="bold")

    handles = [Patch(facecolor=color, edgecolor="none", alpha=0.43, label=f"PCE ≥ {target:.2f}%")
               for target, color in zip(TARGETS, TARGET_COLORS, strict=True)]
    handles.extend((Line2D([], [], color=INK, linestyle="--", label="Central boundary"),
                    Line2D([], [], color=INK, linewidth=1.8, label="All-scenario boundary"),
                    Patch(facecolor=EXTRAPOLATION, edgecolor="none", label="High-offset comparison interval")))
    figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.079, 0.863), ncols=len(handles),
                  frameon=False, fontsize=8.4, columnspacing=1.35)
    figure.supxlabel(r"Increase in oxide conduction-band edge, $\Delta E_\mathrm{CBM}$ (eV)", x=0.539, y=0.100)
    figure.supylabel("Intrinsic transfer attempt time (ps)", x=0.021, y=0.467)
    figure.text(0.085, 0.064,
                "Color fill shows the highest central target attained. Solid lines and patterns identify fit-window-checked all-scenario regions.",
                color=MUTED, fontsize=8.5)
    figure.text(0.085, 0.040,
                "The shaded offset interval ends at Hoye’s mixed-phase comparator. These surfaces project to a hypothetical nanorod device.",
                color=MUTED, fontsize=8.5)
    return _save(figure, output, "band_target_regions.png")


def _profiles_by_time(profiles, label):
    keys = ("offset_ev", "voc_mv", "tau2_ps", "pce_on", "pce_off", "pce_add_on", "pce_sep_on",
            "case_min_on", "case_max_on")
    groups = defaultdict(lambda: defaultdict(list))
    selected = [row for row in profiles if row["label"] == label] or profiles
    for row in selected:
        time = np.atleast_1d(row["intrinsic_time_ps"])[0]
        for key in keys:
            values = np.atleast_1d(row[key])
            if key in ("case_min_on", "case_max_on"):
                values = np.where(row.get("all_voc_in_fit_windows", True), values, np.nan)
            groups[time][key].extend(values)
    result = []
    chosen_times = sorted({min(groups, key=lambda time: abs(time - wanted)) for wanted in (100, 75, 50, 25)}, reverse=True)
    for time in chosen_times:
        profile = groups[time]
        order = np.argsort(profile["offset_ev"])
        result.append((time, {key: np.asarray(values)[order] for key, values in profile.items()}))
    return result


def _tradeoff_profile(output, offsets, profiles, donor, label):
    figure = _page(
        "Higher junction voltage can come with slower extraction",
        "Modeled trajectories at intermediate retained defect strengths and the separate Hoye quantum-dot comparator.",
        figsize=(12.2, 8.5),
    )
    axes = figure.subplots(2, 2, sharex=True)
    figure.subplots_adjust(left=0.088, right=0.964, bottom=0.13, top=0.766, wspace=0.29, hspace=0.49)
    for axis in axes.flat:
        _grid(axis)
        _offset_axis(axis, offsets)

    profiles = _profiles_by_time(profiles, label)
    for index, (time, values) in enumerate(profiles):
        color = PROFILE_COLORS[index % len(PROFILE_COLORS)]
        label = f"{time:g} ps"
        axes[0, 0].plot(values["offset_ev"], values["voc_mv"], linewidth=1.8, color=color, label=label)
        axes[0, 1].plot(values["offset_ev"], values["tau2_ps"], linewidth=1.8, color=color, label=label)
    axes[0, 0].set(title="Simulated open-circuit voltage", ylabel=r"$V_\mathrm{oc}$ (mV)")
    axes[0, 1].set(title="Effective second-step transfer", ylabel="Transfer time (ps)", yscale="log")
    axes[0, 1].yaxis.set_major_locator(LogLocator(subs=(1., 2., 5.)))
    axes[0, 1].yaxis.set_major_formatter(ScalarFormatter())
    axes[0, 1].yaxis.set_minor_formatter(NullFormatter())

    time, selected = min(profiles, key=lambda profile: abs(profile[0] - 50))
    offset = selected["offset_ev"]
    pce_axis = axes[1, 0]
    pce_axis.fill_between(offset, selected["case_min_on"], selected["case_max_on"], color="#94b5c2", alpha=0.34,
                          linewidth=0, label="Coupled range within fit windows")
    pce_axis.plot(offset, selected["pce_on"], color=INK, linewidth=2, label="Coupled")
    pce_axis.plot(offset, selected["pce_add_on"], color="#a96524", linewidth=1.7, linestyle="--", label="Additive")
    pce_axis.plot(offset, selected["pce_sep_on"], color="#87447f", linewidth=1.6, linestyle=":", label="Separable pathways")
    pce_axis.set(title=f"PCE by model at {time:g} ps intrinsic time", ylabel="PCE with MEG (%)")
    pce_axis.legend(frameon=False, fontsize=7.4, ncols=2, loc="best")

    donor_axis = axes[1, 1]
    donor = sorted(donor, key=lambda point: point["offset_ev"])
    donor_offset = [point["offset_ev"] for point in donor]
    for key, label, color, marker in (("voc_v", r"$V_\mathrm{oc}$", "#15596b", "o"),
                                      ("jsc_ma_cm2", r"$|J_\mathrm{sc}|$", "#b46c22", "s")):
        baseline = abs(donor[0][key])
        normalized = [abs(point[key]) / baseline for point in donor]
        donor_axis.plot(donor_offset, normalized, marker=marker, color=color, linestyle="--", linewidth=1.2,
                        markersize=5.5, label=label, zorder=3, clip_on=False)
    donor_axis.set(title="Hoye quantum-dot results (digitized means)", ylabel="Relative to unalloyed ZnO")
    donor_axis.yaxis.set_major_formatter(PercentFormatter(xmax=1, decimals=0))
    donor_axis.legend(frameon=False, fontsize=8.1, loc="best")
    figure.supxlabel(r"Increase in oxide conduction-band edge, $\Delta E_\mathrm{CBM}$ (eV)", x=0.525, y=0.071)
    profile_handles, _ = axes[0, 0].get_legend_handles_labels()
    figure.legend(handles=profile_handles, title="Intrinsic transfer attempt time", loc="upper left",
                  bbox_to_anchor=(0.08, 0.872), ncols=len(profile_handles), frameon=False,
                  fontsize=8.6, title_fontsize=8.6, columnspacing=1.24)
    figure.text(0.085, 0.029,
                "The high-offset interval ends at the mixed-phase donor sample. Lines in the measured panel guide the eye between samples.",
                color=MUTED, fontsize=8.5)
    return _save(figure, output, "band_voltage_tradeoff.png")


def write_plots(output, offset_ev, intrinsic_time_ps, slices, profiles, donor):
    with mpl.rc_context({**STYLE, "hatch.color": MUTED, "hatch.linewidth": 0.6}):
        middle_label = slices[len(slices) // 2]["label"]
        return (_target_regions(output, offset_ev, intrinsic_time_ps, slices),
                _tradeoff_profile(output, offset_ev, profiles, donor, middle_label))


def write_material_slice(output, interface_axis, film_axis, panels):
    with mpl.rc_context({**STYLE, "hatch.color": MUTED, "hatch.linewidth": 0.6}):
        figure = _page(
            "PCE targets across retained defect strengths",
            "0.80 eV Davis cell model. Lower fractions represent stronger passivation.",
            figsize=(11.6, 8.5),
        )
        axes = figure.subplots(2, 2, sharex=True, sharey=True)
        figure.subplots_adjust(left=0.100, right=0.963, bottom=0.15, top=0.76, hspace=0.37, wspace=0.20)
        proxy_interface, proxy_film, proxy_time = 0.50, 4.2 / 5.8, 50
        for axis, panel in zip(axes.flat, panels, strict=True):
            central = np.asarray(panel["pce_on"]).T
            no_meg = np.asarray(panel["pce_off"]).T
            worst_valid = np.ma.masked_invalid(np.ma.asarray(panel["min_valid_on"]).T)
            peak = np.max(central)
            if peak > TARGETS[0]:
                ceiling = max(peak + 1, TARGETS[-1] + 1)
                axis.contourf(interface_axis, film_axis, central, levels=(*TARGETS, ceiling),
                              colors=TARGET_COLORS, alpha=0.19)
            if worst_valid.count() and worst_valid.max() > TARGETS[0]:
                axis.contourf(interface_axis, film_axis, worst_valid,
                              levels=(TARGETS[0], worst_valid.max() + 1), colors="none", hatches=("///",),
                              corner_mask=False, zorder=3)
            for field, style in ((central, "solid"), (no_meg, "--")):
                for target, color in zip(TARGETS, TARGET_COLORS, strict=True):
                    if np.min(field) < target < np.max(field):
                        axis.contour(interface_axis, film_axis, field, levels=(target,), colors=(color,),
                                     linewidths=1.55, linestyles=style, zorder=4)

            material_time = panel["intrinsic_time_ps"] >= proxy_time
            proxy_style = (0, (1.4, 2.4)) if material_time else (0, (1, 3))
            proxy_outline = Rectangle((proxy_interface, proxy_film), interface_axis[-1] - proxy_interface,
                                      film_axis[-1] - proxy_film, fill=False, edgecolor=MUTED,
                                      linewidth=1.25, linestyle=proxy_style, clip_on=False, zorder=5)
            axis.add_patch(proxy_outline)
            axis.text(0.985, 0.891, "Proxy-scale domain" if material_time else "Attempt time outside proxy range",
                      transform=axis.transAxes, ha="right", va="top", color=INK, fontsize=7.9,
                      bbox={"facecolor": "white", "edgecolor": "none", "alpha": 0.77, "pad": 2}, zorder=6)
            axis.set(xlim=(interface_axis[0], interface_axis[-1]), ylim=(film_axis[0], film_axis[-1]),
                     title=f"{1000 * panel['offset_ev']:+.0f} meV band shift  ·  {panel['intrinsic_time_ps']:g} ps attempt")
            _grid(axis)

        handles = [Patch(facecolor=color, edgecolor="none", alpha=0.43, label=f"PCE ≥ {target:.2f}%")
                   for target, color in zip(TARGETS, TARGET_COLORS, strict=True)]
        handles.extend((Line2D([], [], color=INK, linewidth=1.7, label="MEG enabled"),
                        Line2D([], [], color=INK, linestyle="--", label="MEG disabled"),
                        Patch(facecolor="none", edgecolor=MUTED, hatch="///", label="All-scenario 1.61%"),
                        Line2D([], [], color=MUTED, linestyle=":", label="Proxy defect bounds")))
        figure.legend(handles=handles, loc="upper left", bbox_to_anchor=(0.080, 0.864), ncols=len(handles),
                      frameon=False, fontsize=8.4, columnspacing=1.35)
        figure.supxlabel("Retained ZnO/PbSe interface defect strength", x=0.526, y=0.087)
        figure.supylabel("Retained PbSe film defect strength", x=0.024, y=0.458)
        figure.text(0.085, 0.055,
                    "Fill uses the MEG-enabled central prediction. Hatching requires every scenario to pass the voltage-window check.",
                    color=MUTED, fontsize=8.5)
        figure.text(0.085, 0.030,
                    "The dotted box marks interface ≥ 0.50 and film ≥ 0.724. The proxy domain also requires an attempt time of at least 50 ps.",
                    color=MUTED, fontsize=8.5)
        return _save(figure, output, "defect_target_regions.png")
