"""Static plots of the AM1.5G step-yield break-even model."""

from __future__ import annotations

from pathlib import Path

import matplotlib as mpl
import numpy as np
from matplotlib import patheffects
from matplotlib.backends.backend_agg import FigureCanvasAgg
from matplotlib.colors import TwoSlopeNorm
from matplotlib.figure import Figure
from matplotlib.ticker import MultipleLocator, PercentFormatter

from .loss import (
    availability_fraction,
    max_external_loss,
    relative_current_gain,
    relative_power_change,
    required_extra_collection,
)


def _figure(title: str, gap_ev: float, detail: str):
    figure = Figure(figsize=(12.0, 4.8), layout="constrained")
    FigureCanvasAgg(figure)
    figure.suptitle(title, fontsize=19, fontweight="bold", ha="left", x=0.025)
    spec = figure.add_gridspec(2, 3, height_ratios=[0.12, 1.0])
    caption = figure.add_subplot(spec[0, :])
    caption.set_axis_off()
    caption.text(
        0, 0.45,
        rf"AM1.5G  •  $E_g={gap_ev:g}\,\mathrm{{eV}}$  •  "
        "Same-gap reference with full absorption and first-pair collection\n" + detail,
        color="#38495c",
        va="center",
    )
    axes = [figure.add_subplot(spec[1, column]) for column in range(3)]
    return figure, axes


def _outline_line(line):
    line.set_path_effects([
        patheffects.Stroke(linewidth=3.6, foreground="white", alpha=0.92),
        patheffects.Normal(),
    ])


def _threshold_vs_loss(spectrum, output: Path, gap_ev: float) -> Path:
    threshold = np.linspace(2.0, 4.0, 241)
    availability = availability_fraction(spectrum, gap_ev, threshold)
    # The axes adapt if the caller changes the bandgap.
    maximum_loss = 100 * max_external_loss(availability.max())
    loss_limit = max(15, min(100, 5 * np.ceil(1.12 * maximum_loss / 5)))
    loss_percent = np.linspace(0.0, loss_limit, 201)
    span = max(loss_limit, 100 * availability.max())
    norm = TwoSlopeNorm(vmin=-span, vcenter=0.0, vmax=span)

    fig, axes = _figure(
        "When does MEG increase maximum power?", gap_ev,
        "MEG wins below the solid line. The dotted line marks the threshold at 2.5 times the gap.",
    )
    for ax, (probability, collection) in zip(axes, [(0.70, 0.50), (0.70, 1.0), (1.0, 1.0)]):
        gain = relative_current_gain(availability, probability, collection)
        change_percent = 100 * relative_power_change(gain[None, :], loss_percent[:, None] / 100)
        mesh = ax.pcolormesh(
            threshold, loss_percent, change_percent, cmap="RdBu", norm=norm, shading="nearest",
        )
        line, = ax.plot(
            threshold, 100 * max_external_loss(gain), color="#172638", linewidth=1.5, zorder=4,
        )
        _outline_line(line)
        ax.axvline(2.5, color="#40566e", linewidth=0.9, alpha=0.9, linestyle=":")
        ax.set(
            title=f"Generation {probability:.0%}  •  Collection {collection:.0%}",
            xlabel=r"MEG threshold $E_{\rm th}/E_g$",
            xlim=(2.0, 4.0),
            ylim=(0.0, loss_limit),
        )
        ax.xaxis.set_major_locator(MultipleLocator(0.5))
        ax.yaxis.set_major_locator(MultipleLocator(5 if loss_limit <= 30 else 10))
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    axes[0].set_ylabel(r"Relative drop in $V_{\rm oc}\times FF$")
    axes[-1].legend(
        handles=[line], labels=["Equal power (0%)"], loc="upper right",
        framealpha=0.95, edgecolor="none",
    )

    bar = fig.colorbar(mesh, ax=axes, pad=0.02, fraction=0.035)
    bar.set_label("Relative change in maximum power")
    bar.ax.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))

    path = output / "threshold_vs_loss.png"
    fig.savefig(path, dpi=190)
    return path


def _generation_vs_collection(spectrum, output: Path, gap_ev: float) -> Path:
    thresholds = (2.0, 2.5, 3.0)
    availability = availability_fraction(spectrum, gap_ev, thresholds)
    samples = np.linspace(0.0, 100.0, 201)
    max_loss = max(1, 5 * np.ceil(20 * max_external_loss(availability.max())))
    loss_levels = (1.0, 2.5, 5.0, 10.0)
    line_colors = ("#ffffff", "#ffe29b", "#ffa884", "#f7b2e0")

    fig, axes = _figure(
        "How much voltage and fill-factor loss can MEG offset?", gap_ev,
        "Each contour marks equal power at its labeled loss. More collection at fixed generation favors MEG.",
    )
    for ax, ratio, available in zip(axes, thresholds, availability):
        gain = relative_current_gain(available, samples[None, :] / 100, samples[:, None] / 100)
        loss_percent = 100 * max_external_loss(gain)
        mesh = ax.pcolormesh(
            samples, samples, loss_percent, cmap="cividis", vmin=0, vmax=max_loss, shading="nearest",
        )
        for level, color in zip(loss_levels, line_colors):
            if level >= loss_percent.max():
                continue
            contour = ax.contour(
                samples, samples, loss_percent, levels=[level], colors=[color], linewidths=1.6,
            )
            contour.set_path_effects([
                patheffects.Stroke(linewidth=3.1, foreground="#1d2a3c", alpha=0.82),
                patheffects.Normal(),
            ])
            # At equal generation and collection probabilities, each is the
            # square root of the required product. Label the contour there.
            required_product = required_extra_collection(available, 1.0, level / 100)
            diagonal = 100 * np.sqrt(required_product)
            label = ax.clabel(contour, fmt="%g%%", fontsize=9, manual=[(diagonal, diagonal)])
            for text in label:
                text.set_path_effects([
                    patheffects.Stroke(linewidth=2, foreground="#1d2a3c"),
                    patheffects.Normal(),
                ])

        ax.set(
            title=rf"Threshold ${ratio:.1f}\,E_g$",
            xlabel="Extra-pair generation probability",
            xlim=(0, 100),
            ylim=(0, 100),
        )
        ax.xaxis.set_major_locator(MultipleLocator(25))
        ax.yaxis.set_major_locator(MultipleLocator(25))
        ax.xaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
        ax.yaxis.set_major_formatter(PercentFormatter(xmax=100, decimals=0))
    axes[0].set_ylabel("Extra-pair collection probability")

    bar = fig.colorbar(mesh, ax=axes, pad=0.02, fraction=0.035)
    bar.set_label(r"Break-even drop in $V_{\rm oc}\times FF$")
    bar.locator = MultipleLocator(5 if max_loss >= 15 else 1 if max_loss >= 5 else 0.25)
    bar.formatter = PercentFormatter(xmax=100, decimals=0 if max_loss >= 5 else 2)
    bar.update_ticks()

    path = output / "generation_vs_collection.png"
    fig.savefig(path, dpi=190)
    return path


def write_plots(spectrum, output_dir: str | Path, eg_ev: float = 1.1) -> list[Path]:
    """Write the two break-even figures and return their paths."""
    output = Path(output_dir)
    output.mkdir(parents=True, exist_ok=True)
    with mpl.rc_context({
        "font.size": 10,
        "text.color": "#172638",
        "axes.labelcolor": "#172638",
        "axes.titlecolor": "#172638",
        "axes.edgecolor": "#627386",
        "axes.spines.top": False,
        "axes.spines.right": False,
        "xtick.color": "#38495c",
        "ytick.color": "#38495c",
    }):
        return [
            _threshold_vs_loss(spectrum, output, eg_ev),
            _generation_vs_collection(spectrum, output, eg_ev),
        ]
