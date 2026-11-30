"""Reproduce the PbSe quantum-dot and nanorod comparisons under ASTM G173-03."""

import argparse
import csv
from dataclasses import dataclass
from itertools import product
from pathlib import Path

import numpy as np
from scipy.constants import elementary_charge
from scipy.optimize import brentq

from .loss import availability_fraction, max_external_loss
from .spectrum import HC_EV_NM, Spectrum

PROJECT = Path(__file__).resolve().parent.parent
LOSS_LEVELS = (0.01, 0.025, 0.05, 0.10)


@dataclass(frozen=True)
class Device:
    source: str
    name: str
    gap_ev: float
    threshold: tuple[float, float, float]
    baseline: tuple[float, float, float]


DEVICES = (
    Device("semonin", "QD 0.72", 0.72, (2.58, 2.61, 2.80), (0.80, 0.85, 0.90)),
    Device("semonin", "QD 0.83", 0.83, (2.58, 2.61, 2.80), (0.80, 0.85, 0.90)),
    Device("semonin", "QD 0.98", 0.98, (2.58, 2.61, 2.80), (0.80, 0.85, 0.90)),
    Device("davis", "NR 0.80", 0.80, (2.00, 2.50, 2.90), (0.80, 0.90, 1.00)),
    Device("davis", "NR 0.95", 0.95, (2.00, 2.50, 2.90), (0.80, 0.90, 1.00)),
    Device("davis", "NR 1.05", 1.05, (2.00, 2.50, 2.90), (0.80, 0.90, 1.00)),
)


def _read_curves(directory, device):
    with (directory / f"{device.source}.csv").open(encoding="utf-8-sig", newline="") as stream:
        rows = [row for row in csv.DictReader(stream) if float(row["gap_ev"]) == device.gap_ev]
    if not rows:
        raise ValueError(f"No spectral data for {device.name}")
    curves = {}
    for column in rows[0].keys() - {"gap_ev", "energy_ev"}:
        points = sorted(
            (HC_EV_NM / float(row["energy_ev"]), float(row[column]))
            for row in rows if row[column] and row[column].lower() != "nan"
        )
        if not points:
            continue
        wavelength, values = np.array(points).T
        if np.any(np.diff(wavelength) <= 0) or not np.all(np.isfinite(values)):
            raise ValueError(f"Invalid wavelength grid or data for {device.name}, {column}")
        curves[column] = wavelength, values
    return curves


class SpectralComparison:
    def __init__(self, spectrum, curves, device, max_step_nm):
        first, last = spectrum.wavelength_nm[[0, -1]]
        fine = np.linspace(first, last, int(np.ceil((last - first) / max_step_nm)) + 1)
        knots = np.concatenate([points[0] for points in curves.values()])
        knots = knots[(knots >= first) & (knots <= last)]
        self.wavelength = np.unique(np.r_[spectrum.wavelength_nm, fine, knots])
        self.current_density = elementary_charge * 0.1 * np.interp(
            self.wavelength, spectrum.wavelength_nm, spectrum.photon_flux_m2_s_nm,
        )
        self.device = device
        self.ratio = HC_EV_NM / self.wavelength / device.gap_ev
        self.eqe = self._interpolate(curves["eqe"])
        self.has_eqe = self._support(curves["eqe"])
        self.eqe = np.maximum(self.eqe, 0.0)
        self.total = self.integrate(self.eqe)
        last_eqe_nm, last_eqe = curves["eqe"][0][-1], self.eqe[self.has_eqe][-1]
        gap_nm = HC_EV_NM / device.gap_ev
        self.edge_tail = 0.0
        if gap_nm > last_eqe_nm:
            # Sensitivity to the unmeasured near-IR interval, at unchanged MEG current.
            tail = last_eqe * np.clip((gap_nm - self.wavelength) / (gap_nm - last_eqe_nm), 0, 1)
            self.edge_tail = self.integrate(np.where(self.wavelength > last_eqe_nm, tail, 0.0))
        self.tmm_support = self.has_eqe & self._support(curves["absorptance"])
        self.optical_support = self.tmm_support.copy()
        nominal = self._interpolate(curves["absorptance"])
        if device.source == "davis":
            # Davis also measured R and used EQE/(1-R) as a lower IQE bound.
            # Use its denominator where the published PbSe TMM grid ends.
            reflected_support = self.has_eqe & self._support(curves["reflectance"])
            nominal = np.where(~self.tmm_support & reflected_support, 1 - self._interpolate(curves["reflectance"]), nominal)
            self.optical_support |= reflected_support
        self.absorption = {"nominal": nominal}
        for column in ("absorptance_low", "absorptance_high"):
            if column in curves:
                # Where an optical sensitivity trace ends, use central A.
                values = self._interpolate(curves[column])
                self.absorption[column] = np.where(self._support(curves[column]), values, self.absorption["nominal"])
        for column in self.absorption:
            self.absorption[column] = np.where(self.optical_support, np.clip(self.absorption[column], 0.0, 1.0), 0.0)
        self.published = {
            col: self.integrate(np.maximum(self._interpolate(curves[col]), 0.0))
            for col in ("published_delta_eqe_100", "published_delta_eqe_80") if col in curves
        }
        self.nmax = np.maximum(np.floor(self.ratio) - 1, 0)

    def _interpolate(self, series):
        wavelength, values = series
        return np.interp(self.wavelength, wavelength, values, left=0.0, right=0.0)

    def _support(self, series):
        wavelength, _ = series
        return (self.wavelength >= wavelength[0]) & (self.wavelength <= wavelength[-1])

    def integrate(self, response, threshold=None):
        """Return mA/cm². End the quadrature at the exact threshold wavelength."""
        density = response * self.current_density
        if threshold is None:
            return float(np.trapezoid(density, self.wavelength))
        last = HC_EV_NM / (threshold * self.device.gap_ev)
        end = np.searchsorted(self.wavelength, last)
        if end == 0:
            return 0.0
        result = np.trapezoid(density[:end], self.wavelength[:end])
        if end < len(self.wavelength):
            last_density = np.interp(last, self.wavelength[end - 1:end + 1], density[end - 1:end + 1])
            result += (last - self.wavelength[end - 1]) * (density[end - 1] + last_density) / 2
        return float(result)

    def spectral_case(self, threshold, baseline, optics="nominal"):
        absorptance = self.absorption[optics]
        # Assume the measured response is the non-MEG response below threshold.
        # Above it, assign only the positive excess over the specified first-pair baseline.
        delta_eqe = np.minimum(np.maximum(self.eqe - absorptance * baseline, 0.0), absorptance * self.nmax)
        delta = self.integrate(delta_eqe, threshold)
        base = self.total - delta
        available = self.integrate(absorptance, threshold)
        return {
            "device": self.device.name,
            "threshold_ratio": threshold,
            "baseline_iqe": baseline,
            "optics": optics,
            "delta_jsc_ma_cm2": delta,
            "jsc_without_meg_ma_cm2": base,
            "jsc_total_ma_cm2": self.total,
            "fractional_current_gain": delta / base,
            "break_even_loss": delta / self.total,
            "optical_availability": available / base,
            "product": delta / available,
        }

    def ramp_current(self, threshold, slope):
        response = np.clip(slope * (self.ratio - threshold), 0.0, 1.0)
        return self.integrate(self.absorption["nominal"] * response, threshold)

    def comparison(self, spectrum):
        device = self.device
        low_r, r, high_r = device.threshold
        central = self.spectral_case(r, device.baseline[1])
        cases = [
            self.spectral_case(t, b, a)
            for t, b, a in product(device.threshold, device.baseline, self.absorption)
        ]
        base = central["jsc_without_meg_ma_cm2"]
        delta = central["delta_jsc_ma_cm2"]
        absorptance = self.absorption["nominal"]
        window = np.abs(self.ratio * device.gap_ev - 3.30) <= 0.10
        optical_window = self.integrate(absorptance * window)
        uv_excess = np.clip(self.eqe - absorptance * device.baseline[1], 0.0, absorptance)
        anchor = self.integrate(uv_excess * window) / optical_window
        anchor_slope = anchor / (3.30 / device.gap_ev - r)
        # This second ramp is calibrated to the measured integrated excess, for threshold-only sensitivity.
        max_two_pair = self.ramp_current(r, 1e6)
        calibrated_slope = brentq(lambda slope: self.ramp_current(r, slope) - delta, 0, 1e6) if delta < max_two_pair else None
        summary = {
            **central,
            "gap_ev": device.gap_ev,
            "threshold_low": low_r,
            "threshold_nominal": r,
            "threshold_high": high_r,
            "threshold_nominal_ev": r * device.gap_ev,
            "threshold_nominal_nm": HC_EV_NM / (r * device.gap_ev),
            "legacy_full_absorption_fraction": float(availability_fraction(spectrum, device.gap_ev, r)),
            "eqe_gt_one_delta_jsc_ma_cm2": self.integrate(np.maximum(self.eqe - self.has_eqe, 0.0)),
            "linear_ir_tail_jsc_ma_cm2": self.edge_tail,
            "break_even_loss_with_linear_ir_tail": delta / (self.total + self.edge_tail),
            "near_uv_anchor_3_2_to_3_4_ev": anchor,
            "anchor_step_delta_jsc_ma_cm2": anchor * self.integrate(absorptance, r),
            "anchor_ramp_delta_jsc_ma_cm2": self.ramp_current(r, anchor_slope),
            "legacy_35_full_absorption_delta_jsc_ma_cm2": 0.35 * elementary_charge * 0.1 * float(spectrum.photons_above(r * device.gap_ev)),
            "step_35_optical_delta_jsc_ma_cm2": 0.35 * self.integrate(absorptance, r),
            "solar_calibrated_ramp_slope": calibrated_slope,
            "solar_calibrated_ramp_delta_jsc_at_2eg_ma_cm2": self.ramp_current(2, calibrated_slope) if calibrated_slope is not None else None,
            "optical_range_min_ev": float((self.ratio * device.gap_ev)[self.optical_support].min()),
            "optical_range_max_ev": float((self.ratio * device.gap_ev)[self.optical_support].max()),
            "tmm_range_max_ev": float((self.ratio * device.gap_ev)[self.tmm_support].max()),
            "eqe_range_min_ev": float((self.ratio * device.gap_ev)[self.has_eqe].min()),
            "eqe_range_max_ev": float((self.ratio * device.gap_ev)[self.has_eqe].max()),
            "published_delta_eqe_100_jsc_ma_cm2": self.published.get("published_delta_eqe_100"),
            "published_delta_eqe_80_jsc_ma_cm2": self.published.get("published_delta_eqe_80"),
        }
        for baseline in (100, 80):
            published = self.published.get(f"published_delta_eqe_{baseline}")
            summary[f"published_baseline_{baseline}_current_gain"] = published / (self.total - published) if published is not None else None
            summary[f"published_baseline_{baseline}_break_even_loss"] = published / self.total if published is not None else None
        for key in ("delta_jsc_ma_cm2", "fractional_current_gain", "break_even_loss", "product", "optical_availability"):
            summary[f"{key}_low"] = min(case[key] for case in cases)
            summary[f"{key}_high"] = max(case[key] for case in cases)

        boundaries = []
        for threshold in np.linspace(2.0, 4.0, 121):
            available = float(availability_fraction(spectrum, device.gap_ev, threshold))
            boundaries.append({
                "device": device.name,
                "threshold_ratio": threshold,
                "legacy_loss_35": float(max_external_loss(0.35 * available)),
                "legacy_loss_70": float(max_external_loss(0.70 * available)),
                "legacy_loss_100": float(max_external_loss(available)),
                "calibrated_ramp_loss": (
                    float(max_external_loss(self.ramp_current(threshold, calibrated_slope) / base))
                    if calibrated_slope is not None else None
                ),
            })

        targets = []
        for loss in LOSS_LEVELS:
            required = base * loss / (1.0 - loss)
            threshold_only = None
            if calibrated_slope is not None and self.ramp_current(2, calibrated_slope) >= required:
                threshold_only = brentq(lambda t: self.ramp_current(t, calibrated_slope) - required, 2, 10)
            targets.append({
                "device": device.name,
                "assumed_voc_ff_loss": loss,
                "relative_pmax_change": (1.0 + delta / base) * (1.0 - loss) - 1.0,
                "relative_pmax_change_low": (1.0 + summary["fractional_current_gain_low"]) * (1.0 - loss) - 1.0,
                "relative_pmax_change_high": (1.0 + summary["fractional_current_gain_high"]) * (1.0 - loss) - 1.0,
                "required_delta_jsc_ma_cm2": required,
                "extra_delta_jsc_needed_ma_cm2": max(0.0, required - delta),
                "required_current_multiplier": required / delta if delta > 0 else np.inf,
                "required_step_product": required / central["optical_availability"] / base,
                "required_recovery_if_generation_70_percent": required / central["optical_availability"] / base / 0.70,
                "voc_ff_loss_reduction_needed_fraction_points": max(0.0, loss - central["break_even_loss"]),
                "relative_voc_ff_improvement_needed": max(0.0, (1.0 - central["break_even_loss"]) / (1.0 - loss) - 1.0),
                "largest_threshold_ratio_at_fixed_ramp_slope": threshold_only,
                "threshold_reduction_ev": max(0.0, r - threshold_only) * device.gap_ev if threshold_only is not None else None,
            })
        return summary, cases, boundaries, targets


def _csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)


def run(spectrum_path, directory, output):
    spectrum = Spectrum.from_file(spectrum_path)
    output.mkdir(parents=True, exist_ok=True)
    summaries, cases, boundaries, targets, checks = [], [], [], [], []
    for device in DEVICES:
        curves = _read_curves(directory, device)
        comparison = SpectralComparison(spectrum, curves, device, max_step_nm=0.25)
        summary, device_cases, device_boundaries, device_targets = comparison.comparison(spectrum)
        refined = SpectralComparison(spectrum, curves, device, max_step_nm=0.125)
        central_refined = refined.spectral_case(device.threshold[1], device.baseline[1])
        for metric in ("delta_jsc_ma_cm2", "jsc_total_ma_cm2"):
            difference = abs(summary[metric] - central_refined[metric])
            if difference > 0.01:
                raise ValueError(f"Integration failed to converge for {device.name}: {metric}, {difference:.5f} mA/cm²")
            checks.append({"device": device.name, "metric": metric, "absolute_difference_ma_cm2": difference})
        summaries.append(summary)
        cases.extend(device_cases)
        boundaries.extend(device_boundaries)
        targets.extend(device_targets)
    for name, rows in (("summary", summaries), ("scenarios", cases), ("boundaries", boundaries), ("targets", targets), ("integration_checks", checks)):
        _csv(output / f"{name}.csv", rows)

    from .material_plots import write_material_plots

    write_material_plots(output, summaries, boundaries)
    print(f"Material comparison results: {output.resolve()}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip")
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "materials")
    args = parser.parse_args()
    run(args.spectrum, args.data_dir, args.output_dir)


if __name__ == "__main__":
    main()
