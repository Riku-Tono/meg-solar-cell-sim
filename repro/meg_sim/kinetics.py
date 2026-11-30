"""Compare short-circuit PbSe nanorod kinetics using the Davis spectra and AM1.5G."""

import argparse
import math
from dataclasses import dataclass, replace
from itertools import product
from pathlib import Path

import numpy as np
from scipy.linalg import expm
from scipy.optimize import brentq

from .loss import max_external_loss, relative_power_change
from .materials import DEVICES, PROJECT, SpectralComparison, _read_curves, _csv
from .spectrum import Spectrum


LOSSES = (0.05, 0.10)
DEVICES_NR = tuple(device for device in DEVICES if device.source == "davis")
CHAMPIONS = {0.80: (23.5, 0.08, 0.28, 0.54), 0.95: (22.6, 0.19, 0.37, 1.61), 1.05: (21.0, 0.29, 0.41, 2.52)}


@dataclass(frozen=True)
class Rates:
    """Effective first-order rates in ps^-1 and their time constants in ps."""

    tau_auger_ps: float = 300.0
    tau_trion_ps: float = 150.0
    tau_extract_ps: float = 100.0
    tau_release_ps: float = 500.0
    tau_trap_recomb_ps: float = 200.0
    trap_capture_per_ps: float = 0.005
    cooling_per_ps: float = 1.0

    @property
    def trap_loss_per_ps(self):
        return self.trap_capture_per_ps * self.tau_release_ps / (self.tau_release_ps + self.tau_trap_recomb_ps)

    def loss_rates(self, model):
        auger = 1.0 / self.tau_auger_ps
        if model == "minimal":
            return auger, 0.0
        return auger + self.trap_loss_per_ps, 1.0 / self.tau_trion_ps + self.trap_loss_per_ps

    def collection(self, model):
        loss_b, loss_i = self.loss_rates(model)
        return 1.0 / ((1.0 + self.tau_extract_ps * loss_b) * (1.0 + self.tau_extract_ps * loss_i))

    def extraction_limit(self, model, required_collection):
        """Largest allowable transfer time, for equal first and second times in the extended model."""
        if required_collection >= 1.0:
            return math.nan
        loss_b, loss_i = self.loss_rates(model)
        inverse_excess = 1.0 / required_collection - 1.0
        loss_sum = loss_b + loss_i
        return 2.0 * inverse_excess / (loss_sum + math.sqrt(loss_sum**2 + 4.0 * loss_b * loss_i * inverse_excess))


RATE_REFERENCE = Rates()
# These ranges are scenarios, not confidence intervals. Only colloidal neutral-biexciton and cooling data inform their scale.
RANGES = {
    "tau_auger_ps": (100.0, 800.0),
    "tau_trion_ps": (30.0, 300.0),
    "tau_extract_ps": (5.0, 1000.0),
    "tau_release_ps": (50.0, 10000.0),
    "tau_trap_recomb_ps": (50.0, 10000.0),
    "trap_capture_per_ps": (0.0, 0.020),
    "cooling_per_ps": (0.25, 4.0),
    "meg_per_ps": (0.05, 20.0),
}
RECOVERY_SLOW = Rates(tau_auger_ps=100, tau_trion_ps=30, tau_release_ps=10000,
                      tau_trap_recomb_ps=50, trap_capture_per_ps=0.020)
RECOVERY_FAST = Rates(tau_auger_ps=800, tau_trion_ps=300, trap_capture_per_ps=0)


class SolarKinetics:
    def __init__(self, comparison):
        self.spectrum = comparison
        device = comparison.device
        self.threshold = device.threshold[1]
        self.excess = np.maximum(comparison.ratio - self.threshold, 0)
        self.absorption = comparison.absorption["nominal"]
        self.eligible = comparison.integrate(self.absorption, self.threshold)
        observed = comparison.spectral_case(self.threshold, device.baseline[1])
        self.j0 = observed["jsc_without_meg_ma_cm2"]
        self.measured_delta_proxy = observed["delta_jsc_ma_cm2"]

    def generation(self, meg_to_cooling):
        hazard = meg_to_cooling * self.excess
        p2 = hazard / (1.0 + hazard)
        return self.spectrum.integrate(self.absorption * p2, self.threshold) / self.eligible

    def rate_ratio(self, probability):
        if not 0 <= probability < 1:
            return math.nan
        if probability == 0:
            return 0.0
        # Integrate the step support independently of the fitted kinetic scale.
        limit = self.generation(1e10)
        if probability >= limit:
            return math.nan
        return brentq(lambda ratio: self.generation(ratio) - probability, 0.0, 1e10)

    def current(self, meg_per_ps, rates, model):
        return self.eligible * self.generation(meg_per_ps / rates.cooling_per_ps) * rates.collection(model)

    def required_product(self, loss):
        return self.j0 * loss / ((1 - loss) * self.eligible)


def _trajectory_yield(hot_excess, meg_per_ps, rates, model):
    """Evaluate the independent single-photon rate equations at late time."""
    hot, biexciton, transferred, trap_b, trap_i, collected, lost = range(7)
    generator = np.zeros((7, 7))

    def transition(start, end, rate):
        generator[end, start] += rate
        generator[start, start] -= rate

    transition(hot, biexciton, meg_per_ps * hot_excess)
    transition(hot, lost, rates.cooling_per_ps)
    transition(biexciton, lost, 1 / rates.tau_auger_ps)
    if model == "minimal":
        transition(biexciton, collected, 1 / rates.tau_extract_ps)
    else:
        transition(biexciton, transferred, 1 / rates.tau_extract_ps)
        transition(transferred, collected, 1 / rates.tau_extract_ps)
        transition(transferred, lost, 1 / rates.tau_trion_ps)
        for mobile, trap in ((biexciton, trap_b), (transferred, trap_i)):
            transition(mobile, trap, rates.trap_capture_per_ps)
            transition(trap, mobile, 1 / rates.tau_release_ps)
            transition(trap, lost, 1 / rates.tau_trap_recomb_ps)
    return expm(1e6 * generator)[:, hot], collected


def _targets(device, solar, rates):
    anchors, curves = [], []
    for loss, model in product(LOSSES, ("minimal", "extended")):
        target_product = solar.required_product(loss)
        at_fixed_time = target_product / rates.collection(model)
        ratio = solar.rate_ratio(at_fixed_time)
        loss_b, loss_i = rates.loss_rates(model)
        first_limit = (0.50 / target_product / (1 + loss_i * rates.tau_extract_ps) - 1) / loss_b
        second_limit = (0.50 / target_product / (1 + loss_b * rates.tau_extract_ps) - 1) / loss_i if loss_i > 0 else math.nan
        anchors.append({
            "device": device.name,
            "gap_ev": device.gap_ev,
            "loss": loss,
            "model": model,
            "required_delta_jsc_ma_cm2": target_product * solar.eligible,
            "required_product": target_product,
            "p_min_perfect_collection": target_product,
            "p_required_at_100_ps": at_fixed_time,
            "meg_to_cooling_ratio_at_100_ps": ratio,
            "meg_per_ps_at_nominal_cooling_and_100_ps": ratio * rates.cooling_per_ps,
            **{f"tau_extract_max_ps_at_p{int(p * 100)}": rates.extraction_limit(model, target_product / p)
               for p in (0.30, 0.50, 0.70, 0.90)},
            **{f"k_extract_min_per_ps_at_p{int(p * 100)}": 1.0 / rates.extraction_limit(model, target_product / p)
               for p in (0.30, 0.50, 0.70, 0.90)},
            "tau_extract_low_ps_at_p50": RECOVERY_SLOW.extraction_limit(model, target_product / 0.50),
            "tau_extract_high_ps_at_p50": RECOVERY_FAST.extraction_limit(model, target_product / 0.50),
            "tau_extract_low_ps_at_p70": RECOVERY_SLOW.extraction_limit(model, target_product / 0.70),
            "tau_extract_high_ps_at_p70": RECOVERY_FAST.extraction_limit(model, target_product / 0.70),
            "tau_first_max_ps_at_p50_second_100_ps": first_limit if model == "extended" and first_limit > 0 else math.nan,
            "tau_second_max_ps_at_p50_first_100_ps": second_limit if second_limit > 0 else math.nan,
        })
        for p in np.linspace(0.0, 1.0, 301):
            required_collection = target_product / p if p > 0 else math.inf
            curves.append({
                "device": device.name,
                "gap_ev": device.gap_ev,
                "loss": loss,
                "model": model,
                "generation_probability": p,
                "tau_extract_max_ps": rates.extraction_limit(model, required_collection),
                "tau_extract_low_ps": RECOVERY_SLOW.extraction_limit(model, required_collection),
                "tau_extract_high_ps": RECOVERY_FAST.extraction_limit(model, required_collection),
            })
    return anchors, curves


def _rate_sensitivity(device, solar, rates, meg_per_ps):
    delta = solar.current(meg_per_ps, rates, "extended")
    rows = []
    for parameter, (low, high) in RANGES.items():
        nominal = meg_per_ps if parameter == "meg_per_ps" else getattr(rates, parameter)

        def evaluate(value):
            if parameter == "meg_per_ps":
                return solar.current(value, rates, "extended")
            return solar.current(meg_per_ps, replace(rates, **{parameter: value}), "extended")

        elasticity = math.log(evaluate(nominal * 1.001) / evaluate(nominal / 1.001)) / (2 * math.log(1.001))
        for label, value in (("low", low), ("nominal", nominal), ("high", high)):
            value_delta = evaluate(value)
            rows.append({
                "device": device.name,
                "parameter": parameter,
                "scenario": label,
                "value": value,
                "delta_jsc_ma_cm2": value_delta,
                "relative_delta_jsc_change": value_delta / delta - 1.0,
                "break_even_loss": float(max_external_loss(value_delta / solar.j0)),
                "local_log_elasticity_delta_current": elasticity,
            })
    return rows


def _priorities(device, solar, rates, meg_per_ps):
    actions = (
        ("baseline", rates, meg_per_ps),
        ("extraction", replace(rates, tau_extract_ps=rates.tau_extract_ps / 2), meg_per_ps),
        ("meg", rates, 2 * meg_per_ps),
        ("cooling", replace(rates, cooling_per_ps=rates.cooling_per_ps / 2), meg_per_ps),
        ("auger", replace(rates, tau_auger_ps=2 * rates.tau_auger_ps), meg_per_ps),
        ("trion", replace(rates, tau_trion_ps=2 * rates.tau_trion_ps), meg_per_ps),
        ("trapping", replace(rates, trap_capture_per_ps=rates.trap_capture_per_ps / 2), meg_per_ps),
        ("voltage_loss", rates, meg_per_ps),
    )
    nom_delta = solar.current(meg_per_ps, rates, "extended")
    rows = []
    for loss, (lever, moved_rates, moved_meg) in product(LOSSES, actions):
        effective_loss = loss / 2 if lever == "voltage_loss" else loss
        delta = solar.current(moved_meg, moved_rates, "extended")
        power = relative_power_change(delta / solar.j0, effective_loss)
        rows.append({
            "device": device.name,
            "gap_ev": device.gap_ev,
            "loss": loss,
            "lever": lever,
            "delta_jsc_ma_cm2": delta,
            "actual_assumed_loss": effective_loss,
            "relative_pmax_change": float(power),
            "relative_pmax_improvement_points": float(power - relative_power_change(nom_delta / solar.j0, loss)) * 100,
        })
    return rows


def _comparison_rows(device, solar, rates, probability):
    rows = []
    for label, model, selected in (("minimal", "minimal", rates), ("sequential_without_traps", "extended", replace(rates, trap_capture_per_ps=0)),
                                   ("extended", "extended", rates)):
        collection = selected.collection(model)
        delta = solar.eligible * probability * collection
        matched_p = solar.measured_delta_proxy / (solar.eligible * collection)
        rows.append({
            "device": device.name,
            "model": label,
            "generation_at_common_assumed_rates": probability,
            "collection_at_common_assumed_rates": collection,
            "delta_jsc_at_common_rates_ma_cm2": delta,
            "break_even_loss_at_common_rates": float(max_external_loss(delta / solar.j0)),
            "generation_if_refit_at_same_100_ps": matched_p,
            "meg_to_cooling_if_refit_at_same_100_ps": solar.rate_ratio(matched_p),
        })
    return rows


def _calibrated_family(device, solar, rates):
    rows = []
    for model, time_ps in product(("minimal", "extended"), (5., 10., 20., 30., 50., 75., 100., 125., 150., 200., 300., 500., 1000.)):
        selected = replace(rates, tau_extract_ps=time_ps)
        collection = selected.collection(model)
        probability = solar.measured_delta_proxy / (solar.eligible * collection)
        ratio = solar.rate_ratio(probability)
        rows.append({
            "device": device.name,
            "model": model,
            "tau_extract_ps": time_ps,
            "collection_probability": collection,
            "generation_required_to_reproduce_current": probability,
            "meg_to_cooling": ratio,
            "meg_per_ps_at_low_cooling": ratio * RANGES["cooling_per_ps"][0],
            "meg_per_ps_at_high_cooling": ratio * RANGES["cooling_per_ps"][1],
            "delta_if_extraction_rate_doubles_at_matched_current": (solar.current(ratio * selected.cooling_per_ps, replace(selected, tau_extract_ps=time_ps / 2), model)
                                                                     - solar.measured_delta_proxy) if math.isfinite(ratio) else math.nan,
            "delta_if_meg_rate_doubles_at_matched_current": (solar.current(2 * ratio * selected.cooling_per_ps, selected, model)
                                                              - solar.measured_delta_proxy) if math.isfinite(ratio) else math.nan,
        })
    return rows


def _spectral_check(device, solar, rates, meg_per_ps):
    """Compare the integral-calibrated kinetic shape to the source EQE/A excess."""
    comp = solar.spectrum
    energy = comp.ratio * device.gap_ev
    eqe = comp.eqe[comp.optical_support][::-1]
    absorption = solar.absorption[comp.optical_support][::-1]
    supported_energy = energy[comp.optical_support][::-1]
    b = device.baseline[1]
    collection = rates.collection("extended")
    rows = []
    for value in (2.1, 2.3, 2.5, 2.7, 3.0, 3.3):
        a = np.interp(value, supported_energy, absorption)
        eqe_at_energy = np.interp(value, supported_energy, eqe)
        energy_ratio = value / device.gap_ev
        observed = np.clip(eqe_at_energy / a - b, 0, max(0, math.floor(energy_ratio) - 1))
        if energy_ratio < solar.threshold:
            observed = 0.0
        hazard = meg_per_ps / rates.cooling_per_ps * max(0, energy_ratio - solar.threshold)
        modeled = collection * hazard / (1 + hazard)
        rows.append({
            "device": device.name,
            "energy_ev": value,
            "observed_proxy_extra_pairs_per_absorbed_photon": observed,
            "modeled_extra_pairs_per_absorbed_photon": modeled,
            "observed_proxy_extra_pairs_per_incident_photon": a * observed,
            "modeled_extra_pairs_per_incident_photon": a * modeled,
        })
    return rows


def _validate(solar, rates, meg_per_ps):
    checks = []
    for model, excess in product(("minimal", "extended"), (0.0, 0.25, 1.0, 2.0)):
        branch = meg_per_ps * excess / (meg_per_ps * excess + rates.cooling_per_ps)
        population, collected = _trajectory_yield(excess, meg_per_ps, rates, model)
        checks.append((f"{model} ODE branch at excess {excess}", abs(population[collected] - branch * rates.collection(model)), 1e-8))
        checks.append((f"{model} population balance at excess {excess}", abs(population.sum() - 1), 1e-8))
    for model, c in product(("minimal", "extended"), (0.05, 0.25, 0.50, 0.75, 0.99)):
        limit = rates.extraction_limit(model, c)
        error = abs(replace(rates, tau_extract_ps=limit).collection(model) - c)
        checks.append((f"{model} inverse collection at {c}", error, 1e-10))
    checks.append(("AM1.5G calibration closure", abs(solar.current(meg_per_ps, rates, "extended") - solar.measured_delta_proxy), 1e-8))
    return checks


def run(spectrum_path, directory, output):
    spectrum = Spectrum.from_file(spectrum_path)
    names = ("device_metrics", "break_even_targets", "break_even_curves", "spectral_requirements", "spectral_check",
             "model_comparison", "calibrated_family", "rate_sensitivity", "priorities", "validation")
    results = {name: [] for name in names}
    rates = RATE_REFERENCE
    for device in DEVICES_NR:
        curves = _read_curves(directory, device)
        comp = SpectralComparison(spectrum, curves, device, max_step_nm=0.25)
        solar = SolarKinetics(comp)
        x_observed = solar.measured_delta_proxy / solar.eligible
        p_matched = x_observed / rates.collection("extended")
        meg_per_ps = solar.rate_ratio(p_matched) * rates.cooling_per_ps
        if not math.isfinite(meg_per_ps):
            raise ValueError(f"The nominal rates cannot reproduce the spectral excess for {device.name}")
        jsc, voc, ff, pce = CHAMPIONS[device.gap_ev]
        results["device_metrics"].append({
            "device": device.name, "gap_ev": device.gap_ev, "pce_measured_percent": pce,
            "voc_v": voc, "ff": ff, "jsc_measured": jsc, "voc_ff_measured_v": voc * ff,
            "j0_ma_cm2": solar.j0, "eligible_absorbed_photon_current_ma_cm2": solar.eligible,
            "spectral_delta_jsc_proxy_ma_cm2": solar.measured_delta_proxy, "spectral_product": x_observed,
            "calibrated_generation_probability": p_matched, "calibrated_meg_per_ps": meg_per_ps,
            "collection_probability": rates.collection("extended"),
        })
        anchors, surface = _targets(device, solar, rates)
        results["break_even_targets"].extend(anchors)
        results["break_even_curves"].extend(surface)
        results["model_comparison"].extend(_comparison_rows(device, solar, rates, p_matched))
        results["calibrated_family"].extend(_calibrated_family(device, solar, rates))
        results["rate_sensitivity"].extend(_rate_sensitivity(device, solar, rates, meg_per_ps))
        results["priorities"].extend(_priorities(device, solar, rates, meg_per_ps))
        results["spectral_check"].extend(_spectral_check(device, solar, rates, meg_per_ps))
        for threshold, baseline, optics, loss in product(device.threshold, device.baseline, comp.absorption, LOSSES):
            scenario = comp.spectral_case(threshold, baseline, optics)
            required = loss / ((1 - loss) * scenario["optical_availability"])
            results["spectral_requirements"].append({
                **scenario, "loss": loss, "required_product": required,
                "p_required_at_100_ps_extended": required / rates.collection("extended"),
                "tau_extract_max_ps_at_p50_extended": rates.extraction_limit("extended", required / 0.50),
            })
        refined = SolarKinetics(SpectralComparison(spectrum, curves, device, max_step_nm=0.125))
        resolution_error = abs(refined.current(meg_per_ps, rates, "extended") - solar.measured_delta_proxy)
        checks = _validate(solar, rates, meg_per_ps) + [("AM1.5G step 0.25 to 0.125 nm", resolution_error, 0.001)]
        for check, error, tolerance in checks:
            if error > tolerance:
                raise ValueError(f"{device.name}: {check} failed ({error:.3g} > {tolerance:.3g})")
            results["validation"].append({"device": device.name, "check": check, "error": error, "tolerance": tolerance})

    output.mkdir(parents=True, exist_ok=True)
    for name, rows in results.items():
        _csv(output / f"{name}.csv", rows)
    from .kinetics_plots import write_kinetics_plots

    write_kinetics_plots(output, results["break_even_curves"], results["priorities"], results["device_metrics"])
    print(f"Kinetics: {len(results['validation'])} checks passed. Results: {output.resolve()}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip")
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "kinetics")
    args = parser.parse_args()
    run(args.spectrum, args.data_dir, args.output_dir)


if __name__ == "__main__":
    main()
