"""Cross MEG generation and transfer with the actual terminal Voc × FF."""

import argparse
import csv
import math
from dataclasses import dataclass
from functools import cache
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .davis_jv import FIT_WINDOW, LIMITS, TARGETS, VT, _model_metrics, _with_short_current
from .kinetics import CHAMPIONS, DEVICES_NR, RATE_REFERENCE, RECOVERY_FAST, RECOVERY_SLOW, SolarKinetics
from .materials import PROJECT, SpectralComparison, _csv, _read_curves
from .spectrum import Spectrum


GAP = 0.80
J_REF, VOC_REF, FF_REF, REPORTED_PCE = CHAMPIONS[GAP]
C_REF = VOC_REF * FF_REF
PLOT_SLICES_MV = (60.0, 70.3, 95.0, 118.9)
MODELS = ("independent", "coupled")
RATE_CASES = {"slow": RECOVERY_SLOW, "central": RATE_REFERENCE, "fast": RECOVERY_FAST}
COUPLING_EXPONENTS = (0.0, 0.5, 1.0)
NOMINAL_EXPONENT = 0.5
STRESS_EXPONENT = -0.5


@dataclass(frozen=True)
class OpticalCase:
    threshold: float
    baseline_iqe: float
    optical_input: str
    available: float
    excess: float

    @property
    def first_pair(self):
        return J_REF - self.excess


@dataclass(frozen=True)
class Circuit:
    label: str
    vmax: float
    parameters: tuple

    @cache
    def metrics(self, short_current, log_scale):
        scale = math.exp(log_scale)
        parameters = _with_short_current(dict(self.parameters), short_current, scale)
        return _model_metrics(parameters, scale)

    def junction(self, short_current, log_scale):
        return self.metrics(short_current, log_scale)["pce_percent"] / short_current

    @cache
    def scale_at(self, short_current, junction):
        return brentq(lambda log: self.junction(short_current, log) - junction, -14, 3, xtol=1e-10)

    @property
    def anchor_scale(self):
        return self.scale_at(J_REF, C_REF)

    def junction_at_severity(self, short_current, severity):
        return self.junction(short_current, self.anchor_scale + math.log(severity))


def load_circuits(path):
    with path.open(encoding="utf-8", newline="") as stream:
        rows = [row for row in csv.DictReader(stream)
                if float(row["gap_ev"]) == GAP and row["model"] in ("split_junction", "series_shunt")]
    circuits = [Circuit(f'{row["model"]}:{float(row["vmax"]):.2f}', float(row["vmax"]),
                        tuple((key, float(row[key])) for key in LIMITS if row[key])) for row in rows]
    if len(circuits) != 4:
        raise ValueError("Expected the standard and split light/dark Davis fits in both voltage windows")
    central = next(circuit for circuit in circuits if circuit.label == f"split_junction:{FIT_WINDOW[1]:.2f}")
    return central, circuits


def load_optics(spectrum_path, directory):
    device = next(device for device in DEVICES_NR if device.gap_ev == GAP)
    comparison = SpectralComparison(Spectrum.from_file(spectrum_path), _read_curves(directory, device),
                                    device, max_step_nm=0.25)
    solar = SolarKinetics(comparison)
    optics = []
    for threshold, baseline, optical_input in product(device.threshold, device.baseline, comparison.absorption):
        row = comparison.spectral_case(threshold, baseline, optical_input)
        available = comparison.integrate(comparison.absorption[optical_input], threshold)
        optics.append(OpticalCase(threshold, baseline, optical_input, available, row["delta_jsc_ma_cm2"]))
    central = next(case for case in optics if (case.threshold, case.baseline_iqe, case.optical_input)
                   == (device.threshold[1], device.baseline[1], "nominal"))
    return solar, central, optics


def loss_rates(rates, severity=1.0, exponent=0.0):
    # A capped inverse link is a separate trade-off stress, within the kinetic range.
    trap = min(RECOVERY_SLOW.trap_loss_per_ps, rates.trap_loss_per_ps * severity ** exponent)
    return 1 / rates.tau_auger_ps + trap, 1 / rates.tau_trion_ps + trap


def collection(time_ps, losses):
    first, second = losses
    return 1 / ((1 + time_ps * first) * (1 + time_ps * second))


def maximum_time(required, losses):
    if required <= 0:
        return math.inf
    if required >= 1:
        return 0.0 if required == 1 else math.nan
    first, second = losses
    excess = 1 / required - 1
    return 2 * excess / (first + second + math.sqrt((first + second) ** 2 + 4 * first * second * excess))


def current(optical, probability, time_ps, losses):
    return optical.first_pair + optical.available * probability * collection(time_ps, losses)


def point_at_actual_c(optical, probability, time_ps, junction, rates, circuit=None, exponent=NOMINAL_EXPONENT):
    if circuit is None:
        jsc = current(optical, probability, time_ps, loss_rates(rates))
        return jsc, jsc * junction, math.nan, None

    def residual(jsc):
        relative = math.exp(circuit.scale_at(jsc, junction) - circuit.anchor_scale)
        return jsc - current(optical, probability, time_ps, loss_rates(rates, relative, exponent))

    high = optical.first_pair + optical.available * probability
    jsc = brentq(residual, optical.first_pair - 1e-10, high + 1e-10, xtol=1e-9)
    log_scale = circuit.scale_at(jsc, junction)
    metrics = circuit.metrics(jsc, log_scale)
    return jsc, jsc * junction, math.exp(log_scale - circuit.anchor_scale), metrics


def boundary_loss(junction, target, rates, circuit=None, exponent=NOMINAL_EXPONENT):
    if circuit is None:
        return loss_rates(rates), math.nan, None
    jsc = target / junction
    log_scale = circuit.scale_at(jsc, junction)
    relative = math.exp(log_scale - circuit.anchor_scale)
    return loss_rates(rates, relative, exponent), relative, circuit.metrics(jsc, log_scale)


def make_boundaries(times, junctions_mv, central, optics, primary, circuits):
    j0 = np.array([optical.first_pair for optical in optics])
    ja = np.array([optical.available for optical in optics])
    data = []
    for model, junction_mv, target in product(MODELS, junctions_mv, TARGETS):
        junction = junction_mv / 1000
        requested = target / junction
        if requested > np.max(j0 + ja) or requested <= j0.min():
            bound = np.full_like(times, np.inf if requested > np.max(j0 + ja) else 0.0)
            data.append({"model": model, "junction_mv": junction_mv, "target": target,
                         "nominal_p_min": bound, "robust_p_min": bound, "favorable_p_min": bound,
                         "tradeoff_p_min": bound, "nominal_loss_retained_vs_anchor": math.nan,
                         "nominal_voc_at_target_v": math.nan, "nominal_ff_at_target": math.nan})
            continue
        central_circuit = primary if model == "coupled" else None
        losses, severity, metrics = boundary_loss(junction, target, RATE_REFERENCE, central_circuit)
        nominal = max(0, (requested - central.first_pair) / central.available) / collection(times, losses)
        needed = np.maximum(0, (requested - j0) / ja)
        scenarios = [(None, 0.0)] if central_circuit is None else list(product(circuits, COUPLING_EXPONENTS))
        robust = np.zeros_like(times)
        favorable = np.full_like(times, np.inf)
        for circuit, exponent in scenarios:
            slow, _, _ = boundary_loss(junction, target, RECOVERY_SLOW, circuit, exponent)
            fast, _, _ = boundary_loss(junction, target, RECOVERY_FAST, circuit, exponent)
            robust = np.maximum(robust, needed.max() / collection(times, slow))
            favorable = np.minimum(favorable, needed.min() / collection(times, fast))
        stress, _, _ = boundary_loss(junction, target, RATE_REFERENCE, central_circuit, STRESS_EXPONENT)
        stress = max(0, (requested - central.first_pair) / central.available) / collection(times, stress)
        data.append({"model": model, "junction_mv": junction_mv, "target": target,
                     "nominal_p_min": nominal, "robust_p_min": robust, "favorable_p_min": favorable,
                     "tradeoff_p_min": stress, "nominal_loss_retained_vs_anchor": severity,
                     "nominal_voc_at_target_v": metrics["voc_v"] if metrics else math.nan,
                     "nominal_ff_at_target": metrics["ff"] if metrics else math.nan})
    return data


def target_examples(central, optics, primary, circuits):
    rows = []
    for model, junction_mv, target, probability in product(MODELS, PLOT_SLICES_MV, TARGETS, (0.5, 0.7, 1.0)):
        junction = junction_mv / 1000
        j_need = target / junction
        circuit = primary if model == "coupled" else None
        nominal, relative, metrics = boundary_loss(junction, target, RATE_REFERENCE, circuit)
        stress, _, _ = boundary_loss(junction, target, RATE_REFERENCE, circuit, STRESS_EXPONENT)
        needed = (j_need - central.first_pair) / central.available
        variants = [(None, 0.0)] if circuit is None else list(product(circuits, COUPLING_EXPONENTS))
        optical_requirements = [(j_need - case.first_pair) / case.available for case in optics]
        worst = [maximum_time(max(optical_requirements) / probability,
                              boundary_loss(junction, target, RECOVERY_SLOW, fit, exponent)[0])
                 for fit, exponent in variants]
        rows.append({"model": model, "junction_mv": junction_mv, "target_pce_percent": target,
                     "generation_probability": probability, "required_jsc_ma_cm2": j_need,
                     "nominal_tau_max_ps": maximum_time(needed / probability, nominal),
                     "robust_tau_max_ps": math.nan if any(math.isnan(value) for value in worst) else min(worst),
                     "tradeoff_tau_max_ps": maximum_time(needed / probability, stress),
                     "nominal_loss_retained_vs_anchor": relative,
                     "nominal_voc_v": metrics["voc_v"] if metrics else math.nan,
                     "nominal_ff": metrics["ff"] if metrics else math.nan})
    return rows


def junction_requirements(central, optics, primary):
    rows = []
    points = ((0.50, 100.0), (0.70, 50.0), (0.70, 10.0), (0.90, 5.0), (1.0, 0.0))
    for (p, tau), target in product(points, TARGETS):
        nominal_jsc = current(central, p, tau, loss_rates(RATE_REFERENCE))
        worst_jsc = min(current(case, p, tau, loss_rates(RECOVERY_SLOW)) for case in optics)

        def coupled_minimum(exponent):
            def residual(junction):
                rates, _, _ = boundary_loss(junction, target, RATE_REFERENCE, primary, exponent)
                return junction * current(central, p, tau, rates) - target

            return brentq(residual, target / (central.first_pair + central.available * p) - 1e-8,
                          target / central.first_pair + 1e-8)

        rows.append({"generation_probability": p, "tau_ps": tau, "target_pce_percent": target,
                     "independent_junction_min_mv": 1000 * target / nominal_jsc,
                     "coupled_junction_min_mv": 1000 * coupled_minimum(NOMINAL_EXPONENT),
                     "robust_junction_min_mv_both_models": 1000 * target / worst_jsc,
                     "tradeoff_junction_min_mv": 1000 * coupled_minimum(STRESS_EXPONENT)})
    return rows


def priorities(central, probability, primary, circuits, junctions):
    rows, curves = [], []
    for model in MODELS:
        nominal, earliest, latest = [], [], []
        for junction_mv in junctions:
            junction = junction_mv / 1000
            if model == "independent":
                relative = 1.0
                variants = [(1.0, 0.0)]
            else:
                relative = math.exp(primary.scale_at(J_REF, junction) - primary.anchor_scale)
                variants = [(math.exp(fit.scale_at(J_REF, junction) - fit.anchor_scale), exponent)
                            for fit, exponent in product(circuits, COUPLING_EXPONENTS)]
            nominal.append(1 / math.sqrt(math.prod(loss_rates(RATE_REFERENCE, relative, NOMINAL_EXPONENT))))
            bounds = [1 / math.sqrt(math.prod(loss_rates(rates, severity, exponent)))
                      for (severity, exponent), rates in product(variants, RATE_CASES.values())]
            earliest.append(min(bounds))
            latest.append(max(bounds))
            for p in (0.25, probability, 0.75):
                def balance(time_ps):
                    if model == "independent":
                        relative_at_p = 1.0
                    else:
                        relative_at_p = point_at_actual_c(central, p, time_ps, junction, RATE_REFERENCE, primary)[2]
                    return time_ps * math.sqrt(math.prod(loss_rates(RATE_REFERENCE, relative_at_p, NOMINAL_EXPONENT))) - 1

                crossing = brentq(balance, 5.0, 1000.0)
                rows.append({"model": model, "junction_mv": junction_mv, "generation_probability": p,
                             "nominal_crossing_at_actual_current_ps": crossing,
                             "nominal_crossing_at_reference_current_ps": nominal[-1],
                             "earliest_crossing_at_reference_current_ps": earliest[-1],
                             "latest_crossing_at_reference_current_ps": latest[-1]})
        curves.append({"model": model, "junction_mv": junctions, "nominal_time_ps": nominal,
                       "fastest_boundary_ps": earliest, "slowest_boundary_ps": latest})
    return rows, curves


def intervention_table(central, baseline_p, primary):
    rows, interactions = [], []
    for model, final_c in product(MODELS, (0.065, 0.100)):
        circuit = primary if model == "coupled" else None
        values = {}
        for use_a, use_b, use_c in product((0, 1), repeat=3):
            label = "".join(axis for axis, used in zip("ABC", (use_a, use_b, use_c)) if used) or "baseline"
            probability = 0.70 if use_a else baseline_p
            tau = 50.0 if use_b else 100.0
            junction = final_c if use_c else C_REF
            jsc, pce, severity, _ = point_at_actual_c(central, probability, tau, junction, RATE_REFERENCE, circuit)
            values[label] = pce
            rows.append({"model": model, "plan_junction_mv": 1000 * final_c, "intervention": label,
                         "generation_probability": probability, "tau_ps": tau, "junction_mv": 1000 * junction,
                         "jsc_ma_cm2": jsc, "pce_percent": pce, "loss_retained_vs_anchor": severity})
        base = values["baseline"]
        gain_sum = sum(values[axis] - base for axis in "ABC")
        pair_terms = {pair: values[pair] - values[pair[0]] - values[pair[1]] + base for pair in ("AB", "AC", "BC")}
        excess = values["ABC"] - base - gain_sum
        interactions.append({"model": model, "plan_junction_mv": 1000 * final_c,
                             "baseline_pce_percent": base, "joint_pce_percent": values["ABC"],
                             "sum_of_single_gains_pp": gain_sum, "joint_gain_pp": values["ABC"] - base,
                             "joint_gain_above_sum_pp": excess,
                             **{f"{pair}_interaction_pp": term for pair, term in pair_terms.items()},
                             "ABC_only_interaction_pp": excess - sum(pair_terms.values())})
    return rows, interactions


def single_axis_limits(central, baseline_p, primary):
    rows = []
    settings = (("baseline", baseline_p, 100, C_REF), ("A_p100", 1.0, 100, C_REF),
                ("B_5ps", baseline_p, 5, C_REF), ("B_perfect", baseline_p, 0, C_REF),
                ("AB_perfect", 1.0, 0, C_REF), ("C_analog_095", baseline_p, 100, 0.0703),
                ("C_analog_105", baseline_p, 100, 0.1189))
    for model, (label, p, tau, junction) in product(MODELS, settings):
        circuit = primary if model == "coupled" else None
        jsc, pce, relative, metrics = point_at_actual_c(central, p, tau, junction, RATE_REFERENCE, circuit)
        physical_pce = math.nan
        if circuit and junction == C_REF:
            free_current = current(central, p, tau, loss_rates(RATE_REFERENCE))
            physical_pce = circuit.metrics(free_current, circuit.anchor_scale)["pce_percent"]
        rows.append({"model": model, "intervention": label, "generation_probability": p, "tau_ps": tau,
                     "junction_mv": 1000 * junction, "jsc_ma_cm2": jsc, "pce_percent": pce,
                     "pce_with_same_circuit_loss_percent": physical_pce, "loss_retained_vs_anchor": relative,
                     "voltage_in_fit_window": metrics["voc_v"] <= circuit.vmax if metrics else ""})
    return rows


def calibration_rows(optics, times):
    for case, (rate_label, rates) in product(optics, RATE_CASES.items()):
        for tau in times:
            p = case.excess / (case.available * collection(tau, loss_rates(rates)))
            yield {"threshold_over_eg": case.threshold, "baseline_iqe": case.baseline_iqe,
                   "optical_case": case.optical_input, "eligible_current_ma_cm2": case.available,
                   "excess_current_proxy_ma_cm2": case.excess, "p_times_collection": case.excess / case.available,
                   "rate_case": rate_label, "tau_ps": tau, "calibrated_probability": p, "p_between_0_and_1": p <= 1,
                   "champion_measured_junction_mv": C_REF * 1000}


def validate(central, all_optics, probability, primary, circuits, data):
    checks = []

    def check(name, result):
        if not result:
            raise ArithmeticError(name)
        checks.append({"check": name, "passed": True})

    check("reproduce integrated MEG short circuit and champion component PCE",
          abs(current(central, probability, 100, loss_rates(RATE_REFERENCE)) - J_REF) < 1e-10)
    check("all fitted circuits anchored to rounded champion Voc times FF",
          all(abs(fit.junction(J_REF, fit.anchor_scale) - C_REF) < 1e-9 for fit in circuits))
    check("central transfer result agrees with previous 2-step model",
          abs(collection(100, loss_rates(RATE_REFERENCE)) - RATE_REFERENCE.collection("extended")) < 1e-12)
    check("nominal threshold is nested within scenario extrema",
          all(np.all(row["robust_p_min"] >= row["nominal_p_min"] - 1e-10)
              and np.all(row["favorable_p_min"] <= row["nominal_p_min"] + 1e-10) for row in data))
    grid_size = len(data) // 2
    check("shared worst case includes a vanishing link for both target surfaces",
          all(np.allclose(a["robust_p_min"], b["robust_p_min"]) for a, b in zip(data[:grid_size], data[grid_size:])))
    check("slower transfer does not improve the target threshold",
          all(np.all(row["nominal_p_min"][1:] >= row["nominal_p_min"][:-1] - 1e-10) for row in data))
    check("better junction does not make the target harder in any reported envelope",
          all(all(np.all(later[key] <= earlier[key] + 1e-8) for earlier, later in zip(rows, rows[1:]))
              for model, target in product(MODELS, TARGETS)
              for rows in [[row for row in data if row["model"] == model and row["target"] == target]]
              for key in ("nominal_p_min", "robust_p_min", "favorable_p_min", "tradeoff_p_min")))
    crossing = 1 / math.sqrt(math.prod(loss_rates(RATE_REFERENCE)))
    check("equal relative improvement of p and inverse time at the analytic crossover",
          abs(sum(crossing * rate / (1 + crossing * rate) for rate in loss_rates(RATE_REFERENCE)) - 1) < 1e-12)
    check("fitted junction response rises with current within the modeled physical envelope",
          all((dict(fit.parameters).get("rs_illum", dict(fit.parameters)["rs"]) / 1000)
              * max(case.first_pair + case.available for case in all_optics)
              < dict(fit.parameters).get("n_illum", dict(fit.parameters)["n"]) * VT for fit in circuits))
    target_error = []
    zero_link_error = []
    for junction, target, tau in product((0.060, 0.095, 0.100), TARGETS, (5.0, 30.0, 50.0)):
        required = (target / junction - central.first_pair) / central.available
        losses, _, _ = boundary_loss(junction, target, RATE_REFERENCE, primary)
        p = required / collection(tau, losses)
        if 0 < p < 1:
            _, pce, _, metrics = point_at_actual_c(central, p, tau, junction, RATE_REFERENCE, primary)
            target_error.append(max(abs(pce - target), abs(pce - metrics["voc_v"] * metrics["ff"] * metrics["jsc_ma_cm2"])))
        independent = point_at_actual_c(central, 0.50, tau, junction, RATE_REFERENCE)
        coupled = point_at_actual_c(central, 0.50, tau, junction, RATE_REFERENCE, primary, exponent=0.0)
        zero_link_error.append(abs(independent[1] - coupled[1]))
    check("inverse boundary reproduces forward PCE and terminal Voc times FF", target_error and max(target_error) < 1e-8)
    check("zero link reproduces independent model at the same actual junction", max(zero_link_error) < 1e-8)
    return checks


def run(data_dir, spectrum_path, circuit_path, output):
    solar, central, optics = load_optics(spectrum_path, data_dir)
    primary, circuits = load_circuits(circuit_path)
    probability = central.excess / (central.available * RATE_REFERENCE.collection("extended"))
    times = np.geomspace(5, 1000, 161)
    junctions = sorted({C_REF * 1000, *PLOT_SLICES_MV, *np.arange(23., 131.), 65., 100.})
    data = make_boundaries(times, junctions, central, optics, primary, circuits)
    checks = validate(central, optics, probability, primary, circuits, data)
    priority, curves = priorities(central, probability, primary, circuits, np.linspace(C_REF * 1000, 130, 45))
    interventions, interactions = intervention_table(central, probability, primary)
    analogs = [{"gap_ev": gap, "jsc_ma_cm2": jsc, "voc_v": voc, "ff": ff, "junction_mv": 1000 * voc * ff,
                "reported_pce_percent": pce} for gap, (jsc, voc, ff, pce) in CHAMPIONS.items()]
    output.mkdir(parents=True, exist_ok=True)
    surfaces = ({"model": row["model"], "junction_mv": row["junction_mv"], "target_pce_percent": row["target"],
                 "tau_ps": tau, "nominal_p_min": nominal, "robust_p_min": robust, "favorable_p_min": favorable,
                 "tradeoff_p_min": stress, "nominal_loss_retained_vs_anchor": row["nominal_loss_retained_vs_anchor"],
                 "nominal_voc_at_target_v": row["nominal_voc_at_target_v"], "nominal_ff_at_target": row["nominal_ff_at_target"]}
                for row in data for tau, nominal, robust, favorable, stress in
                zip(times, row["nominal_p_min"], row["robust_p_min"], row["favorable_p_min"], row["tradeoff_p_min"]))
    tables = {"target_surfaces": list(surfaces), "target_examples": target_examples(central, optics, primary, circuits),
              "junction_requirements": junction_requirements(central, optics, primary),
              "single_axis_limits": single_axis_limits(central, probability, primary), "interventions": interventions,
              "interactions": interactions, "priority_reversal": priority, "davis_champions": analogs,
              "spectral_calibration": list(calibration_rows(optics, times[::4])), "validation": checks}
    for name, rows in tables.items():
        _csv(output / f"{name}.csv", rows)
    from .three_axis_plots import write_evidence, write_plots

    write_plots(output, np.linspace(0, 1, 201), times,
                [row for row in data if row["junction_mv"] in PLOT_SLICES_MV], curves, analogs,
                kinetic_reference=(probability, RATE_REFERENCE.tau_extract_ps))
    write_evidence(output, tables["spectral_calibration"], analogs)
    print(f"Three-axis analysis: {output.resolve()} ({len(checks)} checks)")
    print(f"Central p={probability:.6f}; prior rate-ratio upper p={solar.generation(80):.6f}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip")
    parser.add_argument("--davis-fits", type=Path, default=PROJECT / "results" / "davis-jv" / "window_sensitivity.csv")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "three-axis")
    args = parser.parse_args()
    run(args.data_dir, args.spectrum, args.davis_fits, args.output_dir)


if __name__ == "__main__":
    main()
