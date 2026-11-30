"""Transfer published PbSe intervention effects to the 0.80 eV Davis circuit as scenarios."""

import argparse
import csv
import math
from dataclasses import dataclass, replace
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .davis_jv import TARGETS, _loss, _model_metrics, _series_resistance, _terminal_current, _with_short_current
from .kinetics import RATE_REFERENCE, RECOVERY_SLOW
from .materials import PROJECT, _csv
from .three_axis import FF_REF, J_REF, VOC_REF, collection, load_circuits, load_optics, loss_rates


MEG_ABSOLUTE = 0.10  # percentage points
MEG_RELATIVE = 0.05  # fractional gain over the same cell with MEG disabled
TAU_REFERENCE = RATE_REFERENCE.tau_extract_ps
ANALOG_COMBINATION = "f_zno_plus_nr_analog"


@dataclass(frozen=True)
class Change:
    voc: float
    log_jsc: float
    log_ff: float


@dataclass(frozen=True)
class State:
    scale: float
    first_pair: float
    reference_jsc: float
    model_parameters: dict

    def metrics(self, short_current, series_factor_at_fixed_source=1.0):
        anchored = _with_short_current(self.model_parameters, short_current, self.scale)
        if series_factor_at_fixed_source != 1:
            key = "rs_illum" if "rs_illum" in anchored else "rs"
            anchored[key] *= series_factor_at_fixed_source
        return _model_metrics(anchored, self.scale)


def _load_analogs(path):
    def log_ratio(row, name):
        if not row[f"{name}_before"]:
            return 0.0  # An unspecified observable is held constant in the voltage-only case.
        return math.log(float(row[f"{name}_after"]) / float(row[f"{name}_before"]))

    with path.open(encoding="utf-8", newline="") as stream:
        rows = list(csv.DictReader(stream))
    return {row["id"]: Change(float(row["rounded_voc_gain_v"]) if row["rounded_voc_gain_v"]
                              else float(row["voc_after"]) - float(row["voc_before"]),
                              log_ratio(row, "jsc"), log_ratio(row, "ff")) for row in rows}


def _combine(left, right, overlap):
    # Both selected donor transfer vectors have positive components.
    def shared(x, y):
        return max(x, y) + (1 - overlap) * min(x, y)

    return Change(shared(left.voc, right.voc), shared(left.log_jsc, right.log_jsc), shared(left.log_ff, right.log_ff))


def _anchor(circuit, first_pair, jsc, voc, desired_ff=None):
    parameters = dict(circuit.parameters)
    resistance_key = "rs_illum" if "rs_illum" in parameters else "rs"

    def state_at_resistance(resistance):
        short_internal = resistance * jsc / 1000
        scale = jsc / float(_loss(voc, True, parameters)[0] - _loss(short_internal, True, parameters)[0])
        return State(scale, first_pair, jsc, {**parameters, resistance_key: resistance})

    if desired_ff is None:
        return state_at_resistance(parameters[resistance_key])
    if not 0.25 < desired_ff < 1:
        return None
    max_resistance = 0.999 * 1000 * voc / jsc

    def residual(resistance):
        return state_at_resistance(resistance).metrics(jsc)["ff"] - desired_ff

    if residual(0) < 0 or residual(max_resistance) > 0:
        return None
    return state_at_resistance(brentq(residual, 0, max_resistance, xtol=1e-8))


def _transfer(change, uptake, transport, circuit, optical, photon_limit, ff_method):
    desired_jsc = J_REF * math.exp(uptake * transport * change.log_jsc)
    first_pair = min(desired_jsc - optical.excess, photon_limit)
    jsc = first_pair + optical.excess
    voc = VOC_REF + uptake * change.voc
    ff_request = FF_REF * math.exp(uptake * change.log_ff)
    state = _anchor(circuit, first_pair, jsc, voc, ff_request if ff_method == "match_donor_ff" else None)
    row = {"requested_jsc_ma_cm2": desired_jsc, "fixed_optics_first_pair_cap_ma_cm2": photon_limit,
           "first_pair_capped": jsc < desired_jsc - 1e-8, "first_pair_ma_cm2": first_pair,
           "requested_voc_v": voc, "transferred_ff_request": ff_request,
           "observable_transfer_pce_percent": jsc * voc * ff_request, "ff_match_feasible": state is not None}
    if state is None:
        return None, {**row, **dict.fromkeys(("jsc_ma_cm2", "voc_v", "ff", "pce_percent", "vmp_v", "jmp_ma_cm2",
                                              "effective_rs_ohm_cm2", "forward_loss_retained", "voc_within_fit_window",
                                              "meg_gain_pp", "meg_relative_percent"), math.nan)}
    on = state.metrics(jsc)
    off = state.metrics(first_pair)["pce_percent"]
    anchor = _anchor(circuit, optical.first_pair, J_REF, VOC_REF)
    return state, {**row, **on, "effective_rs_ohm_cm2": float(_series_resistance(True, state.model_parameters)),
                   "forward_loss_retained": state.scale / anchor.scale,
                   "voc_within_fit_window": on["voc_v"] <= circuit.vmax,
                   "meg_gain_pp": on["pce_percent"] - off,
                   "meg_relative_percent": 100 * (on["pce_percent"] / off - 1)}


def _analog_curves(analogs, central, cases, caps, primary, circuits):
    sweep, uncertainty, summary = [], [], []
    uptake_values = np.linspace(0, 1, 41)
    zero = Change(0., 0., 0.)
    central_cases = {"untreated": zero, **analogs,
                     ANALOG_COMBINATION: _combine(analogs["he_f_zno"], analogs["kolay_nr_edt"], 0.5)}
    for name, change in central_cases.items():
        for uptake, method in product(uptake_values, ("unchanged_rs", "match_donor_ff")):
            _, values = _transfer(change, uptake, 1.0, primary, central, caps[central.optical_input], method)
            sweep.append({"scenario": name, "uptake": uptake, "ff_method": method, **values})
        overlaps = (0., 0.5, 1.) if name == ANALOG_COMBINATION else (0.,)
        transport_cases = (-1., 0., 1.) if name == "hoye_mg_zno" else (0., 1.)
        for uptake in (0., .25, .5, .75, 1.):
            selected = []
            for fit, optical, transport, overlap in product(circuits, cases, transport_cases, overlaps):
                trial = (_combine(analogs["he_f_zno"], analogs["kolay_nr_edt"], overlap)
                         if name == ANALOG_COMBINATION else change)
                _, values = _transfer(trial, uptake, transport, fit, optical, caps[optical.optical_input], "unchanged_rs")
                selected.append({"scenario": name, "uptake": uptake, "jsc_transfer_fraction_of_assumed_gain": transport,
                                 "shared_effect_overlap": overlap, "circuit": fit.label, "threshold_over_eg": optical.threshold,
                                 "baseline_iqe": optical.baseline_iqe, "optical_input": optical.optical_input, **values})
            uncertainty.extend(selected)
            values = [row["pce_percent"] for row in selected]
            observed_map = [row["observable_transfer_pce_percent"] for row in selected]
            summary.append({"scenario": name, "uptake": uptake, "scenarios": len(selected),
                            "pce_circuit_min": min(values), "pce_circuit_max": max(values),
                            "pce_observable_transfer_min": min(observed_map), "pce_observable_transfer_max": max(observed_map),
                            "min_meg_gain_pp": min(row["meg_gain_pp"] for row in selected),
                            "max_meg_gain_pp": max(row["meg_gain_pp"] for row in selected),
                            "scenarios_requiring_current_cap": sum(row["first_pair_capped"] for row in selected)})
    return central_cases, sweep, uncertainty, summary


def _meg_compare(state, optical, probability, time_ps, rates, losses=None, series_factor_at_fixed_source=1.0):
    losses = loss_rates(rates) if losses is None else losses
    extra = optical.available * probability * collection(time_ps, losses)
    short_current = state.first_pair + extra
    on = state.metrics(short_current, series_factor_at_fixed_source)
    off = state.metrics(state.first_pair, series_factor_at_fixed_source)
    gain = on["pce_percent"] - off["pce_percent"]
    return {"pce_percent": on["pce_percent"], "no_meg_pce_percent": off["pce_percent"], "jsc_ma_cm2": on["jsc_ma_cm2"],
            "voc_v": on["voc_v"], "ff": on["ff"], "meg_current_ma_cm2": extra, "meg_gain_pp": gain,
            "meg_relative_percent": 100 * gain / off["pce_percent"],
            "break_even_extra_voc_ff_penalty_percent": 100 * gain / on["pce_percent"]}


def _sensitivity(states, optical, photon_limit):
    p = optical.excess / (optical.available * RATE_REFERENCE.collection("extended"))
    rows = []
    for name, state in states.items():
        resistance_key = "rs_illum" if "rs_illum" in state.model_parameters else "rs"
        half_rs = replace(state, model_parameters={**state.model_parameters,
                                                    resistance_key: float(_series_resistance(True, state.model_parameters)) / 2})
        cases = (("baseline", state, p, TAU_REFERENCE, RATE_REFERENCE),
                 ("generation_1.2x", state, min(1., p * 1.2), TAU_REFERENCE, RATE_REFERENCE),
                 ("transfer_time_half", state, p, TAU_REFERENCE / 2, RATE_REFERENCE),
                 ("biexciton_lifetime_double", state, p, TAU_REFERENCE, replace(RATE_REFERENCE, tau_auger_ps=600)),
                 ("trion_lifetime_double", state, p, TAU_REFERENCE, replace(RATE_REFERENCE, tau_trion_ps=300)),
                 ("effective_trap_loss_half", state, p, TAU_REFERENCE,
                  replace(RATE_REFERENCE, trap_capture_per_ps=RATE_REFERENCE.trap_capture_per_ps / 2)),
                 ("forward_loss_half", replace(state, scale=state.scale / 2), p, TAU_REFERENCE, RATE_REFERENCE),
                 ("series_resistance_half_fixed_jsc", half_rs, p, TAU_REFERENCE, RATE_REFERENCE),
                 ("first_pair_current_plus5pct", replace(state, first_pair=min(photon_limit, state.first_pair * 1.05)),
                  p, TAU_REFERENCE, RATE_REFERENCE))
        baseline = _meg_compare(state, optical, p, TAU_REFERENCE, RATE_REFERENCE)
        for knob, variant, probability, tau, rates in cases:
            metrics = _meg_compare(variant, optical, probability, tau, rates)
            rows.append({"scenario": name, "knob": knob, "probability": probability, "tau_ps": tau, **metrics,
                         "pce_change_pp": metrics["pce_percent"] - baseline["pce_percent"],
                         "meg_gain_change_pp": metrics["meg_gain_pp"] - baseline["meg_gain_pp"]})
        metrics = _meg_compare(state, optical, p, TAU_REFERENCE, RATE_REFERENCE, series_factor_at_fixed_source=0.5)
        rows.append({"scenario": name, "knob": "series_resistance_half_fixed_source", "probability": p,
                     "tau_ps": TAU_REFERENCE, **metrics,
                     "pce_change_pp": metrics["pce_percent"] - baseline["pce_percent"],
                     "meg_gain_change_pp": metrics["meg_gain_pp"] - baseline["meg_gain_pp"]})
    return rows


def _thresholds(primary, central):
    times = np.geomspace(5, 1000, 81)
    rows = []
    for shift_mv in range(0, 211, 5):
        # Sweep forward loss at the fixed postulated Jsc, with native MEG present at the calibration point.
        state = _anchor(primary, central.first_pair, J_REF, VOC_REF + shift_mv / 1000)
        off = state.metrics(central.first_pair)["pce_percent"]
        maximum = state.metrics(central.first_pair + central.available)["pce_percent"]
        electrical_levels = {"meg_absolute_010pp": off + MEG_ABSOLUTE, "meg_relative_5percent": off * (1 + MEG_RELATIVE),
                             "pce_161": TARGETS[0], "pce_252": TARGETS[1]}
        needed = {}
        for name, target in electrical_levels.items():
            if target <= off:
                needed[name] = 0.
            elif target > maximum:
                needed[name] = math.inf
            else:
                root = brentq(lambda j: state.metrics(j)["pce_percent"] - target,
                              central.first_pair, central.first_pair + central.available, xtol=1e-9)
                needed[name] = (root - central.first_pair) / central.available
        anchor = _anchor(primary, central.first_pair, J_REF, VOC_REF)
        for tau in times:
            c = collection(tau, loss_rates(RATE_REFERENCE))
            pce = state.metrics(central.first_pair + central.available * 0.70 * c)["pce_percent"]
            rows.append({"voc_shift_at_reference_current_mv": shift_mv, "tau_ps": tau,
                         "forward_loss_retained": state.scale / anchor.scale,
                         "pce_at_p70_percent": pce, "meg_gain_at_p70_pp": pce - off,
                         **{f"p_min_{name}": value / c for name, value in needed.items()}})
    return rows


def _selected_requirements(primary, central):
    p_reference = central.excess / (central.available * RATE_REFERENCE.collection("extended"))
    rows = []
    for p, tau in product((p_reference, 0.7), (10., 50., 100., 200.)):
        goals = {"meg_absolute_010pp": ("meg_gain_pp", MEG_ABSOLUTE),
                 "meg_relative_5percent": ("meg_relative_percent", 100 * MEG_RELATIVE),
                 "pce_161": ("pce_percent", TARGETS[0]), "pce_252": ("pce_percent", TARGETS[1])}

        def evaluate(voc_shift):
            state = _anchor(primary, central.first_pair, J_REF, VOC_REF + voc_shift)
            return _meg_compare(state, central, p, tau, RATE_REFERENCE)

        baseline = evaluate(0.)
        ceiling = evaluate(0.21)
        for label, (metric, threshold) in goals.items():
            if baseline[metric] >= threshold:
                shift = 0.
            elif ceiling[metric] < threshold:
                shift = math.inf
            else:
                shift = brentq(lambda value: evaluate(value)[metric] - threshold, 0., .21)
            rows.append({"generation_probability": p, "tau_ps": tau, "criterion": label,
                         "required_voc_gain_at_reference_current_mv": shift * 1000,
                         "metric_at_zero_voc_gain": baseline[metric], "metric_at_210mv_voc_gain": ceiling[metric],
                         "forward_loss_retained_at_threshold": (_anchor(primary, central.first_pair, J_REF, VOC_REF + shift).scale
                                                                 / _anchor(primary, central.first_pair, J_REF, VOC_REF).scale
                                                                 if math.isfinite(shift) else math.nan)})
    return rows


def _kinetics_uncertainty(cases, states, caps):
    rows = []
    # The inferred p is recalibrated to each measured-spectrum proxy before changing extraction.
    trap_grid = (0.0, RATE_REFERENCE.trap_loss_per_ps, RECOVERY_SLOW.trap_loss_per_ps)
    for name, state in states.items():
        for optical, tau_a, tau_t, trap, reference_time in product(cases, (100, 300, 800), (30, 150, 300),
                                                                 trap_grid, (20, 50, 100, 150, 250)):
            losses = (1 / tau_a + trap, 1 / tau_t + trap)
            p = optical.excess / (optical.available * collection(reference_time, losses))
            if p > 1:
                continue
            first_pair = min(state.reference_jsc - optical.excess, caps[optical.optical_input])
            evaluated = replace(state, first_pair=first_pair)
            target_tau = reference_time / 2
            reference = _meg_compare(evaluated, optical, p, reference_time, RATE_REFERENCE, losses)
            metrics = _meg_compare(evaluated, optical, p, target_tau, RATE_REFERENCE, losses)
            rows.append({"scenario": name, "threshold_over_eg": optical.threshold, "baseline_iqe": optical.baseline_iqe,
                         "optical_input": optical.optical_input, "tau_biexciton_ps": tau_a, "tau_trion_ps": tau_t,
                         "trap_loss_per_ps": trap, "reference_tau_ps": reference_time, "inferred_probability": p,
                         "improved_tau_ps": target_tau, "reference_pce_percent": reference["pce_percent"],
                         "reference_meg_gain_pp": reference["meg_gain_pp"],
                         "pce_gain_from_halving_time_pp": metrics["pce_percent"] - reference["pce_percent"], **metrics})
    return rows


def _virtual_curves(states, uptake):
    rows = []
    voltages = np.linspace(-0.10, 0.34, 177)
    for name, state in states.items():
        for process, short in (("native_meg", state.reference_jsc), ("meg_disabled", state.first_pair)):
            parameters = _with_short_current(state.model_parameters, short, state.scale)
            current = _terminal_current(voltages, True, parameters, state.scale)
            rows.extend({"scenario": name, "uptake": uptake[name], "process": process, "voltage_v": v, "j_ma_cm2": j,
                         "power_mw_cm2": v * j} for v, j in zip(voltages, current))
    return rows


def run(data_dir, spectrum_path, fitted_circuit_path, output):
    solar, central, cases = load_optics(spectrum_path, data_dir)
    primary, circuits = load_circuits(fitted_circuit_path)
    caps = {name: solar.spectrum.integrate(absorption, 1.0) for name, absorption in solar.spectrum.absorption.items()}
    analogs = _load_analogs(data_dir / "intervention_analogs.csv")
    scenario_changes, sweep, uncertainty, summary = _analog_curves(analogs, central, cases, caps, primary, circuits)
    selected_uptake = {"untreated": 0., "he_f_zno": 1., "hoye_mg_zno": 1., "kolay_nr_edt": .5,
                       "marshall_cd_stress": 1., "davis_tio2_control_analogy": 1., ANALOG_COMBINATION: .5}
    states, highlighted = {}, []
    for name, uptake in selected_uptake.items():
        state, values = _transfer(scenario_changes[name], uptake, 1., primary, central, caps[central.optical_input],
                                  "unchanged_rs")
        states[name] = state
        highlighted.append({"scenario": name, "uptake": uptake, **values})
    sensitivity = _sensitivity(states, central, caps[central.optical_input])
    thresholds = _thresholds(primary, central)
    kinetics = _kinetics_uncertainty(cases, {name: states[name] for name in ("untreated", ANALOG_COMBINATION)}, caps)
    curves = _virtual_curves(states, selected_uptake)

    checks = {
        "baseline reproduces Jsc and Voc from Davis Table 1": abs(highlighted[0]["jsc_ma_cm2"] - J_REF) < 1e-7
        and abs(highlighted[0]["voc_v"] - VOC_REF) < 1e-8,
        "scaled circuits reproduce every requested open circuit voltage": all(abs(row["voc_v"] - row["requested_voc_v"]) < 1e-8
                                                                              for row in uncertainty),
        "fixed-optics first-pair current stays within photon budget": all(row["first_pair_ma_cm2"] <= row["fixed_optics_first_pair_cap_ma_cm2"]
                                                                         for row in uncertainty),
        "alternative circuit matches transferred FF when feasible": all(abs(row["ff"] - row["transferred_ff_request"]) < 1e-7
                                                                        for row in sweep if row["ff_method"] == "match_donor_ff"
                                                                        and row["ff_match_feasible"]),
        "kinetic hypotheses retain only physical generation probabilities": bool(kinetics)
        and all(0 <= row["inferred_probability"] <= 1 for row in kinetics),
        "MEG-off simulation lowers power at positive additional current": all(row["meg_gain_pp"] > 0 for row in kinetics),
        "diagnostic limits agree at zero MEG current": abs(_meg_compare(states["untreated"], central, 0., TAU_REFERENCE,
                                                                       RATE_REFERENCE)["meg_gain_pp"]) < 1e-11,
    }
    if not all(checks.values()):
        raise ArithmeticError(f"Validation failed: {[name for name, value in checks.items() if not value]}")
    tables = {"transfer_sweep": sweep, "transfer_uncertainty": uncertainty, "transfer_bounds": summary,
              "virtual_designs": highlighted, "sensitivities": sensitivity, "meg_thresholds": thresholds,
              "meg_requirements": _selected_requirements(primary, central),
              "kinetics_uncertainty": kinetics, "virtual_jv": curves,
              "treatment_validation": [{"check": name, "passed": result} for name, result in checks.items()]}
    output.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        _csv(output / f"{name}.csv", rows)
    from .virtual_treatment_plots import write_plots

    write_plots(output, curves, sweep, summary, thresholds, sensitivity)
    print(f"Intervention study: {output.resolve()} ({len(checks)} checks); first-pair caps {caps}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip")
    parser.add_argument("--davis-fits", type=Path, default=PROJECT / "results" / "davis-jv" / "window_sensitivity.csv")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "loss-interventions")
    args = parser.parse_args()
    run(args.data_dir, args.spectrum, args.davis_fits, args.output_dir)


if __name__ == "__main__":
    main()
