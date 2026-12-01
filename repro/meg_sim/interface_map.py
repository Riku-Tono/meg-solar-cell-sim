"""Map paired MEG power gains in the Davis 0.80 eV PbSe nanorod/ZnO cell."""

import argparse
import csv
from dataclasses import asdict, dataclass, replace
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .band_tradeoff import (
    FILM_PROXY, LOSSES, TRANSPORTS, SolarInput, _electrical, _evaluate, _junctions,
)
from .kinetics import RATE_REFERENCE, Rates
from .materials import PROJECT, _csv
from .three_axis import J_REF, VOC_REF, load_optics


OFFSETS = np.arange(24) / 100
INTERFACE = np.arange(1, 11) / 10
FILM = np.array((.35, FILM_PROXY, 1.))
TIMES = np.array((25., 30., 35., 40., 45., 50., 60., 70., 75., 80., 90., 100., 120., 150., 200., 300.))
AXIS_NAMES = ("zno_shift_ev", "interface_activity", "film_activity", "intrinsic_time_ps")
GAIN_LEVELS = (.03, .05, .10, .20)
PRACTICAL_GAIN = .10  # PCE percentage points
POWER_PENALTY = .05  # Fractional MEG-only loss of maximum power for a separate stress test.
TARGET_PCE = 1.61
OPTICAL_CASES = (
    ("small_excess", 2.50, 1.00, "absorptance_high"),
    ("late_small_excess", 2.90, 1.00, "absorptance_high"),
    ("central", 2.50, .90, "nominal"),
    ("large_excess", 2.50, .80, "absorptance_low"),
    ("late_large_excess", 2.90, .80, "absorptance_low"),
)
KINETIC_CASES = (
    ("fast", replace(RATE_REFERENCE, tau_extract_ps=50., tau_auger_ps=434., tau_trion_ps=300., trap_capture_per_ps=.001)),
    ("central", RATE_REFERENCE),
    ("slow", replace(RATE_REFERENCE, tau_extract_ps=150., tau_auger_ps=220., tau_trion_ps=100., trap_capture_per_ps=.008)),
)


@dataclass(frozen=True)
class Calibration:
    optics: str
    kinetics: str
    reference_time_ps: float
    rates: Rates
    sunlight: SolarInput


def calibrate(solar, optics):
    cases, rows = [], []
    for (optical_name, threshold, baseline, absorptance), (kinetic_name, rates) in product(
        OPTICAL_CASES, KINETIC_CASES
    ):
        optical = next(case for case in optics if (case.threshold, case.baseline_iqe, case.optical_input)
                       == (threshold, baseline, absorptance))
        absorption = solar.spectrum.absorption[absorptance]
        cap = solar.spectrum.integrate(absorption, 1.0)
        collection = rates.collection("extended")
        p = optical.excess / (optical.available * collection)
        keep = 0 < p <= 1
        sunlight = SolarInput(cap, optical.available, optical.first_pair, p)
        rows.append({"optics": optical_name, "kinetics": kinetic_name, "threshold_over_eg": threshold,
                     "baseline_iqe": baseline, "absorptance": absorptance,
                     **asdict(rates), "collection_ref": collection, "inferred_extra_ma_cm2": optical.excess,
                     **asdict(sunlight), "included": keep})
        if keep:
            cases.append(Calibration(optical_name, kinetic_name, rates.tau_extract_ps, rates, sunlight))
    return cases, rows


def evaluate(axes, transport, loss, junction, calibration, overlap):
    return _evaluate(*axes, transport, loss, junction, calibration.sunlight, rates=calibration.rates,
                     reference_time=calibration.reference_time_ps, tail_overlap=overlap)


def envelope(axes, central, calibrations, junctions):
    shape = central["pce_on"].shape
    result = {key: np.full(shape, np.inf) for key in ("gain_min", "on_min", "off_min", "gain_penalty_min")}
    result["gain_max"] = np.full(shape, -np.inf)
    result["valid_count"] = np.zeros(shape, dtype=np.int16)
    result["practical_count"] = np.zeros(shape, dtype=np.int16)
    result["gain_min_case"] = np.full(shape, -1, dtype=np.int16)
    scenarios = []
    candidates = product(calibrations, TRANSPORTS, LOSSES, junctions, (0., 1.))
    for index, (calibration, transport, loss, junction, overlap) in enumerate(candidates):
        trial = evaluate(axes, transport, loss, junction, calibration, overlap)
        on, off = trial["pce_on"], trial["pce_off"]
        gain = on - off
        valid = trial["voc_in_fit_window"] & (trial["voc_off_mv"] <= 1000 * junction.fit_vmax)
        result["valid_count"] += valid
        result["practical_count"] += valid & (gain >= PRACTICAL_GAIN)
        np.copyto(result["gain_min_case"], index, where=gain < result["gain_min"])
        for name, values in (("gain_min", gain), ("on_min", on), ("off_min", off),
                             ("gain_penalty_min", gain - POWER_PENALTY * on)):
            np.minimum(result[name], values, out=result[name])
        np.maximum(result["gain_max"], gain, out=result["gain_max"])
        scenarios.append({"case": index, "optics": calibration.optics, "kinetics": calibration.kinetics,
                          "generation_probability": calibration.sunlight.probability, "transport": transport.label,
                          "junction_loss": loss.label, "circuit_fit": junction.label,
                          "fit_vmax_v": junction.fit_vmax, "tail_overlap": overlap})
    result["all_in_window"] = result["valid_count"] == len(scenarios)
    return result, scenarios


def comparison_box(axes):
    offset, interface, film, time = axes
    return (offset <= .15) & (interface >= .5) & (film >= FILM_PROXY) & (time >= 50) & (time <= 100)


def classifications(central, limits, axes):
    central_gain = central["pce_on"] - central["pce_off"]
    for name, mask in (("analogue_comparison", comparison_box(axes)), ("entire_scan", np.ones_like(central_gain, bool))):
        valid = mask & limits["all_in_window"]
        for threshold in GAIN_LEVELS:
            strong = valid & (limits["gain_min"] >= threshold)
            yield {"domain": name, "gain_threshold_pp": threshold, "grid_cells": int(mask.sum()),
                   "all_in_voltage_window_cells": int(valid.sum()),
                   "central_pass_cells": int((mask & (central_gain >= threshold)).sum()),
                   "all_cases_pass_cells": int(strong.sum()),
                   "all_cases_pass_and_on_pce_at_least_1_61_cells": int((strong & (limits["on_min"] >= TARGET_PCE)).sum()),
                   "all_cases_gain_survives_5pct_penalty_cells": int((valid & (limits["gain_penalty_min"] > 0)).sum()),
                   "all_cases_pass_5pct_penalty_cells": int((valid & (limits["gain_penalty_min"] >= threshold)).sum())}


def representative_points(axes, limits):
    comparison = comparison_box(axes)
    qualified = limits["all_in_window"]
    known = (
        ("Davis_reference", (0., 1., 1., 100.)),
        ("moderate_shift_example", (.08, .60, FILM_PROXY, 50.)),
        ("high_shift_example", (.15, .60, FILM_PROXY, 50.)),
        ("large_shift_stress", (.23, .60, FILM_PROXY, 50.)),
        ("strong_passivation_stress", (.05, .20, .35, 25.)),
    )
    for label, setting in known:
        index = tuple(int(np.argmin(np.abs(axis.ravel() - value))) for axis, value in zip(axes, setting))
        yield label, index
    for domain, mask in (("comparison", qualified & comparison), ("full", qualified)):
        if np.any(mask):
            for metric in ("gain_min", "on_min", "gain_penalty_min"):
                index = np.unravel_index(np.argmax(np.where(mask, limits[metric], -np.inf)), mask.shape)
                yield f"best_{domain}_{metric}", index


def write_cases(output, points, axes, central, limits, total):
    coordinates = np.broadcast_arrays(*axes)
    rows = []
    for label, index in points:
        row = {"point": label, **{key: axis[index] for key, axis in zip(AXIS_NAMES, coordinates)},
               **{key: value[index] for key, value in central.items()},
               "gain_central_pp": central["pce_on"][index] - central["pce_off"][index],
               **{key: data[index] for key, data in limits.items()}, "cases": total}
        rows.append(row)
    _csv(output / "design_points.csv", rows)
    return rows


def halve_series_at_fixed_source(base, junction):
    reduced = replace(junction, series_ohm_cm2=junction.series_ohm_cm2 / 2)
    diode = base["diode_retained"] * junction.diode_ma_cm2
    shunt = base["shunt_retained"] * junction.shunt_ma_cm2_v

    def required_source(jsc, series):
        u = jsc * series / 1000
        return jsc + diode * np.expm1(u / junction.exponent_voltage) + shunt * u

    trial = dict(base)
    for mode, extra in (("on", base["j_extra"]), ("off", 0.)):
        jsc = base["j_first"] + extra
        source = required_source(jsc, junction.series_ohm_cm2)
        recovered = brentq(lambda j: required_source(j, reduced.series_ohm_cm2) - source, jsc - 1e-9, source + 1e-9)
        power, voc, _ = _electrical(np.asarray(recovered), base["diode_retained"], base["shunt_retained"], reduced)
        trial[f"pce_{mode}"] = power
        if mode == "on":
            trial["voc_in_fit_window"] = voc <= reduced.fit_vmax
        else:
            trial["voc_off_mv"] = 1000 * voc
    return trial


def counterfactuals(points, calibration, junction):
    # All changes are taken one at a time, at the same strength in rate or loss coefficient.
    for row in points:
        axes = tuple(row[key] for key in AXIS_NAMES)
        loss, transport = LOSSES[0], TRANSPORTS[0]

        def observe(setting, case, circuit):
            return evaluate(setting, transport, loss, circuit, case, 1.)

        base = observe(axes, calibration, junction)
        sunlight = calibration.sunlight
        faster = (*axes[:3], axes[3] / 2)
        more_meg = replace(calibration, sunlight=replace(sunlight, probability=min(1., 2 * sunlight.probability)))
        cases = {
            "baseline": base,
            "forward_branch_half": observe(axes, calibration, replace(junction, diode_ma_cm2=junction.diode_ma_cm2 / 2)),
            "shunt_branch_half": observe(axes, calibration, replace(junction, shunt_ma_cm2_v=junction.shunt_ma_cm2_v / 2)),
            "series_resistance_half_at_fixed_photo_source": halve_series_at_fixed_source(base, junction),
            "both_transfer_rates_double": observe(faster, calibration, junction),
            "generation_probability_double_capped": observe(axes, more_meg, junction),
            "biexciton_Auger_rate_half": observe(axes, replace(calibration, rates=replace(
                calibration.rates, tau_auger_ps=2 * calibration.rates.tau_auger_ps)), junction),
            "intermediate_loss_rate_half": observe(axes, replace(calibration, rates=replace(
                calibration.rates, tau_trion_ps=2 * calibration.rates.tau_trion_ps)), junction),
            "capture_rate_half": observe(axes, replace(calibration, rates=replace(
                calibration.rates, trap_capture_per_ps=calibration.rates.trap_capture_per_ps / 2)), junction),
        }
        for label, trial in cases.items():
            yield {"design": row["point"], "intervention": label, "pce_on_percent": trial["pce_on"],
                   "pce_off_percent": trial["pce_off"], "paired_gain_pp": trial["pce_on"] - trial["pce_off"],
                   "change_to_on_pce_pp": trial["pce_on"] - base["pce_on"],
                   "change_to_extra_ma_cm2": trial["j_extra"] - base["j_extra"],
                   "both_in_window": trial["voc_in_fit_window"] and trial["voc_off_mv"] <= junction.fit_vmax * 1000}


def validation(calibrations, central_case, central, limits, transport, loss, junctions, primary):
    reference = (0., 1., 1.)
    all_anchors = all(
        abs(result["j_first"] + result["j_extra"] - J_REF) < 1e-8 and abs(result["voc_mv"] - 1000 * VOC_REF) < 1e-5
        for cal, junction in product(calibrations, junctions)
        for result in (evaluate((*reference, cal.reference_time_ps), transport, loss, junction, cal, 1.),)
    )
    axes = (*reference, central_case.reference_time_ps)
    no_meg = replace(central_case, sunlight=replace(central_case.sunlight, probability=0.))
    zero = evaluate(axes, transport, loss, primary, no_meg, 1.)
    baseline = evaluate(axes, transport, loss, primary, central_case, 1.)
    legacy = _evaluate(*axes, transport, loss, primary, central_case.sunlight)
    faster = evaluate((*reference, 50.), transport, loss, primary, central_case, 1.)
    gain = central["pce_on"] - central["pce_off"]
    return {
        "all accepted optical and kinetic combinations match Jsc and Voc at own reference": all_anchors,
        "p=0 switches MEG off at unchanged first-pair current and J-V": (
            zero["pce_on"] == zero["pce_off"] == baseline["pce_off"] and zero["j_first"] == baseline["j_first"]
        ),
        "central case reproduces the prior solver": abs(baseline["pce_on"] - legacy["pce_on"]) < 1e-10,
        "faster transfer recovers more additional current at fixed optics": faster["j_extra"] > baseline["j_extra"],
        "ordinary plus extra current remains inside the photon budget": np.all(
            (central["j_first"] <= central_case.sunlight.first_photon_current)
            & (central["j_extra"] <= central_case.sunlight.eligible_meg * central_case.sunlight.probability)
        ),
        "central paired gain lies inside the same-case envelope": np.all(
            (limits["gain_min"] <= gain + 1e-10) & (gain <= limits["gain_max"] + 1e-10)
        ),
        "worst paired gain is nonnegative in the additive-current model": np.all(limits["gain_min"] >= -1e-10),
        "penalized paired gain is bounded above by unpenalized gain": np.all(limits["gain_penalty_min"] <= limits["gain_min"]),
    }


def run(data_dir, spectrum, fits, output):
    solar, optical, optics = load_optics(spectrum, data_dir)
    _, primary, junctions = _junctions(fits, optical)
    calibrations, calibration_rows = calibrate(solar, optics)
    central_case = next(case for case in calibrations if case.optics == case.kinetics == "central")
    axes = np.ix_(OFFSETS, INTERFACE, FILM, TIMES)
    central = evaluate(axes, TRANSPORTS[0], LOSSES[0], primary, central_case, 1.)
    limits, scenarios = envelope(axes, central, calibrations, junctions)
    total = len(scenarios)
    checks = validation(calibrations, central_case, central, limits, TRANSPORTS[0], LOSSES[0], junctions, primary)
    if not all(checks.values()):
        raise ArithmeticError([name for name, valid in checks.items() if not valid])

    output.mkdir(parents=True, exist_ok=True)
    _csv(output / "calibrations.csv", calibration_rows)
    _csv(output / "scenarios.csv", scenarios)
    _csv(output / "region_counts.csv", list(classifications(central, limits, axes)))
    _csv(output / "validation.csv", [{"check": name, "passed": valid} for name, valid in checks.items()])
    points = write_cases(output, list(representative_points(axes, limits)), axes, central, limits, total)
    _csv(output / "counterfactuals.csv", list(counterfactuals(points, central_case, primary)))
    coordinates = np.broadcast_arrays(*axes)
    with (output / "design_grid.csv").open("w", encoding="utf-8", newline="") as stream:
        triples = {"pce_on_central": central["pce_on"], "pce_off_central": central["pce_off"],
                   "gain_central": central["pce_on"] - central["pce_off"],
                   "t1_central_ps": central["tau1_ps"], "t2_central_ps": central["tau2_ps"], **limits}
        writer = csv.writer(stream)
        writer.writerow([*AXIS_NAMES, *triples, "cases"])
        for index in np.ndindex(central["pce_on"].shape):
            writer.writerow([*(axis[index] for axis in coordinates), *(grid[index] for grid in triples.values()), total])

    from .interface_map_plots import write_plots

    probabilities = np.linspace(0., 1., 101)
    sensitivity, generation_thresholds = [], []
    varied = replace(central_case, sunlight=replace(central_case.sunlight, probability=probabilities[None, :]))
    for shift in (0., .08, .15):
        trial = evaluate((shift, .60, FILM_PROXY, TIMES[:, None]), TRANSPORTS[0], LOSSES[0], primary, varied, 1.)
        gain = trial["pce_on"] - trial["pce_off"]
        t2 = trial["tau2_ps"][:, 0]
        window = trial["voc_in_fit_window"]
        sensitivity.append((shift, t2, gain, window))
        for time, actual_time, curve, valid in zip(TIMES, t2, gain, window):
            required = np.interp(PRACTICAL_GAIN, curve[valid], probabilities[valid]) if np.any(
                valid & (curve >= PRACTICAL_GAIN)
            ) else np.nan
            generation_thresholds.append({"zno_shift_ev": shift, "interface_activity": .60, "film_activity": FILM_PROXY,
                                          "intrinsic_time_ps": time, "effective_tau2_ps": actual_time,
                                          "gain_target_pp": PRACTICAL_GAIN, "required_p_central": required})
    _csv(output / "generation_thresholds.csv", generation_thresholds)
    write_plots(output, OFFSETS, INTERFACE, FILM, TIMES, central, limits, total, probabilities, sensitivity)
    print(f"Interface map: {output.resolve()} ({total} paired scenarios per cell; {len(checks)} checks passed)")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip")
    parser.add_argument("--davis-fits", type=Path, default=PROJECT / "results" / "davis-jv" / "window_sensitivity.csv")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "interface-map")
    args = parser.parse_args()
    run(args.data_dir, args.spectrum, args.davis_fits, args.output_dir)


if __name__ == "__main__":
    main()
