"""Quantify measured, fitted and counterfactual signatures of Davis cell losses."""

import argparse
import csv
from itertools import product
from pathlib import Path

import numpy as np

from .davis_jv import LIMITS, _curve_metrics, _model_metrics, _observables, _read_observations, _with_short_current
from .kinetics import CHAMPIONS
from .materials import PROJECT, _csv


GAP = 0.80
FIT_MODELS = ("series_shunt", "split_junction")
# The conditions and reported gaps are taken from the caption of Davis Supplementary Figure 5.
SI_PANELS = {
    "a": ("BDTvsHydrazin.csv", 1.05, (("BDT", "light BDT", "dark BDT"),
                                        ("EDT_hydrazine", "light Hyd", "dark Hyd"))),
    "b": ("ZnOvsTiO2.csv", 1.05, (("TiO2", "light TiO2", "dark TiO2"),
                                   ("ZnO", "light ZnO", "dark ZnO"))),
    "c": ("SynthesisComparison.csv", 0.91, (("old_synthesis", "light old", "dark old"),
                                             ("cleaner_synthesis", "light new", "dark new"),
                                             ("CdCl2", "light CdCl2", "darkCdCl2"))),
}


def read_csv(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return list(csv.DictReader(stream))


def observed_rows(observations):
    for gap in CHAMPIONS:
        rows = [row for row in observations if row["gap_ev"] == gap]
        for row in _observables(gap, rows):
            yield {"kind": "secant_resistance", **row}


def point_rows(observations):
    groups = {}
    for row in observations:
        groups.setdefault((row["gap_ev"], row["voltage_v"]), {})[row["condition"]] = row["current_ma_cm2"]
    for (gap, voltage), currents in sorted(groups.items()):
        if -0.31 <= voltage <= 0.41:
            yield {"gap_ev": gap, "voltage_v": voltage, "dark_ma_cm2": currents["dark"],
                   "light_ma_cm2": currents["light"], "light_minus_dark_ma_cm2": currents["light"] - currents["dark"]}


def profile_rows(fits, profiles):
    optimum = {(row["gap_ev"], row["model"]): float(row["weighted_rmse"]) for row in fits}
    for row in profiles:
        if float(row["gap_ev"]) != GAP:
            continue
        delta = float(row["weighted_rmse"]) - optimum[row["gap_ev"], row["model"]]
        yield {**row, "weighted_rmse_above_unconstrained": delta}


def counterfactuals(windows):
    jsc = CHAMPIONS[GAP][0]
    for row in windows:
        if float(row["gap_ev"]) != GAP or row["model"] not in FIT_MODELS:
            continue
        parameters = {name: float(row[name]) for name in LIMITS if row[name]}
        rs_name = "rs_illum" if "rs_illum" in parameters else "rs"
        shunt_name = "g_sh_illum" if "g_sh_illum" in parameters else "g_sh"
        diode_name = "log_js_illum" if "log_js_illum" in parameters else "log_js"
        nominal = _with_short_current(parameters, jsc)
        reference = _model_metrics(nominal)
        cases = (
            ("baseline", {}, 1.0, False),
            ("series_half_photo_source_fixed", {rs_name: parameters[rs_name] / 2}, 1.0, True),
            ("series_zero_photo_source_fixed", {rs_name: 0.0}, 1.0, True),
            ("shunt_zero", {shunt_name: 0.0}, 1.0, False),
            ("diode_amplitude_tenth", {diode_name: parameters[diode_name] - 1}, 1.0, False),
            ("all_forward_loss_tenth", {}, 0.1, False),
        )
        for case, updates, scale, source_fixed in cases:
            updated = {**nominal, **updates}
            if not source_fixed:
                updated = _with_short_current(updated, jsc, scale)
            result = _model_metrics(updated, scale)
            if not source_fixed and abs(result["jsc_ma_cm2"] - jsc) > 1e-7:
                raise ArithmeticError("Counterfactual lost its terminal short-circuit current calibration")
            if source_fixed and abs(result["voc_v"] - reference["voc_v"]) > 1e-10:
                raise ArithmeticError("Series resistance changed open-circuit voltage at fixed source")
            yield {"model": row["model"], "vmin": row["vmin"], "vmax": row["vmax"], "intervention": case,
                   "anchor": "photo_source" if source_fixed else "terminal_jsc", "rs_ohm_cm2": updated[rs_name],
                   "shunt_conductance_ma_cm2_v": updated[shunt_name] * scale,
                   "diode_amplitude_ma_cm2": 10 ** updated[diode_name] * scale,
                   "pce_delta_pp": result["pce_percent"] - reference["pce_percent"], **result}


def load_si_curves(directory):
    curves = {}
    for panel, (file_name, _, conditions) in SI_PANELS.items():
        observations = read_csv(directory / file_name)
        for condition, light_column, dark_column in conditions:
            curves[panel, condition] = [
                {"condition": label, "voltage_v": float(row["Voltage"]), "current_ma_cm2": -float(row[column])}
                for label, column in (("light", light_column), ("dark", dark_column)) for row in observations
                if row["Voltage"].strip() and row[column].strip() not in ("", "--")
            ]
    return curves


def supplemental_metrics(curves):
    for (panel, condition), rows in curves.items():
        measured = {row["voltage_v"]: row["current_ma_cm2"] for row in rows if row["condition"] == "dark"}
        voltages = sorted(measured)
        dark = [measured[v] for v in voltages]
        for metrics in _curve_metrics(rows):
            yield {"panel": panel, "condition": condition, "caption_gap_ev": SI_PANELS[panel][1],
                   "source_file": SI_PANELS[panel][0], "dark_ma_cm2_at_minus_0_1_v": float(np.interp(-0.1, voltages, dark)),
                   "dark_ma_cm2_at_minus_0_3_v": float(np.interp(-0.3, voltages, dark)),
                   "junction_mv": 1000 * metrics["voc_v"] * metrics["ff"], **metrics}


def duplicated_si_series(curves):
    for condition in ("dark", "light"):
        yield compare_si(("a", "EDT_hydrazine"), ("b", "ZnO"), condition, curves)
        yield compare_si(("b", "TiO2"), ("c", "CdCl2"), condition, curves)


def compare_si(first, second, condition, curves):
    left, right = ({row["voltage_v"]: row["current_ma_cm2"] for row in curves[key] if row["condition"] == condition}
                   for key in (first, second))
    common = left.keys() & right.keys()
    return {"first_panel": first[0], "first_condition": first[1], "second_panel": second[0], "second_condition": second[1],
            "illumination": condition, "first_points": len(left), "second_points": len(right), "common_points": len(common),
            "identical_points": sum(left[v] == right[v] for v in common),
            "max_absolute_delta_ma_cm2": max(abs(left[v] - right[v]) for v in common)}


def run(data_dir, fit_dir, output):
    observations = _read_observations(data_dir / "davis_jv.csv")
    fits = read_csv(fit_dir / "fit_summary.csv")
    windows = read_csv(fit_dir / "window_sensitivity.csv")
    profiles = read_csv(fit_dir / "identifiability_profiles.csv")
    supplemental = load_si_curves(data_dir / "davis_si5")
    tables = {
        "loss_observables": list(observed_rows(observations)),
        "loss_current_points": list(point_rows(observations)),
        "loss_fit_profiles": list(profile_rows(fits, profiles)),
        "loss_counterfactuals": list(counterfactuals(windows)),
        "davis_si5_metrics": list(supplemental_metrics(supplemental)),
        "davis_si5_duplicates": list(duplicated_si_series(supplemental)),
    }
    output.mkdir(parents=True, exist_ok=True)
    for name, rows in tables.items():
        _csv(output / f"{name}.csv", rows)
    print(f"Loss diagnostics: {output.resolve()}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--fit-dir", type=Path, default=PROJECT / "results" / "davis-jv")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "loss-interventions")
    args = parser.parse_args()
    run(args.data_dir, args.fit_dir, args.output_dir)


if __name__ == "__main__":
    main()
