"""Fit Davis's mean PbSe nanorod J–V curves and map conditional PCE targets."""

import argparse
import csv
import math
from dataclasses import replace
from pathlib import Path

import numpy as np
from scipy.constants import Boltzmann, elementary_charge
from scipy.interpolate import PchipInterpolator
from scipy.optimize import brentq, least_squares, minimize_scalar

from .kinetics import CHAMPIONS, DEVICES_NR, RATE_REFERENCE, SolarKinetics
from .materials import PROJECT, SpectralComparison, _csv, _read_curves
from .spectrum import Spectrum


VT = Boltzmann * 300 / elementary_charge
FIT_WINDOW = (-0.25, 0.40)
FIT_WINDOW_WIDE = (-0.35, 0.50)
TARGETS = (1.61, 2.52)

# Each additional branch has a directly testable effect on the curve; its parameters are effective.
MODELS = {
    "diode": ("log_js", "n", "jph"),
    "shunt": ("log_js", "n", "jph", "g_sh"),
    "series_shunt": ("log_js", "n", "jph", "g_sh", "rs"),
    "trap_branch": ("log_js", "n", "jph", "g_sh", "rs", "log_j02"),
    "reverse_leakage": ("log_js", "n", "jph", "g_sh", "rs", "j_reverse", "v_reverse"),
    "light_effect": ("log_js", "n", "jph", "g_sh", "rs", "log_js_light", "n_light", "g_light"),
    "full": ("log_js", "n", "jph", "g_sh", "rs", "j_reverse", "v_reverse", "log_js_light", "n_light", "g_light"),
    "split_junction": ("log_js", "n", "jph", "g_sh", "rs", "log_js_illum", "n_illum", "g_sh_illum", "rs_illum"),
}
LIMITS = {
    "log_js": (-14, 4, -1.3),
    "n": (0.8, 8, 2.0),
    "jph": (0.01, 200, 25.0),
    "g_sh": (0, 3000, 10.0),
    "rs": (0, 40, 1.0),
    "log_j02": (-14, 4, -2.0),
    "j_reverse": (0, 300, 8.0),
    "v_reverse": (0.008, 0.5, 0.075),
    "log_js_light": (-14, 4, -1.7),
    "n_light": (0.8, 8, 2.0),
    "g_light": (0, 3000, 10.0),
    "log_js_illum": (-14, 4, -1.0),
    "n_illum": (0.8, 8, 3.0),
    "g_sh_illum": (0, 3000, 10.0),
    "rs_illum": (0, 40, 1.0),
}


def _read_observations(path):
    with path.open(encoding="utf-8-sig", newline="") as stream:
        return [
            {key: value if key == "condition" else float(value) for key, value in row.items()}
            for row in csv.DictReader(stream)
        ]


def _arrays(rows):
    volts = np.array([r["voltage_v"] for r in rows])
    light = np.array([r["condition"] == "light" for r in rows])
    current = np.array([r["current_ma_cm2"] for r in rows])
    return volts, light, current


def _loss(u, light, parameters, scale=1.0):
    """Current lost and its slope at internal voltage u, using mA/cm² and volts."""
    a = parameters["n"] * VT
    diode = 10.0 ** parameters["log_js"]
    conductance = parameters.get("g_sh", 0.0)
    if "log_js_illum" in parameters:
        a = np.where(light, parameters["n_illum"] * VT, a)
        diode = np.where(light, 10.0 ** parameters["log_js_illum"], diode)
        conductance = np.where(light, parameters["g_sh_illum"], conductance)
    z = np.clip(u / a, -100, 300)
    current = diode * np.expm1(z) + conductance * u
    slope = diode / a * np.exp(z) + conductance
    if "log_j02" in parameters:
        a2 = 2 * VT
        z2 = np.clip(u / a2, -100, 300)
        diode2 = 10.0 ** parameters["log_j02"]
        current = current + diode2 * np.expm1(z2)
        slope = slope + diode2 / a2 * np.exp(z2)
    if "j_reverse" in parameters:
        vr = parameters["v_reverse"]
        amplitude = parameters["j_reverse"]
        reverse = np.minimum(u, 0) / vr
        current = current + amplitude * np.expm1(reverse)
        slope = slope + np.where(u < 0, amplitude / vr * np.exp(reverse), 0.0)
    if "log_js_light" in parameters:
        al = parameters["n_light"] * VT
        zl = np.clip(u / al, -100, 300)
        diode_l = 10.0 ** parameters["log_js_light"]
        gl = parameters["g_light"]
        current = current + light * (diode_l * np.expm1(zl) + gl * u)
        slope = slope + light * (diode_l / al * np.exp(zl) + gl)
    return scale * current, scale * slope


def _series_resistance(light, parameters):
    rs = parameters.get("rs", 0.0)
    return np.where(light, parameters["rs_illum"], rs) if "rs_illum" in parameters else rs


def _terminal_current(voltage, light, parameters, scale=1.0):
    """Solve a monotone terminal equation with safeguarded Newton steps."""
    voltage = np.asarray(voltage, dtype=float)
    light = np.asarray(light, dtype=bool)
    source = parameters["jph"] * light
    drop = _series_resistance(light, parameters) / 1000
    if not np.any(drop):
        return source - _loss(voltage, light, parameters, scale)[0]

    at_terminal = source - _loss(voltage, light, parameters, scale)[0]
    far = voltage + drop * at_terminal
    lo = np.maximum(np.minimum(voltage, 0), np.minimum(voltage, far))
    hi = np.minimum(np.maximum(voltage + drop * source, 0), np.maximum(voltage, far))
    internal = voltage.copy()
    for _ in range(45):
        loss, slope = _loss(internal, light, parameters, scale)
        residual = internal - voltage - drop * (source - loss)
        done = np.abs(residual) <= 1e-11
        if np.all(done):
            return source - loss
        hi = np.where(residual > 0, internal, hi)
        lo = np.where(residual < 0, internal, lo)
        newton = internal - residual / (1 + drop * slope)
        proposal = np.where((newton >= lo) & (newton <= hi), newton, (lo + hi) / 2)
        internal = np.where(done, internal, proposal)
    volts, conditions, ph, drops = np.broadcast_arrays(voltage, light, source, drop)
    for index in zip(*np.nonzero(np.atleast_1d(~done))):
        u = np.atleast_1d(internal)
        v_terminal = np.atleast_1d(volts)[index]
        is_lit = np.atleast_1d(conditions)[index]
        photo_current = np.atleast_1d(ph)[index]
        r_drop = np.atleast_1d(drops)[index]
        u[index] = brentq(lambda x: x - v_terminal - r_drop * (photo_current - _loss(x, is_lit, parameters, scale)[0]),
                          min(v_terminal, 0), max(v_terminal + r_drop * photo_current, 0))
    return source - _loss(internal, light, parameters, scale)[0]


def _fit(model, rows, fixed=None, seeds=4, initial=None):
    fixed = fixed or {}
    free = [name for name in MODELS[model] if name not in fixed]
    lower, upper, reference = np.array([LIMITS[name] for name in free]).T
    if initial:
        reference = np.array([initial.get(name, default) for name, default in zip(free, reference)])
    v, light, obs = _arrays(rows)
    weights = 1 + np.abs(obs) / 25

    def unpack(values):
        return {**fixed, **dict(zip(free, values))}

    def residual(values):
        return (_terminal_current(v, light, unpack(values)) - obs) / weights

    rng = np.random.default_rng(69060)
    spread = {"log_js": 2.5, "n": 1.4, "jph": 7.0, "g_sh": 16.0, "rs": 1.5,
              "log_j02": 2.5, "j_reverse": 10.0, "v_reverse": 0.065,
              "log_js_light": 2.5, "n_light": 1.4, "g_light": 16.0,
              "log_js_illum": 2.5, "n_illum": 1.4, "g_sh_illum": 16.0, "rs_illum": 1.5}
    best = None
    for seed in range(seeds):
        start = reference if seed == 0 else reference + rng.normal(size=len(free)) * [spread[name] for name in free]
        start = np.clip(start, lower + 1e-8, upper - 1e-8)
        opt = least_squares(residual, start, bounds=(lower, upper), x_scale="jac", max_nfev=400,
                            ftol=2e-8, xtol=2e-8, gtol=2e-8)
        if best is None or opt.cost < best.cost:
            best = opt
    return unpack(best.x), float(np.linalg.norm(best.fun) / np.sqrt(len(obs)))


def _rmse(model_current, observed):
    return float(np.sqrt(np.mean((model_current - observed) ** 2)))


def _model_metrics(parameters, scale=1.0):
    jsc = float(_terminal_current(0, True, parameters, scale))
    jph = parameters["jph"]
    rs = float(_series_resistance(True, parameters)) / 1000
    voc = brentq(lambda u: float(_loss(u, True, parameters, scale)[0]) - jph, 0, 1.8)

    def power(u):
        j = jph - float(_loss(u, True, parameters, scale)[0])
        return (u - rs * j) * j

    mpp = minimize_scalar(lambda u: -power(u), bounds=(jsc * rs, voc), method="bounded",
                          options={"xatol": 1e-11})
    jmp = jph - float(_loss(mpp.x, True, parameters, scale)[0])
    p = -mpp.fun
    return {"jsc_ma_cm2": jsc, "voc_v": voc, "ff": p / (voc * jsc), "pce_percent": p,
            "vmp_v": mpp.x - jmp * rs, "jmp_ma_cm2": jmp}


def _curve_metrics(rows):
    v, _, js = _arrays([r for r in rows if r["condition"] == "light"])
    order = np.argsort(v)
    v, js = v[order], js[order]
    output = []
    for name, fn in (("linear", lambda x: np.interp(x, v, js)), ("pchip", PchipInterpolator(v, js))):
        jsc = float(fn(0))
        voc = brentq(fn, 0, 0.4)
        mpp = minimize_scalar(lambda x: -x * float(fn(x)), bounds=(0, voc), method="bounded",
                              options={"xatol": 1e-11})
        pce = -mpp.fun
        output.append({"interpolator": name, "jsc_ma_cm2": jsc, "voc_v": voc,
                       "vmp_v": mpp.x, "ff": pce / (jsc * voc), "pce_percent": pce})
    return output


def _cv_error(model, rows, initializer):
    held_residuals = []
    v_all = sorted({r["voltage_v"] for r in rows})
    for parity in (0, 1):
        kept = set(v_all[parity::2])
        training = [r for r in rows if r["voltage_v"] in kept]
        testing = [r for r in rows if r["voltage_v"] not in kept]
        params, _ = _fit(model, training, seeds=2, initial=initializer)
        v, light, y = _arrays(testing)
        held_residuals.extend((_terminal_current(v, light, params) - y) / (1 + np.abs(y) / 25))
    return float(np.linalg.norm(held_residuals) / np.sqrt(len(held_residuals)))


def _model_fits(group, rows, fit_window):
    fit_rows = [row for row in rows if fit_window[0] <= row["voltage_v"] <= fit_window[1]]
    v, light, obs = _arrays(fit_rows)
    all_v, all_lit, all_obs = _arrays(rows)
    fits, result = {}, []
    for model, names in MODELS.items():
        initial = fits.get({"full": "light_effect", "shunt": "diode", "series_shunt": "shunt",
                            "split_junction": "light_effect"}.get(model, "series_shunt"))
        parameters, weighted = _fit(model, fit_rows, initial=initial)
        cv = _cv_error(model, fit_rows, parameters)
        fits[model] = parameters
        predictions = _terminal_current(v, light, parameters)
        extended = (all_v >= -0.50) & (all_v <= 0.60) & ((all_v < fit_window[0]) | (all_v > fit_window[1]))
        off_predictions = _terminal_current(all_v[extended], all_lit[extended], parameters)
        plant = _model_metrics(parameters)
        result.append({
            "gap_ev": group, "model": model, "parameters": len(names), "weighted_rmse": weighted,
            "dark_rmse_ma_cm2": _rmse(predictions[~light], obs[~light]),
            "light_rmse_ma_cm2": _rmse(predictions[light], obs[light]),
            "held_voltage_rmse_weighted": cv,
            "outside_fit_rmse_ma_cm2": _rmse(off_predictions, all_obs[extended]),
            **plant, **{name: parameters.get(name, "") for name in LIMITS},
        })
    # Prefer a simpler curve when the reduction in held-voltage error is small.
    best_cv = min(row["held_voltage_rmse_weighted"] for row in result)
    selected = min((row for row in result if row["held_voltage_rmse_weighted"] <= best_cv + 0.15),
                   key=lambda r: (r["parameters"], r["held_voltage_rmse_weighted"]))["model"]
    for row in result:
        row["selected"] = row["model"] == selected
    return fit_rows, fits, result, selected


def _profiles(group, model, params, fit_rows):
    profile_values = {
        "rs": (0.0, .1, .25, .5, .75, 1.0, 1.25, 1.5, 2, 3, 4, 6, 10),
        "rs_illum": (0.0, .1, .5, .75, 1.0, 1.25, 1.5, 2, 3),
        "g_sh": (0.0, 1, 5, 10, 20, 40, 60, 90, 120, 150, 200, 300),
        "log_j02": (-12, -8, -5, -3, -2, -1, -.5, 0, .5, 1, 2),
    }
    rows = []
    for name, values in profile_values.items():
        if name not in params:
            continue
        for value in sorted({*values, params[name]}):
            fitted, cost = _fit(model, fit_rows, fixed={name: value}, initial=params, seeds=2)
            metrics = _model_metrics(fitted)
            rows.append({"gap_ev": group, "model": model, "fixed_parameter": name, "fixed_value": value,
                         "weighted_rmse": cost, **metrics, **{name: fitted.get(name, "") for name in LIMITS}})
    return rows


def _kinetic_currents(solar):
    rate = RATE_REFERENCE
    p = solar.measured_delta_proxy / (solar.eligible * rate.collection("extended"))
    k_meg = solar.rate_ratio(p) * rate.cooling_per_ps
    return {
        "meg_disabled": 0.0,
        "baseline": solar.current(k_meg, rate, "extended"),
        "faster_extraction": solar.current(k_meg, replace(rate, tau_extract_ps=50), "extended"),
        "ideal_extra": solar.eligible,
    }


def _with_short_current(parameters, jsc, scale=1.0):
    u_sc = float(_series_resistance(True, parameters)) * jsc / 1000
    return {**parameters, "jph": jsc + float(_loss(u_sc, True, parameters, scale)[0])}


def _target_rows(gap, currents):
    jsc, voc, ff, pce = CHAMPIONS[gap]
    for scenario, delta in currents.items():
        new_jsc = jsc + delta - currents["baseline"]
        for pce_target in TARGETS:
            product = pce_target / new_jsc
            yield {
                "gap_ev": gap, "target_pce_percent": pce_target, "kinetic_scenario": scenario,
                "champion_jsc_ma_cm2": jsc, "champion_voc_v": voc, "champion_ff": ff,
                "champion_pce_reported_percent": pce, "delta_vs_nominal_ma_cm2": delta - currents["baseline"],
                "jsc_ma_cm2": new_jsc, "pce_at_unchanged_voc_ff_percent": new_jsc * voc * ff,
                "required_voc_ff_v": product, "required_voc_ff_factor": product / (voc * ff),
                "required_voc_at_fixed_ff_v": product / ff, "required_ff_at_fixed_voc": product / voc,
                "required_voc_at_ff_0_37_v": product / 0.37, "required_voc_at_ff_0_41_v": product / 0.41,
                "required_voc_at_ff_0_50_v": product / 0.50,
            }


def _coupling_rows(gap, model, params, currents):
    baseline = _model_metrics(params)
    for scenario, delta in currents.items():
        desired = baseline["jsc_ma_cm2"] + delta - currents["baseline"]
        selected = _with_short_current(params, desired)
        values = _model_metrics(selected)
        if abs(values["jsc_ma_cm2"] - desired) > 1e-6:
            raise ArithmeticError("Kinetics-to-JV current anchoring failed")
        yield {"gap_ev": gap, "model": model, "kinetic_scenario": scenario,
               "kinetic_delta_jsc_ma_cm2": delta, "fitted_source_ma_cm2": selected["jph"], **values}


def _electrical_rows(gap, model, params, currents):
    """One electrical intervention at a time, holding each assumed Jsc fixed where specified."""
    for scenario in ("baseline", "faster_extraction"):
        jsc, *_ = CHAMPIONS[gap]
        jsc += currents[scenario] - currents["baseline"]
        target_params = _with_short_current(params, jsc)
        rs_name = "rs_illum" if "rs_illum" in params else "rs"
        shunt_name = "g_sh_illum" if "g_sh_illum" in params else "g_sh"
        cases = [("anchored_to_champion_current", 1.0, None, _model_metrics(target_params)),
                 ("series_zero_same_generation", 1.0, None, _model_metrics({**target_params, rs_name: 0.0})),
                 ("shunt_zero_at_fixed_current", 1.0, None, _model_metrics(_with_short_current({**params, shunt_name: 0.0}, jsc)))]
        if "log_j02" in params:
            cases.append(("fixed_n2_branch_zero_at_fixed_current", 1.0, None,
                          _model_metrics(_with_short_current({**params, "log_j02": -40.0}, jsc))))
        if "log_js_light" in params:
            no_light_effect = {key: value for key, value in params.items() if key not in ("log_js_light", "n_light", "g_light")}
            cases.append(("light_only_loss_zero_at_fixed_current", 1.0, None,
                          _model_metrics(_with_short_current(no_light_effect, jsc))))
        if cases[0][3]["voc_v"] <= FIT_WINDOW[1]:
            def metrics_at(keep):
                scaled = _with_short_current(params, jsc, scale=keep)
                return _model_metrics(scaled, scale=keep)

            # Limit the intervention calibration to the same terminal range as the joint fit.
            loss_at_max_v = float(_loss(FIT_WINDOW[1], True, params)[0])
            loss_at_short = float(_loss(float(_series_resistance(True, params)) * jsc / 1000, True, params)[0])
            keep_floor = jsc / (loss_at_max_v - loss_at_short)
            max_pce = metrics_at(keep_floor)["pce_percent"]
            for target in TARGETS:
                if keep_floor < 1 and cases[0][3]["pce_percent"] < target <= max_pce:
                    keep = brentq(lambda value: metrics_at(value)["pce_percent"] - target, keep_floor, 1)
                    cases.append(("uniform_forward_loss_reduction", keep, target, metrics_at(keep)))
        for name, keep, target, metrics in cases:
            yield {"gap_ev": gap, "model": model, "kinetic_scenario": scenario, "intervention": name,
                   "forward_loss_retained": keep, "target_pce_percent": target, **metrics,
                   "voc_within_fit_voltage": FIT_WINDOW[0] <= metrics["voc_v"] <= FIT_WINDOW[1]}


def _observables(gap, rows):
    by_condition = {condition: sorted((r["voltage_v"], r["current_ma_cm2"]) for r in rows if r["condition"] == condition)
                    for condition in ("dark", "light")}
    output = []
    for condition, pairs in by_condition.items():
        v, j = np.array(pairs).T
        for left, right in ((-.30, -.10), (-.05, .05), (.80, 1.0)):
            jleft, jright = np.interp((left, right), v, j)
            output.append({"gap_ev": gap, "condition": condition, "voltage_min_v": left, "voltage_max_v": right,
                           "current_at_min_ma_cm2": jleft, "current_at_max_ma_cm2": jright,
                           "terminal_differential_resistance_ohm_cm2": -1000 * (right - left) / (jright - jleft)})
    return output


def _joint_targets(solar, currents):
    gap = solar.spectrum.device.gap_ev
    champion_jsc = CHAMPIONS[gap][0]
    nominal_generation = currents["baseline"] / (solar.eligible * RATE_REFERENCE.collection("extended"))
    for pce, voc in ((1.61, 0.15), (2.52, 0.25)):
        ff = 0.40
        required_jsc = pce / (voc * ff)
        x = (required_jsc - champion_jsc + currents["baseline"]) / solar.eligible
        required_collection = x / nominal_generation
        max_time = (RATE_REFERENCE.extraction_limit("extended", required_collection)
                    if required_collection > 0 else math.inf)
        yield {"gap_ev": gap, "target_pce_percent": pce, "voc_v": voc, "ff": ff, "jsc_ma_cm2": required_jsc,
               "required_spectral_product": x, "assumed_generation_probability": nominal_generation,
               "required_collection": required_collection,
               "max_equal_transfer_time_ps": max_time}


def run(data_dir, spectrum_path, output):
    observations = _read_observations(data_dir / "davis_jv.csv")
    spectrum = Spectrum.from_file(spectrum_path)
    names = ("measured_metrics", "observed_slopes", "fit_summary", "fit_curves", "identifiability_profiles",
             "window_sensitivity", "kinetic_coupling", "pce_targets", "electrical_scenarios", "joint_targets")
    results = {name: [] for name in names}
    for device in DEVICES_NR:
        gap = device.gap_ev
        rows = [r for r in observations if r["gap_ev"] == gap]
        if not rows:
            raise ValueError(f"No J–V observations for {gap:.2f} eV")
        results["measured_metrics"].extend({"gap_ev": gap, **r} for r in _curve_metrics(rows))
        results["observed_slopes"].extend(_observables(gap, rows))
        fit_rows, fits, diagnostics, selected = _model_fits(gap, rows, FIT_WINDOW)
        results["fit_summary"].extend(diagnostics)
        to_profile = ("trap_branch", selected) if selected != "trap_branch" else (selected,)
        for model in to_profile:
            results["identifiability_profiles"].extend(_profiles(gap, model, fits[model], fit_rows))
        optical = SpectralComparison(spectrum, _read_curves(data_dir, device), device, max_step_nm=0.25)
        solar = SolarKinetics(optical)
        kinetic = _kinetic_currents(solar)
        results["pce_targets"].extend(_target_rows(gap, kinetic))
        if gap == 0.80:
            results["joint_targets"].extend(_joint_targets(solar, kinetic))
        for model in dict.fromkeys(("series_shunt", "trap_branch", selected)):
            params = fits[model]
            results["kinetic_coupling"].extend(_coupling_rows(gap, model, params, kinetic))
            if gap == 0.80:
                results["electrical_scenarios"].extend(_electrical_rows(gap, model, params, kinetic))
            for window in (FIT_WINDOW, FIT_WINDOW_WIDE):
                alternative = [row for row in rows if window[0] <= row["voltage_v"] <= window[1]]
                if window == FIT_WINDOW:
                    details = next(row for row in diagnostics if row["model"] == model)
                    model_params, error = params, details["weighted_rmse"]
                else:
                    model_params, error = _fit(model, alternative, initial=params, seeds=3)
                results["window_sensitivity"].append({"gap_ev": gap, "model": model, "vmin": window[0], "vmax": window[1],
                                                        "weighted_rmse": error, **_model_metrics(model_params),
                                                        **{name: model_params.get(name, "") for name in LIMITS}})
        v = np.linspace(*FIT_WINDOW, 261)
        for model, params in fits.items():
            for label in ("dark", "light"):
                j = _terminal_current(v, label == "light", params)
                results["fit_curves"].extend({"gap_ev": gap, "condition": label, "voltage_v": voltage,
                                               "current_ma_cm2": cur, "model": model, "selected": model == selected}
                                              for voltage, cur in zip(v, j))
    output.mkdir(parents=True, exist_ok=True)
    for name, rows in results.items():
        _csv(output / f"{name}.csv", rows)
    from .davis_jv_plots import write_jv_plots

    write_jv_plots(output, observations, results["fit_curves"], results["pce_targets"])
    print(f"Davis J-V analysis: {output.resolve()}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "davis-jv")
    args = parser.parse_args()
    run(args.data_dir, args.spectrum, args.output_dir)


if __name__ == "__main__":
    main()
