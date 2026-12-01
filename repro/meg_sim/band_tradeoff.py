"""Analyze band alignment and active defects in the Davis 0.80 eV cell."""

import argparse
import csv
from dataclasses import asdict, dataclass, replace
from itertools import product
from pathlib import Path

import numpy as np

from .davis_jv import TARGETS, VT, _model_metrics, _with_short_current
from .kinetics import RATE_REFERENCE
from .materials import PROJECT, _csv
from .three_axis import J_REF, VOC_REF, load_circuits, load_optics
from .virtual_treatments import _anchor


REFERENCE_TIME = 100.0
FILM_PROXY = 4.2 / 5.8
ANALOG_EDGE_EV = 0.15
OFFSETS = np.arange(47) / 200
TIMES = np.linspace(25, 100, 31)
INTERFACE = np.array((.10, .20, .30, .40, .50, .60, .70, .80, .90, 1.))
FILM = np.array((.15, .25, .35, .50, .60, FILM_PROXY, .80, .90, 1.))
SLICES = (("Reference defects", 1., 1.), ("Proxy-scale passivation", .60, FILM_PROXY),
          ("Strong passivation stress", .20, .35))


@dataclass(frozen=True)
class Transport:
    label: str
    onset_ev: float
    direct_energy_ev: float
    tail_energy_ev: float
    tail_share: float
    film_exponent: float


@dataclass(frozen=True)
class Loss:
    label: str
    selectivity_energy_ev: float
    diode_residual: float
    shunt_residual: float
    shunt_offset_strength: float
    interface_share: float


TRANSPORTS = (
    Transport("moderate_onset", .130, .043, .135, .24, .40),
    Transport("early_barrier", .000, .048, .125, .30, .00),
    Transport("delayed_barrier", .165, .052, .160, .12, .70),
)
LOSSES = (
    Loss("central_loss", .048, .035, .10, .50, .65),
    Loss("persistent_loss", .067, .10, .32, .10, .45),
    Loss("selective_loss", .034, .012, .045, .75, .77),
)


@dataclass(frozen=True)
class Junction:
    label: str
    diode_ma_cm2: float
    exponent_voltage: float
    shunt_ma_cm2_v: float
    series_ohm_cm2: float
    fit_vmax: float


@dataclass(frozen=True)
class SolarInput:
    first_photon_current: float
    eligible_meg: float
    baseline_first_pair: float
    probability: float


def _junctions(fit_path, optical):
    primary, circuits = load_circuits(fit_path)
    models = []
    for fit in circuits:
        state = _anchor(fit, optical.first_pair, J_REF, VOC_REF)
        params = state.model_parameters
        light_suffix = "_illum" if "n_illum" in params else ""
        models.append(Junction(fit.label, 10 ** params[f"log_js{light_suffix}"] * state.scale,
                               params[f"n{light_suffix}"] * VT, params[f"g_sh{light_suffix}"] * state.scale,
                               params[f"rs{light_suffix}"], fit.vmax))
    return primary, next(model for model in models if model.label == primary.label), models


def _rates(offset, interface, film, time, transport, defect_model, rates, *, tail_overlap=1.0):
    excess = np.maximum(offset - transport.onset_ev, 0)
    direct = np.exp(-excess / transport.direct_energy_ev)
    tail = np.exp(-excess / transport.tail_energy_ev)
    share = transport.tail_share
    tail_retained = (1 - tail_overlap) + tail_overlap * interface
    if defect_model == "coupled":
        injection = (1 - share) * direct + share * tail_retained * tail
    else:
        injection = ((1 - share) * direct + share * tail) * (1 - share + share * interface)

    k1 = np.power(film, -transport.film_exponent) / time
    k2 = np.power(film, -transport.film_exponent / 2) * injection / time
    loss_b, loss_i = _stage_losses(interface, film, rates)
    collection = (k1 / (k1 + loss_b)) * (k2 / (k2 + loss_i))
    return k1, k2, collection


def _stage_losses(interface, film, rates):
    trap = rates.trap_loss_per_ps
    return (1 / rates.tau_auger_ps + trap * (.25 * interface + .75 * film),
            1 / rates.tau_trion_ps + trap * (.75 * interface + .25 * film))


def _retained_losses(offset, interface, film, loss, defect_model):
    def retained(delta, i, f):
        g = np.exp(-delta / loss.selectivity_energy_ev)
        w = loss.interface_share
        diode = loss.diode_residual + (1 - loss.diode_residual) * (w * i * g + (1 - w) * f * g ** .60)
        shunt = loss.shunt_residual + (1 - loss.shunt_residual) * (
            w * i * g ** loss.shunt_offset_strength + (1 - w) * f
        )
        first = .15 + .50 * i * g ** .55 + .35 * f
        return diode, shunt, first

    if defect_model == "coupled":
        return retained(offset, interface, film)
    align = retained(offset, 1., 1.)
    defects = retained(0., interface, film)
    return tuple(a * b for a, b in zip(align, defects))


def _bisect(low, high, goes_right, iterations=32):
    for _ in range(iterations):
        middle = (low + high) / 2
        right = goes_right(middle)
        low = np.where(right, middle, low)
        high = np.where(right, high, middle)
    return (low + high) / 2


def _electrical(jsc, diode, shunt, junction):
    r = junction.series_ohm_cm2 / 1000
    a = junction.exponent_voltage
    diode = diode * junction.diode_ma_cm2
    shunt = shunt * junction.shunt_ma_cm2_v
    short_internal = r * jsc

    def current(u):
        return jsc + diode * (np.exp(short_internal / a) - np.exp(u / a)) + shunt * (short_internal - u)

    # All scanned points are far below this upper voltage for the Davis fits.
    voc = _bisect(short_internal, np.full_like(jsc, 1.0), lambda u: current(u) > 0)

    def rising(u):
        j = current(u)
        derivative = -diode / a * np.exp(u / a) - shunt
        return j + (u - 2 * r * j) * derivative > 0

    internal_mpp = _bisect(short_internal, voc, rising)
    jmp = current(internal_mpp)
    vmp = internal_mpp - r * jmp
    power = vmp * jmp
    return power, voc, power / (voc * jsc)


def _evaluate(offset, interface, film, time, transport, loss, junction, sun, kind="coupled", rates=RATE_REFERENCE,
              *, reference_time=REFERENCE_TIME, tail_overlap=1.0):
    k1, k2, c2 = _rates(offset, interface, film, time, transport, kind, rates, tail_overlap=tail_overlap)
    diode, shunt, ordinary_loss = _retained_losses(offset, interface, film, loss, kind)
    j_first = _first_current(k1, k2, ordinary_loss, sun, reference_time)
    j_extra = sun.eligible_meg * sun.probability * c2
    pce_on, voc_on, ff_on = _electrical(j_first + j_extra, diode, shunt, junction)
    pce_off, voc_off, ff_off = _electrical(j_first, diode, shunt, junction)
    full = pce_on.shape
    return {"pce_on": pce_on, "pce_off": pce_off, "voc_mv": 1000 * voc_on, "voc_off_mv": 1000 * voc_off,
            "ff_on": ff_on, "ff_off": ff_off, "j_first": j_first, "j_extra": j_extra,
            "tau1_ps": np.broadcast_to(1 / k1, full), "tau2_ps": np.broadcast_to(1 / k2, full),
            "diode_retained": np.broadcast_to(diode, full), "shunt_retained": np.broadcast_to(shunt, full),
            "voc_in_fit_window": voc_on <= junction.fit_vmax}


def _first_current(k1, k2, ordinary_loss, sun, reference_time):
    # Harmonic mean of the two transfer rates controls the first-pair channel.
    effective = 2 * k1 * k2 / (k1 + k2)
    first_baseline_collection = sun.baseline_first_pair / sun.first_photon_current
    first_loss = (1 / first_baseline_collection - 1) / reference_time
    return sun.first_photon_current * effective / (effective + first_loss * ordinary_loss)


def _additive(axes, transport, loss, junction, sun):
    baseline = (0., 1., 1., REFERENCE_TIME)
    reference = _evaluate(*baseline, transport, loss, junction, sun)
    on, off = reference["pce_on"], reference["pce_off"]
    for index, values in enumerate(axes):
        scalar = list(baseline)
        scalar[index] = values
        changed = _evaluate(*scalar, transport, loss, junction, sun)
        on = on + changed["pce_on"] - reference["pce_on"]
        off = off + changed["pce_off"] - reference["pce_off"]
    return on, off


def _summary_grid(axes, primary, junctions, sun):
    central = _evaluate(*axes, TRANSPORTS[0], LOSSES[0], primary, sun)
    separable = _evaluate(*axes, TRANSPORTS[0], LOSSES[0], primary, sun, "separable")
    central["pce_sep_on"], central["pce_sep_off"] = separable["pce_on"], separable["pce_off"]
    central["pce_add_on"], central["pce_add_off"] = _additive(axes, TRANSPORTS[0], LOSSES[0], primary, sun)
    for channel in ("pce_on", "pce_off"):
        for bound in ("min", "max"):
            central[f"{channel}_{bound}"] = np.array(central[channel], copy=True)
    central["all_voc_in_fit_windows"] = central["voc_in_fit_window"].copy()
    for transport, loss, junction in product(TRANSPORTS, LOSSES, junctions):
        trial = _evaluate(*axes, transport, loss, junction, sun)
        central["all_voc_in_fit_windows"] &= trial["voc_in_fit_window"]
        for channel in ("pce_on", "pce_off"):
            np.minimum(central[f"{channel}_min"], trial[channel], out=central[f"{channel}_min"],
                       where=trial["voc_in_fit_window"])
            np.maximum(central[f"{channel}_max"], trial[channel], out=central[f"{channel}_max"],
                       where=trial["voc_in_fit_window"])
    return central


def _box_mask(axes, result_shape):
    offset, interface, film, time = axes
    return np.broadcast_to((offset <= ANALOG_EDGE_EV) & (interface >= .5) & (film >= FILM_PROXY) & (time >= 50), result_shape)


def _regions(result, axes):
    mask = _box_mask(axes, result["pce_on"].shape)
    expanded_axes = np.broadcast_arrays(*axes)
    names = ("offset_ev", "interface_retained", "film_retained", "intrinsic_time_ps")
    counts, peaks = [], []
    for region, valid in (("proxy_box", mask), ("full_sensitivity", np.ones_like(mask))):
        for key in ("pce_off", "pce_on", "pce_sep_off", "pce_sep_on", "pce_add_off", "pce_add_on",
                    "pce_off_min", "pce_on_min", "pce_off_max", "pce_on_max"):
            data = result[key]
            usable = valid & result["all_voc_in_fit_windows"] if key.endswith("_min") else valid
            peak_index = np.unravel_index(np.argmax(np.where(usable, data, -np.inf)), data.shape)
            coordinates = {name: value[peak_index] for name, value in zip(names, expanded_axes)}
            peaks.append({"domain": region, "model_metric": key, "peak_pce_percent": data[peak_index], **coordinates})
            for target in TARGETS:
                reached = usable & (data >= target)
                counts.append({"domain": region, "model_metric": key, "target_pce_percent": target,
                               "grid_points_tested": int(valid.sum()), "grid_points_with_valid_models": int(usable.sum()),
                               "grid_points_reaching": int(reached.sum()),
                               **{f"{name}_{bound}": reduce(value[reached]) if reached.any() else np.nan
                                  for name, value in zip(names, expanded_axes)
                                  for bound, reduce in (("min", np.min), ("max", np.max))}})
    return counts, peaks


def _meg_target_switch(result, axes):
    mask = _box_mask(axes, result["pce_on"].shape)
    for domain, allowed in (("proxy_box", mask), ("full_sensitivity", np.ones_like(mask))):
        for target in TARGETS:
            on, off = result["pce_on"] >= target, result["pce_off"] >= target
            yield {"domain": domain, "target_pce_percent": target, "tested": int(allowed.sum()),
                   "both_reach": int((allowed & off & on).sum()),
                   "only_meg_on_reaches": int((allowed & on & ~off).sum()),
                   "neither_reaches": int((allowed & ~on & ~off).sum())}


def _profile_rows(result, label, interface, film, times, offsets):
    keys = ("voc_mv", "voc_off_mv", "tau1_ps", "tau2_ps", "j_first", "j_extra", "pce_on", "pce_off",
            "pce_add_on", "pce_sep_on", "pce_on_min", "pce_on_max", "diode_retained", "shunt_retained", "all_voc_in_fit_windows")
    for i, time in enumerate(times):
        for j, offset in enumerate(offsets):
            row = {key: result[key][i, j] for key in keys}
            yield {"label": label, "offset_ev": offset, "intrinsic_time_ps": time, "interface_retained": interface,
                   "film_retained": film, **row, "case_min_on": row["pce_on_min"], "case_max_on": row["pce_on_max"]}


def _turnovers(profiles):
    for label, _, _ in SLICES:
        for time in (100., 75., 50., 25.):
            curve = [row for row in profiles if row["label"] == label and row["intrinsic_time_ps"] == time]
            for key in ("pce_on", "pce_off", "pce_add_on", "pce_on_min"):
                usable = [row for row in curve if row["all_voc_in_fit_windows"]] if key.endswith("_min") else curve
                peak = max(usable, key=lambda row: row[key])
                yield {"label": label, "intrinsic_time_ps": time, "metric": key,
                       "optimum_offset_on_full_grid_ev": peak["offset_ev"], "peak_pce_percent": peak[key],
                       "central_voc_at_optimum_mv": peak["voc_mv"], "central_tau2_at_optimum_ps": peak["tau2_ps"],
                       "optimum_is_right_edge_of_scan": peak["offset_ev"] == OFFSETS[-1]}


def _spectral_sensitivity(solar, optics, primary):
    caps = {source: solar.spectrum.integrate(absorption, 1.0)
            for source, absorption in solar.spectrum.absorption.items()}
    settings = ((.15, .60, FILM_PROXY, 50.), (.23, .60, FILM_PROXY, 50.), (.15, .20, .35, 25.))
    rows = []
    for optical, tau_a, tau_i, capture in product(optics, (100., 300., 800.), (30., 150., 300.), (0., .005, .02)):
        rates = replace(RATE_REFERENCE, tau_auger_ps=tau_a, tau_trion_ps=tau_i, trap_capture_per_ps=capture)
        probability = optical.excess / (optical.available * rates.collection("extended"))
        if probability > 1.0:
            continue
        sun = SolarInput(caps[optical.optical_input], optical.available, optical.first_pair, probability)
        for offset, interface, film, time in settings:
            trial = _evaluate(offset, interface, film, time, TRANSPORTS[0], LOSSES[0], primary, sun, rates=rates)
            rows.append({"offset_ev": offset, "interface_retained": interface, "film_retained": film,
                         "intrinsic_time_ps": time, "optical_input": optical.optical_input, "threshold_over_eg": optical.threshold,
                         "baseline_iqe": optical.baseline_iqe, "reference_generation_probability": probability,
                         "auger_lifetime_ps": tau_a, "trion_lifetime_ps": tau_i, "trap_capture_per_ps": capture,
                         **trial, "meg_gain_pp": trial["pce_on"] - trial["pce_off"]})
    return rows


def _interactions(primary, sun):
    base = (0., 1., 1., REFERENCE_TIME)
    cases = (("proxy", (.15, .60, FILM_PROXY, 50.)),
             ("high_offset_proxy_defects", (.23, .60, FILM_PROXY, 50.)),
             ("strong_stress", (.15, .20, .35, 25.)))
    rows = []
    for case, altered in cases:
        values = {}
        for flags in product((0, 1), repeat=4):
            settings = tuple(altered[i] if flag else base[i] for i, flag in enumerate(flags))
            metrics = _evaluate(*settings, TRANSPORTS[0], LOSSES[0], primary, sun)
            values[flags] = metrics
            rows.append({"design": case, "changes": "".join(name for name, flag in zip("BIFX", flags) if flag) or "reference",
                         "offset_ev": settings[0], "interface_retained": settings[1], "film_retained": settings[2],
                         "intrinsic_time_ps": settings[3], **metrics, "meg_gain_pp": metrics["pce_on"] - metrics["pce_off"]})
    return rows


def _validation(primary_fit, primary, solar, sun, result):
    base = _evaluate(0, 1, 1, REFERENCE_TIME, TRANSPORTS[0], LOSSES[0], primary, sun)
    benchmark = _anchor(primary_fit, solar.first_pair, J_REF, VOC_REF).metrics(J_REF)
    trial = _evaluate(.15, .60, FILM_PROXY, 50, TRANSPORTS[0], LOSSES[0], primary, sun)
    anchor = _anchor(primary_fit, solar.first_pair, J_REF, VOC_REF)
    jsc = trial["j_first"] + trial["j_extra"]
    params = {**anchor.model_parameters,
              "log_js_illum": np.log10(primary.diode_ma_cm2 * trial["diode_retained"]),
              "g_sh_illum": primary.shunt_ma_cm2_v * trial["shunt_retained"]}
    oracle = _model_metrics(_with_short_current(params, jsc))
    checks = {
        "reference reproduces Davis terminal Jsc and previous fitted PCE":
            abs(base["j_first"] + base["j_extra"] - J_REF) < 1e-9 and abs(base["pce_on"] - benchmark["pce_percent"]) < 1e-8,
        "reference reproduces calibrated separate transfer times": abs(base["tau2_ps"] - REFERENCE_TIME) < 1e-10,
        "Davis reference Voc equals published rounded champion": abs(base["voc_mv"] / 1000 - VOC_REF) < 1e-8,
        "ordinary current is nonnegative and inside model photon budget":
            np.all((result["j_first"] >= 0) & (result["j_first"] <= sun.first_photon_current)),
        "positive MEG current increases power in every central grid cell": np.all(result["pce_on"] >= result["pce_off"]),
        "scenario envelope contains the central prediction": np.all(result["pce_on_min"] <= result["pce_on"])
        and np.all(result["pce_on"] <= result["pce_on_max"]),
        "all central Voc values remain below the observed fit ceiling": np.all(result["voc_in_fit_window"]),
        "modified junction agrees with the original scalar circuit solver":
            abs(oracle["pce_percent"] - trial["pce_on"]) < 1e-8,
        "coupled and separable variants agree when only band offset is changed":
            np.allclose(_evaluate(OFFSETS, 1., 1., 100., TRANSPORTS[0], LOSSES[0], primary, sun)["pce_on"],
                        _evaluate(OFFSETS, 1., 1., 100., TRANSPORTS[0], LOSSES[0], primary, sun, "separable")["pce_on"]),
    }
    if not all(checks.values()):
        raise ArithmeticError([name for name, success in checks.items() if not success])
    return [{"check": name, "passed": success} for name, success in checks.items()]


def _read_donor(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return [{key: float(row[key]) for key in ("offset_ev", "voc_v", "jsc_ma_cm2", "pce_percent")}
                for row in csv.DictReader(stream) if row["voc_v"]]


def run(data_dir, spectrum_path, fit_path, output):
    solar, central, optics = load_optics(spectrum_path, data_dir)
    primary_fit, primary, junctions = _junctions(fit_path, central)
    sun = SolarInput(solar.spectrum.integrate(solar.absorption, 1.0), central.available, central.first_pair,
                     central.excess / (central.available * RATE_REFERENCE.collection("extended")))
    axes = np.ix_(OFFSETS, INTERFACE, FILM, TIMES)
    global_result = _summary_grid(axes, primary, junctions, sun)
    checks = _validation(primary_fit, primary, central, sun, global_result)
    counts, peaks = _regions(global_result, axes)
    slices, profiles = [], []
    names = ("pce_on", "pce_off", "pce_on_min", "pce_off_min", "pce_add_on", "tau2_ps")
    for label, interface, film in SLICES:
        i = np.flatnonzero(np.isclose(INTERFACE, interface))[0]
        j = np.flatnonzero(np.isclose(FILM, film))[0]
        selected = {key: value[:, i, j, :].T for key, value in global_result.items()}
        plotted = {key: (np.where(selected["all_voc_in_fit_windows"], selected[key], np.nan)
                         if key.endswith("_min") else selected[key]) for key in names}
        slices.append({"label": label, "interface_retained": interface, "film_retained": film,
                       **plotted})
        profiles.extend(_profile_rows(selected, label, interface, film, TIMES, OFFSETS))

    examples, example_scenarios = [], []
    for offset, interface, film, time in ((0., 1., 1., 100.), (.08, .60, FILM_PROXY, 50.),
                                         (.15, .60, FILM_PROXY, 50.), (.15, .60, FILM_PROXY, 35.),
                                         (.23, .60, FILM_PROXY, 50.), (.15, .20, .35, 25.),
                                         (.23, .20, .35, 25.), (.045, .10, .15, 25.)):
        values = _summary_grid((offset, interface, film, time), primary, junctions, sun)
        examples.append({"offset_ev": offset, "interface_retained": interface, "film_retained": film,
                         "intrinsic_time_ps": time, **values, "meg_gain_pp": values["pce_on"] - values["pce_off"],
                         "physical_coupling_on_minus_separable_pp": values["pce_on"] - values["pce_sep_on"],
                         "coupled_on_minus_additive_pp": values["pce_on"] - values["pce_add_on"]})
        for transport, loss, junction in product(TRANSPORTS, LOSSES, junctions):
            trial = _evaluate(offset, interface, film, time, transport, loss, junction, sun)
            example_scenarios.append({"offset_ev": offset, "interface_retained": interface, "film_retained": film,
                                      "intrinsic_time_ps": time, "transport_case": transport.label,
                                      "loss_case": loss.label, "davis_fit": junction.label, **trial})

    output.mkdir(parents=True, exist_ok=True)
    arrays = {"axis_offset_ev": OFFSETS, "axis_interface_retained": INTERFACE, "axis_film_retained": FILM,
              "axis_intrinsic_time_ps": TIMES, **global_result}
    np.savez_compressed(output / "material_grid.npz", **arrays)
    tables = {"material_regions": counts, "material_peaks": peaks, "example_designs": examples, "offset_profiles": profiles,
              "meg_target_switch": list(_meg_target_switch(global_result, axes)), "example_scenarios": example_scenarios,
              "turnovers": list(_turnovers(profiles)), "spectral_sensitivity": _spectral_sensitivity(solar, optics, primary),
              "intervention_factorial": _interactions(primary, sun), "validation": checks,
              "transport_settings": [asdict(t) for t in TRANSPORTS], "loss_settings": [asdict(loss) for loss in LOSSES]}
    for name, rows in tables.items():
        _csv(output / f"{name}.csv", rows)
    from .band_tradeoff_plots import write_material_slice, write_plots

    write_plots(output, OFFSETS, TIMES, slices, profiles, _read_donor(data_dir / "hoye_band_anchors.csv"))
    panels = []
    for offset, time in ((.08, 50.), (.15, 50.), (.15, 35.), (.045, 25.)):
        i = np.flatnonzero(np.isclose(OFFSETS, offset))[0]
        j = np.flatnonzero(np.isclose(TIMES, time))[0]
        valid = global_result["all_voc_in_fit_windows"][i, :, :, j]
        panels.append({"offset_ev": offset, "intrinsic_time_ps": time,
                       **{key: global_result[key][i, :, :, j] for key in ("pce_on", "pce_off")},
                       "min_valid_on": np.where(valid, global_result["pce_on_min"][i, :, :, j], np.nan)})
    write_material_slice(output, INTERFACE, FILM, panels)
    print(f"ZnO trade-off: {output.resolve()} ({len(checks)} checks; p={sun.probability:.6f})")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip")
    parser.add_argument("--davis-fits", type=Path, default=PROJECT / "results" / "davis-jv" / "window_sensitivity.csv")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "band-tradeoff")
    args = parser.parse_args()
    run(args.data_dir, args.spectrum, args.davis_fits, args.output_dir)


if __name__ == "__main__":
    main()
