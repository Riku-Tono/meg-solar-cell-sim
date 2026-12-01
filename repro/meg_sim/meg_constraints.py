"""Diagnose paired MEG gain and solve for target gains in the Davis comparison grid."""

import argparse
import csv
from dataclasses import dataclass, replace
from itertools import product
from pathlib import Path

import numpy as np
from scipy.optimize import brentq

from .band_tradeoff import (
    FILM_PROXY, LOSSES, TRANSPORTS, _bisect, _electrical, _first_current, _junctions,
    _rates, _retained_losses, _stage_losses,
)
from .interface_map import AXIS_NAMES, FILM, INTERFACE, OFFSETS, TIMES, calibrate
from .materials import PROJECT, _csv
from .three_axis import load_optics


TARGETS = np.array((.10, .20, .50))


@dataclass(frozen=True)
class Intervention:
    name: str
    generation: float = 1.
    auger_floor_ps: float = 0.
    tau1_cap_ps: float = np.inf
    tau2_cap_ps: float = np.inf
    interface_cap: float = 1.
    capture_only: bool = False
    diode_factor: float = 1.
    series_factor: float = 1.
    voltage_add_v: float = 0.
    ff_add: float = 0.


BASE = Intervention("baseline")
TRANSFER = Intervention("both_transfers_50ps", tau1_cap_ps=50., tau2_cap_ps=50.)
JOINT = replace(TRANSFER, name="both_transfers_interface_and_forward", interface_cap=.5, diode_factor=.5)
INTERVENTIONS = (
    BASE, Intervention("generation_double", generation=2.), Intervention("auger_lifetime_434ps", auger_floor_ps=434.),
    Intervention("first_transfer_50ps", tau1_cap_ps=50.), Intervention("second_transfer_50ps", tau2_cap_ps=50.),
    Intervention("interface_capture_to_0p5", interface_cap=.5, capture_only=True),
    Intervention("interface_coupled_to_0p5", interface_cap=.5),
    Intervention("voltage_add_50mV_arithmetic", voltage_add_v=.05), Intervention("FF_add_0p05_arithmetic", ff_add=.05),
    Intervention("forward_branch_half", diode_factor=.5), Intervention("series_resistance_half", series_factor=.5),
    TRANSFER, replace(TRANSFER, name="both_transfers_and_auger", auger_floor_ps=434.),
    replace(TRANSFER, name="both_transfers_with_ligand_tradeoffs", generation=.70, voltage_add_v=-.05),
    replace(TRANSFER, name="both_transfers_and_forward", diode_factor=.5), JOINT,
    replace(JOINT, name="joint_generation_down_30pct", generation=.70),
    replace(JOINT, name="joint_generation_double_and_auger", generation=2., auger_floor_ps=434.),
)


def photon_and_transport(axes, transport, loss, calibration, overlap, change):
    offset, interface, film, time = axes
    capture_interface = np.minimum(interface, change.interface_cap)
    rate_interface = interface if change.capture_only else capture_interface
    rates = calibration.rates
    k1, k2, _ = _rates(offset, rate_interface, film, time, transport, "coupled", rates, tail_overlap=overlap)
    k1, k2 = np.maximum(k1, 1 / change.tau1_cap_ps), np.maximum(k2, 1 / change.tau2_cap_ps)
    altered_rates = replace(rates, tau_auger_ps=max(rates.tau_auger_ps, change.auger_floor_ps))
    loss1, loss2 = _stage_losses(capture_interface, film, altered_rates)
    diode, shunt, ordinary = _retained_losses(offset, rate_interface, film, loss, "coupled")
    sun = calibration.sunlight
    j0 = _first_current(k1, k2, ordinary, sun, calibration.reference_time_ps)
    c1, c2 = k1 / (k1 + loss1), k2 / (k2 + loss2)
    p = min(1., sun.probability * change.generation)
    return j0, sun.eligible_meg * p * c1 * c2, 1 / k1, 1 / k2, loss1, loss2, c1, c2, diode * change.diode_factor, shunt


def short_at_source(source, diode, shunt, junction):
    r, a = junction.series_ohm_cm2 / 1000, junction.exponent_voltage
    return _bisect(np.zeros_like(source), source, lambda j: j + diode * np.expm1(r * j / a) + shunt * r * j < source)


def terminal(j0, dj, diode, shunt, junction, change):
    ja = j0 + dj
    if change.series_factor != 1.:
        a = junction.exponent_voltage
        r = junction.series_ohm_cm2 / 1000
        new_junction = replace(junction, series_ohm_cm2=junction.series_ohm_cm2 * change.series_factor)
        diode_abs, shunt_abs = diode * junction.diode_ma_cm2, shunt * junction.shunt_ma_cm2_v
        ja, j0 = (short_at_source(j + diode_abs * np.expm1(r * j / a) + shunt_abs * r * j,
                                  diode_abs, shunt_abs, new_junction) for j in (ja, j0))
        junction = new_junction
    pa, va, fa = _electrical(ja, diode, shunt, junction)
    p0, v0, f0 = _electrical(j0, diode, shunt, junction)
    if change.voltage_add_v or change.ff_add:
        va, v0 = va + change.voltage_add_v, v0 + change.voltage_add_v
        fa, f0 = fa + change.ff_add, f0 + change.ff_add
        pa, p0 = ja * va * fa, j0 * v0 * f0
    vmax = min(junction.fit_vmax, .80)
    valid = (va > 0.) & (v0 > 0.) & (va <= vmax) & (v0 <= vmax) & (fa <= 1.) & (f0 <= 1.)
    return pa, p0, va, v0, fa, f0, valid


def product_contributions(off, on):
    """Average each factor's marginal contribution over the six replacement orders."""
    delta = [b - a for a, b in zip(off, on)]
    result = []
    for i, j, k in ((0, 1, 2), (1, 0, 2), (2, 0, 1)):
        result.append(delta[i] * (off[j] * off[k] + (delta[j] * off[k] + delta[k] * off[j]) / 2 + delta[j] * delta[k] / 3))
    return result


def reverse_targets(j0, power_off, diode, shunt, junction):
    """Invert MPP power at fixed first current and circuit using the internal diode voltage."""
    r, a = junction.series_ohm_cm2 / 1000, junction.exponent_voltage
    d, g = diode[:, None] * junction.diode_ma_cm2, shunt[:, None] * junction.shunt_ma_cm2_v
    desired = power_off[:, None] + TARGETS

    def slope(u):
        return d / a * np.exp(u / a) + g

    def mpp_current(u):
        s = slope(u)
        return u * s / (1 + 2 * r * s)

    def power(u):
        j = mpp_current(u)
        return j * (u - r * j)

    def recombination(u):
        return d * np.expm1(u / a) + g * u

    hi = np.full_like(desired, .80)
    assert np.all(power(hi) >= desired), "Target inversion exceeded the 0.80 eV model domain"
    u = _bisect(np.zeros_like(desired), hi, lambda u: power(u) < desired)
    source = mpp_current(u) + recombination(u)
    short = short_at_source(source, d, g, junction)
    source_ceiling = recombination(junction.fit_vmax)
    short_ceiling = short_at_source(source_ceiling, d, g, junction)[:, 0]
    return short - j0[:, None], source <= source_ceiling, short_ceiling - j0


def time_requirements(required, ell1, ell2, tau1, tau2):
    with np.errstate(divide="ignore", invalid="ignore"):
        t1 = (1 / (required * (1 + ell2 * tau2)) - 1) / ell1
        t2 = (1 / (required * (1 + ell1 * tau1)) - 1) / ell2
        term = 1 / required - 1
        a, b = ell1 * tau1, ell2 * tau2
        both = 2 * np.maximum(term, 0.) / (a + b + np.sqrt((a + b)**2 + 4 * a * b * np.maximum(term, 0.)))
    return np.where(t1 > 0, t1, np.nan), np.where(t2 > 0, t2, np.nan), np.where(term > 0, both, np.nan)


def reverse_coupled_times(setting, args, t1, t2):
    """Scale either or both times including the change in first-pair current."""
    cal, transport, loss, junction, overlap = args
    result = {}
    minimum = .001  # A numerical limit three orders below the original transfer time.
    for first, second, label in ((True, False, "tau1"), (False, True, "tau2"), (True, True, "both")):
        def response(scale):
            altered = Intervention(label, tau1_cap_ps=t1 * scale if first else np.inf,
                                   tau2_cap_ps=t2 * scale if second else np.inf)
            j0, dj, *_, diode, shunt = photon_and_transport(setting, transport, loss, cal, overlap, altered)
            pa, p0, _, _, _, _, ok = terminal(j0, dj, diode, shunt, junction, altered)
            return pa - p0, bool(ok)

        gains = np.array([response(x)[0] for x in np.geomspace(minimum, 1., 25)])
        np.testing.assert_array_less(np.diff(gains), 1e-8)
        solutions = []
        for target in TARGETS:
            if gains[0] < target:
                solutions.append((np.nan, False))
                continue
            scale = 1. if gains[-1] >= target else brentq(lambda x: response(x)[0] - target, minimum, 1., xtol=1e-9)
            _, in_window = response(scale)
            solutions.append((scale, in_window))
        result[label] = solutions
    return result


def scan_axes():
    return tuple(np.asarray(a).ravel() for a in np.meshgrid(
        OFFSETS[OFFSETS <= .15], INTERFACE[INTERFACE >= .5], FILM[FILM >= FILM_PROXY],
        TIMES[(TIMES >= 50) & (TIMES <= 100)], indexing="ij"))


def read_reference(path):
    with path.open(encoding="utf-8", newline="") as stream:
        reference = {tuple(float(row[key]) for key in AXIS_NAMES): row for row in csv.DictReader(stream)}
    rows = [reference[setting] for setting in zip(*scan_axes())]
    assert len(rows) == 1344 and all(row["all_in_window"] == "True" and int(row["cases"]) == 720 for row in rows)
    return np.array([float(row["gain_min"]) for row in rows]), np.array([int(row["gain_min_case"]) for row in rows])


def run(output, spectrum, data_dir, fits, baseline_path):
    axes = scan_axes()
    n = len(axes[0])
    previous, bound_case = read_reference(baseline_path)
    solar, central, optics = load_optics(spectrum, data_dir)
    _, primary, junctions = _junctions(fits, central)
    calibrations, _ = calibrate(solar, optics)
    scenarios = list(product(calibrations, TRANSPORTS, LOSSES, junctions, (0., 1.)))
    m = len(scenarios)
    shape = (len(INTERVENTIONS), m, n)
    gains, improvements = np.empty(shape), np.empty(shape)
    valid = np.empty(shape, bool)
    required_p = np.zeros((n, len(TARGETS)))
    required_fold = np.zeros_like(required_p)
    p_cap_fails = np.zeros(required_p.shape, int)
    window_fails = np.zeros_like(p_cap_fails)
    collection_fails = np.zeros_like(p_cap_fails)
    max_common_p = np.ones(n)
    max_multiplier = np.full(n, np.inf)
    representative = {"Davis_reference": (0., 1., 1., 100.), "best_original_floor": (0., .50, FILM_PROXY, 50.),
                      "shift_0p08": (.08, .60, FILM_PROXY, 50.), "shift_0p15": (.15, .60, FILM_PROXY, 50.)}
    points = {name: np.flatnonzero(np.all(np.equal(axes, np.array(setting)[:, None]), axis=0))[0]
              for name, setting in representative.items()}
    binding_rows, inverse_rows, intervention_points = [], [], []
    max_closure_error = 0.
    for si, (cal, transport, loss, junction, overlap) in enumerate(scenarios):
        is_central = (cal.optics == cal.kinetics == "central" and transport == TRANSPORTS[0]
                      and loss == LOSSES[0] and junction == primary and overlap == 1.)
        for ci, change in enumerate(INTERVENTIONS):
            j0, dj, t1, t2, ell1, ell2, c1, c2, diode, shunt = photon_and_transport(axes, transport, loss, cal, overlap, change)
            pa, p0, va, v0, fa, f0, ok = terminal(j0, dj, diode, shunt, junction, change)
            gain = pa - p0
            gains[ci, si], valid[ci, si] = gain, ok
            if ci == 0:
                original_on = pa
            improvements[ci, si] = pa - original_on
            for name, pi in points.items():
                if is_central or bound_case[pi] == si:
                    intervention_points.append({"point": name, "scenario": "central" if is_central else "original_binding",
                                                "case": si, "intervention": change.name, "gain_pp": gain[pi],
                                                "pce_on_percent": pa[pi], "pce_off_percent": p0[pi], "in_window": ok[pi]})
            if ci != 0:
                continue

            phi = product_contributions((j0, v0, f0), (j0 + dj, va, fa))
            np.testing.assert_allclose(sum(phi), gain, atol=2e-12, rtol=0)
            need_j, fit, extra_fit_max = reverse_targets(j0, p0, diode, shunt, junction)
            closure, _, _ = _electrical(j0[:, None] + need_j, diode[:, None], shunt[:, None], junction)
            max_closure_error = max(max_closure_error, np.max(np.abs(closure - p0[:, None] - TARGETS)))
            sun = cal.sunlight
            p_need = need_j / (sun.eligible_meg * c1 * c2)[:, None]
            p_fit_max = extra_fit_max / (sun.eligible_meg * c1 * c2)
            np.minimum(max_common_p, p_fit_max, out=max_common_p)
            np.minimum(max_multiplier, np.where(p_fit_max < 1., p_fit_max / sun.probability, np.inf), out=max_multiplier)
            recovery_need = need_j / (sun.eligible_meg * sun.probability)
            t1_max, t2_max, time_scale = time_requirements(recovery_need, ell1[:, None], ell2[:, None], t1[:, None], t2[:, None])
            for array, values in ((required_p, p_need), (required_fold, p_need / sun.probability)):
                np.maximum(array, values, out=array)
            p_cap_fails += p_need > 1
            window_fails += ~fit
            collection_fails += recovery_need > 1

            match = bound_case == si
            for pi in np.flatnonzero(match):
                binding_rows.append({**dict(zip(AXIS_NAMES, (a[pi] for a in axes))), "case": si,
                                     "optics": cal.optics, "kinetics": cal.kinetics, "transport": transport.label,
                                     "junction_loss": loss.label, "circuit": junction.label, "tail_overlap": overlap,
                                     "p": sun.probability, "eligible_ma_cm2": sun.eligible_meg,
                                     "tau_auger_ps": cal.rates.tau_auger_ps, "tau1_ps": t1[pi], "tau2_ps": t2[pi],
                                     "stage1_survival": c1[pi], "stage2_survival": c2[pi], "jextra": dj[pi],
                                     "voc_off_v": v0[pi], "ff_off": f0[pi], "gain_pp": gain[pi],
                                     **dict(zip(("shapley_j_pp", "shapley_voc_pp", "shapley_ff_pp"), (a[pi] for a in phi)))})
            for name, pi in points.items():
                if is_central or match[pi]:
                    coupled = reverse_coupled_times(tuple(a[pi] for a in axes), scenarios[si], t1[pi], t2[pi])
                    current_on = j0[pi] + dj[pi]
                    voltage_slope = current_on * fa[pi] - j0[pi] * f0[pi]
                    ff_slope = current_on * va[pi] - j0[pi] * v0[pi]
                    for ti, target in enumerate(TARGETS):
                        dv = max(0., (target - gain[pi]) / voltage_slope) if voltage_slope > 0 else np.nan
                        df = max(0., (target - gain[pi]) / ff_slope) if ff_slope > 0 else np.nan
                        inverse_rows.append({"point": name, "scenario": "central" if is_central else "original_binding",
                                             "case": si, "gain_target_pp": target, "base_p": sun.probability,
                                             "base_jextra_ma_cm2": dj[pi], "required_jextra_ma_cm2": need_j[pi, ti],
                                             "required_p": p_need[pi, ti], "required_collection": recovery_need[pi, ti],
                                             "frozen_j0_tau1_limit_ps": t1_max[pi, ti], "frozen_j0_tau2_limit_ps": t2_max[pi, ti],
                                             "frozen_j0_both_times_max_fraction": time_scale[pi, ti],
                                             "recomputed_tau1_limit_ps": t1[pi] * coupled["tau1"][ti][0],
                                             "recomputed_tau2_limit_ps": t2[pi] * coupled["tau2"][ti][0],
                                             "recomputed_both_times_max_fraction": coupled["both"][ti][0],
                                             **{f"recomputed_{label}_in_window": values[ti][1] for label, values in coupled.items()},
                                             "base_tau1_ps": t1[pi], "base_tau2_ps": t2[pi],
                                             "voltage_only_add_v": dv, "voltage_only_in_window": va[pi] + dv <= junction.fit_vmax,
                                             "ff_only_absolute_add": df, "ff_only_at_most_one": max(fa[pi], f0[pi]) + df <= 1.,
                                             "baseline_voc_on_v": va[pi],
                                             "baseline_ff_on": fa[pi], "in_fit_window_at_target": fit[pi, ti],
                                             **dict(zip(("shapley_j_pp", "shapley_voc_pp", "shapley_ff_pp"), (a[pi] for a in phi)))})

    np.testing.assert_allclose(gains[0].min(axis=0), previous, atol=1e-11, rtol=0)
    np.testing.assert_allclose(gains[0, bound_case, np.arange(n)], previous, atol=1e-11, rtol=0)
    assert np.all(valid[0]) and max_closure_error < 1e-6 and m == 720
    output.mkdir(parents=True, exist_ok=True)
    rows, design_rows = [], []
    base_fail = gains[0] < TARGETS[0]
    for ci, change in enumerate(INTERVENTIONS):
        qualified = np.all(valid[ci], axis=0)
        min_gain = np.min(gains[ci], axis=0)
        rank = int(np.argmax(np.where(qualified, min_gain, -np.inf)))
        comparable = base_fail & valid[ci]
        binding_valid = valid[ci, bound_case, np.arange(n)]
        for pi in range(n):
            design_rows.append({"intervention": change.name, **{key: a[pi] for key, a in zip(AXIS_NAMES, axes)},
                                "paired_gain_min_pp": min_gain[pi], "all_in_window": qualified[pi],
                                "new_binding_case": np.argmin(gains[ci, :, pi])})
        for target in TARGETS:
            passed = (gains[ci] >= target) & valid[ci]
            rows.append({"intervention": change.name, "threshold_pp": target, "pairs_pass": int(passed.sum()),
                         "designs_pass_all": int((qualified & (min_gain >= target)).sum()),
                         "pairs_in_window": int(valid[ci].sum()), "designs_all_in_window": int(qualified.sum()),
                         "median_gain_change_in_original_failures_pp": np.median((gains[ci] - gains[0])[comparable]),
                         "median_on_pce_change_in_original_failures_pp": np.median(improvements[ci][comparable]),
                         "median_gain_change_original_binding_pp": np.median((gains[ci, bound_case, np.arange(n)] - previous)[binding_valid]),
                         "largest_all_case_floor_pp": min_gain[rank] if np.any(qualified) else np.nan,
                         **{key: a[rank] if np.any(qualified) else np.nan for key, a in zip(AXIS_NAMES, axes)}})
    reverse_grid = [{**{key: a[pi] for key, a in zip(AXIS_NAMES, axes)}, "target_pp": target,
                     "largest_required_p": required_p[pi, ti], "largest_required_p_multiplier": required_fold[pi, ti],
                     "p_over_1_cases": p_cap_fails[pi, ti], "out_of_window_cases": window_fails[pi, ti],
                     "collection_over_1_cases_at_calibrated_p": collection_fails[pi, ti],
                     "max_common_p_within_fit_window": max_common_p[pi], "max_multiplier_within_fit_window": max_multiplier[pi],
                     "common_p_feasible_in_model": required_p[pi, ti] <= max_common_p[pi],
                     "calibrated_multiplier_feasible_in_model": (p_cap_fails[pi, ti] == 0 and required_fold[pi, ti] <= max_multiplier[pi])}
                    for pi in range(n) for ti, target in enumerate(TARGETS)]
    for name, data in (("interventions", rows), ("design_interventions", design_rows), ("binding_cases", binding_rows),
                       ("inverse_points", inverse_rows), ("inverse_grid", reverse_grid), ("intervention_points", intervention_points)):
        _csv(output / f"{name}.csv", data)
    from .meg_constraints_plots import write_plot

    write_plot(output, rows)
    print(f"MEG constraints: {n} designs x {m} cases, {len(INTERVENTIONS)} interventions; inverse closure {max_closure_error:.2g} pp")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "meg-constraints")
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip")
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--davis-fits", type=Path, default=PROJECT / "results" / "davis-jv" / "window_sensitivity.csv")
    parser.add_argument("--interface-grid", type=Path, default=PROJECT / "results" / "interface-map" / "design_grid.csv")
    args = parser.parse_args()
    run(args.output_dir, args.spectrum, args.data_dir, args.davis_fits, args.interface_grid)


if __name__ == "__main__":
    main()
