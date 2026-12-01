"""Compare spatial PbSe/ZnO interface models in the existing 720-case family."""

import argparse
import csv
from dataclasses import asdict, dataclass, replace
from itertools import product
from pathlib import Path

import numpy as np

from .band_tradeoff import FILM_PROXY, LOSSES, TRANSPORTS, _first_current, _junctions, _rates, _stage_losses
from .interface_map import calibrate
from .materials import PROJECT, _csv
from .meg_constraints import BASE, short_at_source, terminal
from .three_axis import load_optics


ARCHITECTURES = {
    "f_cl": "F/Cl–ZnO", "low_mg": "Low-Mg ZnO", "ligand": "PbSe ligand",
    "uniform": "Uniform combination", "separated": "Function-separated",
}
TIERS = {"analogue": "Analogue-scale inputs", "hypothetical": "Hypothetical extension"}
LOSS_LIMIT = .50
TIME_LIMIT_PS = 50.
PRACTICAL_RETENTION = .95
THERMAL_EV = .025852
TOL = 1e-10


@dataclass(frozen=True)
class Design:
    architecture: str
    evidence_tier: str
    oxide_shift_ev: float = 0.
    contact_dipole_ev: float = 0.
    interface_activity: float = 1.
    film_activity: float = 1.
    attempt_ps: float = 0.  # Zero uses the individual case's unmodified attempt time.
    hot_factor: float = 1.
    contact_mg_fraction: float = 1.
    grade_nm: float = 0.


@dataclass(frozen=True)
class Physics:
    hot_cooling_per_ps: float = 1.
    modified_absorption: float = 1.
    grade_attempt_ps: float = 4.
    grade_back_prefactor: float = .25
    dark_bypass: float = .25
    tunnel_shape: float = 2 / 3  # Linear rise: integral of sqrt(x) on [0, 1].
    tunnel_mass: float = .28
    tunnel_resistance_ohm_cm2: float = .25
    hot_cooling_multiplier: float = 1.


def designs():
    """Use common material settings for uniform/split comparisons."""
    yield Design("reference", "reference")
    for tier, shifts, dipoles, interfaces, films, attempts, hot_factors in (
        ("analogue", (.04, .06, .08), (-.04, 0., .04), (.50, .70), (FILM_PROXY, 1.), (50., 75., 100.), (1.,)),
        ("hypothetical", (.06, .10, .15), (-.04, 0., .04), (.35, .50, .70), (.55, FILM_PROXY),
         (15., 25., 35.), (.10, .20, .35, 1.)),
    ):
        for dipole, activity in product(dipoles, interfaces):
            yield Design("f_cl", tier, contact_dipole_ev=dipole, interface_activity=activity)
        for shift in shifts:
            yield Design("low_mg", tier, oxide_shift_ev=shift)
        for dipole, film, attempt, hot in product(dipoles, films, attempts, hot_factors):
            yield Design("ligand", tier, contact_dipole_ev=dipole, film_activity=film, attempt_ps=attempt,
                         hot_factor=hot)
        for settings in product(shifts, dipoles, interfaces, films, attempts, hot_factors):
            uniform = Design("uniform", tier, *settings)
            yield uniform
            for contact, thickness in product((.20, .40), (.40, .80, 1.50)):
                yield replace(uniform, architecture="separated", contact_mg_fraction=contact, grade_nm=thickness)


def optical_generation(sun, attempt, reference, hot_factor, physics):
    # Infer the local MEG hazard from p0 with the unmodified hot and cooling channels.
    # A scaled hot escape channel then competes with MEG before either relaxed transfer.
    p0 = sun.probability
    old_hot = 1 / reference
    cooling = physics.hot_cooling_per_ps
    new_hot = hot_factor / attempt
    other_hazard_ratio = (physics.hot_cooling_multiplier * cooling + new_hot) / (cooling + old_hot)
    local = p0 / (p0 + (1 - p0) * other_hazard_ratio)
    return p0 + physics.modified_absorption * (local - p0)


def evaluate(settings, calibration, transport, loss, junction, overlap, physics, *, include_internals=False):
    shift, dipole, interface, film, nominal_time, hot_factor, fraction, width = settings
    has_grade = width > 0.
    contact = fraction * shift + dipole
    # Potential at the Mg-rich maximum, in the same energy reference as the contact.
    ridge = np.where(has_grade, np.maximum(shift - contact, 0.), 0.)
    tunnel = np.exp(-10.246 * physics.tunnel_shape * width * np.sqrt(physics.tunnel_mass * ridge))
    thermal = np.exp(-ridge / THERMAL_EV)
    transmission = thermal + (1 - thermal) * tunnel
    escape_time = np.where(has_grade, physics.grade_attempt_ps / transmission, 0.)
    reference = calibration.reference_time_ps
    attempt = np.where(nominal_time > 0, nominal_time, reference)
    sun, rates = calibration.sunlight, calibration.rates
    k1_in, k2_in, _ = _rates(contact, interface, film, attempt, transport, "coupled", rates, tail_overlap=overlap)
    # The contact state can return to PbSe. A higher contact edge favors return.
    return_ratio = physics.grade_back_prefactor * np.exp((contact - transport.onset_ev) / loss.selectivity_energy_ev)
    tau1 = 1 / k1_in + (1 + return_ratio) * escape_time
    tau2 = 1 / k2_in + (1 + return_ratio) * escape_time
    ell1, ell2 = _stage_losses(interface, film, rates)
    oxide_capture = .25 * rates.trap_loss_per_ps * interface

    def yield_through(k_in, ell):
        # Absorption probability of I → A ⇄ I → collector, with losses in I and A.
        return 1 / (1 + ell / k_in + escape_time * (oxide_capture * (1 + ell / k_in) + ell * return_ratio))

    survival = yield_through(k1_in, ell1) * yield_through(k2_in, ell2)
    probability = optical_generation(sun, attempt, reference, hot_factor, physics)
    local_selectivity = np.exp(-np.maximum(contact, 0.) / loss.selectivity_energy_ev)
    dark_thermal = np.exp(-ridge / loss.selectivity_energy_ev)
    dark_transmission = dark_thermal + (1 - dark_thermal) * tunnel
    dark_access = physics.dark_bypass + (1 - physics.dark_bypass) * dark_transmission
    w = loss.interface_share
    oxide_diode = (1 - loss.diode_residual) * w * interface * local_selectivity
    other_diode = loss.diode_residual + (1 - loss.diode_residual) * (1 - w) * film * local_selectivity ** .60
    diode = other_diode + oxide_diode * dark_access
    shunt = loss.shunt_residual + (1 - loss.shunt_residual) * (
        w * interface * local_selectivity ** loss.shunt_offset_strength + (1 - w) * film
    )
    ordinary = .15 + .50 * interface * local_selectivity ** .55 * dark_access + .35 * film
    j0 = _first_current(1 / tau1, 1 / tau2, ordinary, sun, reference)
    extra = sun.eligible_meg * probability * survival
    # Added tunnelling resistance changes terminal Jsc at the same internal photocurrent source.
    added_rs = physics.tunnel_resistance_ohm_cm2 * (1 / transmission - 1)
    r = junction.series_ohm_cm2 / 1000
    a = junction.exponent_voltage
    absolute_diode = diode * junction.diode_ma_cm2
    absolute_shunt = shunt * junction.shunt_ma_cm2_v
    changed = replace(junction, series_ohm_cm2=junction.series_ohm_cm2 + added_rs)

    def short_at_new_series(j):
        source = j + absolute_diode * np.expm1(r * j / a) + absolute_shunt * r * j
        return np.where(has_grade, short_at_source(source, absolute_diode, absolute_shunt, changed), j)

    no_meg = short_at_new_series(j0)
    with_meg = short_at_new_series(j0 + extra)
    on, off, voc_on, voc_off, _, _, voltage_valid = terminal(no_meg, with_meg - no_meg, diode, shunt, changed, BASE)
    result = {
        "loss_ratio": diode, "loss_with_dark_bypass": other_diode + oxide_diode,
        "tau1_ps": tau1, "tau2_ps": tau2, "local_tau2_ps": 1 / k2_in,
        "meg_retention": probability / sun.probability, "meg_probability": probability,
        "second_pair_collection": survival, "extra_jsc_ma_cm2": with_meg - no_meg,
        "pce_on_percent": on, "pce_off_percent": off, "gain_pp": on - off, "voltage_valid": voltage_valid,
        "voc_on_v": voc_on, "voc_off_v": voc_off, "contact_edge_ev": contact, "ridge_ev": ridge,
        "grade_transmission": transmission, "escape_ps": escape_time, "dark_access": dark_access,
        "added_rs_ohm_cm2": added_rs,
    }
    if include_internals:
        result.update(
            first_source=j0 + absolute_diode * np.expm1(r * j0 / a) + absolute_shunt * r * j0,
            first_short_at_base_series=j0, attempt_ps=attempt, hot_factor=hot_factor,
            local_tau1_ps=1 / k1_in, return_ratio=return_ratio, oxide_capture=oxide_capture,
            neutral_rate=1 / rates.tau_auger_ps, intermediate_rate=1 / rates.tau_trion_ps,
            pbse_capture1=rates.trap_loss_per_ps * (.25 * interface + .75 * film),
            pbse_capture2=rates.trap_loss_per_ps * (.75 * interface + .25 * film),
            ordinary_loss=ordinary, diode=absolute_diode, shunt=absolute_shunt,
            series_ohm_cm2=changed.series_ohm_cm2, first_photon_current=sun.first_photon_current,
            baseline_first_pair=sun.baseline_first_pair, eligible_meg=sun.eligible_meg, reference_probability=sun.probability,
            reference_time_ps=reference, fit_vmax=junction.fit_vmax, exponent_voltage=a,
            diode_residual=loss.diode_residual, diode_reference=junction.diode_ma_cm2, base_series_v_per_ma=r,
        )
    return result


def masks(values):
    voltage = values["voltage_valid"]
    loss = values["loss_ratio"] <= LOSS_LIMIT + TOL
    fast = values["tau2_ps"] <= TIME_LIMIT_PS + TOL
    meg = values["meg_retention"] >= 1. - TOL
    practical = values["meg_retention"] >= PRACTICAL_RETENTION - TOL
    return {
        "voltage": voltage, "loss": loss, "fast": fast, "meg": meg, "practical_meg": practical,
        "electrical": voltage & loss & fast, "joint": voltage & loss & fast & meg,
        "practical": voltage & loss & fast & practical,
        "joint_gain_0p10": voltage & loss & fast & meg & (values["gain_pp"] >= .10),
    }


def arrays(points):
    keys = tuple(asdict(points[0]))[2:]
    return tuple(np.array([getattr(point, key) for point in points]) for key in keys)


def envelope(points, family, physics=Physics(), *, details=False):
    settings = arrays(points)
    size = len(points)
    extremes = {
        "loss_ratio": np.max, "loss_with_dark_bypass": np.max, "tau2_ps": np.max,
        "local_tau2_ps": np.max, "meg_retention": np.min,
        "second_pair_collection": np.min, "extra_jsc_ma_cm2": np.min, "gain_pp": np.min,
        "pce_on_percent": np.min, "added_rs_ohm_cm2": np.max, "escape_ps": np.max,
    }
    bounds = {f"{key}_{reduce.__name__}": np.full(size, np.inf if reduce == np.min else -np.inf)
              for key, reduce in extremes.items()}
    worst = {key: np.full(size, -1, dtype=int) for key in bounds}
    counts, case_rows = {}, []
    for index, case in enumerate(family):
        result = evaluate(settings, *case, physics)
        qualifies = masks(result)
        for key, passed in qualifies.items():
            counts.setdefault(f"{key}_pass_count", np.zeros(size, dtype=int))[:] += passed
        for key, reduce in extremes.items():
            name = f"{key}_{reduce.__name__}"
            values, bound = result[key], bounds[name]
            better = values < bound if reduce == np.min else values > bound
            np.copyto(worst[name], index, where=better)
            np.copyto(bound, values, where=better)
        if details:
            for point in range(size):
                case_rows.append({"case": index, "row": point, **{key: val[point] for key, val in result.items()},
                                  **{f"{key}_pass": val[point] for key, val in qualifies.items()}})
    return [{**asdict(point), "case_count": len(family),
             **{key: val[i] for key, val in counts.items()}, **{key: val[i] for key, val in bounds.items()},
             **{f"{key}_case": val[i] for key, val in worst.items()}}
            for i, point in enumerate(points)], case_rows


def ranking(row):
    return (row["joint_pass_count"], row["practical_pass_count"], row["electrical_pass_count"],
            -max(row["loss_ratio_max"] / LOSS_LIMIT, row["tau2_ps_max"] / TIME_LIMIT_PS),
            row["gain_pp_min"])


def write_tables(output, points, rows, family):
    picks = [("Davis_reference", 0)]
    groups = []
    for tier, architecture in product(TIERS, ARCHITECTURES):
        eligible = [i for i, row in enumerate(rows)
                    if row["architecture"] == architecture and row["evidence_tier"] == tier]
        top = max(eligible, key=lambda i: ranking(rows[i]))
        best = rows[top]
        picks.append((f"best_{tier}_{architecture}", top))
        groups.append({"evidence_tier": tier, "architecture": architecture, "designs": len(eligible),
                       "best_design": top, "max_joint_pass_count": best["joint_pass_count"],
                       **{f"max_{key}_pass_count": max(rows[i][f"{key}_pass_count"] for i in eligible)
                          for key in ("electrical", "practical", "joint_gain_0p10")},
                       **{f"all720_{key}_designs": sum(rows[i][f"{key}_pass_count"] == len(family) for i in eligible)
                          for key in ("voltage", "electrical", "joint", "practical", "joint_gain_0p10")}})

    def signature(point):
        return tuple(asdict(point).values())[1:-2]

    uniform_index = {signature(point): i for i, point in enumerate(points) if point.architecture == "uniform"}
    matched, by_material = [], {i: [] for i in uniform_index.values()}
    for i, point in enumerate(points):
        if point.architecture == "separated":
            j = uniform_index[signature(point)]
            by_material[j].append(i)
            matched.append({"separated_design": i, "uniform_design": j, "evidence_tier": point.evidence_tier,
                            **{f"{key}_difference": rows[i][key] - rows[j][key]
                               for key in ("loss_ratio_max", "tau2_ps_max", "joint_pass_count",
                                           "practical_pass_count", "gain_pp_min")},
                            "separated_joint_count": rows[i]["joint_pass_count"],
                            "uniform_joint_count": rows[j]["joint_pass_count"]})
    splits = [row for row in matched if row["separated_joint_count"] == len(family)
              and row["uniform_joint_count"] < len(family)]
    if splits:
        match = max(splits, key=lambda row: ranking(rows[row["separated_design"]]))
        picks.extend((("split_only_example", match["separated_design"]), ("same_settings_uniform", match["uniform_design"])))
    access_needed = [i for group in by_material.values() for i in group
                     if rows[i]["joint_pass_count"] == len(family) and rows[i]["loss_with_dark_bypass_max"] > LOSS_LIMIT]
    proxy_access_needed = [i for i in access_needed if points[i].film_activity >= FILM_PROXY
                           and points[i].interface_activity >= .50]
    if proxy_access_needed:
        i = max(proxy_access_needed, key=lambda i: ranking(rows[i]))
        picks.extend((("dark_access_example", i), ("dark_access_same_peak_uniform", uniform_index[signature(points[i])])))

    matched_summary = []
    for tier, goal in product(TIERS, ("joint", "practical")):
        combinations = [(rows[i][f"{goal}_pass_count"] == len(family),
                         any(rows[j][f"{goal}_pass_count"] == len(family) for j in group))
                        for i, group in by_material.items() if points[i].evidence_tier == tier]
        matched_summary.append({"evidence_tier": tier, "criterion": goal, "shared_material_settings": len(combinations),
                                **{name: combinations.count(pair) for name, pair in (
                                    ("both", (True, True)), ("uniform_only", (True, False)),
                                    ("separated_only", (False, True)), ("neither", (False, False)))},
                                "separated_joint_designs_that_require_lower_dark_access":
                                    sum(points[i].evidence_tier == tier for i in access_needed)})

    selected = [points[i] for _, i in picks]
    _, case_rows = envelope(selected, family, details=True)
    _csv(output / "representative_cases.csv",
         [{**row, "design": picks[row["row"]][1], "label": picks[row["row"]][0]} for row in case_rows])
    _csv(output / "representative_designs.csv",
         [{"label": label, "design": i, **rows[i]} for label, i in picks])
    _csv(output / "matched_comparison.csv", matched)
    _csv(output / "matched_material_summary.csv", matched_summary)
    _csv(output / "architecture_summary.csv", groups)
    _csv(output / "design_grid.csv", [{"design": i, **row} for i, row in enumerate(rows)])
    return picks


def stress_tests(output, examples, family):
    nominal = Physics()
    rows = []
    for example, point in examples.items():
        uniform = replace(point, architecture="uniform", contact_mg_fraction=1., grade_nm=0.)
        variants = (
            ("nominal", point, nominal),
            ("same_contact_uniform", replace(uniform, oxide_shift_ev=point.contact_mg_fraction * point.oxide_shift_ev),
             nominal),
            ("same_mean_grade_mg_uniform",
             replace(uniform, oxide_shift_ev=(1 + point.contact_mg_fraction) / 2 * point.oxide_shift_ev), nominal),
            ("dark_path_bypasses_grade", point, replace(nominal, dark_bypass=1.)),
            ("contact_pinning_plus_20meV", replace(point, contact_dipole_ev=point.contact_dipole_ev + .02), nominal),
            ("contact_dipole_minus_20meV", replace(point, contact_dipole_ev=point.contact_dipole_ev - .02), nominal),
            ("less_passivation", replace(point, interface_activity=.70, film_activity=1.), nominal),
            ("thick_grade_3nm", replace(point, grade_nm=3.), nominal),
            ("abrupt_barrier", point, replace(nominal, tunnel_shape=1.)),
            ("more_return_and_slower_escape", point, replace(nominal, grade_back_prefactor=.60, grade_attempt_ps=8.)),
            ("no_hot_selectivity", replace(point, hot_factor=1.), nominal),
            ("no_hot_selectivity_slow_cooling", replace(point, hot_factor=1.), replace(nominal, hot_cooling_per_ps=.25)),
            ("no_hot_selectivity_slow_cooling_local_ligand", replace(point, hot_factor=1.),
             replace(nominal, hot_cooling_per_ps=.25, modified_absorption=.30)),
            ("fast_hot_escape", replace(point, hot_factor=10.), nominal),
            ("cooling_20pct_faster", point, replace(nominal, hot_cooling_multiplier=1.20)),
            ("selectivity_lost_and_grade_thick", replace(point, hot_factor=1., grade_nm=3.),
             replace(nominal, dark_bypass=.75, hot_cooling_per_ps=.25)),
        )
        for label, design, physics in variants:
            design_rows, _ = envelope([design], family, physics)
            rows.append({"example": example, "test": label, **asdict(physics), **design_rows[0]})
    _csv(output / "stress_tests.csv", rows)


def validations(points, rows, family, prior_scenarios):
    from .interface_map import evaluate as prior_evaluate

    def legacy_agreement():
        for case in family:
            cal, transport, loss, junction, overlap = case
            old = prior_evaluate((0., 1., 1., cal.reference_time_ps), transport, loss, junction, cal, overlap)
            new = evaluate(arrays(points[:1]), *case, Physics())
            if not all(np.allclose(new[key], old[old_key], atol=1e-10, rtol=0.) for key, old_key in (
                ("pce_on_percent", "pce_on"), ("pce_off_percent", "pce_off"), ("tau2_ps", "tau2_ps"),
                ("loss_ratio", "diode_retained"),
            )):
                return False
        return True

    return {
        "same ordered 720 prior scenarios": len(family) == 720 and all(
            (scenario["case"], scenario["optics"], scenario["kinetics"], scenario["transport"], scenario["junction_loss"],
             scenario["circuit_fit"], float(scenario["tail_overlap"]))
            == (str(i), ca.optics, ca.kinetics, tr.label, loss.label, j.label, ov)
            for i, ((ca, tr, loss, j, ov), scenario) in enumerate(zip(family, prior_scenarios, strict=True))),
        "Davis baseline reproduces previous model for all cases": legacy_agreement(),
        "threshold masks are nested": all(
            row["joint_pass_count"] <= row["practical_pass_count"] <= row["electrical_pass_count"]
            <= min(row["voltage_pass_count"], row["loss_pass_count"], row["fast_pass_count"]) for row in rows),
        "nonnegative paired gain, escape resistance and photon-channel yield": all(
            row["gain_pp_min"] >= -TOL and row["added_rs_ohm_cm2_max"] >= 0.
            and 0. <= row["second_pair_collection_min"] <= 1. for row in rows),
        "buried stage cannot shorten its local second-transfer time": all(
            row["tau2_ps_max"] >= row["local_tau2_ps_max"] - TOL for row in rows),
        "buried suppression can only reduce the modeled forward branch": all(
            0. < row["loss_ratio_max"] <= row["loss_with_dark_bypass_max"] + TOL for row in rows),
        "all-case pass agrees with individual worst-case gates": all(
            (row["joint_pass_count"] == len(family)) ==
            (row["voltage_pass_count"] == len(family) and row["loss_ratio_max"] <= LOSS_LIMIT + TOL
             and row["tau2_ps_max"] <= TIME_LIMIT_PS + TOL and row["meg_retention_min"] >= 1. - TOL)
            for row in rows),
    }


def run(data_dir, spectrum, fits, prior_scenarios, output):
    solar, optical, optics = load_optics(spectrum, data_dir)
    _, _, junctions = _junctions(fits, optical)
    calibrations, _ = calibrate(solar, optics)
    family = tuple(product(calibrations, TRANSPORTS, LOSSES, junctions, (0., 1.)))
    points = list(designs())
    rows, _ = envelope(points, family)
    with prior_scenarios.open(encoding="utf-8", newline="") as stream:
        checks = validations(points, rows, family, list(csv.DictReader(stream)))
    if not all(checks.values()):
        raise ArithmeticError([name for name, passed in checks.items() if not passed])
    output.mkdir(parents=True, exist_ok=True)
    _csv(output / "validation.csv", [{"check": name, "passed": passed} for name, passed in checks.items()])
    picks = dict(write_tables(output, points, rows, family))
    stress_tests(output, {key: points[picks[key]] for key in ("split_only_example", "dark_access_example") if key in picks}
                 or {"best_hypothetical_separated": points[picks["best_hypothetical_separated"]]}, family)

    from .interface_architecture_plots import write_plots

    write_plots(output, rows[1:], tier_labels=TIERS, architecture_labels=ARCHITECTURES,
                loss_limit=LOSS_LIMIT, time_limit_ps=TIME_LIMIT_PS, meg_min_retention=1.)
    print(f"Architecture comparison: {len(points):,} designs × {len(family)} cases; {len(checks)} checks passed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip")
    parser.add_argument("--davis-fits", type=Path, default=PROJECT / "results" / "davis-jv" / "window_sensitivity.csv")
    parser.add_argument("--prior-scenarios", type=Path, default=PROJECT / "results" / "interface-map" / "scenarios.csv")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "interface-architecture")
    args = parser.parse_args()
    run(args.data_dir, args.spectrum, args.davis_fits, args.prior_scenarios, args.output_dir)


if __name__ == "__main__":
    main()
