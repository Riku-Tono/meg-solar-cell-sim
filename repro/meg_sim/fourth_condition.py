"""Resolve the MEG power deficit in the 112 robust Davis interface designs."""

import argparse
import csv
from itertools import product
from math import comb
from pathlib import Path

import numpy as np

from .band_tradeoff import LOSSES, TRANSPORTS, _bisect, _first_current, _junctions, SolarInput
from .interface_architecture import Physics, arrays, designs, evaluate
from .interface_map import calibrate
from .materials import PROJECT, _csv
from .meg_constraints import product_contributions
from .three_axis import load_optics


TARGET = .10
RETENTION = (1., .90, .80)
ARCHITECTURES = ("uniform", "separated")
KINETIC_FACTORS = (
    "first_transfer", "second_transfer", "neutral_auger", "intermediate_decay",
    "pbse_capture", "oxide_capture", "back_transfer",
)
INTERVENTIONS = (*KINETIC_FACTORS, "both_transfer", "escape", "joint_kinetics", "series", "shunt",
                 "removable_diode", "diode_and_series", "meg_hazard", "contact_fixed_hot",
                 "contact_with_hot_control")
EPSILON = 1e-8


def read_csv(path):
    with path.open(encoding="utf-8", newline="") as stream:
        return list(csv.DictReader(stream))


def build_state(points, family):
    settings = arrays(points)
    results = [evaluate(settings, *case, Physics(), include_internals=True) for case in family]
    n = len(points)
    return {name: np.stack([np.broadcast_to(row[name], (n,)) for row in results])
            for name in results[0]}


def charge_ledger(state, first_scale=1., second_scale=1., neutral_scale=1., intermediate_scale=1.,
                  trap_scale=1., oxide_scale=1., back_scale=1., escape_scale=1., fixed_return_ratio=False):
    escape = state["escape_ps"] * escape_scale
    oxide = state["oxide_capture"] * oxide_scale
    back = state["return_ratio"] * back_scale
    output = {}
    initial_biexcitons = 1.
    for i, move, decay, decay_key in (
        (1, first_scale, neutral_scale, "neutral_rate"),
        (2, second_scale, intermediate_scale, "intermediate_rate"),
    ):
        local = state[f"local_tau{i}_ps"] * move
        ratio = back if fixed_return_ratio else back * move
        intrinsic_decay = state[decay_key] * decay
        pbse_trap = state[f"pbse_capture{i}"] * trap_scale
        loss = intrinsic_decay + pbse_trap
        denominator = 1 + local * loss + escape * (oxide * (1 + local * loss) + loss * ratio)
        yield_stage = 1 / denominator
        donor_exposure = yield_stage * (local * (1 + oxide * escape) + ratio * escape)
        oxide_exposure = yield_stage * escape
        output[f"c{i}"] = yield_stage
        output[f"tau{i}_ps"] = local + (1 + ratio) * escape
        output[f"decay{i}"] = intrinsic_decay * donor_exposure * initial_biexcitons
        output[f"pbse_trap{i}"] = pbse_trap * donor_exposure * initial_biexcitons
        output[f"oxide_trap{i}"] = oxide * oxide_exposure * initial_biexcitons
        # Expected number of returns per initial biexciton at the nominal finite injection rate.
        back_rate = back / state[f"local_tau{i}_ps"]
        if fixed_return_ratio:
            back_rate = back_rate / move
        output[f"return{i}"] = back_rate * oxide_exposure * initial_biexcitons
        initial_biexcitons = initial_biexcitons * yield_stage
    output["collection"] = initial_biexcitons
    return output


def circuit(state, first, extra, retention):
    """Optimize in internal voltage, with MEG collection anchored at terminal short circuit."""
    diode, shunt, r, a = (state[k] for k in ("diode", "shunt", "r", "exponent_voltage"))
    high = np.full_like(first, .80)

    def dark(u):
        return diode * np.expm1(u / a) + shunt * u

    source_sc = first + extra
    short = _bisect(np.zeros_like(first), source_sc, lambda j: j + dark(r * j) < source_sc)
    u_short = r * short
    drop_per_v = (1 - retention) / .10
    extra_slope = extra * drop_per_v

    # The model is linear in internal bias over its specified domain. With nonnegative
    # generation it is exactly equivalent to an additional light-current slope.
    def current(u):
        return source_sc - dark(u) - extra_slope * (u - u_short)

    voc = _bisect(u_short, high, lambda u: current(u) > 0)

    def below_mpp(u):
        j = current(u)
        slope = diode / a * np.exp(u / a) + shunt + extra_slope
        return j > (u - 2 * r * j) * slope

    ump = _bisect(u_short, voc, below_mpp)
    jmp = current(ump)
    vmp = ump - r * jmp
    power = vmp * jmp
    valid = ((voc <= state["fit_vmax"]) & (voc > 0.) & (1 - drop_per_v * (voc - u_short) >= -EPSILON))
    return {"jsc": short, "voc": voc, "vmp": vmp, "ump": ump, "jmp": jmp, "power": power,
            "ff": power / (voc * short), "intrinsic_retention": 1 - drop_per_v * (ump - u_short),
            "voltage_valid": valid}


def paired(state, first, extra, retention, off=None):
    if off is None:
        off = circuit(state, first, np.zeros_like(first), 1.)
    on = circuit(state, first, extra, retention)
    return on, off, on["power"] - off["power"], on["voltage_valid"] & off["voltage_valid"]


def reference_state(state):
    return {**state, "r": state["series_ohm_cm2"] / 1000.}


def legacy_source(state, short):
    # The earlier optical/collection model predicts reference-series terminal current.
    u = state["base_series_v_per_ma"] * short
    return short + state["diode"] * np.expm1(u / state["exponent_voltage"]) + state["shunt"] * u


def legacy_extra_source(state, raw_extra, short=None):
    if short is None:
        short = state["first_short_at_base_series"]
    return legacy_source(state, short + raw_extra) - legacy_source(state, short)


def equal_terminal_meg_current(state, off, on):
    v = on["vmp"]

    def surplus(j):
        u = v + state["r"] * j
        return state["first_source"] - state["diode"] * np.expm1(u / state["exponent_voltage"]) - state["shunt"] * u - j

    j0 = _bisect(np.minimum(0., on["jmp"] - off["jsc"]), off["jsc"], lambda j: surplus(j) > 0)
    return on["jmp"] - j0


def transform(state, name, strength):
    """Apply one common intervention strength per design to all its scenarios."""
    scale = 1 - strength
    kwargs = {}
    p = state["meg_probability"]
    first = state["first_source"]
    changed = state
    if name in KINETIC_FACTORS:
        index = KINETIC_FACTORS.index(name)
        key = ("first", "second", "neutral", "intermediate", "trap", "oxide", "back")[index]
        kwargs[key + "_scale"] = scale
    if name == "both_transfer":
        kwargs.update(first_scale=scale, second_scale=scale)
    if name == "escape":
        kwargs["escape_scale"] = scale
    if name == "joint_kinetics":
        kwargs.update({key + "_scale": scale for key in ("first", "second", "neutral", "intermediate",
                                                         "trap", "oxide", "back", "escape")})
    if name in ("removable_diode", "diode_and_series"):
        floor = state["diode_reference"] * state["diode_residual"]
        changed = {**changed, "diode": floor + (state["diode"] - floor) * scale}
    if name in ("series", "diode_and_series"):
        changed = {**changed, "r": state["r"] * scale}
    if name == "shunt":
        changed = {**changed, "shunt": state["shunt"] * scale}
    if name == "meg_hazard":
        p = p * (1 + 2 * strength) / (1 + 2 * strength * p)
    if name in ("contact_fixed_hot", "contact_with_hot_control"):
        time_scale = 1 - .75 * strength
        kwargs.update(first_scale=time_scale, second_scale=time_scale, fixed_return_ratio=True)
        if name == "contact_fixed_hot":
            hot_rate = state["hot_factor"] / state["attempt_ps"]
            hot_cooling = Physics().hot_cooling_per_ps
            other_rate_ratio = (hot_cooling + hot_rate / time_scale) / (hot_cooling + hot_rate)
            p = p / (1 + (1 - p) * (other_rate_ratio - 1))
    ledger = charge_ledger(state, **kwargs)
    short = state["first_short_at_base_series"]
    if name in ("contact_fixed_hot", "contact_with_hot_control"):
        sun = SolarInput(state["first_photon_current"], state["eligible_meg"], state["baseline_first_pair"], p)
        short = _first_current(1 / ledger["tau1_ps"], 1 / ledger["tau2_ps"], state["ordinary_loss"],
                               sun, state["reference_time_ps"])
        first = legacy_source(state, short)
    extra = legacy_extra_source(state, state["eligible_meg"] * p * ledger["collection"], short)
    return changed, first, extra, p, ledger


def intervention(state, name, strength, retention, baseline_off=None):
    changed, first, extra, p, ledger = transform(state, name, strength)
    electrical = name in ("series", "shunt", "removable_diode", "diode_and_series", "contact_fixed_hot",
                          "contact_with_hot_control")
    on, off, gain, voltage = paired(changed, first, extra, retention, None if electrical else baseline_off)
    loss_ratio = changed["diode"] / state["diode_reference"]
    first_three = ((loss_ratio <= .50 + EPSILON) & (ledger["tau2_ps"] <= 50. + EPSILON)
                   & (p + 1e-10 >= state["reference_probability"]) & voltage)
    return on, off, gain, first_three, p, ledger


def choose_inverse(state, name, retention, baseline_off):
    """Locate a common all-case crossing on the sampled path, then refine that bracket."""
    points = state["first_source"].shape[1]
    lo, hi = np.zeros(points), np.full(points, np.inf)
    max_gain, best_strength = np.full(points, -np.inf), np.full(points, np.nan)
    for strength in (0., .25, .50, .75, 1.):
        _, _, gain, valid, _, _ = intervention(state, name, strength, retention, baseline_off)
        valid_all = valid.all(axis=0)
        worst = np.min(gain, axis=0)
        better = valid_all & (worst > max_gain)
        max_gain[better], best_strength[better] = worst[better], strength
        newly = valid_all & (worst >= TARGET - EPSILON) & ~np.isfinite(hi)
        hi[newly], lo[newly] = strength, max(0., strength - .25)
    admitted = np.isfinite(hi)
    if admitted.any():
        subset = {key: values[:, admitted] if values.ndim == 2 and values.shape[1] == points else values
                  for key, values in state.items()}
        off = {key: values[:, admitted] for key, values in baseline_off.items()}
        low, high = lo[admitted], hi[admitted]
        for _ in range(17):
            mid = (low + high) / 2
            _, _, gain, valid, _, _ = intervention(subset, name, mid, retention, off)
            passes = np.all(valid & (gain >= TARGET - EPSILON), axis=0)
            low, high = np.where(passes, low, mid), np.where(passes, mid, high)
        hi[admitted] = high
    return hi, max_gain, best_strength


def inverse_at_fixed_circuit(state, first, off, cap, retention, *, target=TARGET):
    """Invert the required intrinsic extra source separately for each scenario."""
    def gain(source):
        return circuit(state, first, source, retention)["power"] - off["power"]

    reachable = gain(cap) >= target
    needed = _bisect(np.zeros_like(first), cap, lambda source: gain(source) < target, iterations=26)
    return np.where(reachable, needed, np.inf)


def attribution(state, selector):
    sample = {key: field[selector] for key, field in state.items()}
    values = []
    for switches in product((0, 1), repeat=len(KINETIC_FACTORS)):
        values.append(charge_ledger(sample, *[1 - bit for bit in switches])["collection"])
    count = len(KINETIC_FACTORS)
    shares = {}
    for i, category in enumerate(KINETIC_FACTORS):
        bit = 1 << (count - 1 - i)
        shares[category] = sum(
            (values[mask | bit] - value) / (count * comb(count - 1, mask.bit_count()))
            for mask, value in enumerate(values) if not mask & bit)
    return shares


def summarize_failures(points, state, retention, gain, ideal_gain, ledger, on, off, valid):
    fails = valid & (gain < TARGET - EPSILON)
    selector = np.nonzero(fails)
    if not selector[0].size:
        return []
    shares = attribution(state, selector)
    kinetic_gap = ideal_gain[selector] - gain[selector]
    collection_gap = 1 - ledger["collection"][selector]
    if not np.allclose(sum(shares.values()), collection_gap, rtol=0., atol=1e-10):
        raise ArithmeticError("All-failure collection attribution does not close")
    weights = kinetic_gap / collection_gap
    jsc, voc, ff = product_contributions(tuple(off[k][selector] for k in ("jsc", "voc", "ff")),
                                          tuple(on[k][selector] for k in ("jsc", "voc", "ff")))
    outcomes = {key: val * weights for key, val in shares.items()}
    outcomes.update({"kinetic_gap": kinetic_gap, "target_gap": TARGET - gain[selector],
                     "target_gap_after_ideal_kinetics": TARGET - ideal_gain[selector],
                     "gain_from_jsc": jsc, "gain_from_voc": voc, "gain_from_ff": ff})
    architecture = np.array([point.architecture for point in points])[selector[1]]
    rows = []
    for name in ARCHITECTURES:
        mask = architecture == name
        if not mask.any():
            continue
        ideal_pass = np.sum(mask & (ideal_gain[selector] >= TARGET - EPSILON))
        for category, val in outcomes.items():
            low, median, high = np.percentile(val[mask], (10, 50, 90))
            rows.append({"retention_100mv": retention, "architecture": name, "category": category,
                         "failing_design_case_pairs": mask.sum(), "would_pass_with_ideal_kinetics": ideal_pass,
                         "p10_pp": low, "median_pp": median, "p90_pp": high})
    return rows


def core_rows(ids, points, state):
    ledger = charge_ledger(state)
    first = state["first_source"]
    budget = state["eligible_meg"] * state["meg_probability"]
    extra = legacy_extra_source(state, budget * ledger["collection"])
    off = circuit(state, first, np.zeros_like(first), 1.)
    sweeps, cases, inverses, limits, failures = [], [], [], [], []
    for retention in RETENTION:
        on, _, gain, valid = paired(state, first, extra, retention, off)
        ideal, _, ideal_gain, ideal_valid = paired(state, first, legacy_extra_source(state, budget), retention, off)
        photon_cap = legacy_extra_source(state, state["eligible_meg"])
        photon, _, photon_gain, photon_valid = paired(state, first, photon_cap, retention, off)
        needed = inverse_at_fixed_circuit(state, first, off, photon_cap, retention)
        need_raw = _bisect(np.zeros_like(first), state["eligible_meg"],
                           lambda raw: legacy_extra_source(state, raw) < needed)
        need_raw = np.where(np.isfinite(needed), need_raw, np.inf)
        fixed_p_collection = need_raw / budget
        fixed_collection_p = need_raw / (state["eligible_meg"] * ledger["collection"])
        bias_p = ledger["collection"] * on["intrinsic_retention"]
        same_bias = equal_terminal_meg_current(state, off, on)
        binding = np.argmin(gain, axis=0)
        delta_jsc = on["jsc"] - off["jsc"]
        failures.extend(summarize_failures(points, state, retention, gain, ideal_gain, ledger, on, off, valid))
        for j, (design, point) in enumerate(zip(ids, points)):
            i = binding[j]
            sweeps.append({
                "design": design, "architecture": point.architecture, "retention_100mv": retention,
                "gain_min_pp": gain[i, j], "limiting_case": i, "ideal_kinetic_gain_min_pp": ideal_gain[:, j].min(),
                "ideal_all_fit": ideal_valid[:, j].all(), "photon_ceiling_min_pp": photon_gain[:, j].min(),
                "photon_ceiling_all_fit": photon_valid[:, j].all(), "all_fit": valid[:, j].all(),
                "mpp_retention_min": on["intrinsic_retention"][:, j].min(),
                "pce_target_count": np.sum(valid[:, j] & (gain[:, j] >= TARGET - EPSILON)), "case_count": len(on["power"]),
                "case_collection_sc": ledger["collection"][i, j], "case_collection_mpp": bias_p[i, j],
                "case_extra_jsc": delta_jsc[i, j], "case_delta_j_at_on_mpp": same_bias[i, j],
                "case_vmp_on_v": on["vmp"][i, j], "case_vmp_off_v": off["vmp"][i, j],
                "case_pce_on": on["power"][i, j], "case_pce_off": off["power"][i, j],
                "required_collection_max_at_fixed_p": fixed_p_collection[:, j].max(),
                "required_p_multiplier_max_at_fixed_collection": (fixed_collection_p[:, j] / state["meg_probability"][:, j]).max(),
                "required_p_case_at_fixed_collection": fixed_collection_p[i, j], "case_generation_probability": state["meg_probability"][i, j],
                "case_extra_source_needed": needed[i, j], "case_ideal_kinetic_gain_pp": ideal_gain[i, j],
            })
        if retention == 1.:
            idx = (binding, np.arange(len(ids)))
            share = product_contributions(tuple(off[k] for k in ("jsc", "voc", "ff")),
                                          tuple(on[k] for k in ("jsc", "voc", "ff")))
            kinetic = attribution(state, idx)
            gap = ideal_gain[idx] - gain[idx]
            lost = 1 - ledger["collection"][idx]
            voltage_inc = (TARGET - gain) / (on["jsc"] * on["ff"] - off["jsc"] * off["ff"])
            ff_inc = (TARGET - gain) / (on["jsc"] * on["voc"] - off["jsc"] * off["voc"])
            for j, (design, point) in enumerate(zip(ids, points)):
                i = binding[j]
                cases.append({
                    "design": design, "architecture": point.architecture, "case": i,
                    **{k: state[k][i, j] for k in ("tau1_ps", "tau2_ps", "local_tau1_ps", "local_tau2_ps",
                                                   "escape_ps", "loss_ratio", "meg_probability", "added_rs_ohm_cm2")},
                    **{k: values[i, j] for k, values in ledger.items() if not k.startswith("tau")},
                    **{f"{k}_{name}": item[k][i, j] for name, item in (("on", on), ("off", off))
                       for k in ("jsc", "voc", "ff", "vmp")},
                    **{f"{k}_share_pp": values[i, j] for k, values in zip(("jsc", "voc", "ff"), share)},
                    "gain_pp": gain[i, j], "kinetic_gap_pp": gap[j],
                    **{k + "_pp": values[j] * gap[j] / lost[j] for k, values in kinetic.items()},
                    "kinetic_shapley_collection_sum": sum(values[j] for values in kinetic.values()),
                    "diagnostic_delta_voc_mv": max(0., voltage_inc[:, j].max() * 1000),
                    "diagnostic_delta_ff": max(0., ff_inc[:, j].max()),
                })
        # All inverse source roots use the same bias law; store the residual and its limiting case.
        finite = np.isfinite(needed)
        required_power = circuit(state, first, np.where(finite, needed, 0.), retention)["power"] - off["power"]
        limits.append(np.max(np.abs(required_power[finite] - TARGET)))
        for key in ARCHITECTURES:
            selected = [j for j, point in enumerate(points) if point.architecture == key]
            j = max(selected, key=lambda candidate: gain[:, candidate].min())
            for i in range(len(on["power"])):
                inverses.append({"design": ids[j], "architecture": key, "case": i, "retention_100mv": retention,
                                 "gain_pp": gain[i, j], "extra_jsc": delta_jsc[i, j], "extra_j_at_mpp": same_bias[i, j],
                                 "c_sc": ledger["collection"][i, j], "c_mpp": bias_p[i, j],
                                 "mpp_retention": on["intrinsic_retention"][i, j],
                                 "internal_vmp_on_v": on["ump"][i, j], "terminal_vmp_on_v": on["vmp"][i, j],
                                 "required_source": needed[i, j], "voltage_valid": valid[i, j],
                                 "required_p": fixed_collection_p[i, j], "required_collection": fixed_p_collection[i, j]})
    return sweeps, cases, inverses, off, max(limits), failures


def write_inverse(output, ids, points, state, off):
    rows, summary = [], []
    for retention, name in product(RETENTION, INTERVENTIONS):
        strength, maximum, best_strength = choose_inverse(state, name, retention, off)
        admitted = np.isfinite(strength)
        applied = np.where(admitted, strength, 0.)
        on, _, gain, valid, p, ledger = intervention(state, name, applied, retention, off)
        if not np.all((valid & (gain >= TARGET - EPSILON)).all(axis=0)[admitted]):
            raise ArithmeticError(f"Intervention failed closure: {name}, {retention}")
        for j, (design, point) in enumerate(zip(ids, points)):
            i = int(np.argmin(gain[:, j]))
            d = state["loss_ratio"][:, j]
            if name in ("removable_diode", "diode_and_series"):
                floor = state["diode_residual"][:, j]
                d = floor + (d - floor) * (1 - applied[j])
            rows.append({
                "design": design, "architecture": point.architecture, "retention_100mv": retention, "intervention": name,
                "strength_min": strength[j], "best_grid_strength": best_strength[j],
                "best_grid_feasible_gain_pp": maximum[j], "worst_case_at_threshold": i if admitted[j] else -1,
                "gain_min_at_threshold_pp": gain[i, j] if admitted[j] else np.nan,
                "case_probability_at_threshold": p[i, j] if admitted[j] else np.nan,
                "case_c_mpp_at_threshold": ledger["collection"][i, j] * on["intrinsic_retention"][i, j] if admitted[j] else np.nan,
                "case_voc_on_at_threshold_v": on["voc"][i, j] if admitted[j] else np.nan,
                "max_voc_on_at_threshold_v": on["voc"][:, j].max() if admitted[j] else np.nan,
                "max_tau2_at_threshold_ps": ledger["tau2_ps"][:, j].max() if admitted[j] else np.nan,
                "max_forward_retained_at_threshold": d.max() if admitted[j] else np.nan,
                "min_meg_retention_at_threshold": (p[:, j] / state["reference_probability"][:, j]).min() if admitted[j] else np.nan,
            })
        for architecture in ARCHITECTURES:
            options = [i for i, point in enumerate(points) if point.architecture == architecture]
            reached = [i for i in options if admitted[i]]
            best = min(reached, key=lambda i: strength[i]) if reached else None
            summary.append({"retention_100mv": retention, "intervention": name, "architecture": architecture,
                            "feasible_designs": len(reached), "total_designs": len(options),
                            "threshold_best_design": ids[best] if best is not None else -1,
                            "min_strength": strength[best] if best is not None else np.inf,
                            "best_grid_feasible_gain_pp": max(maximum[i] for i in options)})
    _csv(output / "inverse_interventions.csv", rows)
    _csv(output / "inverse_summary.csv", summary)


def linked_alternatives(output, ids, points, state, family):
    from dataclasses import replace

    rows = []
    for label, changes in (
        ("interface_activity_x0p75", {"interface_activity": .75}),
        ("film_activity_x0p75", {"film_activity": .75}),
        ("both_activities_x0p75", {"interface_activity": .75, "film_activity": .75}),
        ("gradient_width_x0p75", {"grade_nm": .75}),
    ):
        modified = [replace(point, **{key: getattr(point, key) * scale for key, scale in changes.items()})
                    for point in points]
        changed = reference_state(build_state(modified, family))
        for retention in RETENTION:
            first = changed["first_source"]
            extra = legacy_extra_source(changed, changed["eligible_meg"] * changed["meg_probability"]
                                         * changed["second_pair_collection"])
            _, _, gain, valid = paired(changed, first, extra, retention)
            passed = (valid & (changed["loss_ratio"] <= .50 + EPSILON) & (changed["tau2_ps"] <= 50. + EPSILON)
                      & (changed["meg_retention"] >= 1 - 1e-10))
            for j, (design, point) in enumerate(zip(ids, points)):
                rows.append({
                    "design": design, "architecture": point.architecture, "retention_100mv": retention, "test": label,
                    "max_tau2_ps": changed["tau2_ps"][:, j].max(), "max_loss_ratio": changed["loss_ratio"][:, j].max(),
                    "min_retention": changed["meg_retention"][:, j].min(), "gain_min_pp": gain[:, j].min(),
                    "three_pass_count": int(passed[:, j].sum()),
                    "four_pass_count": int((passed[:, j] & (gain[:, j] >= TARGET - EPSILON)).sum()),
                })
    _csv(output / "linked_alternatives.csv", rows)


def run(data, spectrum, fits, design_grid, output):
    solar, optical, optics = load_optics(spectrum, data)
    _, _, junctions = _junctions(fits, optical)
    calibrations, _ = calibrate(solar, optics)
    family = tuple(product(calibrations, TRANSPORTS, LOSSES, junctions, (0., 1.)))
    catalog = list(designs())
    old = [row for row in read_csv(design_grid) if row["joint_pass_count"] == "720"]
    ids = [int(row["design"]) for row in old]
    points = [catalog[i] for i in ids]
    state = reference_state(build_state(points, family))
    sweeps, cases, inverses, off, inverse_error, failures = core_rows(ids, points, state)
    baseline = [row for row in sweeps if row["retention_100mv"] == 1.]
    nominal_extra = legacy_extra_source(state, state["eligible_meg"] * state["meg_probability"]
                                       * state["second_pair_collection"])

    def unchanged_at_zero_change(name):
        changed, first, extra, p, ledger = transform(state, name, 0.)
        return all(np.allclose(a, b, rtol=0., atol=1e-10) for a, b in (
            (changed["diode"], state["diode"]), (changed["shunt"], state["shunt"]), (changed["r"], state["r"]),
            (first, state["first_source"]), (extra, nominal_extra), (p, state["meg_probability"]),
            (ledger["tau2_ps"], state["tau2_ps"]),
        ))

    checks = {
        "exact original design selection and scenario counts": len(family) == 720
            and sum(point.architecture == "uniform" for point in points) == 8
            and sum(point.architecture == "separated" for point in points) == 104,
        "bias-independent minimum and case index reproduce interface analysis": all(
            abs(row["gain_min_pp"] - float(prior["gain_pp_min"])) < 2e-7
            and row["limiting_case"] == int(prior["gain_pp_min_case"]) for row, prior in zip(baseline, old, strict=True)),
        "short-circuit source and paired collection reproduce original results": np.allclose(
            circuit(state, state["first_source"], legacy_extra_source(state, state["eligible_meg"] * state["meg_probability"]
                    * state["second_pair_collection"]), 1.)["jsc"] - off["jsc"], state["extra_jsc_ma_cm2"], atol=2e-7),
        "loss ledger, kinetic allocation, and terminal allocation close": all(
            abs(row["collection"] + sum(row[f"{k}{i}"] for i in (1, 2) for k in ("decay", "pbse_trap", "oxide_trap")) - 1) < 1e-10
            and abs(row["kinetic_shapley_collection_sum"] + row["collection"] - 1) < 1e-10
            and abs(sum(row[f"{key}_pp"] for key in KINETIC_FACTORS) - row["kinetic_gap_pp"]) < 1e-10
            and abs(sum(row[f"{key}_share_pp"] for key in ("jsc", "voc", "ff")) - row["gain_pp"]) < 1e-10
            for row in cases),
        "inverse target source re-solves optimized power": inverse_error < 2e-7,
        "zero intervention reproduces all nominal sources, transfer, generation, and circuit quantities": all(
            unchanged_at_zero_change(name) for name in INTERVENTIONS),
        "MPP stress leaves short-circuit extra current unchanged": all(
            abs(row["extra_jsc"] - state["extra_jsc_ma_cm2"][row["case"], ids.index(row["design"])]) < 2e-7
            and 0. <= row["mpp_retention"] <= 1. for row in inverses),
    }
    if not all(checks.values()):
        raise ArithmeticError({name: val for name, val in checks.items() if not val})
    output.mkdir(parents=True, exist_ok=True)
    _csv(output / "retention_sweep.csv", sweeps)
    _csv(output / "limiting_cases.csv", cases)
    _csv(output / "all_failure_attribution.csv", failures)
    _csv(output / "representative_720_cases.csv", inverses)
    _csv(output / "validation.csv", [{"check": key, "passed": val} for key, val in checks.items()])
    attribution_rows = []
    for architecture, category in product(ARCHITECTURES, KINETIC_FACTORS):
        values = [row[category + "_pp"] for row in cases if row["architecture"] == architecture]
        p10, median, p90 = np.percentile(values, (10, 50, 90))
        attribution_rows.append({"architecture": architecture, "category": category, "median_pp": median,
                                 "p10_pp": p10, "p90_pp": p90})
    _csv(output / "kinetic_attribution.csv", attribution_rows)
    from .fourth_condition_plots import write_plots

    write_plots(output, sweeps, attribution_rows)
    write_inverse(output, ids, points, state, off)
    linked_alternatives(output, ids, points, state, family)
    print(f"Fourth condition: {len(points)} designs, {len(family)} models, {len(checks)} checks")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip")
    parser.add_argument("--davis-fits", type=Path, default=PROJECT / "results" / "davis-jv" / "window_sensitivity.csv")
    parser.add_argument("--design-grid", type=Path, default=PROJECT / "results" / "interface-architecture" / "design_grid.csv")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "fourth-condition")
    args = parser.parse_args()
    run(args.data_dir, args.spectrum, args.davis_fits, args.design_grid, args.output_dir)


if __name__ == "__main__":
    main()
