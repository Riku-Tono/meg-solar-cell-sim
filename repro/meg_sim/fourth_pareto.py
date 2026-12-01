"""Find certified grid Pareto fronts for combined MEG, collection and junction changes."""

import argparse
from itertools import product
from pathlib import Path

import numpy as np

from .band_tradeoff import LOSSES, TRANSPORTS, SolarInput, _bisect, _first_current, _junctions
from .fourth_condition import (
    ARCHITECTURES, build_state, charge_ledger, circuit, legacy_extra_source, legacy_source, read_csv, reference_state,
)
from .interface_architecture import designs
from .interface_map import calibrate
from .materials import PROJECT, _csv
from .three_axis import load_optics


TARGETS = (.05, .10, .15, .20)
RETENTIONS = (1., .9, .8)
MODELS = ("independent", "linked")
CAPS = np.array((1., 1., .4, .6, .6))
KEYS = ("gen_increase", "trion_increase", "transfer_reduction", "series_reduction", "diode_reduction")
LEVELS = (0., .25, .50, .75, 1.)
SCREEN = (253, 37, 325, 685, 229, 245, 251, 255, 252)
TOL = 1e-9


def prepare(points, family):
    base = reference_state(build_state(points, family))
    shape = base["r"].shape
    contact = base["contact_edge_ev"]
    transport = [case[1] for case in family]
    loss = [case[2] for case in family]
    junction = [case[3] for case in family]
    ex = np.maximum(contact - np.array([t.onset_ev for t in transport])[:, None], 0.)
    share = np.array([t.tail_share for t in transport])[:, None]
    direct = (1 - share) * np.exp(-ex / np.array([t.direct_energy_ev for t in transport])[:, None])
    tail = share * np.exp(-ex / np.array([t.tail_energy_ev for t in transport])[:, None])
    overlap = np.array([case[4] for case in family])[:, None]
    active = overlap * np.array([point.interface_activity for point in points])[None, :]
    return {
        **base,
        "active_tail_fraction": tail * active / (direct + tail * (1 - overlap + active)),
        "film_exponent": np.broadcast_to(np.array([t.film_exponent for t in transport])[:, None], shape),
        "shunt_floor": np.broadcast_to(np.array([l.shunt_residual * j.shunt_ma_cm2_v
                                                for l, j in zip(loss, junction)])[:, None], shape),
    }


def parameters(base, controls, model, *, hot_power=4.):
    g, lifetime, transfer, series, diode = np.moveaxis(controls * CAPS, -1, 0)
    retained = 1 - diode
    floor = base["diode_residual"] * base["diode_reference"]
    new_diode = floor + (base["diode"] - floor) * retained
    first = base["first_source"]
    old_p = base["meg_probability"]
    hazard_ratio = 1.
    cold2 = 1 - transfer
    if model == "linked":
        # Passivation acts on the same defect densities used for traps and tail transport.
        native = {**base, "diode": new_diode,
                  "shunt": base["shunt_floor"] + (base["shunt"] - base["shunt_floor"]) * retained,
                  "ordinary_loss": .15 + (base["ordinary_loss"] - .15) * retained}
        film_penalty = retained ** (base["film_exponent"] / 2)
        # A lifetime extension via lower overlap can slow transfer. The factor is a sensitivity model.
        overlap_time = 1 + .20 * lifetime
        time1 = (1 - transfer / 2) * overlap_time * film_penalty**2
        time2 = cold2 * overlap_time * film_penalty / (1 - base["active_tail_fraction"] * diode)
        ledger = charge_ledger(native, first_scale=time1, second_scale=time2, intermediate_scale=1 / (1 + lifetime),
                               neutral_scale=1 + .25 * g, trap_scale=retained, oxide_scale=retained,
                               fixed_return_ratio=True)
        hot = base["hot_factor"] / base["attempt_ps"]
        # Pre-MEG escape can rise more steeply than the cold injection rate.
        hazard_ratio = (1 + hot * cold2 ** -hot_power) / (1 + hot)
        r = base["base_series_v_per_ma"] * (1 - series) + base["added_rs_ohm_cm2"] / 1000
        probability = old_p * (1 + g) / (old_p * (1 + g) + (1 - old_p) * hazard_ratio)
        sun = SolarInput(base["first_photon_current"], base["eligible_meg"], base["baseline_first_pair"], probability)
        short = _first_current(1 / ledger["tau1_ps"], 1 / ledger["tau2_ps"], native["ordinary_loss"],
                               sun, base["reference_time_ps"])
        first = legacy_source(native, short)
        extra = legacy_extra_source(native, base["eligible_meg"] * probability * ledger["collection"], short)
        state = {**native, "r": r}
    else:
        ledger = charge_ledger(base, second_scale=cold2, intermediate_scale=1 / (1 + lifetime))
        probability = old_p * (1 + g) / (1 + old_p * g)
        extra = legacy_extra_source(base, base["eligible_meg"] * probability * ledger["collection"])
        state = {**base, "diode": new_diode, "r": base["r"] * (1 - series)}
    forward = new_diode / base["diode_reference"]
    gate = ((forward <= .50 + TOL) & (ledger["tau2_ps"] <= 50. + TOL)
            & (probability + 1e-10 >= base["reference_probability"]))
    return state, first, extra, gate, {
        "probability": probability, "tau2_ps": ledger["tau2_ps"], "collection_sc": ledger["collection"],
        "forward_retained": forward, "rs": state["r"] * 1000, "trion_ps": (1 + lifetime) / base["intermediate_rate"],
    }


def power_at_retention(state, first, extra, retention, *, shape="linear"):
    """Find the MPP with specified intrinsic extra-current retention at that MPP."""
    d, shunt, r, a, window = (state[key] for key in ("diode", "shunt", "r", "exponent_voltage", "fit_vmax"))
    source_sc = first + extra

    def dark(u):
        return d * np.expm1(u / a) + shunt * u

    u_sc = r * _bisect(np.zeros_like(source_sc), source_sc,
                       lambda j: j + dark(r * j) < source_sc, iterations=24)
    source_mpp = first + retention * extra
    tangent_loss = (1 - retention) if shape == "linear" else -retention * np.log(retention)

    def rising(u):
        j = source_mpp - dark(u)
        slope = d / a * np.exp(u / a) + shunt
        slope += tangent_loss * extra / np.maximum(u - u_sc, 1e-14)
        return j > (u - 2 * r * j) * slope

    u = _bisect(u_sc, np.full_like(source_sc, .80), rising, iterations=24)
    j = source_mpp - dark(u)
    v = u - r * j
    scale = (window - u_sc) / np.maximum(u - u_sc, 1e-14)
    if shape == "linear":
        window_retention = np.maximum(1 - (1 - retention) * scale, 0.)
        beta = (1 - retention) / np.maximum(u - u_sc, 1e-14)
    else:
        window_retention = retention**scale
        beta = -np.log(retention) / np.maximum(u - u_sc, 1e-14)
    valid = ((first + extra * window_retention <= dark(window) + TOL) & (v > 0.) & (j > 0.)
             & (u < window) & (source_sc - dark(u_sc) >= 2 * (1 - retention) * extra))
    return v * j, valid, beta


def simulate(base, controls, model, retentions=RETENTIONS, *, hot_power=4., shape="linear"):
    state, first, extra, gate, material = parameters(base, controls, model, hot_power=hot_power)
    off, valid_off, _ = power_at_retention(state, first, np.zeros_like(extra), 1., shape=shape)
    gains, valid, slopes = [], [], []
    for rho in retentions:
        on, valid_on, beta = power_at_retention(state, first, extra, rho, shape=shape)
        gains.append(on - off)
        valid.append(gate & valid_on & valid_off & (on >= off - TOL))
        slopes.append(beta)
    return np.array(gains), np.array(valid), material, slopes


def nominal_rows(vector):
    return {**dict(zip(KEYS, vector * CAPS)), "balance_cost": float(max(vector)), "sum_cost": float(sum(vector))}


def min_on_grid(feasible, dim):
    predecessors = feasible.reshape((dim,) * len(CAPS)).astype(np.int32)
    for axis in range(len(CAPS)):
        predecessors = predecessors.cumsum(axis=axis)
    return np.flatnonzero(feasible & (predecessors.ravel() == 1))


def screen_grid(base, vectors, model):
    small = {key: values[np.array(SCREEN), None, :] for key, values in base.items()}
    upper = np.empty((len(RETENTIONS), len(vectors), base["r"].shape[1]))
    for lo in range(0, len(vectors), 32):
        hi = min(lo + 32, len(vectors))
        gain, valid, _, _ = simulate(small, vectors[None, lo:hi, None, :], model)
        upper[:, lo:hi] = np.where(valid, gain, -np.inf).min(axis=1)
    return upper


class GridSearch:
    """Use the screen only as an upper bound. Report full-case fixed-design witnesses."""

    def __init__(self, base, vectors, model):
        self.base = base
        self.vectors = vectors
        self.model = model
        self.upper = screen_grid(base, vectors, model)
        self.cache = {}

    def point(self, j):
        return {key: value[:, j:j + 1] for key, value in self.base.items()}

    def exact(self, i, j):
        if (i, j) not in self.cache:
            g, v, _, _ = simulate(self.point(j), self.vectors[i], self.model)
            minima = np.where(v, g, -np.inf).min(axis=1)[:, 0]
            if np.any(minima > self.upper[:, i, j] + TOL):
                raise ArithmeticError("Screen does not upper bound the verified result")
            self.cache[i, j] = (minima, g.argmin(axis=1)[:, 0])
        return self.cache[i, j]

    def peak(self, ri, cols):
        screened = self.upper[ri][:, cols]
        order = np.argsort(-screened.ravel(), kind="stable")
        best = (-np.inf, -1, -1)
        for flat in order:
            i, local = divmod(int(flat), len(cols))
            if screened[i, local] <= best[0] + TOL:
                break
            j = cols[local]
            minimum, _ = self.exact(i, j)
            if minimum[ri] > best[0]:
                best = minimum[ri], i, j
        return best

    def front(self, ri, target, cols, dim):
        screened = self.upper[ri][:, cols]
        potential = screened.max(axis=1) >= target - TOL
        witnesses = {}
        while potential.any():
            indices = min_on_grid(potential, dim)
            removed = 0
            for i in indices:
                if i in witnesses:
                    continue
                for local in np.argsort(-screened[i], kind="stable"):
                    if screened[i, local] < target - TOL:
                        break
                    j = cols[local]
                    minimum, binding = self.exact(i, j)
                    if minimum[ri] >= target - TOL:
                        witnesses[i] = j, minimum[ri], binding[ri]
                        break
                else:
                    potential[i] = False
                    removed += 1
                    continue
                if i not in witnesses:
                    potential[i] = False
                    removed += 1
            if not removed:
                return [(i, *witnesses[i]) for i in indices]
        return []


def sample_details(base, vector, model, rho, **kwargs):
    gains, valid, result, _ = simulate(base, vector, model, (rho,), **kwargs)
    g, v = gains[0, :, 0], valid[0, :, 0]
    i = int(np.argmin(g))
    return {"gain_min_pp": g[i], "limiting_case": i, "gate_pass_count": int(v.sum()),
            "max_tau2_ps": float(np.max(result["tau2_ps"])),
            "max_forward_retained": float(np.max(result["forward_retained"])),
            "p_limiting": result["probability"][i, 0], "c_sc_limiting": result["collection_sc"][i, 0],
            "tau2_limiting_ps": result["tau2_ps"][i, 0], "trion_limiting_ps": result["trion_ps"][i, 0],
            "series_limiting_ohm_cm2": result["rs"][i, 0], "forward_limiting": result["forward_retained"][i, 0],
            "min_p_retention": float(np.min(result["probability"] / base["reference_probability"]))}


def refine(search, rays, front, cols, ri, target):
    """Find a feasible lower-burden point along selected certified profile directions."""
    chosen = sorted(front, key=lambda row: (max(search.vectors[row[0]]), sum(search.vectors[row[0]]), -row[2]))[:5]
    candidates = [(search.vectors[i], j) for i, j, _, _ in chosen]
    if not np.any(candidates[0][0]):
        vector, j = candidates[0]
        return vector, j, sample_details(search.point(j), vector, search.model, RETENTIONS[ri])
    found = 0
    for i in range(len(rays.vectors)):
        if max(rays.vectors[i]) > max(candidates[0][0]):
            break
        if found >= 5:
            break
        for j in sorted(cols, key=lambda idx: -rays.upper[ri, i, idx]):
            if rays.upper[ri, i, j] < target - TOL:
                break
            minimum, _ = rays.exact(i, j)
            if minimum[ri] >= target:
                candidates.append((rays.vectors[i], j))
                found += 1
                break
    options = []
    for vector, j in candidates:
        point = search.point(j)
        # Keep a passing endpoint even if the linked path is nonmonotonic.
        low, high = 0., 1.
        for _ in range(16):
            middle = (low + high) / 2
            result = sample_details(point, middle * vector, search.model, RETENTIONS[ri])
            if result["gate_pass_count"] == point["r"].shape[0] and result["gain_min_pp"] >= target:
                high = middle
            else:
                low = middle
        options.append((high * vector, j, sample_details(point, high * vector, search.model, RETENTIONS[ri])))
    return min(options, key=lambda row: (max(row[0]), sum(row[0]), -row[2]["gain_min_pp"]))


def filters(rows):
    return {
        "full": np.ones(len(rows), dtype=bool),
        "without_case_253": np.array([int(r["case"]) != 253 for r in rows]),
        "without_late_small_excess": np.array([r["optics"] != "late_small_excess" for r in rows]),
        "without_fast_kinetics": np.array([r["kinetics"] != "fast" for r in rows]),
        "without_early_barrier": np.array([r["transport"] != "early_barrier" for r in rows]),
        "without_persistent_loss": np.array([r["junction_loss"] != "persistent_loss" for r in rows]),
        "without_fully_shared_tail": np.array([float(r["tail_overlap"]) != 1. for r in rows]),
        "without_split_040": np.array([r["circuit_fit"] != "split_junction:0.40" for r in rows]),
        "without_split_junctions": np.array([not r["circuit_fit"].startswith("split_junction") for r in rows]),
    }


def audit_blockers(base, ids, points, scenarios, witnesses):
    rows = []
    subsets = filters(scenarios)
    g, v, _, _ = simulate(base, np.zeros(len(CAPS)), "independent")
    for (ri, rho), architecture, (name, mask) in product(enumerate(RETENTIONS), ARCHITECTURES, subsets.items()):
        cols = [i for i, point in enumerate(points) if point.architecture == architecture]
        gl = np.where(v[ri], g[ri], -np.inf)[mask][:, cols]
        col = int(np.argmax(gl.min(axis=0)))
        case = int(np.flatnonzero(mask)[np.argmin(gl[:, col])])
        rows.append({"sample": "baseline", "model": "baseline", "architecture": architecture, "mpp_retention": rho,
                     "subset": name, "cases": int(mask.sum()), "design": ids[cols[col]],
                     "gain_min_pp": gl[:, col].min(), "limiting_case": case})
    for witness in witnesses:
        if witness["target_pp"] != .10:
            continue
        point = {key: value[:, witness["design_col"]:witness["design_col"] + 1] for key, value in base.items()}
        g, v, _, _ = simulate(point, witness["vector"], witness["model"], (witness["mpp_retention"],))
        gain = np.where(v[0, :, 0], g[0, :, 0], -np.inf)
        for name, mask in subsets.items():
            case = int(np.flatnonzero(mask)[np.argmin(gain[mask])])
            rows.append({"sample": "refined_target_0p10", "model": witness["model"],
                         "architecture": witness["architecture"], "mpp_retention": witness["mpp_retention"],
                         "subset": name, "cases": int(mask.sum()), "design": witness["design"],
                         "gain_min_pp": gain[case], "limiting_case": case})
    return rows


def selected_stress(base, profiles, summary, ids):
    rows = []
    for row in profiles:
        if row["target_pp"] not in (.10, .20):
            continue
        col = row["design_col"]
        state = {k: v[:, col:col + 1] for k, v in base.items()}
        tests = [("exponential_bias_curve", {"shape": "exponential"})]
        if row["model"] == "linked":
            tests.extend((("hot_escape_power_1", {"hot_power": 1.}), ("hot_escape_power_8", {"hot_power": 8.})))
        for label, settings in tests:
            detail = sample_details(state, row["vector"], row["model"], row["mpp_retention"], **settings)
            rows.append({**{key: row[key] for key in ("model", "architecture", "mpp_retention", "target_pp", "design")},
                         "test": label, **nominal_rows(row["vector"]), **detail})
    for row in summary:
        if row["target_pp"] != .20 or row["pareto_count"]:
            continue
        col = ids.index(row["peak_design"])
        state = {k: v[:, col:col + 1] for k, v in base.items()}
        vector = np.array([row["peak_" + key] for key in KEYS]) / CAPS
        lo, hi = vector[0], 1.60
        trial = vector.copy()
        trial[0] = hi
        detail = sample_details(state, trial, row["model"], row["mpp_retention"])
        if detail["gate_pass_count"] == 720 and detail["gain_min_pp"] >= .20:
            for _ in range(17):
                trial[0] = (lo + hi) / 2
                detail = sample_details(state, trial, row["model"], row["mpp_retention"])
                if detail["gate_pass_count"] == 720 and detail["gain_min_pp"] >= .20:
                    hi = trial[0]
                else:
                    lo = trial[0]
        trial[0] = hi
        detail = sample_details(state, trial, row["model"], row["mpp_retention"])
        rows.append({**{key: row[key] for key in ("model", "architecture", "mpp_retention", "target_pp")},
                     "design": row["peak_design"], "test": "extend_generation_cap_at_grid_peak",
                     **nominal_rows(trial), **detail})
    if 1376 in ids:
        col = ids.index(1376)
        state = {k: v[:, col:col + 1] for k, v in base.items()}
        vector = np.array((.23, 0., 0., .45, .45))
        detail = sample_details(state, vector, "linked", .90)
        rows.append({"model": "linked", "architecture": "separated", "mpp_retention": .90, "target_pp": .10,
                     "design": 1376, "test": "no_direct_lifetime_or_transfer_change", **nominal_rows(vector), **detail})
    return rows


def solve(base, ids, points, levels):
    vectors = np.array(list(product(levels, repeat=len(CAPS))))
    patterns = sorted(product((0., 1.), repeat=len(CAPS)), key=sum)[1:]
    ray_vectors = np.array([scale * np.array(pattern) for scale, pattern in product(np.arange(1, 17) / 16, patterns)])
    summary, pareto, profiles, diagnostics = [], [], [], []
    baseline, base_valid, _, _ = simulate(base, np.zeros(len(CAPS)), "independent")
    for model in MODELS:
        search = GridSearch(base, vectors, model)
        rays = GridSearch(base, ray_vectors, model)
        for architecture, (ri, rho) in product(ARCHITECTURES, enumerate(RETENTIONS)):
            cols = [j for j, point in enumerate(points) if point.architecture == architecture]
            peak, ip, jp = search.peak(ri, cols)
            for target in TARGETS:
                front = search.front(ri, target, cols, len(levels))
                group = {"model": model, "architecture": architecture, "mpp_retention": rho, "target_pp": target}
                if front:
                    best = min(front, key=lambda row: (max(vectors[row[0]]), sum(vectors[row[0]]), -row[2]))
                    for i, j, gain, case in front:
                        pareto.append({**group, **nominal_rows(vectors[i]), "design": ids[j], "gain_min_pp": gain,
                                       "limiting_case": case})
                    vector, j, detail = refine(search, rays, front, cols, ri, target)
                    profiles.append({**group, **nominal_rows(vector), "design": ids[j], "design_col": j,
                                     "vector": vector, **detail})
                summary.append({**group, "balance_cost": max(vectors[best[0]]) if front else np.nan,
                                "best_design": ids[best[1]] if front else -1, "pareto_count": len(front),
                                "baseline_pass_count": int(np.count_nonzero(
                                    (base_valid[ri] & (baseline[ri] >= target - TOL)).all(axis=0)[cols])),
                                "peak_gain_pp": peak, "peak_design": ids[jp],
                                **{"peak_" + k: val for k, val in nominal_rows(vectors[ip]).items()}})
        diagnostics.append({"model": model, "vectors": len(vectors), "screen_cases": len(SCREEN),
                            "screened_design_vectors": len(vectors) * len(points),
                            "full_verified_design_vectors": len(search.cache),
                            "refinement_ray_vectors": len(ray_vectors), "full_verified_refinement_ray_vectors": len(rays.cache)})
        print(f"{model}: screened {len(vectors) * len(points):,} design-vectors; "
              f"verified {len(search.cache):,} on all cases", flush=True)
    return summary, pareto, profiles, diagnostics


def validate(base, points, profiles):
    g, v, _, _ = simulate(base, np.zeros(len(CAPS)), "independent")
    linked, lv, _, _ = simulate(base, np.zeros(len(CAPS)), "linked")
    selected = {key: value[:, ::13] for key, value in base.items()}
    state, first, extra, _, _ = parameters(selected, np.full(len(CAPS), .5), "linked")
    estimates = []
    for rho in RETENTIONS:
        own, _, beta = power_at_retention(state, first, extra, rho)
        established = circuit(state, first, extra, 1 - .1 * beta)
        estimates.append(np.max(np.abs(own - established["power"])))
        estimates.append(np.max(np.abs(established["intrinsic_retention"] - rho)))
    toy = np.random.default_rng(74).integers(0, 2, size=3**len(CAPS)).astype(bool)
    coords = np.array(list(product(range(3), repeat=len(CAPS))))
    check_front = min_on_grid(toy, 3)
    brute = [i for i, vector in enumerate(coords) if toy[i] and np.count_nonzero(toy & (coords <= vector).all(axis=1)) == 1]
    return {
        "112 original robust designs and 720 cases": base["r"].shape == (720, 112)
            and sum(point.architecture == "uniform" for point in points) == 8,
        "unchanged 100 percent collection reproduces original paired power": np.max(np.abs(g[0] - base["gain_pp"])) < 3e-7,
        "zero linked intervention reproduces independent state at every retention": np.max(np.abs(g - linked)) < 3e-7
            and np.array_equal(v, lv) and v.all(),
        "independent established J-V solver reproduces requested own-MPP retention and power": max(estimates) < 2e-6,
        "grid predecessor test agrees with direct dominance": np.array_equal(check_front, brute),
        "refined witness retains base gates and reaches target": all(row["gate_pass_count"] == 720
            and row["gain_min_pp"] >= row["target_pp"] - TOL for row in profiles),
    }


def run(data, spectrum, fits, grid, cases_csv, output, levels):
    solar, optical, optics = load_optics(spectrum, data)
    _, _, junctions = _junctions(fits, optical)
    calibrations, _ = calibrate(solar, optics)
    family = tuple(product(calibrations, TRANSPORTS, LOSSES, junctions, (0., 1.)))
    scenarios = read_csv(cases_csv)
    if not all((r["case"], r["optics"], r["kinetics"], r["transport"], r["junction_loss"], r["circuit_fit"],
                float(r["tail_overlap"])) == (str(i), c.optics, c.kinetics, t.label, loss.label, j.label, overlap)
               for i, (r, (c, t, loss, j, overlap)) in enumerate(zip(scenarios, family, strict=True))):
        raise ValueError("Scenario table has drifted from the model")
    ids = [int(row["design"]) for row in read_csv(grid) if int(row["joint_pass_count"]) == len(family)]
    catalog = list(designs())
    points = [catalog[i] for i in ids]
    base = prepare(points, family)
    summary, pareto, profiles, diagnostics = solve(base, ids, points, levels)
    checks = validate(base, points, profiles)
    if not all(checks.values()):
        raise ArithmeticError({key: value for key, value in checks.items() if not value})
    output.mkdir(parents=True, exist_ok=True)
    _csv(output / "boundary_summary.csv", summary)
    _csv(output / "pareto_front.csv", pareto)
    _csv(output / "refined_profiles.csv",
         [{k: v for k, v in row.items() if k not in ("vector", "design_col")} for row in profiles])
    _csv(output / "case_audit.csv", audit_blockers(base, ids, points, scenarios, profiles))
    _csv(output / "selected_stress.csv", selected_stress(base, profiles, summary, ids))
    _csv(output / "screening.csv", diagnostics)
    _csv(output / "validation.csv", [{"check": key, "passed": value} for key, value in checks.items()])
    from .fourth_pareto_plots import write_plots

    write_plots(output, summary, pareto)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--data-dir", type=Path, default=PROJECT / "data" / "materials")
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip")
    parser.add_argument("--davis-fits", type=Path, default=PROJECT / "results" / "davis-jv" / "window_sensitivity.csv")
    parser.add_argument("--design-grid", type=Path, default=PROJECT / "results" / "interface-architecture" / "design_grid.csv")
    parser.add_argument("--scenarios", type=Path, default=PROJECT / "results" / "interface-map" / "scenarios.csv")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results" / "fourth-pareto")
    parser.add_argument("--levels", choices=(3, 5), type=int, default=len(LEVELS),
                        help="Evenly spaced values per control, including zero and the cap")
    a = parser.parse_args()
    run(a.data_dir, a.spectrum, a.davis_fits, a.design_grid, a.scenarios, a.output_dir, np.linspace(0., 1., a.levels))


if __name__ == "__main__":
    main()
