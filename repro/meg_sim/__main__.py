"""Run the AM1.5G MEG benchmark and publish the threshold study locally."""

import argparse
import csv
import json
from dataclasses import asdict
from hashlib import sha256
from importlib.metadata import version
from pathlib import Path

import numpy as np

from .ideal import ideal_cell
from .loss import (
    availability_fraction,
    max_external_loss,
    relative_current_gain,
    relative_power_change,
    required_extra_collection,
)
from .spectrum import HC_EV_NM, Spectrum
from .validation import Check, run_validation

PROJECT = Path(__file__).resolve().parent.parent
BENCHMARKS = {1: 33.69, 2: 41.94, 20: 44.41}


def _csv(path, rows):
    with path.open("w", encoding="utf-8", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=rows[0].keys())
        writer.writeheader()
        writer.writerows(rows)


def _cell_row(cell, max_pairs):
    return {
        "max_pairs": max_pairs,
        "eg_ev": cell.eg_ev,
        "pce_percent": cell.efficiency * 100,
        "pmax_w_m2": cell.max_power_w_m2,
        "jsc_ma_cm2": cell.jsc_a_m2 * 0.1,
        "voc_v": cell.voc_v,
        "fill_factor": cell.fill_factor,
        "vmp_v": cell.vmp_v,
        "jmp_ma_cm2": cell.jmp_a_m2 * 0.1,
    }


def _loss_rows(spectrum, gap_ev, conventional):
    thresholds = np.linspace(2.0, 4.0, 201)
    available = availability_fraction(spectrum, gap_ev, thresholds)
    boundary = []
    for probability in (0.4, 0.7, 1.0):
        for collection in (0.5, 0.75, 1.0):
            gains = relative_current_gain(available, probability, collection)
            for threshold, fraction, gain, allowed in zip(thresholds, available, gains, max_external_loss(gains)):
                boundary.append({
                    "eg_ev": gap_ev,
                    "eth_over_eg": threshold,
                    "extra_probability": probability,
                    "extra_collection": collection,
                    "eligible_photon_fraction": fraction,
                    "jsc_gain_percent": 100 * gain,
                    "break_even_voc_ff_drop_percent": 100 * allowed,
                })

    examples = []
    for threshold in (2.0, 2.5, 3.0):
        fraction = availability_fraction(spectrum, gap_ev, threshold)
        for collection in (0.5, 1.0):
            gain = relative_current_gain(fraction, 0.7, collection)
            for drop in (0.0, 0.05):
                output_change = relative_power_change(gain, drop)
                examples.append({
                    "eg_ev": gap_ev,
                    "eth_over_eg": threshold,
                    "threshold_ev": gap_ev * threshold,
                    "threshold_nm": HC_EV_NM / (gap_ev * threshold),
                    "extra_probability": 0.7,
                    "extra_collection": collection,
                    "external_voc_ff_drop_percent": 100 * drop,
                    "jsc_base_ma_cm2": conventional.jsc_a_m2 * 0.1,
                    "jsc_gain_ma_cm2": conventional.jsc_a_m2 * gain * 0.1,
                    "jsc_gain_percent": 100 * gain,
                    "relative_pmax_change_percent": 100 * output_change,
                    "simple_model_pce_percent": 100 * conventional.efficiency * (1 + output_change),
                    "break_even_voc_ff_drop_percent": 100 * max_external_loss(gain),
                    "break_even_extra_collection": required_extra_collection(fraction, 0.7, drop).item(),
                })
    return boundary, examples


def _run(spectrum_path, results_dir, gap_ev, verify_only):
    spectrum = Spectrum.from_file(spectrum_path)
    gaps = np.arange(500, 1601) / 1000
    scan = {cap: [ideal_cell(spectrum, gap, cap) for gap in gaps] for cap in BENCHMARKS}
    peaks = [(max(scan[cap], key=lambda cell: cell.efficiency), cap, target) for cap, target in BENCHMARKS.items()]
    checks = run_validation(spectrum, peaks)
    for optimum, cap, _ in peaks:
        local_gaps = optimum.eg_ev + np.arange(-12, 13) * 0.00025
        refined = max(ideal_cell(spectrum, gap, cap).efficiency for gap in local_gaps)
        coarse = max(cell.efficiency for cell in scan[cap][::4])
        checks.append(Check(f"PCE gap grid 4 meV to 1 meV, cap {cap}", 100 * abs(optimum.efficiency - coarse), 0.01, "percentage point"))
        checks.append(Check(f"PCE gap grid 1 meV to 0.25 meV locally, cap {cap}", 100 * abs(refined - optimum.efficiency), 0.002, "percentage point"))

    for cell, cap, target in peaks:
        print(f"cap {cap:2d}: {cell.efficiency:.6%} at {cell.eg_ev:.3f} eV (reference {target:.2f}%)")
    failed = [check.name for check in checks if not check.passed]
    print(f"Validation: {len(checks) - len(failed)}/{len(checks)} passed")
    if not verify_only:
        results_dir.mkdir(parents=True, exist_ok=True)
        payload = {
            "spectrum_file": spectrum_path.name,
            "spectrum_sha256": sha256(spectrum_path.read_bytes()).hexdigest(),
            "spectrum_source": "https://www.nlr.gov/grid/solar-resource/spectra-am1.5",
            "wavelength_samples": len(spectrum.wavelength_nm),
            "incident_power_w_m2": spectrum.power_w_m2,
            "package_versions": {name: version(name) for name in ("numpy", "scipy", "matplotlib")},
            "checks": [{**asdict(check), "passed": check.passed} for check in checks],
        }
        (results_dir / "validation.json").write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    if failed:
        raise SystemExit("Validation failed: " + ", ".join(failed))
    if verify_only:
        return

    selected = {cap: ideal_cell(spectrum, gap_ev, cap) for cap in BENCHMARKS}
    conventional = selected[1]
    same_gap = [
        {**_cell_row(cell, cap), "delta_pce_percentage_points": 100 * (cell.efficiency - conventional.efficiency)}
        for cap, cell in selected.items()
    ]
    _csv(results_dir / "ideal_benchmarks.csv", [
        {**_cell_row(cell, cap), "reference_pce_percent": target, "error_percentage_points": 100 * cell.efficiency - target}
        for cell, cap, target in peaks
    ])
    _csv(results_dir / "ideal_scan.csv", [_cell_row(cell, cap) for cap, cells in scan.items() for cell in cells])
    _csv(results_dir / "same_gap.csv", same_gap)
    boundary, examples = _loss_rows(spectrum, gap_ev, conventional)
    _csv(results_dir / "loss_boundary.csv", boundary)
    _csv(results_dir / "loss_examples.csv", examples)

    from .plots import write_plots

    write_plots(spectrum, results_dir, eg_ev=gap_ev)
    print(f"Results: {results_dir.resolve()}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--gap", type=float, default=1.1, help="Same-gap comparison and loss map in eV (default: 1.1).")
    parser.add_argument("--spectrum", type=Path, default=PROJECT / "data" / "astmg173.zip", help="ASTM G173-03 source ZIP or CSV.")
    parser.add_argument("--output-dir", type=Path, default=PROJECT / "results", help="Directory for CSV, JSON and PNG outputs.")
    parser.add_argument("--verify-only", action="store_true", help="Run all checks without writing results.")
    args = parser.parse_args()
    if not 0.5 <= args.gap <= 1.6:
        parser.error("--gap must be between 0.50 and 1.60 eV.")
    _run(args.spectrum, args.output_dir, args.gap, args.verify_only)


if __name__ == "__main__":
    main()
