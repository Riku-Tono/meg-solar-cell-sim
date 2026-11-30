"""Numerical and physical checks for the benchmark and loss sweep."""

from dataclasses import dataclass

import numpy as np
from scipy.constants import elementary_charge

from .ideal import ideal_cell, ideal_current_density, radiated_pair_flux
from .loss import (
    availability_fraction,
    max_external_loss,
    relative_current_gain,
    relative_power_change,
    required_extra_collection,
)
from .spectrum import HC_EV_NM, PHOTONS_PER_WATT_NM, Spectrum


@dataclass(frozen=True)
class Check:
    name: str
    error: float
    limit: float
    unit: str

    @property
    def passed(self):
        return bool(self.error <= self.limit)


class _QuadraticPhotons:
    """Use the alternate interpolation convention in the same cell solver."""

    def __init__(self, spectrum):
        self.spectrum = spectrum
        self.power_w_m2 = spectrum.power_w_m2

    def photons_above(self, energy_ev, order=1):
        return self.spectrum.photons_above(energy_ev, order=2)


@dataclass(frozen=True)
class _MonochromaticLight:
    energy_ev: float
    photon_flux: float = 1e20

    def photons_above(self, energy_ev, order=1):
        return self.photon_flux * (np.asarray(energy_ev) <= self.energy_ev)


def _energy_axis_integrals(spectrum, threshold_ev):
    """Integrate in eV with its Jacobian, interpolating irradiance in nm."""
    edges = HC_EV_NM / spectrum.wavelength_nm[::-1]
    start = max(threshold_ev, edges[0])
    if start >= edges[-1]:
        return 0.0, 0.0
    edges = np.r_[start, edges[edges > start]]
    nodes, weights = np.polynomial.legendre.leggauss(8)
    half = np.diff(edges) / 2
    energies = (edges[:-1] + half)[:, None] + half[:, None] * nodes
    wavelength = HC_EV_NM / energies
    irradiance = np.interp(wavelength, spectrum.wavelength_nm, spectrum.irradiance_w_m2_nm)
    flux = irradiance * wavelength * PHOTONS_PER_WATT_NM * HC_EV_NM / energies**2
    integrated_photons = np.sum(half * (flux @ weights))
    integrated_power = np.sum(half * ((elementary_charge * energies * flux) @ weights))
    return integrated_photons, integrated_power


def _energy_budget(spectrum, eg_ev, max_pairs):
    """Count sub-gap, band-edge and prompt thermalization power at generation."""
    edges = eg_ev * np.arange(1, max_pairs + 1)
    edges = np.append(edges, np.inf)
    band_photons = -np.diff(spectrum.photons_above(edges, order=2))
    band_power = -np.diff(spectrum.power_above(edges))
    stored = eg_ev * elementary_charge * np.arange(1, max_pairs + 1) * band_photons
    heat = band_power - stored
    below_gap = spectrum.power_w_m2 - spectrum.power_above(eg_ev)
    # Independent staircase identity: an m-pair photon crosses m thresholds.
    edge_power = eg_ev * elementary_charge * np.sum(spectrum.photons_above(edges[:-1], order=2))
    residual = spectrum.power_w_m2 - (below_gap + edge_power + np.sum(heat))
    return residual, float(np.min(heat))


def run_validation(spectrum, benchmark_results):
    checks = []

    def record(name, error, limit, unit):
        checks.append(Check(name, float(abs(error)), limit, unit))

    record("G173-03 global incident power", spectrum.power_w_m2 - 1000.370655573442, 1e-7, "W/m2")
    synthetic = Spectrum([500.0, 600.0], [1.0, 1.0])
    expected_photons = PHOTONS_PER_WATT_NM * (550.0**2 - 500.0**2) / 2
    record("Constant-density spectrum cut inside interval, optical power", synthetic.power_above(HC_EV_NM / 550) - 50.0, 1e-11, "W/m2")
    record("Analytic photon flux of a constant-density spectrum", synthetic.photons_above(HC_EV_NM / 550) / expected_photons - 1, 1e-13, "fraction")
    record("500 nm photon energy", HC_EV_NM / 500 - 2.479683968664005, 1e-12, "eV")

    photon_errors = []
    power_errors = []
    for cutoff in (0.0, 0.698, 1.337, 2.75, 3.3):
        flux, power = _energy_axis_integrals(spectrum, cutoff)
        photon_errors.append(abs(spectrum.photons_above(cutoff, order=2) / flux - 1))
        power_errors.append(abs(spectrum.power_above(cutoff) - power))
    record("Wavelength integral vs independent energy-axis photon integral", max(photon_errors), 1e-10, "relative")
    record("Wavelength integral vs independent energy-axis power integral", max(power_errors), 1e-7, "W/m2")

    dark = Spectrum(spectrum.wavelength_nm, np.zeros_like(spectrum.irradiance_w_m2_nm))
    dark_currents = []
    residuals = []
    nonnegative_errors = []
    closure = []
    for result, max_pairs, _ in benchmark_results:
        gap = result.eg_ev
        dark_currents.append(abs(ideal_current_density(dark, gap, 0.0, max_pairs)))
        closure.append(abs(ideal_current_density(spectrum, gap, result.voc_v, max_pairs)))
        residual, min_heat = _energy_budget(spectrum, gap, max_pairs)
        residuals.append(abs(residual))
        nonnegative_errors.append(max(0.0, -min_heat))
    record("No illumination and no bias at thermal equilibrium", max(dark_currents), 1e-12, "A/m2")
    record("Current at open circuit", max(closure), 1e-5, "A/m2")
    record("Solar energy budget closure", max(residuals), 1e-9, "W/m2")
    record("Negative prompt heat across generation channels", max(nonnegative_errors), 1e-9, "W/m2")

    line_gap = 0.625
    count_errors = []
    line_errors = []
    for cap in (1, 2, 20):
        for k in range(1, 9):
            edge = k * line_gap
            for line_energy, count in ((np.nextafter(edge, 0.0), k - 1), (edge, k)):
                light = _MonochromaticLight(line_energy)
                actual = ideal_current_density(light, line_gap, 0.0, cap) / (elementary_charge * light.photon_flux)
                count_errors.append(abs(actual - min(count, cap)))
                line_errors.append(max(0.0, actual * line_gap - line_energy))
    record("Monochromatic threshold and m-pair photocurrent", max(count_errors), 1e-12, "pairs/photon")
    record("Monochromatic line energy available for generated pairs", max(line_errors), 1e-12, "eV")

    for result, max_pairs, target_percent in benchmark_results:
        record(f"Ideal reference, cap {max_pairs} pair(s)", 100 * result.efficiency - target_percent, 0.005, "percentage point")
    ruhle = ideal_cell(spectrum, 1.337, temperature_k=298.15, emitting_faces=2)
    record("Ruhle ordinary cell, 298.15 K and two faces", 100 * ruhle.efficiency - 33.16, 0.005, "percentage point")

    planck_errors = []
    tolerance_errors = []
    interpolation_errors = []
    for result, max_pairs, _ in benchmark_results:
        gap = result.eg_ev
        alternate = ideal_cell(_QuadraticPhotons(spectrum), gap, max_pairs)
        interpolation_errors.append(abs(alternate.efficiency - result.efficiency) * 100)
        for voltage in (0.0, result.vmp_v, gap - 0.02):
            series = radiated_pair_flux(gap, voltage, max_pairs)
            quad = radiated_pair_flux(gap, voltage, max_pairs, integration="quadrature", rtol=1e-12)
            loose = radiated_pair_flux(gap, voltage, max_pairs, rtol=1e-6)
            planck_errors.append(abs(series / quad - 1))
            tolerance_errors.append(abs(loose / series - 1))
    record("Planck integral, series vs adaptive quadrature", max(planck_errors), 2e-10, "relative")
    record("Planck integral, tighten series tolerance from 1e-6 to 1e-10", max(tolerance_errors), 1.1e-6, "relative")
    record("PCE, linear vs quadratic photon interpolation", max(interpolation_errors), 0.002, "percentage point")

    many = next(result for result, max_pairs, _ in benchmark_results if max_pairs == 20)
    cap_errors = []
    for gap in (0.5, many.eg_ev, 1.1):
        cap_errors.append(abs(ideal_cell(spectrum, gap, 12).efficiency - ideal_cell(spectrum, gap, 20).efficiency) * 100)
    record("PCE, increase multiplication cap from 12 to 20", max(cap_errors), 1e-8, "percentage point")

    availability = availability_fraction(spectrum, 1.1, 2.5)
    p = 0.7
    c = 0.6
    gain = relative_current_gain(availability, p, c)
    max_loss = max_external_loss(gain)
    no_meg = [relative_current_gain(availability, 0.0, c), relative_current_gain(availability, p, 0.0)]
    beyond_spectrum = availability_fraction(spectrum, 1.1, 8.0)
    record("No MEG output gain at p=0, c=0, or no available photons", max(*no_meg, beyond_spectrum), 1e-15, "fraction")
    record("No MEG with external loss returns just the penalty", relative_power_change(no_meg[0], 0.05) + 0.05, 1e-15, "fraction")
    record("Break-even output equality", relative_power_change(gain, max_loss), 1e-15, "fraction")
    record("Inverting break-even yields original conditional collection", required_extra_collection(availability, p, max_loss) - c, 1e-14, "fraction")
    try:
        availability_fraction(spectrum, 1.1, np.nextafter(2.0, 0.0))
    except ValueError:
        record("Simplified model rejects two-pair thresholds below 2 Eg", 0, 0, "violations")
    else:
        record("Simplified model rejects two-pair thresholds below 2 Eg", 1, 0, "violations")
    return checks
