"""Radiative detailed balance for a single junction with ideal multiplication."""

from dataclasses import dataclass
from math import exp, expm1, isfinite, log, nextafter, pi
from numbers import Integral
from typing import Protocol

import numpy as np
from scipy.constants import Boltzmann, c, elementary_charge, h
from scipy.integrate import quad
from scipy.optimize import brentq, minimize_scalar


class _Spectrum(Protocol):
    @property
    def power_w_m2(self) -> float: ...

    def photons_above(self, energy_ev: np.ndarray, order: int = 1) -> np.ndarray: ...


@dataclass(frozen=True)
class IdealCellResult:
    """Electrical performance of the radiative-limit cell."""

    eg_ev: float
    efficiency: float
    jsc_a_m2: float
    voc_v: float
    vmp_v: float
    jmp_a_m2: float
    fill_factor: float

    @property
    def max_power_w_m2(self) -> float:
        return self.vmp_v * self.jmp_a_m2


def _quadrature_band(lower: float, width: float, distance: float, rtol: float) -> float:
    """Integrate the Planck spectrum in units of kT above the band's lower edge."""
    band_integral = 0.0
    offset_start = 0.0
    if distance < 0.1:
        # In this variable the Bose factor is the Jacobian, which avoids the
        # narrow peak near E = mu at forward biases close to the band gap.
        def transformed_integrand(log_vacancy: float) -> float:
            offset = -log(-expm1(log_vacancy)) - distance
            return (lower + offset) ** 2

        offset_start = min(width, 1.0)
        start = log(-expm1(-distance))
        end = log(-expm1(-distance - offset_start))
        band_integral, _ = quad(transformed_integrand, start, end, epsabs=0.0, epsrel=rtol)
        if offset_start == width:
            return band_integral

    def integrand(offset: float) -> float:
        return (lower + offset) ** 2 * exp(-offset) / -expm1(-distance - offset)

    # A decay length here is kT. The omitted integral beyond 50 kT is
    # smaller than floating-point resolution even for a vanishing gap.
    value, _ = quad(integrand, offset_start, min(width, 50.0), epsabs=0.0, epsrel=rtol)
    return band_integral + exp(-distance) * value


def _series_band(lower: float, width: float, distance: float, rtol: float) -> float:
    """Integrate by expanding the Bose factor and integrating each exponential."""
    if distance < 0.1 or width < 1e-4:
        return _quadrature_band(lower, width, distance, rtol)

    upper = lower + width
    has_upper_edge = isfinite(upper)
    ratio = exp(-distance)
    remainder_factor = ratio / -expm1(-distance)
    exponential = 1.0
    integral = 0.0
    n = 1
    while True:
        inv_n = 1.0 / n
        coefficient = inv_n * (lower ** 2 + 2 * inv_n * (lower + inv_n))
        if has_upper_edge:
            coefficient -= (
                exp(-n * width) * inv_n * (upper ** 2 + 2 * inv_n * (upper + inv_n))
            )
        term = exponential * coefficient
        integral += term
        if term * remainder_factor <= rtol * integral:
            return ratio * integral
        exponential *= ratio
        n += 1


@dataclass(frozen=True)
class _Radiation:
    eg_ev: float
    max_pairs: int
    temperature_k: float
    emitting_faces: int
    integration: str
    rtol: float

    def __post_init__(self) -> None:
        if not isfinite(self.eg_ev) or self.eg_ev <= 0:
            raise ValueError("The band gap must be positive and finite.")
        if not isfinite(self.temperature_k) or self.temperature_k <= 0:
            raise ValueError("The cell temperature must be positive and finite.")
        if (
            isinstance(self.max_pairs, bool)
            or not isinstance(self.max_pairs, Integral)
            or self.max_pairs < 1
        ):
            raise ValueError("max_pairs must be a positive integer.")
        if self.emitting_faces not in (1, 2):
            raise ValueError("Specify one or two emitting faces.")
        if self.integration not in ("series", "quadrature"):
            raise ValueError("integration must be 'series' or 'quadrature'.")
        if not 2e-14 <= self.rtol < 1:
            raise ValueError("rtol must be at least 2e-14 and below 1.")

    @property
    def thermal_voltage(self) -> float:
        return Boltzmann * self.temperature_k / elementary_charge

    def flux(self, voltage_v: float) -> float:
        if not isfinite(voltage_v) or voltage_v >= self.eg_ev:
            raise ValueError("The voltage must be finite and below Eg/q.")

        thermal_energy_j = Boltzmann * self.temperature_k
        scaled_gap = self.eg_ev / self.thermal_voltage
        voltage_distance = (self.eg_ev - voltage_v) / self.thermal_voltage
        integrate_band = _series_band if self.integration == "series" else _quadrature_band
        pair_flux = 0.0

        for m in range(1, self.max_pairs + 1):
            # The capped final band extends to infinity. Each emitted photon
            # reverses the generation of m pairs, with chemical potential mqV.
            width = scaled_gap if m < self.max_pairs else float("inf")
            pair_flux += m * integrate_band(m * scaled_gap, width, m * voltage_distance, self.rtol)

        hemisphere_scale = 2 * pi * thermal_energy_j ** 3 / (h ** 3 * c ** 2)
        return self.emitting_faces * hemisphere_scale * pair_flux

    def photocurrent(self, spectrum: _Spectrum) -> float:
        # The staircase is a sum of unit steps at m Eg.
        thresholds_ev = self.eg_ev * np.arange(1, self.max_pairs + 1)
        pair_flux = np.sum(spectrum.photons_above(thresholds_ev))
        return elementary_charge * float(pair_flux)


def radiated_pair_flux(
    eg_ev: float,
    voltage_v: float,
    max_pairs: int = 1,
    temperature_k: float = 300.0,
    emitting_faces: int = 1,
    integration: str = "series",
    *,
    rtol: float = 1e-10,
) -> float:
    """Return total emitted pair-equivalent flux in pairs per m² per second.

    The value includes equilibrium thermal emission. The solar input is
    independent of whether the rear face also exchanges thermal radiation.
    """
    radiation = _Radiation(eg_ev, max_pairs, temperature_k, emitting_faces, integration, rtol)
    return radiation.flux(voltage_v)


def ideal_current_density(
    spectrum: _Spectrum,
    eg_ev: float,
    voltage_v: float,
    max_pairs: int = 1,
    temperature_k: float = 300.0,
    emitting_faces: int = 1,
    integration: str = "series",
    *,
    rtol: float = 1e-10,
) -> float:
    """Return the net current density in A/m², positive for power generation."""
    radiation = _Radiation(eg_ev, max_pairs, temperature_k, emitting_faces, integration, rtol)
    net_radiated_flux = radiation.flux(voltage_v) - radiation.flux(0.0)
    return radiation.photocurrent(spectrum) - elementary_charge * net_radiated_flux


def ideal_cell(
    spectrum: _Spectrum,
    eg_ev: float,
    max_pairs: int = 1,
    temperature_k: float = 300.0,
    emitting_faces: int = 1,
    integration: str = "series",
    *,
    rtol: float = 1e-10,
) -> IdealCellResult:
    """Solve the open-circuit voltage and maximum power under a solar spectrum."""
    radiation = _Radiation(eg_ev, max_pairs, temperature_k, emitting_faces, integration, rtol)
    jsc = radiation.photocurrent(spectrum)
    if jsc == 0.0:
        return IdealCellResult(eg_ev, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0)

    equilibrium_flux = radiation.flux(0.0)

    def current(voltage: float) -> float:
        return jsc - elementary_charge * (radiation.flux(voltage) - equilibrium_flux)

    upper_voltage = max(eg_ev / 2, eg_ev - radiation.thermal_voltage)
    if current(upper_voltage) > 0:
        upper_voltage = nextafter(eg_ev, 0.0)
    voc = brentq(current, 0.0, upper_voltage)
    maximum = minimize_scalar(
        lambda voltage: -voltage * current(voltage),
        bounds=(0.0, voc),
        method="bounded",
        options={"xatol": 1e-12},
    )
    if not maximum.success:
        raise RuntimeError("Unable to find the maximum power point.")
    vmp = maximum.x
    jmp = current(vmp)
    max_power = vmp * jmp
    return IdealCellResult(
        eg_ev=eg_ev,
        efficiency=max_power / spectrum.power_w_m2,
        jsc_a_m2=jsc,
        voc_v=voc,
        vmp_v=vmp,
        jmp_a_m2=jmp,
        fill_factor=max_power / (voc * jsc),
    )
