"""Integration of the G173 global-tilt tabulation on its native wavelength grid."""

import csv
import io
from dataclasses import dataclass, field
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from scipy.constants import c, elementary_charge, h

HC_EV_NM = h * c / elementary_charge * 1e9
PHOTONS_PER_WATT_NM = 1e-9 / (h * c)


@dataclass(frozen=True)
class _CumulativeIntegral:
    """Antiderivative of piecewise polynomials with local wavelength offsets."""

    wavelength: np.ndarray
    coefficients: np.ndarray
    cumulative: np.ndarray

    @classmethod
    def create(cls, wavelength, density, slope, curvature):
        coefficients = np.array([np.zeros_like(density), density, slope / 2, curvature / 3])
        areas = np.polynomial.polynomial.polyval(np.diff(wavelength), coefficients, tensor=False)
        return cls(wavelength, coefficients, np.r_[0.0, np.cumsum(areas)])

    def at(self, wavelength):
        cutoff = np.clip(wavelength, self.wavelength[0], self.wavelength[-1])
        i = np.clip(np.searchsorted(self.wavelength, cutoff, side="right") - 1, 0, len(self.wavelength) - 2)
        partial = np.polynomial.polynomial.polyval(cutoff - self.wavelength[i], self.coefficients[:, i], tensor=False)
        return self.cumulative[i] + partial


@dataclass(frozen=True)
class Spectrum:
    """Wavelength samples in nm and global irradiance in W m^-2 nm^-1."""

    wavelength_nm: np.ndarray
    irradiance_w_m2_nm: np.ndarray
    photon_flux_m2_s_nm: np.ndarray = field(init=False, repr=False)
    _power: _CumulativeIntegral = field(init=False, repr=False)
    _photons_linear: _CumulativeIntegral = field(init=False, repr=False)
    _photons_quadratic: _CumulativeIntegral = field(init=False, repr=False)

    def __post_init__(self):
        wavelength = np.array(self.wavelength_nm, dtype=float, copy=True)
        irradiance = np.array(self.irradiance_w_m2_nm, dtype=float, copy=True)
        if wavelength.ndim != 1 or irradiance.shape != wavelength.shape or wavelength.size < 2:
            raise ValueError("Provide at least two matching wavelength and irradiance samples.")
        width = np.diff(wavelength)
        if not np.all(np.isfinite(wavelength)) or np.any(wavelength <= 0) or np.any(width <= 0):
            raise ValueError("Wavelengths must be finite, positive, and strictly increasing.")
        if not np.all(np.isfinite(irradiance)) or np.any(irradiance < 0):
            raise ValueError("Irradiance must be finite and nonnegative.")

        photon_flux = PHOTONS_PER_WATT_NM * wavelength * irradiance
        for name, values in (
            ("wavelength_nm", wavelength),
            ("irradiance_w_m2_nm", irradiance),
            ("photon_flux_m2_s_nm", photon_flux),
        ):
            values.setflags(write=False)
            object.__setattr__(self, name, values)

        irradiance_slope = np.diff(irradiance) / width
        zero = np.zeros_like(width)
        object.__setattr__(self, "_power", _CumulativeIntegral.create(wavelength, irradiance[:-1], irradiance_slope, zero))
        object.__setattr__(self, "_photons_linear", _CumulativeIntegral.create(wavelength, photon_flux[:-1], np.diff(photon_flux) / width, zero))
        object.__setattr__(
            self,
            "_photons_quadratic",
            _CumulativeIntegral.create(
                wavelength,
                photon_flux[:-1],
                PHOTONS_PER_WATT_NM * (irradiance[:-1] + wavelength[:-1] * irradiance_slope),
                PHOTONS_PER_WATT_NM * irradiance_slope,
            ),
        )

    @classmethod
    def from_file(cls, path):
        """Read the original NLR zip or the extracted ASTM G173-03 CSV."""
        path = Path(path)
        if path.suffix.lower() == ".zip":
            with ZipFile(path) as archive, archive.open("ASTMG173.csv") as raw:
                return cls._from_csv(io.TextIOWrapper(raw, encoding="utf-8-sig", newline=""))
        with path.open(encoding="utf-8-sig", newline="") as stream:
            return cls._from_csv(stream)

    @classmethod
    def _from_csv(cls, stream):
        reader = csv.reader(stream)
        next(reader, None)
        header = next(reader, [])
        columns = [index for index, title in enumerate(header) if "global" in title.lower()]
        if len(columns) != 1 or columns[0] == 0:
            raise ValueError("Expected ASTM G173 metadata followed by wavelength and Global Tilt columns.")
        data = np.array([(float(row[0]), float(row[columns[0]])) for row in reader if row])
        if data.size == 0:
            raise ValueError("The ASTM table contains no data rows.")
        return cls(data[:, 0], data[:, 1])

    @property
    def power_w_m2(self):
        return float(self._power.cumulative[-1])

    @staticmethod
    def _cutoff_nm(energy_ev):
        energy = np.asarray(energy_ev, dtype=float)
        if np.any(np.isnan(energy)) or np.any(energy < 0):
            raise ValueError("Photon energy in eV must be nonnegative.")
        return np.divide(HC_EV_NM, energy, out=np.full_like(energy, np.inf), where=energy != 0)

    def photons_above(self, energy_ev, order=1):
        """Return photons m^-2 s^-1 above the cutoff, splitting the endpoint bin.

        Order 1 interpolates sampled photon flux linearly. Order 2 interpolates
        irradiance linearly and then converts to photon flux (quadratic per bin).
        """
        if order not in (1, 2):
            raise ValueError("Photon interpolation order must be 1 or 2.")
        integral = self._photons_linear if order == 1 else self._photons_quadratic
        return integral.at(self._cutoff_nm(energy_ev))

    def power_above(self, energy_ev):
        """Return incident power in W m^-2 above the cutoff."""
        return self._power.at(self._cutoff_nm(energy_ev))
