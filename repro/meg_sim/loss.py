"""Power trade-offs for a same-bandgap cell that can collect one extra pair."""

from __future__ import annotations

import numpy as np
from numpy.typing import ArrayLike, NDArray


def _bounded_values(
    values: ArrayLike,
    name: str,
    minimum: float,
    maximum: float = np.inf,
) -> NDArray[np.float64]:
    values = np.asarray(values, dtype=float)
    if np.any(~np.isfinite(values) | (values < minimum) | (values > maximum)):
        raise ValueError(f"{name} must be finite and between {minimum} and {maximum}")
    return values


def availability_fraction(spectrum, gap_ev: ArrayLike, threshold_ratio: ArrayLike):
    """Fraction of above-gap photons that also exceed the MEG threshold.

    The reference absorber collects one pair for every photon at or above
    its gap. The threshold ratio is E_th/E_g and must be at least two.
    The ratio is defined only where the spectrum supplies above-gap photons.
    """
    gap_ev = _bounded_values(gap_ev, "gap_ev", 0.0)
    if np.any(gap_ev == 0):
        raise ValueError("gap_ev must be positive")
    threshold_ratio = _bounded_values(threshold_ratio, "threshold_ratio", 2.0)
    with np.errstate(over="ignore"):
        threshold_ev = gap_ev * threshold_ratio
    if np.any(~np.isfinite(threshold_ev)):
        raise ValueError("MEG threshold energy must be finite")

    above_gap = spectrum.photons_above(gap_ev, order=1)
    if np.any(above_gap <= 0):
        raise ValueError("gap_ev must have positive above-gap photon flux")
    return spectrum.photons_above(threshold_ev, order=1) / above_gap


def relative_current_gain(
    availability: ArrayLike,
    extra_probability: ArrayLike,
    extra_collection: ArrayLike,
):
    """Fractional short-circuit current gain over the same-gap reference.

    Inputs are fractions in [0, 1]. Collection is conditional on generation
    of the extra pair. The first pair is collected in both cells.
    """
    availability = _bounded_values(availability, "availability", 0.0, 1.0)
    extra_probability = _bounded_values(extra_probability, "extra_probability", 0.0, 1.0)
    extra_collection = _bounded_values(extra_collection, "extra_collection", 0.0, 1.0)
    return availability * extra_probability * extra_collection


def relative_power_change(current_gain: ArrayLike, external_loss: ArrayLike):
    """Fractional change in maximum power for a fractional drop in Voc × FF."""
    current_gain = _bounded_values(current_gain, "current_gain", 0.0)
    external_loss = _bounded_values(external_loss, "external_loss", 0.0, 1.0)
    return current_gain * (1.0 - external_loss) - external_loss


def max_external_loss(current_gain: ArrayLike):
    """Fractional drop in Voc × FF at which both cells give equal power."""
    current_gain = _bounded_values(current_gain, "current_gain", 0.0)
    return current_gain / (1.0 + current_gain)


def required_extra_collection(
    availability: ArrayLike,
    extra_probability: ArrayLike,
    external_loss: ArrayLike,
    target_gain: ArrayLike = 0.0,
):
    """Minimum extra-pair collection needed for a nonnegative power target.

    A result above one means the target is infeasible at the specified values.
    Infinity represents a positive required contribution with no available gain.
    """
    available_gain = relative_current_gain(availability, extra_probability, 1.0)
    external_loss = _bounded_values(external_loss, "external_loss", 0.0, 1.0)
    target_gain = _bounded_values(target_gain, "target_gain", 0.0)
    required_gain = external_loss + target_gain
    available_gain, required_gain = np.broadcast_arrays(
        available_gain * (1.0 - external_loss), required_gain,
    )
    return np.divide(
        required_gain,
        available_gain,
        out=np.where(required_gain == 0.0, 0.0, np.inf),
        where=available_gain > 0.0,
    )
