"""Unit and linewidth-convention conversions.

All damping enters calculations as the angular half width at half maximum Gamma (rad/s), the convention of the
zero-field study: a cyclic HWHM d in THz gives Gamma = 2 pi 1e12 d; an HWHM in cm^-1 gives Gamma = 2 pi c 100 d; an
energy HWHM hbar Gamma in meV gives Gamma = E / hbar. A full width is halved here and nowhere else.
"""

from math import pi

from scipy.constants import electron_volt, hbar, speed_of_light

__all__ = ["CM1_TO_RAD_S", "MEV_TO_RAD_S", "THZ_TO_RAD_S", "MEV_TO_CM1", "to_rad_s", "hwhm_rad_s"]

CM1_TO_RAD_S = 2.0 * pi * speed_of_light * 100.0
MEV_TO_RAD_S = 1e-3 * electron_volt / hbar
THZ_TO_RAD_S = 2.0 * pi * 1e12
MEV_TO_CM1 = MEV_TO_RAD_S / CM1_TO_RAD_S

_FACTORS = {"cm-1": CM1_TO_RAD_S, "meV": MEV_TO_RAD_S, "THz": THZ_TO_RAD_S, "rad/s": 1.0}


def to_rad_s(value, unit):
    """Angular frequency (rad/s) from a frequency or energy in cm-1, meV, cyclic THz or rad/s."""
    try:
        return value * _FACTORS[unit]
    except KeyError:
        raise ValueError(f"unknown unit {unit!r}; expected one of {sorted(_FACTORS)}") from None


def hwhm_rad_s(value, unit, width):
    """Angular HWHM Gamma (rad/s) from a published width.

    ``width`` states what the source tabulates: ``"hwhm"`` (half width at half maximum) or ``"fwhm"`` (full width,
    halved here once).
    """
    if width == "hwhm":
        return to_rad_s(value, unit)
    if width == "fwhm":
        return 0.5 * to_rad_s(value, unit)
    raise ValueError(f"width must be 'hwhm' or 'fwhm', not {width!r}")
