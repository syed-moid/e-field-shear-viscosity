"""Measured zone-centre soft-mode inputs at zero field.

Damping conventions (each converted once, in ``efshear.units.hwhm_rad_s``):

- Vogt, Phys. Rev. B 51, 8046 (1995), Fig. 6, as read in the zero-field study
  (``data/paper1/softmode_inputs_SrTiO3.csv``): the plotted damping gamma is a full width; that file stores
  Gamma_HWHM = gamma/2 in cm^-1 ("Damping column converted full-gamma -> HWHM ... on import"). Read here as an HWHM.
  This is the reference reading.
- Vogt (1995), second digitisation (``data/literature/STO/vogt_1995/gamma_T.csv``): the plotted gamma in meV, read
  as a full width in the transport study's extraction log ("gamma = FWHM => Gamma_HWHM = gamma/2"). Read as FWHM.
- Yamada and Shirane, J. Phys. Soc. Jpn. 26, 396 (1969), Eq. (7): the cross-section is proportional to
  Gamma / [(omega - omega_1(q))^2 + Gamma^2], so hbar Gamma (Fig. 6, meV) is the half width at half maximum.
  Read as HWHM. Omega from Table II (``material == "SrTiO3"``, ``condition_direction == "q_0_TO_soft"``); the file
  also holds BaTiO3 schematic rows, which are excluded explicitly.
"""

from pathlib import Path

import numpy as np
import pandas as pd

from efshear.units import hwhm_rad_s, to_rad_s

__all__ = [
    "DATA",
    "paper1_vogt",
    "tc_vogt",
    "yamada_shirane_omega",
    "yamada_shirane_gamma",
    "interp",
]

DATA = Path(__file__).resolve().parents[2] / "data"


def paper1_vogt():
    """Vogt (1995) as read in the zero-field study: dict of DataFrames (T_K, value_cm1, rad_s) per quantity.

    Keys: omega_F1u, omega_A2u, omega_Eu (angular frequency) and Gamma (angular HWHM).
    """
    frame = pd.read_csv(DATA / "paper1" / "softmode_inputs_SrTiO3.csv", comment="#")
    out = {}
    for quantity, key in (("omega_F1u_cm1", "omega_F1u"), ("omega_A2u_cm1", "omega_A2u"),
                          ("omega_Eu_cm1", "omega_Eu")):
        part = frame[frame["quantity"] == quantity][["T_K", "value_cm1"]].copy()
        part["rad_s"] = to_rad_s(part["value_cm1"].to_numpy(float), "cm-1")
        out[key] = part.reset_index(drop=True)
    part = frame[frame["quantity"] == "Gamma_HWHM_cm1"][["T_K", "value_cm1"]].copy()
    part["rad_s"] = hwhm_rad_s(part["value_cm1"].to_numpy(float), "cm-1", "hwhm")
    out["Gamma"] = part.reset_index(drop=True)
    return out


def tc_vogt():
    """Second digitisation of Vogt (1995): (omega frame with rad_s, gamma frame with Gamma_rad_s as HWHM)."""
    base = DATA / "literature" / "STO" / "vogt_1995"
    omega = pd.read_csv(base / "omega_T.csv")
    omega["rad_s"] = to_rad_s(omega["Omega_meV"].to_numpy(float), "meV")
    gamma = pd.read_csv(base / "gamma_T.csv")
    gamma["Gamma_rad_s"] = hwhm_rad_s(gamma["gamma_meV"].to_numpy(float), "meV", "fwhm")
    return omega, gamma


def yamada_shirane_omega():
    """Yamada-Shirane Table II: zone-centre soft-mode energy (SrTiO3 only), with angular frequency."""
    frame = pd.read_csv(DATA / "literature" / "STO" / "yamada_shirane_1969" / "omega_T.csv")
    frame = frame[(frame["material"] == "SrTiO3") & (frame["condition_direction"] == "q_0_TO_soft")].copy()
    frame["rad_s"] = to_rad_s(frame["omega_meV"].to_numpy(float), "meV")
    return frame.sort_values("T_K").reset_index(drop=True)


def yamada_shirane_gamma():
    """Yamada-Shirane Fig. 6: intrinsic width hbar Gamma (HWHM, meV), with angular HWHM."""
    frame = pd.read_csv(DATA / "literature" / "STO" / "yamada_shirane_1969" / "gamma_T.csv")
    frame["Gamma_rad_s"] = hwhm_rad_s(frame["gamma_meV"].to_numpy(float), "meV", "hwhm")
    return frame.sort_values("T_K").reset_index(drop=True)


def interp(x, xp, fp):
    """Linear interpolation on sorted abscissae; NaN outside the data range (no extrapolation)."""
    order = np.argsort(xp)
    xp, fp = np.asarray(xp, float)[order], np.asarray(fp, float)[order]
    return np.interp(x, xp, fp, left=np.nan, right=np.nan)
