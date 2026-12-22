"""Reader and re-evaluation of the zero-field 300 K mode table of the earlier study.

Source: ``data/paper1/mode_table_SrTiO3_300K_v6.csv`` (lattice-shear-viscosity v3.1). Convention of that study
(``scripts/compute_eta_SrTiO3.py`` at v3.1: ``A_PBESOL``/``V_CELL`` lines 135-136, ``norm`` line 1001):

    eta_xyxy = sum_m (hbar omega_m)^2 gamma_m^2 n_m (n_m + 1) tau_m / (V_cell N_q k_B T),

with V_cell = (3.8930 Angstrom)^3 (five-atom PBEsol cell), N_q = 11^3 points of equal weight 1/N_q, omega and the
angular HWHM Gamma converted from cm^-1 with 2 pi c (100 cm/m), and tau the stress-correlator time
1/(2 Gamma) + 2 Gamma/omega^2. The table stores inputs and outputs to six significant figures, so a per-mode
re-evaluation agrees only to the rounding level; ``rounding_bound`` gives that level to first order.
"""

from dataclasses import dataclass
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.constants import Boltzmann as K_B
from scipy.constants import hbar as HBAR
from scipy.constants import speed_of_light

from latvisc.viscosity import bose_einstein, shear_viscosity, tau_two_pole_stress

__all__ = [
    "A_CELL_M",
    "V_CELL_M3",
    "MESH_N",
    "N_Q",
    "CM1_TO_RAD_S",
    "MODE_TABLE",
    "ModeTable",
    "read_mode_table",
    "mode_contributions",
    "total_viscosity",
    "rounding_bound",
    "quantity_rounding_bound",
]

A_CELL_M = 3.8930e-10
V_CELL_M3 = A_CELL_M**3
MESH_N = 11
N_Q = MESH_N**3
CM1_TO_RAD_S = 2.0 * np.pi * speed_of_light * 100.0
MODE_TABLE = Path(__file__).resolve().parents[2] / "data" / "paper1" / "mode_table_SrTiO3_300K_v6.csv"


@dataclass(frozen=True)
class ModeTable:
    """Mode table with its header comment lines (without the leading '# ') and the stored total, Pa s."""

    frame: pd.DataFrame
    header: tuple
    eta_total_Pas: float
    temperature_K: float = 300.0


def read_mode_table(path=MODE_TABLE):
    """Read the mode table, keeping the header comments as metadata."""
    path = Path(path)
    header = []
    with path.open(encoding="utf-8") as handle:
        for line in handle:
            if not line.startswith("#"):
                break
            header.append(line[1:].strip())
    total = None
    for line in header:
        if "eta_xyxy(300 K) =" in line:
            total = float(line.split("eta_xyxy(300 K) =")[1].split("Pa s")[0])
    if total is None:
        raise ValueError(f"no stored eta_xyxy(300 K) in the header of {path}")
    frame = pd.read_csv(path, comment="#")
    return ModeTable(frame=frame, header=tuple(header), eta_total_Pas=total)


def _arrays(frame):
    omega = frame["omega_used_cm1"].to_numpy(float) * CM1_TO_RAD_S
    linewidth = frame["Gamma_hwhm_cm1"].to_numpy(float) * CM1_TO_RAD_S
    gamma = frame["gamma_C"].to_numpy(float)
    return omega, linewidth, gamma


def mode_contributions(frame, temperature_K=300.0):
    """Per-mode eta contribution (Pa s), stress time (ps) and n(n+1), recomputed from omega, Gamma and gamma_C."""
    omega, linewidth, gamma = _arrays(frame)
    tau = tau_two_pole_stress(omega, linewidth)
    n = bose_einstein(omega, temperature_K)
    nn1 = n * (n + 1.0)
    eta = (HBAR * omega) ** 2 * gamma**2 * nn1 * tau / (V_CELL_M3 * N_Q * K_B * temperature_K)
    return eta, tau * 1e12, nn1


def total_viscosity(frame, temperature_K=300.0):
    """Total eta_xyxy (Pa s) through latvisc.viscosity.shear_viscosity with volume V_cell * N_q."""
    omega, linewidth, gamma = _arrays(frame)
    return shear_viscosity(omega, gamma, tau_two_pole_stress(omega, linewidth), V_CELL_M3 * N_Q, temperature_K)


def _half_ulp_6sf(values):
    """Relative half unit in the sixth significant figure."""
    x = np.abs(np.asarray(values, float))
    return 0.5 * 10.0 ** (np.floor(np.log10(x)) - 5) / x


def rounding_bound(frame, temperature_K=300.0, step=1e-6):
    """First-order relative bound on |recomputed/stored - 1| from six-significant-figure storage.

    Sums |d ln eta / d ln x| times the relative half-ulp of x for x = omega_used, Gamma_hwhm, gamma_C (the last with
    logarithmic sensitivity 2), plus the half-ulp of the stored eta_contrib itself.
    """
    base, _, _ = mode_contributions(frame, temperature_K)
    bound = 2.0 * _half_ulp_6sf(frame["gamma_C"]) + _half_ulp_6sf(frame["eta_contrib_Pas"])
    for column in ("omega_used_cm1", "Gamma_hwhm_cm1"):
        shifted = frame.copy()
        shifted[column] = shifted[column] * (1.0 + step)
        eta, _, _ = mode_contributions(shifted, temperature_K)
        bound = bound + np.abs(np.log(eta / base) / step) * _half_ulp_6sf(frame[column])
    return bound


_QUANTITY = {
    # name: (index in mode_contributions output, stored column, inputs it depends on)
    "tau_stress": (1, "tau_stress_ps", ("omega_used_cm1", "Gamma_hwhm_cm1")),
    "n_n_plus_1": (2, "n_n_plus_1", ("omega_used_cm1",)),
}


def quantity_rounding_bound(frame, quantity, temperature_K=300.0, step=1e-6):
    """First-order relative bound for the per-mode tau_stress or n(n+1), as ``rounding_bound`` does for eta.

    Sums |d ln y / d ln x| times the relative half-ulp of each six-figure input x the quantity depends on, plus the
    half-ulp of the stored value of y itself. ``quantity`` is "tau_stress" or "n_n_plus_1".
    """
    index, stored, inputs = _QUANTITY[quantity]
    base = mode_contributions(frame, temperature_K)[index]
    bound = _half_ulp_6sf(frame[stored])
    for column in inputs:
        shifted = frame.copy()
        shifted[column] = shifted[column] * (1.0 + step)
        value = mode_contributions(shifted, temperature_K)[index]
        bound = bound + np.abs(np.log(value / base) / step) * _half_ulp_6sf(frame[column])
    return bound
