"""Tetragonal zero-field reference for the field response below the antiferrodistortive transition.

Zero-field branches: the polar soft mode splits below about 105 K into E_u (polarisation perpendicular to the
tetragonal axis c) and A_2u (along c). Their frequencies are those of H. Vogt, Phys. Rev. B 51, 8046 (1995), Fig. 6,
in the reading of S. Moid, Eur. Phys. J. B 99, 187 (2026) (data/paper1/softmode_inputs_SrTiO3.csv), linearly
interpolated and never extrapolated: E_u 11.50-80.49 K, A_2u 11.06-79.87 K. Vogt's hyper-Raman sample is itself a
domain average; the branch assignment follows that reading.

Single-domain geometries under a field E along z (``GEOMETRIES``):
- "c_par_E" (c along z, point group 4mm): z = A_2u (field-parallel), x = y = E_u.
- "c_perp_E_x" and "c_perp_E_y" (c along x or y, point group mm2): z = E_u-like (field-parallel), the axis along c is
  A_2u and the remaining perpendicular axis E_u.
Field shift (calibrated quantum-paraelectric model, src/efshear/landau_qpe.py, re-fitted with the tetragonal
zero-field stiffness): the field-parallel mode has stiffness a1_par(T) = Omega_par(T)^2/kappa; P_z solves
2 a1_par P + 4 a11 P^3 = E; Omega_par(E)^2 = Omega_par(0)^2 + kappa 6 a11 P^2. For each perpendicular member
Omega(E)^2 = Omega(0)^2 + kappa a12 P^2 (case "landau", a12 = a11 x 1.37/1.70), + 0 ("zero", null test) or
+ kappa 6 a11 P^2 ("parallel", deliberately strong control). a11 is re-fitted per geometry with the common-gap fit
(landau_qpe.fit_a11_common) at the 2 K stiffness of that geometry's field-parallel mode: for E_u-like the calibrated
model a1(2 K) (fitted to E_u, F_1u and the 2 K neutron gap); for A_2u the Barrett form fitted in the same way to
Vogt's A_2u (below 105 K) and F_1u (at or above 110 K) and evaluated at 2 K (a model value; no A_2u data below
11 K). This is a model with stated inputs; the assignment of the neutron gap to a branch and domain is not known.

Shear channels in each geometry (allowed forms from src/efshear/symmetry.py, field_group):
- c_par_E: xy couples x and y (degenerate E_u pair); xz couples x (E_u) and z (A_2u); yz the same.
- c_perp_E_x: xy couples x (A_2u) and y (E_u); xz couples x (A_2u) and z (E_u-like); yz couples y (E_u) and z.
- c_perp_E_y: xy couples x (E_u) and y (A_2u); xz couples x (E_u) and z; yz couples y (A_2u) and z.
Domain average with fraction f of c_par_E domains and (1 - f)/2 of each perpendicular orientation (``domain_pairs``):
an arithmetic average of the coefficient (uniform strain), stated as an assumption.
"""

from functools import lru_cache
from math import sqrt
from pathlib import Path

import numpy as np
import pandas as pd

from . import landau_qpe as q

__all__ = [
    "VOGT",
    "GEOMETRIES",
    "branch_omega_cm1",
    "omega_eu_cm1",
    "omega_a2u_cm1",
    "a2u_barrett",
    "a1_par_2K",
    "geometry_a11",
    "geometry_a11_tied",
    "TREATMENTS",
    "treatment_a11",
    "polarisation_z",
    "field_gaps",
    "channel_pairs",
    "domain_pairs",
]

VOGT = Path(__file__).resolve().parents[2] / "data" / "paper1" / "softmode_inputs_SrTiO3.csv"
GEOMETRIES = ("c_par_E", "c_perp_E_x", "c_perp_E_y")
F1U_MIN_K, SPLIT_MAX_K = 110.0, 105.0


@lru_cache(maxsize=None)
def _series(quantity):
    v = pd.read_csv(VOGT, comment="#")
    s = v[v.quantity == quantity].sort_values("T_K")
    return s.T_K.to_numpy(float), s.value_cm1.to_numpy(float)


def branch_omega_cm1(branch, T):
    """Vogt E_u or A_2u frequency (cm^-1) at T, linear interpolation; None outside the digitised range."""
    t, w = _series({"Eu": "omega_Eu_cm1", "A2u": "omega_A2u_cm1"}[branch])
    if not t.min() <= T <= t.max():
        return None
    return float(np.interp(T, t, w))


def omega_eu_cm1(T):
    return branch_omega_cm1("Eu", T)


def omega_a2u_cm1(T):
    return branch_omega_cm1("A2u", T)


@lru_cache(maxsize=None)
def a2u_barrett():
    """Barrett fit (landau_qpe.fit_barrett) to Vogt A_2u below 105 K and F_1u at or above 110 K."""
    a2u_t, a2u_w = _series("omega_A2u_cm1")
    f_t, f_w = _series("omega_F1u_cm1")
    keep = f_t >= F1U_MIN_K
    return q.fit_barrett(np.r_[a2u_t[a2u_t < SPLIT_MAX_K], f_t[keep]], np.r_[a2u_w[a2u_t < SPLIT_MAX_K], f_w[keep]])


def a1_par_2K(geometry):
    """2 K stiffness of the field-parallel mode of ``geometry`` (SI): E_u-like -> calibrated model a1(2 K);
    A_2u -> Barrett fit to A_2u and F_1u at 2 K, divided by kappa."""
    if geometry == "c_par_E":
        fit = a2u_barrett()
        return fit.kappa_a * q.barrett(2.0, fit.t1, fit.t0) / q.KAPPA
    if geometry in GEOMETRIES:
        return q.a1(2.0)
    raise ValueError(f"geometry must be one of {GEOMETRIES}")


@lru_cache(maxsize=None)
def geometry_a11(geometry):
    """a11 re-fitted with the common-gap fit at the 2 K stiffness of the geometry's field-parallel mode."""
    return q.fit_a11_common(a1_value=a1_par_2K(geometry))


@lru_cache(maxsize=None)
def geometry_a11_tied(geometry):
    """a11 with the field-fit intercept tied to the model 2 K gap of the geometry's field-parallel mode."""
    return q.fit_a11_tied(a1_value=a1_par_2K(geometry))


#: Calibration treatments of the per-geometry quartic coefficient: "free_scale" (the common-gap fit with a free
#: intercept at the geometry's field-parallel 2 K stiffness; it fixes a11/a1^3, so the two geometry values are not
#: independent measurements), "shared_b" (one a11, the central cubic-model value, for every geometry) and
#: "tied_scale" (intercept tied to the geometry's model 2 K gap).
TREATMENTS = ("free_scale", "shared_b", "tied_scale")


def treatment_a11(treatment, geometry):
    """a11 (SI) of ``geometry`` under a calibration treatment."""
    if treatment == "free_scale":
        return geometry_a11(geometry).a11
    if treatment == "shared_b":
        return q.A11
    if treatment == "tied_scale":
        return geometry_a11_tied(geometry).a11
    raise ValueError(f"treatment must be one of {TREATMENTS}")


def _axes(geometry):
    """Zero-field branch of each axis (x, y, z); z is the field-parallel mode."""
    return {"c_par_E": ("Eu", "Eu", "A2u"), "c_perp_E_x": ("A2u", "Eu", "Eu"),
            "c_perp_E_y": ("Eu", "A2u", "Eu")}[geometry]


def polarisation_z(geometry, field_kV_cm, T, a11=None):
    """P_z (C/m^2) in the field-parallel mode's stiffness a1_par(T) = Omega_par(T)^2/kappa."""
    a11 = geometry_a11(geometry).a11 if a11 is None else a11
    w = branch_omega_cm1(_axes(geometry)[2], T)
    if w is None:
        raise ValueError("temperature outside the Vogt range of the field-parallel branch")
    return q.polarisation(field_kV_cm, w * w / q.KAPPA, a11)


def field_gaps(geometry, field_kV_cm, T, case="landau", a11=None, a12_over_a11=q.A12_OVER_A11):
    """Gaps (cm^-1) of the x, y, z modes at field E (z the field-parallel mode); None if T is outside Vogt's range."""
    if case not in q.PERPENDICULAR_CASES:
        raise ValueError(f"case must be one of {q.PERPENDICULAR_CASES}")
    branches = _axes(geometry)
    w0 = [branch_omega_cm1(b, T) for b in branches]
    if any(w is None for w in w0):
        return None
    a11 = geometry_a11(geometry).a11 if a11 is None else a11
    p2 = polarisation_z(geometry, field_kV_cm, T, a11) ** 2
    par = q.KAPPA * 6 * a11 * p2
    perp = {"landau": q.KAPPA * a11 * a12_over_a11 * p2, "zero": 0.0, "parallel": par}[case]
    return tuple(sqrt(w0[i] ** 2 + perp) for i in range(2)) + (sqrt(w0[2] ** 2 + par),)


def channel_pairs(geometry, gaps):
    """{channel: (gap a, gap b)} of the pair coupled by each shear channel, from the x, y, z gaps."""
    x, y, z = gaps
    return {"xy": (x, y), "xz": (x, z), "yz": (y, z)}


def domain_pairs(f, gaps_by_geometry):
    """Weighted pair list per channel for a domain average: {channel: [(weight, gap a, gap b), ...]} with weight f
    for c_par_E and (1 - f)/2 for each perpendicular orientation."""
    weights = {"c_par_E": f, "c_perp_E_x": 0.5 * (1 - f), "c_perp_E_y": 0.5 * (1 - f)}
    out = {"xy": [], "xz": [], "yz": []}
    for g, w in weights.items():
        if w == 0:
            continue
        for ch, pair in channel_pairs(g, gaps_by_geometry[g]).items():
            out[ch].append((w, *pair))
    return out
