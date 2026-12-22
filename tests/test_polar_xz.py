"""Tests for the direct polar xz scale estimate."""

import importlib.util
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from efshear import landau_qpe as q
from efshear.paper1_modes import CM1_TO_RAD_S

REPO = Path(__file__).resolve().parents[1]


@pytest.fixture(scope="module")
def polar():
    sys.path.insert(0, str(REPO / "scripts"))
    spec = importlib.util.spec_from_file_location("estimate_polar_xz", REPO / "scripts" / "estimate_polar_xz.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_c44_from_paper1_literature_row(polar):
    assert polar.c44_pa() == pytest.approx(5110.0 * 4916.1**2, rel=1e-12)


def test_zero_field_and_reversal(polar):
    c44 = polar.c44_pa()
    for case in ("landau", "zero", "parallel"):
        assert polar.eta_per_q44sq(0.0, 20.0, case, 0.6, c44)[0] == 0.0
        assert polar.eta_per_q44sq(-6.8, 20.0, case, 0.6, c44)[0] == polar.eta_per_q44sq(6.8, 20.0, case, 0.6, c44)[0]


def test_formula_equals_green_kubo_form(polar):
    # lambda^2 Gamma / (a_perp omega_perp^2), omega_perp^2 = kappa a_perp
    c44, T, field, g = polar.c44_pa(), 25.0, 9.0, 0.7
    s = q.shifts(field, T)
    a_perp = s.a1 + q.A12 * s.P_z**2
    omega2 = q.KAPPA * a_perp * CM1_TO_RAD_S**2
    expected = (c44 * s.P_z) ** 2 * g * CM1_TO_RAD_S / (a_perp * omega2)
    assert polar.eta_per_q44sq(field, T, "landau", g, c44)[0] == pytest.approx(expected, rel=1e-12)


def test_output_breakeven_consistent():
    t = pd.read_csv(REPO / "data" / "processed" / "polar_xz_estimate.csv", comment="#")
    # three columns at 6 significant figures (one squared): relative rounding up to 4 x 5e-6
    assert (t.eta_polar_per_Q44sq * t.breakeven_Q44_m4_C2**2 / t.reference_abs_Pas).sub(1).abs().max() < 2.1e-5
    lit = pd.read_csv(REPO / "data" / "literature" / "electrostriction.csv", comment="#").set_index("unit")
    cgs = lit[lit.quantity == "Q44"].loc["cm^4 esu^-2", "value"]
    si = cgs * 1e-8 / 3.33564095e-10**2
    assert si == pytest.approx(lit[lit.quantity == "Q44"].loc["m^4 C^-2", "value"], rel=2e-4)
    assert lit[lit.quantity == "Q_eng"].loc["m^4 C^-2", "value"] == pytest.approx(2 * si, rel=2e-4)
    assert np.allclose(t.eta_polar_Li_Pas, t.eta_polar_per_Q44sq * 0.01914**2, rtol=2e-5)
    assert np.allclose(t.polar_over_reference_Li, t.eta_polar_Li_Pas / t.reference_abs_Pas, rtol=3e-5)
