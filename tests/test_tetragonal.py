"""Tests for the tetragonal zero-field reference with domain geometries."""

from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from efshear import landau_qpe as q
from efshear import tetragonal as tg

REPO = Path(__file__).resolve().parents[1]


def test_vogt_interpolation_and_no_extrapolation():
    assert tg.omega_eu_cm1(15.0) == pytest.approx(10.5534, abs=1e-4)
    assert tg.omega_a2u_cm1(15.0) == pytest.approx(18.0457, abs=1e-4)
    assert tg.omega_eu_cm1(10.0) is None and tg.omega_a2u_cm1(81.0) is None


def test_zero_field_gaps_are_vogt_branches():
    eu, a2u = tg.omega_eu_cm1(20.0), tg.omega_a2u_cm1(20.0)
    assert tg.field_gaps("c_par_E", 0.0, 20.0) == pytest.approx((eu, eu, a2u))
    assert tg.field_gaps("c_perp_E_x", 0.0, 20.0) == pytest.approx((a2u, eu, eu))
    assert tg.field_gaps("c_perp_E_y", 0.0, 20.0) == pytest.approx((eu, a2u, eu))
    assert tg.field_gaps("c_par_E", 0.0, 5.0) is None


@pytest.mark.parametrize("geometry", tg.GEOMETRIES)
def test_field_shift_cases(geometry):
    g0 = tg.field_gaps(geometry, 0.0, 15.0)
    zero = tg.field_gaps(geometry, 9.0, 15.0, "zero")
    lan = tg.field_gaps(geometry, 9.0, 15.0, "landau")
    par = tg.field_gaps(geometry, 9.0, 15.0, "parallel")
    assert zero[:2] == pytest.approx(g0[:2]) and zero[2] > g0[2]
    assert lan[2] == pytest.approx(zero[2]) and par[2] == pytest.approx(zero[2])
    inc = zero[2] ** 2 - g0[2] ** 2
    for i in range(2):
        assert lan[i] ** 2 - g0[i] ** 2 == pytest.approx(inc * q.A12_OVER_A11 / 6, rel=1e-10)
        assert par[i] ** 2 - g0[i] ** 2 == pytest.approx(inc, rel=1e-10)


def test_per_geometry_a11():
    assert tg.geometry_a11("c_perp_E_x").a11 == pytest.approx(q.A11, rel=1e-9)
    stiff = tg.geometry_a11("c_par_E")
    assert tg.a1_par_2K("c_par_E") > tg.a1_par_2K("c_perp_E_x") and stiff.a11 > q.A11
    for g in tg.GEOMETRIES:  # the calibrated gap ratio is reproduced at 2 K by construction
        c = tg.geometry_a11(g)
        p = q.polarisation(6.8, tg.a1_par_2K(g), c.a11)
        assert np.isfinite(p) and p > 0


def test_domain_pairs_weights():
    gaps = {g: tg.field_gaps(g, 0.0, 15.0) for g in tg.GEOMETRIES}
    for f in (0.0, 1 / 3, 1.0):
        pairs = tg.domain_pairs(f, gaps)
        for ch in ("xy", "xz", "yz"):
            assert sum(w for w, _, _ in pairs[ch]) == pytest.approx(1.0)


def test_unbiased_average_has_equal_zero_field_xy_and_xz():
    frame = pd.read_csv(REPO / "data" / "processed" / "field_sector_tetragonal.csv", comment="#",
                        dtype={"f_c_par_E": str})
    third = frame[frame.f_c_par_E == "1/3"]
    assert np.allclose(third.xz0_over_xy0, 1.0, rtol=1e-12)
    single = frame[frame.f_c_par_E == "1"]
    assert (single.xz0_over_xy0 < 1).all()  # c along E: xy is the degenerate E_u pair, xz is detuned


def test_zero_case_leaves_xy_unchanged_for_all_domains():
    frame = pd.read_csv(REPO / "data" / "processed" / "field_sector_tetragonal.csv", comment="#",
                        dtype={"f_c_par_E": str})
    zero = frame[frame.case == "zero"]
    vals = zero.delta_eta_xy_rel.dropna()
    assert len(vals) > 0 and np.allclose(vals, 0.0, atol=1e-12)


def test_unknown_geometry_and_case_rejected():
    with pytest.raises(ValueError):
        tg.a1_par_2K("c_diag")
    with pytest.raises(ValueError):
        tg.field_gaps("c_par_E", 1.0, 15.0, "strong")
