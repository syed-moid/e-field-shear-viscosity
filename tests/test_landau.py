"""Tests of the 300 K Landau sensitivity screen (efshear.landau)."""

from math import isclose, sqrt

import pytest

from efshear.landau import A1, A11, A12, CENTER_SHARE, KB_MEV, ratios, thermal, xy_ratio


# Checks of the original script's check() routine.

def test_zero_field():
    assert ratios(0) == (0., 1., 1.)
    assert xy_ratio(0) == 1


def test_field_reversal():
    assert isclose(xy_ratio(9), xy_ratio(-9))


def test_coupling_and_width_cancel():
    assert isclose(xy_ratio(9, 2, 4), xy_ratio(9))


def test_break_even_coupling():
    assert isclose(xy_ratio(9, 1/sqrt(xy_ratio(9))), 1.)


def test_small_field_quadratic_limit():
    assert isclose((1-xy_ratio(1))/(1-xy_ratio(.5)), 4., rel_tol=1e-5)


def test_classical_thermal_limit():
    assert isclose(thermal(1e-6), 1., rel_tol=1e-12)


def test_negative_width_rejected():
    with pytest.raises(ValueError):
        xy_ratio(9, width_ratio=0)


@pytest.mark.parametrize("field", (3.4, 6.8, 9, 25, 50))
def test_curvatures(field):
    p, u, v = ratios(field)
    dp = p*1e-4

    def force(z):
        return 2*A1*z + 4*A11*z**3

    def energy_x(x):
        return A1*x*x + A11*x**4 + A12*x*x*p*p

    assert isclose((force(p+dp)-force(p-dp))/(2*dp), 2*A1*u*u, rel_tol=1e-9)
    assert isclose((energy_x(dp)+energy_x(-dp))/dp**2, 2*A1*v*v, rel_tol=1e-9)


# Regression against the theory-draft table (section 6), to the printed precision.

def _row(field):
    _, u, v = ratios(field)
    R = xy_ratio(field)
    return 100*(u-1), 100*(v-1), 100*(R-1), 1e6*CENTER_SHARE*(R-1)


def test_table_9_kV_cm():
    parallel, perpendicular, centre, total = _row(9)
    assert round(parallel, 4) == 0.0164
    assert round(perpendicular, 5) == 0.00220
    assert round(centre, 5) == -0.00888
    assert round(total, 2) == -0.27


def test_table_25_kV_cm():
    parallel, perpendicular, centre, total = _row(25)
    assert round(parallel, 3) == 0.126
    assert round(perpendicular, 5) == 0.01697
    assert round(centre, 4) == -0.0684
    assert round(total, 1) == -2.1


def test_table_50_kV_cm():
    parallel, perpendicular, centre, total = _row(50)
    assert round(parallel, 3) == 0.502
    assert round(perpendicular, 5) == 0.06753
    assert round(centre, 3) == -0.272
    assert round(total, 1) == -8.2


def test_break_even_coupling_9_kV_cm():
    assert round(100*(1/sqrt(xy_ratio(9))-1), 4) == 0.0044


@pytest.mark.parametrize("energy_meV, expected", ((1, 0.102), (2, 0.00123)))
def test_2K_weights(energy_meV, expected):
    value = thermal(energy_meV/(KB_MEV*2))
    digits = 3 if expected > 0.01 else 5
    assert round(value, digits) == expected
