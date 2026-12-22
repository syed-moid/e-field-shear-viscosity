"""Temperature-dependent Landau shifts (efshear.landau.shifts and helpers)."""

from math import copysign, isclose, isnan, sqrt

import pytest

from efshear.landau import (
    A1,
    A11,
    A12,
    CENTER_CM,
    a1,
    omega_model_cm1,
    perpendicular_shift,
    ratios,
    shifts,
)

FIELDS = (0, 1, 2, 3.4, 4.5, 6.8, 9, 25, 50)
PARAELECTRIC_T = (31, 50, 80, 105, 150, 200, 250, 300)


@pytest.mark.parametrize("field", FIELDS)
def test_300K_reproduces_ratios_exactly(field):
    s = shifts(field, 300.0)
    p, u, v = ratios(field)
    assert a1(300.0) == A1
    assert s.P_z == p
    assert sqrt(s.parallel_sq) == u
    assert sqrt(s.perpendicular_sq) == v


def test_300K_regression_table():
    # Step 1 regression values (theory-draft table) through the new function.
    for field, parallel, perpendicular in ((9, 0.0164, 0.00220), (25, 0.126, 0.01697), (50, 0.502, 0.06753)):
        s = shifts(field, 300.0)
        digits = 4 if field == 9 else 3
        assert round(100 * (sqrt(s.parallel_sq) - 1), digits) == parallel
        assert round(100 * (sqrt(s.perpendicular_sq) - 1), 5) == perpendicular


@pytest.mark.parametrize("T", PARAELECTRIC_T)
@pytest.mark.parametrize("field", (1, 9, 50))
def test_field_reversal(T, field):
    plus, minus = shifts(field, T), shifts(-field, T)
    assert minus.P_z == -plus.P_z
    assert minus.parallel_sq == plus.parallel_sq
    assert minus.perpendicular_sq == plus.perpendicular_sq


@pytest.mark.parametrize("T", PARAELECTRIC_T)
def test_linear_response_slope(T):
    field = 1e-7  # kV/cm: 4 a11 P^3 / (2 a1 P) < 1e-11 even at 31 K
    s = shifts(field, T)
    assert isclose(s.P_z / (field * 1e5), 1 / (2 * a1(T)), rel_tol=1e-9)


@pytest.mark.parametrize("T", PARAELECTRIC_T)
@pytest.mark.parametrize("field", FIELDS[1:])
def test_parallel_exceeds_perpendicular(T, field):
    assert 6 * A11 > A12
    s = shifts(field, T)
    assert s.parallel_sq > s.perpendicular_sq > 1


@pytest.mark.parametrize("T", PARAELECTRIC_T)
def test_equation_of_state(T):
    s = shifts(9, T)
    assert isclose(2 * a1(T) * s.P_z + 4 * A11 * s.P_z**3, 9e5, rel_tol=1e-12)


@pytest.mark.parametrize("T", (2, 5, 10, 20, 30))
def test_no_paraelectric_state_below_30K(T):
    assert a1(T) <= 0
    s = shifts(3.4, T)
    assert not s.paraelectric
    assert isnan(s.P_z) and isnan(s.parallel_sq) and isnan(s.perpendicular_sq)
    assert isnan(omega_model_cm1(T))
    assert isnan(perpendicular_shift(3.4, T, "zero"))


def test_perpendicular_cases():
    s = shifts(6.8, 150)
    assert perpendicular_shift(6.8, 150, "landau") == s.perpendicular_sq
    assert perpendicular_shift(6.8, 150, "zero") == 1.0
    assert perpendicular_shift(6.8, 150, "parallel") == s.parallel_sq
    assert 1.0 < perpendicular_shift(6.8, 150) < perpendicular_shift(6.8, 150, "parallel")
    with pytest.raises(ValueError):
        perpendicular_shift(6.8, 150, "isotropic")


def test_omega_model_normalisation():
    assert omega_model_cm1(300) == CENTER_CM
    assert isclose(omega_model_cm1(150), CENTER_CM * sqrt(a1(150) / A1))


def test_bad_temperature():
    with pytest.raises(ValueError):
        a1(0)
    assert copysign(1, shifts(-1e-6, 300).P_z) == -1
