"""Tests for the low-temperature xy field sector and the high-temperature mesh bound."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from efshear import landau_qpe as q

REPO = Path(__file__).resolve().parents[1]


def _script(name):
    spec = importlib.util.spec_from_file_location(name, REPO / "scripts" / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


@pytest.fixture(scope="module")
def xy():
    return _script("field_sector_xy")


@pytest.fixture(scope="module")
def table():
    return pd.read_csv(REPO / "data" / "processed" / "field_sector_xy.csv", comment="#")


@pytest.fixture(scope="module")
def bound():
    return _script("field_bound_mesh")


def test_zero_field_change_is_exactly_zero(table):
    zero = table[(table.field_kV_cm == 0) & table.valid]
    assert len(zero) > 0
    assert (zero.delta_eta_Pas == 0).all() and (zero.delta_eta_rel == 0).all()


def test_zero_case_gives_no_change_at_any_field(table):
    rows = table[(table.case == "zero") & table.valid]
    assert len(rows) > 0
    assert (rows.delta_eta_Pas == 0).all()
    for name in ("a11_zero_minus", "a11_zero_plus", "a11_EIGER"):
        assert (rows[f"delta_eta_rel_{name}"] == 0).all()


def test_hardening_alone_lowers_the_sector(table):
    rows = table[table.valid & (table.case != "zero") & (table.field_kV_cm > 0)]
    assert len(rows) > 0
    assert (rows.delta_perpE_cm1 > rows.delta_perp0_cm1).all()
    assert (rows.delta_eta_Pas < 0).all()


def test_invalid_points_have_no_numbers(table):
    bad = table[~table.valid]
    assert bad.delta_eta_Pas.isna().all() and bad.delta_eta_rel.isna().all()
    assert (bad.point_spread > 0.05).all()
    good = table[table.valid]
    assert (good.point_spread <= 0.05).all() and good.delta_eta_rel.notna().all()
    assert set(table.T_K) == {15.0, 20.0, 25.0, 30.0, 40.0, 50.0}  # 10 K outside the damping range: skipped


def test_small_field_change_is_quadratic(xy, table):
    L, _ = xy.pair_L_cm2()
    v = xy.velocities()["Jacobsen_D_central"][0]
    valid_T = sorted(set(table[table.valid].T_K))
    for T in valid_T:
        gamma, d0 = xy.gamma_cm1(T), q.omega_cm1(T)
        for case in ("landau", "parallel"):
            d = []
            for field in (0.01, 0.02):
                s = q.shifts(field, T)
                r2 = s.perpendicular_sq if case == "landau" else s.parallel_sq
                d.append(xy.change(d0, r2, v, gamma, L, T, "stress")[1])
            assert d[1] / d[0] == pytest.approx(4.0, rel=0.02)


def test_parallel_case_uses_measured_ratio_at_2K(xy):
    measured = xy.measured_parallel_sq()
    for field, (_, meas, _inst) in measured.items():
        r2, source = xy.ratio_sq(field, 2.0, "parallel", q.A11, measured)
        assert r2 == pytest.approx(meas, rel=1e-14)
        assert source == f"measured 2 K {_inst} x model T dependence"
        assert _inst == ("TASP" if field in (3.4, 6.8) else "EIGER")


def test_bound_zero_field_and_reproduction(bound):
    frame = bound.read_mode_table().frame
    every = np.ones(len(frame), bool)
    base = bound.eta(frame, 0.0, every)
    assert base == pytest.approx(4.749411e-4, rel=1e-6)
    assert bound.eta(frame, 0.0, frame.sector.isin(bound.SOFT).to_numpy()) == base


def test_bound_matches_analytic_classical_check(bound):
    out = pd.read_csv(REPO / "data" / "processed" / "field_bound_mesh.csv", comment="#")
    assert (out[out.field_kV_cm == 0].filter(like="rel_") == 0).all().all()
    measured = out[(out.field_kV_cm > 0) & ~out.extrapolated_field]
    assert np.allclose(measured.rel_b_all_occupation_classical, measured.analytic_b_classical_occupation, rtol=0.01)
    assert np.allclose(out.rel_b_all_occupation_classical, out.exact_b_classical_occupation, rtol=1e-9, atol=1e-15)
    assert (measured.rel_a_soft_stress.abs() < measured.rel_b_all_stress.abs()).all()
