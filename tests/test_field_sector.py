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
    zero = table[(table.field_kV_cm == 0) & table.valid_D & table.valid_R]
    assert len(zero) > 0
    assert (zero.delta_eta_Pas == 0).all() and (zero.delta_eta_rel == 0).all()


def test_zero_case_gives_no_change_at_any_field(table):
    rows = table[(table.case == "zero") & table.valid_D & table.valid_R]
    assert len(rows) > 0
    assert (rows.delta_eta_Pas == 0).all()
    assert rows.S_D.isna().all() and rows.S_R.isna().all()  # zero by identity
    for name in ("a11_zero_minus", "a11_zero_plus", "a11_TASP", "a11_EIGER"):
        assert (rows[f"delta_eta_rel_{name}"] == 0).all()


def test_gauss_xy_close_to_stress_kernel(table):
    g = table[(table.kernel == "gauss") & table.gauss_over_stress.notna()]
    assert len(g) > 0 and np.allclose(g.gauss_over_stress, 1.0, atol=0.005)


def test_hardening_alone_lowers_the_sector(table):
    rows = table[table.valid_D & (table.case != "zero") & (table.field_kV_cm > 0)]
    assert len(rows) > 0
    assert (rows.delta_perpE_cm1 > rows.delta_perp0_cm1).all()
    assert (rows.delta_eta_Pas < 0).all()


def test_invalid_points_have_no_numbers(table):
    for X, col in (("D", "delta_eta_Pas"), ("R", "delta_eta_rel")):
        bad = table[~table[f"valid_{X}"]]
        assert bad[col].isna().all()
        assert (bad[f"point_S_{X}"] > 0.05).all()
        good = table[table[f"valid_{X}"]]
        assert (good[f"point_S_{X}"] <= 0.05).all() and good[col].notna().all()
        assert (good[f"S_{X}"].fillna(0) <= 0.05).all()
    assert set(table.T_K) == {15.0, 20.0, 25.0, 30.0, 40.0, 50.0}  # 10 K outside the damping range: skipped


def test_validity_per_quantity_windows(table):
    """R is the stricter test: its window is contained in the window for D."""
    for (v, m), part in table.groupby(["v_source", "model"]):
        sub = part.groupby("T_K")[["valid_D", "valid_R"]].first()
        assert (~sub.valid_R | sub.valid_D).all()


def test_validity_summary_matches_rows(table):
    summary = pd.read_csv(REPO / "data" / "processed" / "field_sector_xy_validity.csv", comment="#")
    for (T, v, m), part in table.groupby(["T_K", "v_source", "model"]):
        for X in ("B", "D", "R"):
            row = summary[(summary.T_K == T) & (summary.v_source == v) & (summary.model == m)
                          & (summary.quantity == X)].iloc[0]
            s = part[f"S_{X}"]
            assert row.n_rows == len(part) and row.n_pass == int((~(s > 0.05)).sum())
            assert row.worst_S == pytest.approx(s.max(), rel=1e-5)
            if X != "B":
                assert bool(row.valid) == bool(part[f"valid_{X}"].iloc[0])


def test_default_calibration_is_pure_model(xy, table):
    assert xy.CALIBRATION == "pure_model" and (table.calibration == "pure_model").all()
    assert set(table.ratio_source) <= {"none", "zero case", "model"}


def test_ratio_points_are_markers_only():
    pts = pd.read_csv(REPO / "data" / "processed" / "field_sector_xy_ratio_points.csv", comment="#")
    assert set(pts.transport) == {"draft", "excess"} and set(pts.instrument) == {"TASP", "EIGER"}
    two = pts[pts.T_K == pts.T_K.min()]
    assert (pts.ratio_sq_T > 1).all() and len(two) > 0


def test_pure_model_calibration_uses_model_everywhere(xy):
    measured = xy.measured_parallel_sq()
    for T in (2.0, 15.0, 40.0):
        for field in (1.0, 3.4, 4.5, 6.8, 9.0):
            r2, source = xy.ratio_sq(field, T, "parallel", q.A11, measured, "pure_model")
            assert source == "model" and r2 == pytest.approx(q.shifts(field, T).parallel_sq, rel=1e-14)
            r2l, _ = xy.ratio_sq(field, T, "landau", q.A11, measured, "pure_model")
            assert r2l == pytest.approx(q.shifts(field, T).perpendicular_sq, rel=1e-14)


def test_spread_definition(xy):
    assert xy.spread([2.0, 2.1, 1.9]) == pytest.approx(0.1)
    assert np.isnan(xy.spread([0.0, 0.0, 0.0]))
    assert bool(xy.passes(np.nan)) and bool(xy.passes(0.05)) and not bool(xy.passes(0.0501))


def test_small_field_change_is_quadratic(xy, table):
    L, _ = xy.pair_L_cm2()
    v = xy.velocities()["Jacobsen_D_central"][0]
    valid_T = sorted(set(table[table.valid_D].T_K))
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
        r2, source = xy.ratio_sq(field, 2.0, "parallel", q.A11, measured, "stitched")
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
