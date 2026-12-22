"""Tests for the calibrated quantum-paraelectric Landau model."""

import importlib.util
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

from efshear import landau, landau_qpe as q

REPO = Path(__file__).resolve().parents[1]


def _calibration_script():
    spec = importlib.util.spec_from_file_location("calibrate_landau_qpe", REPO / "scripts" / "calibrate_landau_qpe.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_a1_positive_everywhere_for_fitted_parameters():
    T = np.linspace(0, 1000, 10001)
    assert np.all(q.a1(T) > 0)
    assert q.T1 / 2 > q.T0


def test_zero_temperature_limit():
    assert q.barrett(0.0) == pytest.approx(q.T1 / 2 - q.T0, rel=1e-15)
    assert q.barrett(1e-3) == pytest.approx(q.T1 / 2 - q.T0, rel=1e-12)


def test_classical_limit_is_curie_weiss():
    # (T1/2) coth(T1/2T) = T + T1^2/(12 T) + O(T^-3): a1 -> A (T - T0) for T >> T1
    for T in (1e4, 1e5, 1e6):
        assert q.a1(T) / (q.A * (T - q.T0)) == pytest.approx(1 + q.T1**2 / (12 * T * (T - q.T0)), rel=1e-6)
    slope = (q.a1(2e5) - q.a1(1e5)) / 1e5
    assert slope == pytest.approx(q.A, rel=1e-6)  # correction -T1^2/(24 T^2) = -4e-8 here
    assert q.barrett(1e12, 50.0, 10.0) == pytest.approx(1e12 - 10.0, rel=1e-12)


def test_field_reversal_symmetry():
    for T in (2.0, 50.0, 300.0):
        for f in (0.5, 3.4, 9.0, 50.0):
            plus, minus = q.shifts(f, T), q.shifts(-f, T)
            assert minus.P_z == -plus.P_z
            assert minus.parallel_sq == plus.parallel_sq
            for case in q.PERPENDICULAR_CASES:
                assert q.perpendicular_shift_qpe(-f, T, case) == q.perpendicular_shift_qpe(f, T, case)


def test_polarisation_solves_equation_of_state():
    for T in (2.0, 105.0, 300.0):
        a = q.a1(T)
        for f in (1e-6, 1.0, 9.0, 50.0):
            p = q.polarisation(f, a, q.A11)
            assert 2 * a * p + 4 * q.A11 * p**3 == pytest.approx(f * 1e5, rel=1e-12)
    assert q.polarisation(0.0, q.a1(2.0), q.A11) == 0.0


def test_perpendicular_cases():
    for T in (2.0, 300.0):
        s = q.shifts(6.8, T)
        assert q.perpendicular_shift_qpe(6.8, T, "zero") == 1.0
        assert q.perpendicular_shift_qpe(6.8, T, "landau") == s.perpendicular_sq
        assert q.perpendicular_shift_qpe(6.8, T, "parallel") == s.parallel_sq
        assert 1.0 < s.perpendicular_sq < s.parallel_sq
    assert q.A12 / q.A11 == pytest.approx(1.37 / 1.70, rel=1e-15)
    with pytest.raises(ValueError):
        q.perpendicular_shift_qpe(1.0, 300.0, "other")


def test_bai_scale_match():
    grid = np.arange(150.0, 300.5, 1.0)
    assert np.mean(q.a1(grid)) == pytest.approx(np.mean([landau.a1(t) for t in grid]), rel=1e-12)
    assert q.KAPPA == pytest.approx(q.KAPPA_A_CM2_PER_K / q.A, rel=1e-15)


def test_synthetic_refit_recovers_parameters():
    t1, t0, ka = 90.0, 35.0, 30.0
    T = np.r_[np.linspace(2, 100, 15), np.linspace(110, 300, 20)]
    w = np.sqrt(ka * q.barrett(T, t1, t0))
    fit = q.fit_barrett(T, w)
    assert (fit.t1, fit.t0, fit.kappa_a) == pytest.approx((t1, t0, ka), rel=1e-7)
    a1_2 = q.match_bai_scale(t1, t0) * q.barrett(2.0, t1, t0)
    a11 = 2.2e9
    fields = np.array([3.4, 6.8])
    delta0 = 1.4
    gaps = [delta0 * np.sqrt(1 + 6 * a11 * q.polarisation(f, a1_2, a11) ** 2 / a1_2) for f in fields]
    a11_fit, err = q.fit_a11(fields, gaps, [0.1, 0.1], delta0, a1_2)
    assert a11_fit == pytest.approx(a11, rel=1e-7)
    assert err > 0


def test_constants_reproduce_calibration():
    module = _calibration_script()
    f1u, eu, jac, _ = module.load()
    zero = jac[np.isclose(jac.field_nominal_kV_cm, 0)].set_index("instrument")
    fit, _, _ = module.barrett_fit(f1u, eu, float(zero.loc["TASP", "delta_meV"]))
    assert (fit.t1, fit.t0, fit.kappa_a) == pytest.approx((q.T1, q.T0, q.KAPPA_A_CM2_PER_K), rel=1e-6)
    assert q.match_bai_scale(fit.t1, fit.t0) == pytest.approx(q.A, rel=1e-6)
    tasp = jac[(jac.instrument == "TASP") & (jac.field_nominal_kV_cm > 0)]
    a11, err = q.fit_a11(tasp.field_kV_cm, tasp.delta_meV, tasp.delta_err_meV, float(zero.loc["TASP", "delta_meV"]),
                         q.a1(2.0))
    assert (a11, err) == pytest.approx((q.A11_TASP, q.A11_TASP_ERR), rel=1e-6)
    common = q.fit_a11_common()
    assert (common.a11, common.a11_err) == pytest.approx((q.A11, q.A11_ERR), rel=1e-6)
    assert (common.delta0_meV, common.delta0_err_meV) == pytest.approx((q.DELTA0_COMMON_MEV,
                                                                         q.DELTA0_COMMON_ERR_MEV), rel=1e-6)


def test_calibration_csv_matches_constants():
    par = pd.read_csv(REPO / "data" / "processed" / "landau_qpe_calibration.csv", comment="#").set_index("parameter")
    assert par.loc["T1_K", "value"] == pytest.approx(q.T1, rel=1e-5)
    assert par.loc["T0_K", "value"] == pytest.approx(q.T0, rel=1e-5)
    assert par.loc["a11_SI", "value"] == pytest.approx(q.A11, rel=1e-5)
    assert par.loc["a11_TASP_SI", "value"] == pytest.approx(q.A11_TASP, rel=1e-5)
    assert par.loc["a11_profile_lo", "value"] < q.A11 < par.loc["a11_profile_hi", "value"]
    assert par.loc["a1_min_0_300K_SI", "value"] > 0


def test_landau_module_unchanged_values():
    assert landau.A11 == 1.70e9 and landau.A12 == 1.37e9


def test_tasp_instrument_fit_equals_step4_value_exactly():
    tasp = q.fit_a11("TASP")
    assert tasp.a11 == q.A11_TASP and tasp.a11_err == q.A11_TASP_ERR
    assert tasp.fields_kV_cm == pytest.approx((3.4, 6.8), abs=0.02)
    assert q.CENTRAL_CALIBRATION == "common"


def test_common_fit_values_and_profile():
    c = q.fit_a11_common()
    assert c.dof == 4 and c.dof_per_instrument == 2
    assert c.chi2 == pytest.approx(3.76, abs=0.005) and c.chi2_per_instrument == pytest.approx(3.05, abs=0.005)
    assert c.delta0_meV == pytest.approx(1.482, abs=5e-4) and c.a11 == pytest.approx(1.81e9, rel=2e-3)
    assert c.a11_profile_lo < c.a11 < c.a11_profile_hi
    assert c.a11_zero_plus < c.a11 < c.a11_zero_minus  # larger zero gap -> less hardening needed


def test_synthetic_common_refit(tmp_path):
    a1_2, a11, d0 = q.a1(2.0), 2.4e9, 1.55
    rows = []
    for inst, fields in (("TASP", (0.0, 3.4, 6.8)), ("EIGER", (0.0, 4.5, 9.0))):
        for f in fields:
            gap = d0 * np.sqrt(1 + 6 * a11 * q.polarisation(f, a1_2, a11) ** 2 / a1_2)
            rows.append((f, f, gap, 0.1, inst))
    path = tmp_path / "fig5a.csv"
    pd.DataFrame(rows, columns=["field_kV_cm", "field_nominal_kV_cm", "delta_meV", "delta_err_meV",
                                "instrument"]).to_csv(path, index=False)
    c = q.fit_a11_common(path=path)
    assert c.a11 == pytest.approx(a11, rel=1e-6) and c.delta0_meV == pytest.approx(d0, rel=1e-8)
    assert c.chi2 < 1e-12


def test_eiger_instrument_fit_matches_constant():
    eiger = q.fit_a11("EIGER")
    assert (eiger.a11, eiger.a11_err) == pytest.approx((q.A11_EIGER, q.A11_EIGER_ERR), rel=1e-9)
    assert eiger.fields_kV_cm == pytest.approx((4.5, 9.0), abs=0.1)
    assert eiger.a11_zero_plus < eiger.a11 < eiger.a11_zero_minus  # larger zero gap -> less hardening needed


@pytest.mark.parametrize("instrument, fields, a11, delta0", [("TASP", (3.4, 6.8), 2.2e9, 1.4),
                                                              ("EIGER", (4.5, 9.0), 7.0e8, 1.8)])
def test_synthetic_refit_per_instrument(tmp_path, instrument, fields, a11, delta0):
    a1_2 = q.a1(2.0)
    rows = [("0", 0.0, delta0, 0.3, instrument)]
    for f in fields:
        gap = delta0 * np.sqrt(1 + 6 * a11 * q.polarisation(f, a1_2, a11) ** 2 / a1_2)
        rows.append((str(f), f, gap, 0.1, instrument))
    other = "EIGER" if instrument == "TASP" else "TASP"
    rows += [("0", 0.0, 9.0, 0.3, other), ("5", 5.0, 9.9, 0.1, other)]  # must be ignored
    frame = pd.DataFrame(rows, columns=["field_kV_cm", "field_nominal_kV_cm", "delta_meV", "delta_err_meV",
                                        "instrument"])
    frame["field_kV_cm"] = frame.field_nominal_kV_cm
    path = tmp_path / "fig5a.csv"
    frame.to_csv(path, index=False)
    res = q.fit_a11_instrument(instrument, path=path)
    assert res.a11 == pytest.approx(a11, rel=1e-7)
    assert res.delta0_meV == delta0


def test_unknown_instrument_rejected():
    with pytest.raises(ValueError):
        q.fit_a11("IN8")


def test_derived_outputs_use_current_calibration():
    """Outputs computed from the central a11 must be regenerated when the calibration changes."""
    bound = pd.read_csv(REPO / "data" / "processed" / "field_bound_mesh.csv", comment="#")
    row = bound[bound.field_kV_cm == 9].iloc[0]
    s = q.shifts(9.0, 300.0)
    assert row.frac_omega2_shift == pytest.approx(s.parallel_sq - 1, rel=1e-4)
