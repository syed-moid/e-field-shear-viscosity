"""Transverse quartic coefficient: model identity and the transferred-ratio sensitivity (a12_sheng)."""

import sys
from pathlib import Path

import numpy as np
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "scripts"))
import field_sector_xy as xy  # noqa: E402

from efshear import landau_qpe as q  # noqa: E402


@pytest.mark.parametrize("ratio", [q.A12_OVER_A11, q.A12_OVER_A11_SHENG, 0.0, 6.0])
@pytest.mark.parametrize("field", [1.0, 3.4, 9.0, 50.0])
@pytest.mark.parametrize("T", [2.0, 15.0, 30.0])
def test_increment_ratio_identity(ratio, field, T):
    """[Delta_perp^2(E) - Delta_perp^2(0)]/[Delta_par^2(E) - Delta_par^2(0)] = a12/(6 a11) for equal reference gaps."""
    s = q.shifts(field, T, a12=q.A11 * ratio)
    assert (s.perpendicular_sq - 1) / (s.parallel_sq - 1) == pytest.approx(ratio / 6, rel=1e-12, abs=0.0)


def test_ratio_values():
    assert q.A12_OVER_A11 / 6 == pytest.approx(0.13431, abs=5e-6)
    assert q.A12_OVER_A11_SHENG / 6 == pytest.approx(0.38492, abs=5e-6)


def test_transverse_ratio_leaves_polarisation_and_parallel_gap():
    a, b = q.shifts(9.0, 15.0), q.shifts(9.0, 15.0, a12=q.A11 * q.A12_OVER_A11_SHENG)
    assert (a.P_z, a.parallel_sq) == (b.P_z, b.parallel_sq)
    assert b.perpendicular_sq > a.perpendicular_sq


def test_controls_and_evenness():
    m = xy.measured_parallel_sq()
    sheng = q.A11 * q.A12_OVER_A11_SHENG
    assert xy.ratio_sq(9.0, 15.0, "landau", q.A11, m, a12=0.0)[0] == 1.0
    six = xy.ratio_sq(9.0, 15.0, "landau", q.A11, m, a12=6 * q.A11)[0]
    assert six == pytest.approx(xy.ratio_sq(9.0, 15.0, "parallel", q.A11, m)[0], rel=1e-14, abs=0.0)
    assert xy.ratio_sq(0.0, 15.0, "landau", q.A11, m, a12=sheng)[0] == 1.0
    assert xy.ratio_sq(-9.0, 15.0, "landau", q.A11, m, a12=sheng) == xy.ratio_sq(9.0, 15.0, "landau", q.A11, m,
                                                                                    a12=sheng)
    assert xy.ratio_sq(9.0, 15.0, "zero", q.A11, m, a12=sheng)[0] == 1.0


def test_reference_value_15K_9kV():
    """Stress-kernel fraction with the Sheng ratio at 15 K, 9 kV/cm, Jacobsen D (independent check: -80.022 %)."""
    L, _ = xy.pair_L_cm2()
    v, _, _, _, d = xy.dispersions()["Jacobsen_D_central"]
    gamma, d0 = xy.gamma_cm1(15.0), q.omega_cm1(15.0)
    r2 = xy.ratio_sq(9.0, 15.0, "landau", q.A11, {}, a12=q.A11 * q.A12_OVER_A11_SHENG)[0]
    R = xy.eta(d0 * np.sqrt(r2), v, gamma, L, 15.0, "stress", 1.0, "sine", d) / \
        xy.eta(d0, v, gamma, L, 15.0, "stress", 1.0, "sine", d) - 1
    assert R == pytest.approx(-0.800217, abs=2e-5)


def test_spread_rejects_unexpected_nan():
    assert np.isnan(xy.spread([0.0, 0.0, 0.0]))
    with pytest.raises(ValueError):
        xy.spread([0.0, 1e-9, 0.0])
    with pytest.raises(ValueError):
        xy.spread([1.0, np.nan, 1.0])
