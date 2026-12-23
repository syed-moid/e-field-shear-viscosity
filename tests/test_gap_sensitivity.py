"""Zero-field gap sensitivity variants (scripts/gap_sensitivity.py) and the tied-scale calibration control."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))
import gap_sensitivity as gs  # noqa: E402

from efshear import landau_qpe as q  # noqa: E402

KEY = ["T_K", "v_source", "kernel", "case", "field_kV_cm"]


@pytest.fixture(scope="module")
def frame():
    return pd.read_csv(REPO / "data" / "processed" / "gap_sensitivity.csv", comment="#")


def test_tied_scale_fit():
    t = q.fit_a11_tied()
    assert t.delta0_meV == pytest.approx(q.omega_cm1(2.0) * q.MEV_PER_CM1, rel=1e-12, abs=0.0)
    assert t.a11 == pytest.approx(3.2446e9, rel=2e-4, abs=0.0)
    assert t.chi2 == pytest.approx(4.1412, abs=2e-3)
    assert t.dof == 5


@pytest.mark.parametrize("T", [15.0, 20.0, 24.0])
@pytest.mark.parametrize("field", [3.4, 9.0])
def test_fixed_shape_keeps_the_field_response(T, field):
    """(ii) holds b/a^3: the squared-frequency ratios equal the central ones at the same T; (i) does not."""
    c = gs.model_at("central", T)
    ii = gs.model_at("ys_gap_fixed_shape", T)
    i = gs.model_at("ys_gap_fixed_quartic", T)
    ref = gs.ratios(field, *c, "landau")
    assert ii[2] / (ii[0] ** 2 / ii[1]) ** 3 == pytest.approx(c[2] / (c[0] ** 2 / c[1]) ** 3, rel=1e-12, abs=0.0)
    assert gs.ratios(field, *ii, "landau")[1:] == pytest.approx(ref[1:], rel=1e-10, abs=0.0)
    assert gs.ratios(field, *i, "landau")[1] < ref[1]


def test_substituted_gap_is_the_neutron_peak():
    assert gs.model_at("ys_gap_fixed_quartic", 15.0)[0] * q.MEV_PER_CM1 == pytest.approx(1.9, rel=1e-12, abs=0.0)
    assert gs.model_at("ys_gap_fixed_quartic", 25.0) is None


def test_central_matches_production(frame):
    prod = pd.read_csv(REPO / "data" / "processed" / "field_sector_xy.csv", comment="#")
    prod = prod[prod.kernel.isin(["occupation", "stress"]) & (prod.field_kV_cm > 0)].set_index(KEY)
    c = frame[frame.variant == "central"].set_index(KEY).join(prod.delta_eta_rel.rename("prod"), how="inner")
    c = c.dropna(subset=["prod"])
    assert len(c) == 216  # Jacobsen D 15-30 K and Yamada-Shirane D 15-20 K, 36 rows each
    assert np.allclose(c.delta_eta_rel, c["prod"], rtol=1e-5, atol=0)


def test_review_values(frame):
    sel = frame[(frame.v_source == "Jacobsen_D_central") & (frame.case == "landau") & (frame.kernel == "stress")
                & (frame.field_kV_cm == 9.0) & (frame.T_K == 15.0)].set_index("variant").delta_eta_rel * 100
    for name, val in {"ys_gap_fixed_quartic": -34.914, "ys_recalibrated": -60.355, "tied_scale": -59.511,
                      "no_neutron_anchor": -52.605, "central": -53.061}.items():
        assert sel[name] == pytest.approx(val, abs=2e-3)


def test_group_validity_blanks(frame):
    assert frame.loc[~frame.valid_R, "delta_eta_rel"].isna().all()
    assert frame.loc[frame.valid_R, "delta_eta_rel"].notna().all()
