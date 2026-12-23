"""Anisotropy with the direct polar xz term (scripts/anisotropy_polar.py)."""

import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

REPO = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(REPO / "scripts"))

import anisotropy_polar as ap  # noqa: E402
import estimate_polar_xz as pol  # noqa: E402

from efshear import landau_qpe as q  # noqa: E402

P = REPO / "data" / "processed"


@pytest.fixture(scope="module")
def frame():
    return pd.read_csv(P / "anisotropy_polar.csv", comment="#", dtype={"f_c_par_E": str})


def test_shared_formula_matches_cubic_estimate():
    c44 = pol.c44_pa()
    for T in (15.0, 30.0):
        for case in ("landau", "zero", "parallel"):
            ref, pz, a_perp = pol.eta_per_q44sq(9.0, T, case, 3.0, c44)
            omega = np.sqrt(q.KAPPA * a_perp)
            assert pol.eta_polar_per_q44sq(pz, omega, 3.0, c44) == pytest.approx(ref, rel=1e-12, abs=0.0)


def test_polar_term_vanishes_without_mean_polarisation():
    gaps = {g: (10.0, 10.0, 12.0) for g in ap.WEIGHTS}
    assert ap.polar_domain_average(0.5, gaps, {g: 0.0 for g in ap.WEIGHTS}, 3.0, 1e11) == 0.0


def test_domain_average_of_equal_domains_is_the_single_domain_value():
    gaps = {g: (10.0, 14.0, 12.0) for g in ap.WEIGHTS}
    pz = {g: 0.03 for g in ap.WEIGHTS}
    one = 0.5 * (pol.eta_polar_per_q44sq(0.03, 10.0, 3.0, 1e11) + pol.eta_polar_per_q44sq(0.03, 14.0, 3.0, 1e11))
    for f in (0.0, 1 / 3, 1.0):
        assert ap.polar_domain_average(f, gaps, pz, 3.0, 1e11) == pytest.approx(one, rel=1e-12, abs=0.0)


def test_central_variant_reproduces_polar_estimate():
    v = pd.read_csv(P / "polar_xz_variants.csv", comment="#")
    e = pd.read_csv(P / "polar_xz_estimate.csv", comment="#")
    e = e[(e.T_K < 300)]
    for _, r in e.iterrows():
        m = v[(v.variant == "central") & (v.T_K == r.T_K) & (v.case == r.case) & np.isclose(v.field_kV_cm,
                                                                                            r.field_kV_cm)]
        if len(m):
            assert m.eta_polar_Pas.iloc[0] == pytest.approx(r.eta_polar_Li_Pas, rel=1e-5, abs=0.0)
    r = v[(v.variant == "central") & (v.T_K == 15) & (v.case == "landau") & (v.field_kV_cm == 9.0)].iloc[0]
    assert r.polar_over_abs_delta_eta_xy == pytest.approx(0.556665, rel=1e-5, abs=0.0)


def test_polar_mixture_is_linear_and_fstar_consistent(frame):
    sel = frame[(frame.case == "landau") & (frame.v_source == "Jacobsen_D_central")]
    checked = 0
    for _, g in sel.groupby(["treatment", "T_K", "field_kV_cm"]):
        e = g.set_index("f_c_par_E").eta_polar_Pas
        assert e["1/3"] == pytest.approx((2 * e["0"] + e["1"]) / 3, rel=1e-7, abs=0.0)  # 8-digit file
        a = g.set_index("f_c_par_E").anisotropy_polar_Pas
        if a.notna().all():
            assert a["1/3"] == pytest.approx((2 * a["0"] + a["1"]) / 3, rel=1e-5, abs=0.0)
        fs = g.f_star_polar.iloc[0]
        if np.isfinite(fs):  # kept only where both endpoints pass
            assert np.isfinite(a["0"]) and np.isfinite(a["1"])
            assert fs == pytest.approx(-a["0"] / (a["1"] - a["0"]), rel=1e-4, abs=0.0)
            checked += 1
    assert checked > 0


def test_polar_term_raises_the_anisotropy(frame):
    """The polar term adds to xz only and is positive, so A + eta_polar > A wherever both are defined."""
    both = frame.dropna(subset=["anisotropy_Pas", "anisotropy_polar_Pas"])
    both = both[both.case != "zero"]
    assert len(both) > 0 and (both.anisotropy_polar_Pas > both.anisotropy_Pas).all()


@pytest.mark.parametrize("treatment,fstar,fstar_pol", [("free_scale", 0.388872, 0.283128),
                                                       ("shared_b", 0.549833, 0.310190)])
def test_fstar_shift_15K_9kV(frame, treatment, fstar, fstar_pol):
    r = frame[(frame.treatment == treatment) & (frame.T_K == 15) & (frame.v_source == "Jacobsen_D_central")
              & (frame.case == "landau") & (frame.field_kV_cm == 9.0)].iloc[0]
    assert r.f_star == pytest.approx(fstar, abs=2e-6)
    assert r.f_star_polar == pytest.approx(fstar_pol, abs=2e-6)
