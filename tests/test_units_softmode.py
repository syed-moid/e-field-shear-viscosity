"""Linewidth conventions, soft-mode readers and the zero-field diagnostics."""

import importlib.util
from math import isclose, pi
from pathlib import Path

import numpy as np
import pytest
from scipy.constants import speed_of_light

from efshear.softmode_inputs import paper1_vogt, tc_vogt, yamada_shirane_gamma, yamada_shirane_omega
from efshear.units import CM1_TO_RAD_S, MEV_TO_CM1, MEV_TO_RAD_S, THZ_TO_RAD_S, hwhm_rad_s, to_rad_s

SCRIPTS = Path(__file__).resolve().parent.parent / "scripts"


def _script(name):
    spec = importlib.util.spec_from_file_location(name, SCRIPTS / f"{name}.py")
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


def test_unit_factors():
    assert isclose(CM1_TO_RAD_S, 2 * pi * speed_of_light * 100)
    assert isclose(THZ_TO_RAD_S, 2 * pi * 1e12)
    assert isclose(MEV_TO_CM1, 8.065544, rel_tol=1e-6)
    assert isclose(to_rad_s(1.0, "meV"), MEV_TO_RAD_S)


def test_cyclic_thz_hwhm_matches_project_convention():
    # Gamma = 2 pi 1e12 d for a cyclic HWHM d in THz
    assert isclose(hwhm_rad_s(0.2, "THz", "hwhm"), 2 * pi * 1e12 * 0.2)


def test_full_width_is_halved_once():
    assert isclose(hwhm_rad_s(2.0, "meV", "fwhm"), hwhm_rad_s(1.0, "meV", "hwhm"))
    with pytest.raises(ValueError):
        hwhm_rad_s(1.0, "meV", "fullwidth")
    with pytest.raises(ValueError):
        to_rad_s(1.0, "K")


def test_paper1_vogt_is_read_as_hwhm():
    gamma = paper1_vogt()["Gamma"]
    assert np.allclose(gamma["rad_s"], gamma["value_cm1"] * CM1_TO_RAD_S)


def test_tc_vogt_is_halved():
    _, gamma = tc_vogt()
    assert np.allclose(gamma["Gamma_rad_s"], 0.5 * gamma["gamma_meV"] * MEV_TO_RAD_S)


def test_yamada_shirane_readers():
    omega = yamada_shirane_omega()
    assert set(omega["material"]) == {"SrTiO3"}
    assert len(omega) == 19 and omega["T_K"].min() == 4.5 and omega["T_K"].max() == 293
    gamma = yamada_shirane_gamma()
    assert np.allclose(gamma["Gamma_rad_s"], gamma["gamma_meV"] * MEV_TO_RAD_S)


def test_vogt_digitisation_ratios():
    module = _script("compare_vogt_digitisations")
    frame = module.build()
    g = frame[frame["quantity"] == "Gamma_HWHM"]["ratio"]
    assert len(g) == 35
    assert (round(g.mean(), 3), round(g.min(), 3), round(g.max(), 3)) == (0.890, 0.823, 1.021)


def test_sector_checks_against_quoted_shares():
    module = _script("sector_weights_300K")
    _, frame, total = module.build()
    checks = frame[frame["grouping"] == "check"].set_index("label")["share"]
    assert round(100 * checks["gamma_TO1_triplet"], 1) == 0.3
    assert round(100 * checks["omega_r_[100-150)"]) == 76
    for grouping in ("sector_column", "omega_r_band_cm1", "q_shell"):
        assert isclose(frame[frame["grouping"] == grouping]["share"].sum(), 1.0, rel_tol=1e-12)
        assert frame[frame["grouping"] == grouping]["n_modes"].sum() == 19962


def test_softmode_weight_reference_is_unity_at_paper1_inputs():
    module = _script("softmode_weight_vs_T")
    ref, omega_cm1, gamma_cm1 = module.reference()
    assert (omega_cm1, gamma_cm1) == (88.9641, 11.2969)
    f = module.factors(300.0, omega_cm1 * CM1_TO_RAD_S, gamma_cm1 * CM1_TO_RAD_S)
    assert f["_F_stress"] == ref["_F_stress"]
    assert isclose(module.heat_capacity(1e-8), 1.0)
