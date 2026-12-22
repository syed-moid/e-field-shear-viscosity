"""Zero-field eta_xyxy(300 K) of the earlier study is reproduced from its copied mode table."""

import numpy as np
import pytest

from efshear.paper1_modes import (
    mode_contributions,
    quantity_rounding_bound,
    read_mode_table,
    rounding_bound,
    total_viscosity,
)


@pytest.fixture(scope="module")
def table():
    return read_mode_table()


def test_stored_total_and_mode_count(table):
    assert table.eta_total_Pas == 4.749411e-04
    assert len(table.frame) == 11**3 * 15 - 3  # acoustic zeros at Gamma omitted


def test_summed_column_matches_stored_total(table):
    # The column is stored to six significant figures; its sum is within 1.4e-7 of the stored total.
    assert np.isclose(table.frame["eta_contrib_Pas"].sum(), table.eta_total_Pas, rtol=1e-6, atol=0)


def test_recomputed_total_matches_stored_total(table):
    assert np.isclose(total_viscosity(table.frame), table.eta_total_Pas, rtol=1e-6, atol=0)


def test_recomputed_total_matches_summed_column(table):
    eta, _, _ = mode_contributions(table.frame)
    assert np.isclose(eta.sum(), table.frame["eta_contrib_Pas"].sum(), rtol=1e-6, atol=0)


def test_per_mode_within_six_figure_rounding(table):
    frame = table.frame
    eta, tau_ps, nn1 = mode_contributions(frame)
    bound = rounding_bound(frame)
    assert np.all(np.abs(eta / frame["eta_contrib_Pas"] - 1) <= bound)
    assert np.all(np.abs(tau_ps / frame["tau_stress_ps"] - 1) <= quantity_rounding_bound(frame, "tau_stress"))
    assert np.all(np.abs(nn1 / frame["n_n_plus_1"] - 1) <= quantity_rounding_bound(frame, "n_n_plus_1"))
