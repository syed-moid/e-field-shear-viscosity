"""Electrostrictive versus lattice xz coupling in the mode coordinate."""
import sys
from pathlib import Path

import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "scripts"))
import xz_coupling_consistency as xc  # noqa: E402

SAVED = pd.read_csv(ROOT / "data/processed/xz_coupling_consistency.csv", comment="#").set_index("quantity").value


def test_file_matches_recomputation():
    fresh = xc.table().set_index("quantity").value
    assert fresh.to_dict() == pytest.approx(SAVED.to_dict(), rel=1e-9, abs=0)


def test_ratio_definition():
    assert SAVED["k_el_electrostrictive"] == pytest.approx(SAVED.c44 * SAVED.Q_eng * SAVED.kappa / 2, rel=1e-9, abs=0)
    assert SAVED["ratio_squared"] == pytest.approx(SAVED["ratio_k_el_over_k44"] ** 2, rel=1e-9, abs=0)


@pytest.mark.parametrize("kappa,a,c44q,pz,gamma,vc", [(2.0, 3.0, 0.7, 0.4, 0.1, 5.0), (0.3, 1.1, 2.5, 1.3, 0.02, 0.6)])
def test_mode_space_polar_term_equals_polarisation_form(kappa, a, c44q, pz, gamma, vc):
    """With Zbar^2/V_c = kappa/2 and k_el = c44 Q kappa/2, the linear force k_el <Q_z> Q_x per cell relaxed through the
    mode susceptibility 1/(omega^2 - nu^2 - 2 i Gamma nu) gives lambda^2 Gamma / (a omega^2), the polar form of S10."""
    zbar = (kappa * vc / 2) ** 0.5
    omega2 = kappa * a
    k_el = c44q * kappa / 2
    qz = vc * pz / zbar
    mode_space = (k_el * qz) ** 2 / vc * 2 * gamma / omega2**2
    polar_form = (c44q * pz) ** 2 * gamma / (a * omega2)
    assert mode_space == pytest.approx(polar_form, rel=1e-12, abs=0)
