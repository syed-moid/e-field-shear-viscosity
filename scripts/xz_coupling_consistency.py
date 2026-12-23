"""Compare the electrostrictive and lattice couplings of xz shear to the polar pair.

Both the pair term and the direct polar term come from one h_xz P_x P_z coupling. The pair term uses the lattice value
|k44| of the zero-field study: the off-diagonal shear derivative of the mass-weighted dynamical matrix in the 300 K
Gamma triplet, set equal to |k66| by cubic symmetry (rms of the two large projected eigenvalues, cm^-2). The direct
polar term uses the electrostrictive coefficient of the free-energy density, c44 Q_eng h_xz P_x P_z.

Conversion. For one polar mode with mass-weighted coordinate Q per primitive cell and P = Zbar Q / V_c, the harmonic
energy per cell V_c a1 P^2 = (1/2) Omega^2 Q^2 with Omega^2 = kappa a1 (src/efshear/landau_qpe.py) gives
Zbar^2 / V_c = kappa / 2. The electrostrictive energy per cell is then h_xz k_el Q_x Q_z with
k_el = c44 Q_eng kappa / 2, in the same units as k44 (the potential h k Q_x Q_z of the pair term).

This conversion is internal to the calibrated model: it inherits the single-mode mapping Omega^2 = kappa a1 and the
scale A of the a1 coefficient. A first-principles conversion would need the soft-mode effective charge and mass, or
the soft-mode eigenvector with Born charges; neither is among the zero-field study's committed data (data/paper1/), so
that route is not evaluated. The polar-to-pair ratio of the two contributions scales as (k_el / k44)^2.
Output: data/processed/xz_coupling_consistency.csv
"""
import sys
from pathlib import Path

import pandas as pd

REPO = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(REPO / "src"), str(REPO / "scripts")]
import estimate_polar_xz as ep  # noqa: E402
import field_sector_xy as xy  # noqa: E402
from efshear import landau_qpe as q  # noqa: E402

OUT = REPO / "data" / "processed" / "xz_coupling_consistency.csv"


def table():
    k44 = xy.pair_L_cm2()[0]
    c44, q_eng = ep.c44_pa(), ep.q_eng_li()
    k_el = c44 * q_eng * q.KAPPA / 2
    ratio = k_el / k44
    rows = [
        ("k44_lattice", k44, "cm^-2", "data/paper1/mode_table_SrTiO3_300K_v6.csv",
         "rms of the two large projected eigenvalues of the 300 K Gamma triplet (scripts/field_sector_xy.py)"),
        ("c44", c44, "Pa", "data/paper1/sound_velocities.csv", "rho v_TA[100]^2 (scripts/estimate_polar_xz.py)"),
        ("Q_eng", q_eng, "m^4 C^-2", "data/literature/electrostriction.csv", "engineering-shear literature scenario"),
        ("kappa", q.KAPPA, "cm^-2 per SI unit of a1", "data/processed/landau_qpe_calibration.csv",
         "Omega^2 = kappa a1 of the calibrated model"),
        ("Zbar2_over_Vc", q.KAPPA / 2, "cm^-2 per SI unit of a1", "derived", "kappa / 2 (single-mode mapping)"),
        ("k_el_electrostrictive", k_el, "cm^-2", "derived", "c44 Q_eng kappa / 2"),
        ("ratio_k_el_over_k44", ratio, "1", "derived", "model-internal conversion"),
        ("ratio_squared", ratio**2, "1", "derived", "factor by which the polar-to-pair ratio scales"),
    ]
    return pd.DataFrame(rows, columns=["quantity", "value", "unit", "source", "note"])


def main():
    frame = table()
    header = ("# xz_coupling_consistency.csv - produced by scripts/xz_coupling_consistency.py\n"
              "# Electrostrictive (c44 Q_eng) and lattice (|k44|) couplings of xz shear to the polar pair, compared in the\n"
              "# mode coordinate through the calibrated model's kappa (Zbar^2/V_c = kappa/2). Model-internal conversion; the\n"
              "# Born-charge route is not available from the zero-field study's committed data.\n")
    with OUT.open("w", encoding="utf-8") as handle:
        handle.write(header)
        frame.to_csv(handle, index=False, float_format="%.10g")
    print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
