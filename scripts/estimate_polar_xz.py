"""Scale estimate of the direct polar xz term under a [001] field.

Order-of-magnitude estimate; mode mass and effective charge from the stated model; electrical boundary condition for
the ac strain not derived; excluded from occupation coefficients and added separately in anisotropy_polar.py.

Physics (theory draft, "A second distinction at finite bias"): at fixed strain the free energy per volume contains
(1/2) c44 (h_xz - Q44 P_x P_z)^2, so with a mean P_z the shear force per volume is linear in the fluctuation dP_x:
lambda = c44 Q44 P_z. With Green-Kubo, <dP_x^2> = k_B T / (2 V a_perp) for the uniform perpendicular polar mode of
curvature a_perp (F = V a_perp dP_x^2) and int f dt = 2 Gamma/omega_perp^2 for its normalised correlation,

    eta_polar = lambda^2 Gamma / (a_perp omega_perp^2) = (c44 Q44 P_z)^2 Gamma / (kappa a_perp^2),

with omega_perp^2 = kappa a_perp. This is the time 2 Gamma/omega^2 of a directly relaxing polar coordinate, not an
occupation relaxation.
Inputs: P_z(E, T), a1, a11, a12 and kappa from the calibrated quantum-paraelectric model (src/efshear/landau_qpe.py,
central a11); a_perp = a1 + a12 P_z^2 (landau), a1 (zero) or a1 + 6 a11 P_z^2 (parallel), the three perpendicular
cases; Gamma = Vogt (1995) HWHM in the reading of S. Moid, Eur. Phys. J. B 99, 187 (2026), interpolated at low T
(300 K proxy: 11.2969 cm^-1, the last point of that reading, at 298.17 K, which is also the Gamma-point TO1 width of
that paper's 300 K mode table; used at 300 K without extrapolation); c44 = rho v_TA[100]^2 from the literature row of data/paper1/sound_velocities.csv (Bell and
Rupprecht, Phys. Rev. 129, 90 (1963), 300 K), used at all T. Q (engineering shear, h_xz = Q P_x P_z): the estimate is
given per Q^2 (eta_polar_per_Q44sq, Pa s per (m^4 C^-2)^2) with the break-even Q that would make eta_polar equal to a
reference change, and as a literature scenario with Q_eng = 0.01914 m^4 C^-2 (Li et al., Phys. Rev. B 73, 184112
(2006), Eq. (7) and Table II; data/literature/electrostriction.csv): eta_polar_Li_Pas and its ratio to the reference,
polar_over_reference_Li (a ratio of magnitudes, never a fraction of the xz loss). The reference is the low-T xy sector change |Delta eta_xy| (field_sector_xy.csv, landau case, occupation kernel, central
dispersion, valid points) and, at 300 K, the stress-interpolation imposed shifts (a) and (b)
(field_bound_mesh.csv). The comparison is of magnitudes only.

Output: data/processed/polar_xz_estimate.csv
"""

import sys
from pathlib import Path

import numpy as np
import pandas as pd

sys.path.insert(0, str(Path(__file__).resolve().parent))
import field_sector_xy as xy  # noqa: E402

from efshear import landau_qpe as q  # noqa: E402
from efshear.paper1_modes import CM1_TO_RAD_S  # noqa: E402

REPO = Path(__file__).resolve().parents[1]
SOUND = REPO / "data" / "paper1" / "sound_velocities.csv"
XY = REPO / "data" / "processed" / "field_sector_xy.csv"
BOUND = REPO / "data" / "processed" / "field_bound_mesh.csv"
OUT = REPO / "data" / "processed" / "polar_xz_estimate.csv"
LIT = REPO / "data" / "literature" / "electrostriction.csv"
RHO_LIT = 5110.0  # kg/m^3, density quoted in the header of data/paper1/sound_velocities.csv (Bell and Rupprecht)
GAMMA_300_CM1 = 11.2969
LOW_FIELDS = (3.4, 4.5, 6.8, 9.0)
HIGH_FIELDS = (3.4, 6.8, 9.0, 25.0, 50.0)


def c44_pa():
    s = pd.read_csv(SOUND, comment="#")
    row = s[(s.material == "SrTiO3") & (s.direction == "[100]") & (s.branch == "TA")].iloc[0]
    return RHO_LIT * float(row.v_lit_m_s) ** 2


def q_eng_li():
    """Engineering-shear electrostrictive coefficient (m^4 C^-2) of the literature scenario."""
    lit = pd.read_csv(LIT, comment="#")
    row = lit[(lit.quantity == "Q_eng") & (lit.unit == "m^4 C^-2")].iloc[0]
    return float(row.value)


def eta_polar_per_q44sq(p_z, omega_perp_cm1, gamma_cm1, c44):
    """eta_polar / Q44^2 = (c44 P_z)^2 Gamma / (kappa a_perp^2), with a_perp = omega_perp^2 / kappa (Pa s per
    (m^4 C^-2)^2); omega_perp is the gap of the polar mode that couples to the shear channel."""
    kappa_si = q.KAPPA * CM1_TO_RAD_S**2  # (rad/s)^2 per SI unit of a
    a_perp = omega_perp_cm1**2 / q.KAPPA
    return (c44 * p_z) ** 2 * gamma_cm1 * CM1_TO_RAD_S / (kappa_si * a_perp**2)


def eta_per_q44sq(field, T, case, gamma_cm1, c44):
    s = q.shifts(field, T)
    a1 = s.a1
    a_perp = {"landau": a1 + q.A12 * s.P_z**2, "zero": a1, "parallel": a1 + 6 * q.A11 * s.P_z**2}[case]
    kappa_si = q.KAPPA * CM1_TO_RAD_S**2  # (rad/s)^2 per SI unit of a
    lam_per_q44 = c44 * s.P_z
    return lam_per_q44**2 * gamma_cm1 * CM1_TO_RAD_S / (kappa_si * a_perp**2), s.P_z, a_perp


def main():
    c44 = c44_pa()
    q_eng = q_eng_li()
    xyt = pd.read_csv(XY, comment="#")
    ref_xy = xyt[(xyt.kernel == "occupation") & (xyt.case == "landau") & (xyt.v_source == "Jacobsen_D_central")
                 & xyt.valid_D]
    bound = pd.read_csv(BOUND, comment="#").set_index("field_kV_cm")
    rows = []
    for T in sorted(ref_xy.T_K.unique()):
        gamma = xy.gamma_cm1(T)
        for field in LOW_FIELDS:
            ref = ref_xy[(ref_xy.T_K == T) & (ref_xy.field_kV_cm == field)].iloc[0]
            for case in xy.CASES:
                c, pz, ap = eta_per_q44sq(field, T, case, gamma, c44)
                rows.append({"T_K": T, "field_kV_cm": field, "extrapolated_field": False, "case": case,
                             "P_z_C_m2": pz, "a_perp_SI": ap, "Gamma_hwhm_cm1": gamma, "c44_Pa": c44,
                             "eta_polar_per_Q44sq": c, "reference": "low-T xy sector |Delta eta|, landau, occupation",
                             "reference_abs_Pas": abs(ref.delta_eta_Pas),
                             "breakeven_Q44_m4_C2": np.sqrt(abs(ref.delta_eta_Pas) / c)})
    for field in HIGH_FIELDS:
        for case in xy.CASES:
            c, pz, ap = eta_per_q44sq(field, 300.0, case, GAMMA_300_CM1, c44)
            for label, col in (("300 K stress scenario (a) soft manifold", "delta_eta_a_soft_stress_Pas"),
                               ("300 K stress scenario (b) all modes", "delta_eta_b_all_stress_Pas")):
                ref = abs(float(bound.loc[field, col]))
                rows.append({"T_K": 300.0, "field_kV_cm": field, "extrapolated_field": field > 9.1, "case": case,
                             "P_z_C_m2": pz, "a_perp_SI": ap, "Gamma_hwhm_cm1": GAMMA_300_CM1, "c44_Pa": c44,
                             "eta_polar_per_Q44sq": c, "reference": label, "reference_abs_Pas": ref,
                             "breakeven_Q44_m4_C2": np.sqrt(ref / c)})
    frame = pd.DataFrame(rows)
    doc = __doc__.split("\n\n")
    head = ["polar_xz_estimate - produced by scripts/estimate_polar_xz.py", *doc[:4],
            f"c44 = {c44:.4e} Pa. Columns: eta_polar_per_Q44sq in Pa s per (m^4 C^-2)^2; eta_polar = that x Q44^2; "
            "breakeven_Q44_m4_C2 = Q44 at which eta_polar equals reference_abs_Pas."]
    with OUT.open("w", encoding="utf-8") as handle:
        handle.write("".join("# " + line + "\n" for block in head for line in block.split("\n")))
        frame["eta_polar_Li_Pas"] = frame.eta_polar_per_Q44sq * q_eng**2
        frame["polar_over_reference_Li"] = frame.eta_polar_Li_Pas / frame.reference_abs_Pas
        frame.to_csv(handle, index=False, float_format="%.6g")
    with pd.option_context("display.width", 250, "display.max_rows", 200):
        print(f"c44 = {c44:.4e} Pa")
        print(frame[(frame.case == "landau")][["T_K", "field_kV_cm", "P_z_C_m2", "eta_polar_per_Q44sq", "reference",
                                               "reference_abs_Pas", "breakeven_Q44_m4_C2"]].to_string(index=False))


if __name__ == "__main__":
    main()
