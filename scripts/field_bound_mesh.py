"""Imposed-shift sensitivities of the finite-mesh shear coefficient at 300 K.

Use the same kernel in the zero-field and shifted sums. Occupation relaxation is primary.
The stress interpolation reproduces the Paper 1 reference (4.749411e-4 Pa s).

Shift: the calibrated quantum-paraelectric model (src/efshear/landau_qpe.py, central a11) gives the parallel-like
fractional squared-frequency shift s(E) = 6 a11 P^2/a1 at q = 0 and 300 K, the largest of the three cases. The same s
is applied as omega^2 -> (1 + s) omega^2 to
  (a) the soft manifold: rows with sector "imaginary" or "gamma_sector";
  (b) every mode.
Strain derivatives and linewidths stay fixed. Both cases are illustrative, without a bound on material response.
Fields of 25 and 50 kV/cm exceed the measured range.

Analytic check: with classical weights (n(n+1) -> (k_B T / hbar omega)^2) and the occupation time, case (b) is exactly
(1 + s)^-2 - 1 = -2 s + O(s^2).

250 K: paper 1 committed per-mode data only at 300 K, so this calculation is unavailable at 250 K without new runs.

Output: data/processed/field_bound_mesh.csv
"""

from pathlib import Path

import numpy as np
import pandas as pd
from scipy.constants import Boltzmann as K_B
from scipy.constants import hbar as HBAR

from efshear import landau_qpe as q
from efshear.paper1_modes import CM1_TO_RAD_S, N_Q, V_CELL_M3, read_mode_table, total_viscosity
from latvisc.viscosity import bose_einstein

REPO = Path(__file__).resolve().parents[1]
OUT = REPO / "data" / "processed" / "field_bound_mesh.csv"
BASELINES = REPO / "data" / "processed" / "field_bound_baselines.csv"
T_K = 300.0
FIELDS = (0.0, 3.4, 6.8, 9.0, 25.0, 50.0)
MEASURED_MAX_KV_CM = 9.1
ETA_PAPER1 = 4.749411e-4
SOFT = ("imaginary", "gamma_sector")


def eta(frame, s, mask, kernel="stress", classical=False, T=T_K, width_factor=1.0):
    """eta_xyxy with omega^2 -> (1 + s) omega^2 and Gamma -> width_factor Gamma on rows ``mask``, Lambda fixed."""
    factor = np.where(mask, 1.0 + s, 1.0)
    omega = frame.omega_used_cm1.to_numpy(float) * CM1_TO_RAD_S * np.sqrt(factor)
    width = frame.Gamma_hwhm_cm1.to_numpy(float) * CM1_TO_RAD_S * np.where(mask, width_factor, 1.0)
    gamma = frame.gamma_C.to_numpy(float) / factor
    if kernel == "stress":
        tau = 1 / (2 * width) + 2 * width / omega**2
    elif kernel == "occupation":
        tau = 1 / (2 * width)
    else:
        raise ValueError(kernel)
    if classical:
        weight = np.full_like(omega, K_B * T)
    else:
        n = bose_einstein(omega, T)
        weight = (HBAR * omega) ** 2 * n * (n + 1) / (K_B * T)
    return float(np.sum(weight * gamma**2 * tau) / (V_CELL_M3 * N_Q))


def rows(frame):
    soft = frame.sector.isin(SOFT).to_numpy()
    every = np.ones(len(frame), bool)
    out = []
    base = {(k, c): eta(frame, 0.0, every, k, c) for k in ("stress", "occupation") for c in (False, True)}
    for field in FIELDS:
        s = q.shifts(field, T_K).parallel_sq - 1.0 if field else 0.0
        row = {"T_K": T_K, "field_kV_cm": field, "extrapolated_field": field > MEASURED_MAX_KV_CM,
               "frac_omega2_shift": s}
        for kernel in ("stress", "occupation"):
            for label, mask in (("a_soft", soft), ("b_all", every)):
                row[f"rel_{label}_{kernel}"] = eta(frame, s, mask, kernel) / base[(kernel, False)] - 1.0
            row[f"rel_b_all_{kernel}_classical"] = eta(frame, s, every, kernel, True) / base[(kernel, True)] - 1.0
        row["analytic_b_classical_occupation"] = -2.0 * s
        row["exact_b_classical_occupation"] = (1.0 + s) ** -2 - 1.0
        row["delta_eta_a_soft_stress_Pas"] = row["rel_a_soft_stress"] * ETA_PAPER1
        row["delta_eta_b_all_stress_Pas"] = row["rel_b_all_stress"] * ETA_PAPER1
        out.append(row)
    return pd.DataFrame(out)


def main():
    table = read_mode_table()
    total = total_viscosity(table.frame)
    if f"{total:.6e}" != f"{ETA_PAPER1:.6e}":
        raise SystemExit(f"STOP: reproduced eta_xyxy(300 K) = {total:.6e} differs from {ETA_PAPER1:.6e}")
    own = eta(table.frame, 0.0, np.ones(len(table.frame), bool))
    assert abs(own / total - 1) < 1e-12, (own, total)
    frame = rows(table.frame)
    doc = __doc__.split("\n\n")
    head = ["field_bound_mesh - produced by scripts/field_bound_mesh.py", *doc[:5],
            f"Paper 1 stress eta_xyxy(300 K) = {total:.6e} Pa s. Soft-manifold share of eta: "
            f"{table.frame[table.frame.sector.isin(SOFT)].eta_contrib_Pas.sum() / table.eta_total_Pas:.4f}.",
            "Columns: rel_<case>_<kernel> = Delta eta / eta at zero field; delta_eta_*_Pas use the stress kernel "
            "and the stress baseline at 300 K."]
    with OUT.open("w", encoding="utf-8") as handle:
        handle.write("".join("# " + line + "\n" for block in head for line in block.split("\n")))
        frame.to_csv(handle, index=False, float_format="%.6g")
    soft = table.frame.sector.isin(SOFT).to_numpy()
    base = []
    for kernel in ("occupation", "stress"):
        e0 = eta(table.frame, 0.0, np.ones(len(table.frame), bool), kernel)
        es = eta(table.frame[soft], 0.0, np.ones(int(soft.sum()), bool), kernel)
        base.append({"kernel": kernel, "eta0_xy_300K_Pas": e0, "soft_manifold_Pas": es, "soft_share": es / e0})
    with BASELINES.open("w", encoding="utf-8") as handle:
        handle.write("# field_bound_baselines - produced by scripts/field_bound_mesh.py\n"
                     "# Zero-field whole-mesh eta_xyxy(300 K) of the zero-field study's mode table and its soft-manifold part\n"
                     "# (sectors imaginary and gamma_sector), for each kernel; the denominators of field_bound_mesh.csv.\n")
        pd.DataFrame(base).to_csv(handle, index=False, float_format="%.10g")
    with pd.option_context("display.width", 250, "display.max_columns", 30):
        print(frame.to_string(index=False))


if __name__ == "__main__":
    main()
