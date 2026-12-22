"""Zero-field consistency of the continuum soft sector with the 11^3 mesh of the zero-field study at 300 K.

Inputs (all from data/paper1, lattice-shear-viscosity v3.1):
- Delta = 88.9641 cm^-1 and Gamma = 11.2969 cm^-1: the Gamma-point TO1 row of the mode table (Vogt values);
- |L|: root mean square of the Gamma-triplet Lambda_C values of the mode table, degeneracy 3 (preserves sum L^2);
- v: fit of omega^2 = Delta_0^2 + v^2 q^2 to the transverse soft pair (branches 4, 5, SCPH 300 K) of
  dispersion_hybrid_SrTiO3.csv for 0 < |q| <= 1/11 (2 pi/a), all three directions together (written to
  data/processed/soft_branch_velocity_fit.csv, with per-direction fits);
- q_c = |q| of the first shell of the 11^3 mesh, 1/11 (2 pi/a): the radius of shells 0 and 1.
Compared with the sum of eta over shells 0 and 1 in data/processed/sector_weights_300K.csv (all modes), and, as a
second diagnostic, over the soft-branch modes of those shells only. Nothing is tuned. A second cutoff, the sphere
with the volume of the seven mesh cells, is reported as a cutoff sensitivity.

Output: data/processed/sector_vs_mesh_300K.csv
"""

from pathlib import Path

import numpy as np
import pandas as pd

from efshear.paper1_modes import A_CELL_M, CM1_TO_RAD_S, MESH_N, N_Q, read_mode_table
from efshear.sector import Branch, sector_eta

REPO = Path(__file__).resolve().parents[1]
DISP = REPO / "data" / "paper1" / "dispersion_hybrid_SrTiO3.csv"
SECTORS = REPO / "data" / "processed" / "sector_weights_300K.csv"
OUT = REPO / "data" / "processed" / "sector_vs_mesh_300K.csv"
OUT_FIT = REPO / "data" / "processed" / "soft_branch_velocity_fit.csv"
T = 300.0
Q_FIT_MAX = 1.0 / MESH_N  # 2 pi / a
SOFT_BRANCHES = (4, 5)
TWO_PI_A = 2 * np.pi / A_CELL_M


def _direction(row):
    nonzero = np.sort(np.abs([row.qx, row.qy, row.qz]))[::-1]
    count = int(np.sum(nonzero > 1e-9))
    return {1: "Gamma-X [100]", 2: "Gamma-M [110]", 3: "Gamma-R [111]"}[count]


def velocity_fit():
    d = pd.read_csv(DISP, comment="#")
    d["q"] = np.sqrt(d.qx**2 + d.qy**2 + d.qz**2)
    d = d[(d.branch.isin(SOFT_BRANCHES)) & (d.q > 0.002) & (d.q <= Q_FIT_MAX + 1e-9)].copy()
    d["direction"] = [_direction(r) for r in d.itertuples()]
    d = d.drop_duplicates(subset=["qx", "qy", "qz", "branch"])
    rows = []
    for name, group in [("all", d)] + list(d.groupby("direction")):
        x = group.q.to_numpy() ** 2  # (2 pi/a)^2; fitted in these units and cm^-2, converted after
        y = group.omega_scph300_cm1.to_numpy() ** 2
        A = np.column_stack([np.ones_like(x), x])
        coef, *_ = np.linalg.lstsq(A, y, rcond=None)
        resid = y - A @ coef
        dof = len(x) - 2
        cov = np.linalg.inv(A.T @ A) * (resid @ resid) / dof
        scale = CM1_TO_RAD_S / TWO_PI_A  # (cm^-1 per 2 pi/a) -> m/s
        v = np.sqrt(coef[1]) * scale
        rows.append({
            "direction": name, "n_points": len(x), "q_max_2pi_a": group.q.max(),
            "delta0_cm1": np.sqrt(coef[0]), "v_m_s": v,
            "v_err_m_s": 0.5 * np.sqrt(cov[1, 1]) / np.sqrt(coef[1]) * scale,
            "rms_rel_resid_omega2": float(np.sqrt(np.mean((resid / y) ** 2))),
        })
    return pd.DataFrame(rows)


def mesh_sums():
    frame = read_mode_table().frame
    fold = lambda x: x - np.round(x)  # noqa: E731
    n2 = np.round(sum((fold(frame[c]) * MESH_N) ** 2 for c in ("qa", "qb", "qc"))).astype(int)
    soft = ((n2 == 0) & (frame.sector == "gamma_sector")) | ((n2 == 1) & frame.nu.isin(SOFT_BRANCHES))
    triplet = frame[(n2 == 0) & (frame.sector == "gamma_sector")]
    shells = pd.read_csv(SECTORS, comment="#")
    shell01 = shells[(shells.grouping == "q_shell") & shells.label.isin(["shell_0", "shell_1"])].eta_Pas.sum()
    return {
        "all_modes_shells_0_1": float(shell01),
        "soft_branch_shells_0_1": float(frame.loc[soft, "eta_contrib_Pas"].sum()),
        "gamma_triplet_only": float(triplet.eta_contrib_Pas.sum()),
    }, triplet


def main():
    fit = velocity_fit()
    with OUT_FIT.open("w", encoding="utf-8") as handle:
        handle.write("# soft_branch_velocity_fit.csv - produced by scripts/sector_vs_mesh_300K.py\n"
                     "# Fit omega^2 = Delta0^2 + v^2 q^2 to the transverse soft pair (branches 4, 5) of\n"
                     "# data/paper1/dispersion_hybrid_SrTiO3.csv, SCPH 300 K, 0 < |q| <= 1/11 (2 pi/a), a = 3.8930 Angstrom.\n"
                     "# Linear least squares in (q^2, omega^2), unweighted. 'all' is the isotropic value used by the sector model.\n")
        fit.to_csv(handle, index=False, float_format="%.6g")
    v = float(fit.loc[fit.direction == "all", "v_m_s"].iloc[0])

    mesh, triplet = mesh_sums()
    gamma_row = triplet.iloc[0]
    delta_cm1, width_cm1 = float(gamma_row.omega_used_cm1), float(gamma_row.Gamma_hwhm_cm1)
    L_cm2 = float(np.sqrt(np.mean(triplet.Lambda_C_cm2.to_numpy() ** 2)))
    branch = Branch(delta_cm1 * CM1_TO_RAD_S, v, width_cm1 * CM1_TO_RAD_S, 3, "soft TO triplet")
    L = L_cm2 * CM1_TO_RAD_S**2
    cutoffs = {
        "first-shell radius 1/11": Q_FIT_MAX * TWO_PI_A,
        "equal-volume sphere, 7 cells (sensitivity)": (7 * 3 / (4 * np.pi * N_Q)) ** (1 / 3) * TWO_PI_A,
    }
    rows = []
    for cut_name, q_c in cutoffs.items():
        for kernel in ("occupation", "stress"):
            res = sector_eta([branch], L, T, kernel, q_cut=q_c)
            for mesh_name, mesh_eta in mesh.items():
                rows.append({
                    "cutoff": cut_name, "q_c_2pi_a": q_c / TWO_PI_A, "kernel": kernel,
                    "delta_cm1": delta_cm1, "Gamma_hwhm_cm1": width_cm1, "v_m_s": v, "L_rms_cm2": L_cm2,
                    "degeneracy": 3, "sector_eta_Pas": res.eta, "n_grid": res.n_grid,
                    "mesh_quantity": mesh_name, "mesh_eta_Pas": mesh_eta, "ratio_sector_over_mesh": res.eta / mesh_eta,
                })
    table = pd.DataFrame(rows)
    with OUT.open("w", encoding="utf-8") as handle:
        handle.write("# sector_vs_mesh_300K.csv - produced by scripts/sector_vs_mesh_300K.py; zero field, 300 K, diagnostic.\n"
                     "# Continuum sector model (sphere, isotropic v, constant L and Gamma, one triplet branch) vs finite-mesh\n"
                     "# model result of the zero-field study (11^3 mesh, stress-correlator kernel) over the same shells.\n"
                     "# Not expected to agree closely; nothing tuned. Mesh values: all_modes_shells_0_1 from\n"
                     "# data/processed/sector_weights_300K.csv; soft_branch_shells_0_1 = Gamma triplet + branches 4, 5 at\n"
                     "# the six first-shell points; gamma_triplet_only = the three Gamma-point TO1 modes.\n")
        table.to_csv(handle, index=False, float_format="%.6g")
    with pd.option_context("display.width", 220, "display.max_columns", 30):
        print(fit.to_string(index=False))
        print(table[["cutoff", "kernel", "sector_eta_Pas", "mesh_quantity", "mesh_eta_Pas",
                     "ratio_sector_over_mesh"]].to_string(index=False))


if __name__ == "__main__":
    main()
