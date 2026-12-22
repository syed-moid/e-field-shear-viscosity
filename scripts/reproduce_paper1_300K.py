"""Reproduce eta_xyxy(300 K) of the zero-field study from its copied mode table.

Checks: (1) the summed eta_contrib column against the stored total; (2) the total recomputed from omega_used,
Gamma_hwhm and gamma_C with latvisc against the stored total; (3) per-mode contribution, stress time and n(n+1)
against the stored columns, relative to the six-significant-figure rounding bound.
"""

import numpy as np

from efshear.paper1_modes import N_Q, V_CELL_M3, mode_contributions, read_mode_table, rounding_bound, total_viscosity


def main():
    table = read_mode_table()
    frame = table.frame
    stored = table.eta_total_Pas
    summed = frame["eta_contrib_Pas"].sum()
    recomputed = total_viscosity(frame)
    eta, tau_ps, nn1 = mode_contributions(frame)
    rel = np.abs(eta / frame["eta_contrib_Pas"].to_numpy() - 1)
    bound = rounding_bound(frame)
    print(f"modes: {len(frame)}   V_cell = {V_CELL_M3:.6e} m^3   N_q = {N_Q}")
    print(f"stored total      {stored:.7e} Pa s")
    print(f"summed column     {summed:.10e} Pa s   rel {summed / stored - 1:+.3e}   (7 s.f.: {summed:.6e})")
    print(f"recomputed total  {recomputed:.10e} Pa s   rel {recomputed / stored - 1:+.3e}")
    print(f"per mode: max rel {rel.max():.3e}, median {np.median(rel):.3e}; "
          f"max rel/rounding bound {np.max(rel / bound):.3f}; above bound {int(np.sum(rel > bound))}")
    print(f"tau_stress_ps max rel {np.max(np.abs(tau_ps / frame['tau_stress_ps'] - 1)):.3e};"
          f" n_n_plus_1 max rel {np.max(np.abs(nn1 / frame['n_n_plus_1'] - 1)):.3e}")


if __name__ == "__main__":
    main()
