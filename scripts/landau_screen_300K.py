"""Print the 300 K Landau sensitivity table and write data/processed/landau_screen_300K.csv.

Strain-relaxed bulk polynomial of Bai et al. (2015), sensitivity illustration only, not a fixed-cell phonon
calculation. Width and projected derivative fixed; centre fraction 0.003 (see efshear.landau).
"""

import csv
from math import sqrt
from pathlib import Path

from efshear.landau import CENTER_SHARE, KB_MEV, ratios, thermal, xy_ratio

FIELDS = (0, 3.4, 6.8, 9, 25, 50)
ENERGIES = (1, 1.5, 2, 3, 4)
OUT = Path(__file__).resolve().parent.parent / "data" / "processed" / "landau_screen_300K.csv"
COLUMNS = ["E_kV_cm", "P_C_m2", "parallel_shift_pct", "transverse_shift_pct", "xy_centre_pct",
           "total_change_ppm", "break_even_L_pct"]


def rows():
    for E in FIELDS:
        p, u, v = ratios(E)
        R = xy_ratio(E)
        yield E, (p, 100*(u-1), 100*(v-1), 100*(R-1), 1e6*CENTER_SHARE*(R-1), 100*(1/sqrt(R)-1))


def main():
    print('300 K sensitivity only. Width and L fixed. Assumed centre fraction 0.003.')
    print('  '.join(COLUMNS))
    table = list(rows())
    for E, values in table:
        print(E, *(f'{a:.8g}' for a in values))
    print('2 K Bose weights at illustrative energies, not a fit')
    print('energy_meV  C_over_kB')
    for energy in ENERGIES:
        print(energy, f'{thermal(energy/(KB_MEV*2)):.7g}')

    OUT.parent.mkdir(parents=True, exist_ok=True)
    with OUT.open("w", newline="", encoding="utf-8") as handle:
        handle.write("# landau_screen_300K.csv - produced by scripts/landau_screen_300K.py (efshear.landau)\n"
                     "# 300 K, strain-relaxed bulk Landau polynomial of Bai et al., J. Adv. Dielectr. 5, 1550031 (2015),\n"
                     "# Table 1; sensitivity illustration only, not a fixed-cell phonon calculation. [001] field.\n"
                     "# Linewidth and projected derivative fixed; occupation approximation; centre-only share 0.003\n"
                     "# (finite-mesh, Moid 2026 Table 1; not a finite-q weight). Shifts are of cyclic frequencies.\n"
                     "# xy_centre_pct: change of the zone-centre xy contribution; total_change_ppm: that change applied\n"
                     "# to the centre share only, all other modes fixed. No xz estimate.\n")
        writer = csv.writer(handle, lineterminator="\n")
        writer.writerow(COLUMNS)
        for E, values in table:
            writer.writerow([E, *(f'{a:.8g}' for a in values)])
    print(f'wrote {OUT.relative_to(OUT.parents[2])}')


if __name__ == '__main__':
    main()
