"""Zero-field control: the Gamma-point shear-derivative blocks of the earlier study against the O_h form.

Under O_h the allowed xy block of a triplet is k [[0,1,0],[1,0,0],[0,0,0]] (efshear.symmetry), with eigenvalues
(-k, 0, +k). The mode table stores, for each Gamma triplet, the eigenvalues of the projected block (construction C,
Lambda_C_cm2; construction B, Lambda_B_cm2; cm^-2 per unit engineering shear). Eigenvalues do not depend on the basis
chosen inside the triplet, so they test the allowed form without the eigenvectors (a necessary condition). The
remainder is |lambda - (-k, 0, k)| / |(-k, 0, k)| with k = (lambda_max - lambda_min)/2, compared with the
symmetry-forbidden fraction the earlier study reported over its mesh (data/paper1/strain_symmetry_check.csv,
block mesh_norm).
"""

import numpy as np
import pandas as pd

from efshear.paper1_modes import read_mode_table
from efshear.symmetry import O_H, allowed_form

CONSTRUCTIONS = {"C": ("Lambda_C_cm2", "K_SCPH (production, C)"), "B": ("Lambda_B_cm2", "K_HA (production, B)")}


def mesh_remainder():
    from efshear.paper1_modes import MODE_TABLE
    frame = pd.read_csv(MODE_TABLE.parent / "strain_symmetry_check.csv", comment="#")
    rows = frame[frame["block"] == "mesh_norm"].set_index("K")
    return rows[["median", "p90", "p99", "max"]]


def gamma_triplets():
    frame = read_mode_table().frame
    gamma = frame[frame["iq"] == 0]
    out = []
    form = allowed_form(O_H, "xy")[0]
    expected = np.sort(np.linalg.eigvalsh(form))  # (-1/sqrt2, 0, 1/sqrt2): pattern (-k, 0, k)
    for name, (column, _) in CONSTRUCTIONS.items():
        for omega, group in gamma.groupby("omega_r_cm1"):
            lam = np.sort(group[column].to_numpy(float))
            k = (lam[2] - lam[0]) / 2
            pattern = k * expected / expected[2]
            out.append({"construction": name, "omega_r_cm1": omega, "lambda_cm2": lam, "k_cm2": k,
                        "remainder": float(np.linalg.norm(lam - pattern) / np.linalg.norm(pattern))})
    return out


def main():
    mesh = mesh_remainder()
    print("earlier study, symmetry-forbidden fraction over the mesh:")
    print(mesh.to_string(float_format=lambda v: f"{v:.4f}"))
    print("Gamma triplets, eigenvalues of the projected xy block vs O_h pattern (-k, 0, k):")
    for row in gamma_triplets():
        lam = ", ".join(f"{v:.6g}" for v in row["lambda_cm2"])
        print(f"  {row['construction']}  omega_r {row['omega_r_cm1']:8.3f} cm^-1  lambda = ({lam})  "
              f"k = {row['k_cm2']:.6g}  remainder {100 * row['remainder']:.2f} %")


if __name__ == "__main__":
    main()
