"""Write data/README.md: one table of every input file (origin, licence, SHA-256, scripts that refer to it) and one of
every processed file with its producing script.

Inputs and checksums come from provenance/inputs.csv (checked by tests/test_provenance.py). Producers are pinned in
PRODUCERS below; tests/test_data_inventory.py checks that every processed file is listed and that the file written
here is current. "Read by" lists the scripts, modules and tests whose source names the file (folder and file name).
"""
import csv
import re
from pathlib import Path

REPO = Path(__file__).resolve().parents[1]
INPUTS = REPO / "provenance" / "inputs.csv"
PROCESSED = REPO / "data" / "processed"
OUT = REPO / "data" / "README.md"

PAPER1 = "https://github.com/syed-moid/lattice-shear-viscosity"
TC = "https://github.com/syed-moid/ferroelectric-soft-mode-transport"
JACOBSEN = "https://arxiv.org/abs/2404.16334"

LICENCE = {
    PAPER1: "MIT (zero-field study repository, tag v3.1)",
    TC: "CC BY 4.0 (transport study, `DATA_LICENSE.md`)",
    JACOBSEN: "numeric readings checked against the [CC BY 4.0 article](https://doi.org/10.1103/PhysRevB.110.054302), "
              "[credit and method](literature/STO/jacobsen_2024/README.md)",
    "this repository": "MIT (this repository); cite the original source",
}

#: Literature source of each extraction folder or file (figure, table or page where known).
SOURCE = {
    "yamada_shirane_1969/omega_T.csv": "Y. Yamada and G. Shirane, J. Phys. Soc. Jpn. 26, 396 (1969), Table II (p. 399) "
                                       "and Figs. 2-3 (p. 398)",
    "yamada_shirane_1969/gamma_T.csv": "Y. Yamada and G. Shirane, J. Phys. Soc. Jpn. 26, 396 (1969), Fig. 6",
    "vogt_1995/": "H. Vogt, Phys. Rev. B 51, 8046 (1995), Fig. 6",
    "fauque_2022/": "B. Fauqué et al., Phys. Rev. B 106, L140301 (2022)",
    "verdi_2023/": "C. Verdi et al., Phys. Rev. Materials 7, L030801 (2023)",
    "tadano_2015/": "T. Tadano and S. Tsuneyuki, Phys. Rev. B 92, 054301 (2015)",
    "TC_": "extraction notes of the transport study",
    "jacobsen_2024/fig4": "H. Jacobsen et al., Phys. Rev. B 110, 054302 (2024); arXiv:2404.16334v2, Fig. 4",
    "jacobsen_2024/fig5": "H. Jacobsen et al., Phys. Rev. B 110, 054302 (2024); arXiv:2404.16334v2, Fig. 5",
    "electrostriction.csv": "Y. L. Li et al., Phys. Rev. B 73, 184112 (2006), Table II",
    "transverse_coefficient.csv": "G. Bai et al., J. Adv. Dielectr. 5, 1550031 (2015), Table 1; G. Sheng et al., "
                                  "J. Appl. Phys. 108, 084113 (2010), ref. 30",
    "ys1969_marker_readings.csv": "manual reading of Yamada and Shirane (1969), Figs. 2-3, p. 398",
    "data/paper1/": "zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026)",
}

#: Producing script of every processed file.
PRODUCERS = {
    "anisotropy_polar.csv": "anisotropy_polar.py",
    "anisotropy_polar_validity.csv": "anisotropy_polar.py",
    "polar_xz_variants.csv": "anisotropy_polar.py",
    "cancellation.csv": "cancellation.py",
    "cancellation_curve.csv": "cancellation.py",
    "cutoff_vs_D.csv": "cutoff_vs_D.py",
    "field_bound_mesh.csv": "field_bound_mesh.py",
    "field_bound_baselines.csv": "field_bound_mesh.py",
    "field_sector_tetragonal.csv": "field_sector_tetragonal.py",
    "field_sector_tetragonal_geometry.csv": "field_sector_tetragonal.py",
    "field_sector_tetragonal_validity.csv": "field_sector_tetragonal.py",
    "field_sector_xy.csv": "field_sector_xy.py",
    "field_sector_xy_2K_scenario.csv": "field_sector_xy.py",
    "field_sector_xy_ratio_points.csv": "field_sector_xy.py",
    "field_sector_xy_validity.csv": "field_sector_xy.py",
    "field_sector_xz.csv": "field_sector_xz.py",
    "field_sector_xz_validity.csv": "field_sector_xz.py",
    "gap_sensitivity.csv": "gap_sensitivity.py",
    "gap_sensitivity_validity.csv": "gap_sensitivity.py",
    "jacobsen_fig4_curve_fits.csv": "extract_jacobsen_vector.py",
    "jacobsen_vector_extraction_log.csv": "extract_jacobsen_vector.py",
    "landau_qpe_calibration.csv": "calibrate_landau_qpe.py",
    "landau_qpe_checks.csv": "calibrate_landau_qpe.py",
    "landau_screen_300K.csv": "landau_screen_300K.py",
    "landau_shifts_vs_T.csv": "landau_shifts_vs_T.py",
    "landau_vs_measured.csv": "landau_shifts_vs_T.py",
    "numbers_ledger.csv": "build_numbers_ledger.py",
    "polar_xz_estimate.csv": "estimate_polar_xz.py",
    "sector_vs_mesh_300K.csv": "sector_vs_mesh_300K.py",
    "soft_branch_velocity_fit.csv": "sector_vs_mesh_300K.py",
    "sector_weights_300K.csv": "sector_weights_300K.py",
    "sector_zero_field_vs_T.csv": "sector_zero_field_vs_T.py",
    "softmode_weight_vs_T.csv": "softmode_weight_vs_T.py",
    "vogt_digitisation_comparison.csv": "compare_vogt_digitisations.py",
    "xz_coupling_consistency.csv": "xz_coupling_consistency.py",
    "ys_dispersion_4p5K.csv": "fit_zero_field_dispersion.py",
    "ys_marker_sensitivity.csv": "ys_marker_sensitivity.py",
    "zero_field_dispersion_fits.csv": "fit_zero_field_dispersion.py",
}


def code_files():
    return sorted([*REPO.glob("scripts/*.py"), *REPO.glob("src/efshear/*.py"), *REPO.glob("tests/**/*.py")])


def readers(path):
    """Scripts and modules whose source names the file's folder and file name (the stem for processed files)."""
    folder, name = Path(path).parent.name, Path(path).name
    out = []
    for f in code_files():
        if f.name == "build_data_inventory.py":
            continue
        text = f.read_text(encoding="utf-8")
        if name in text and (folder in text or folder in ("processed", "literature")):
            out.append(f.relative_to(REPO).as_posix())
    return out


def source_of(path):
    for key, value in SOURCE.items():
        if key in path:
            return value
    return ""


def input_rows():
    with INPUTS.open(encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def cell(text):
    return text.replace("|", "/").replace("\n", " ")


def render():
    lines = [
        "# data",
        "",
        "Produced by `scripts/build_data_inventory.py` from `provenance/inputs.csv`; do not edit by hand.",
        "Raw calculation files of the zero-field study are not copied (`data/raw/MANIFEST.md`). Source PDFs and figures",
        "of literature works are not distributed. Conventions and column notes are in `data/literature/README.md` and",
        "`data/processed/README.md`.",
        "",
        "Reader lists come from filenames in the code. The five Paper 1 CSVs without a named reader",
        "are supporting checks only. See [provenance](../provenance/README.md) for upstream-only files.",
        "A blank downstream reader for a processed table can indicate a final output.",
        "",
        "## Input files",
        "",
        "| file | origin | source | licence | SHA-256 | read by |",
        "|---|---|---|---|---|---|",
    ]
    for row in input_rows():
        repo, tag = row["source_repo"], row["source_tag"]
        origin = repo if repo == "this repository" else f"{repo} {tag}".strip()
        if row["source_path"] and repo != "this repository":
            origin += f", `{row['source_path']}`"
        lines.append("| `{}` | {} | {} | {} | `{}` | {} |".format(
            row["path"], cell(origin), cell(source_of(row["path"])), cell(LICENCE.get(repo, "unknown")), row["sha256"],
            ", ".join(f"`{r}`" for r in readers(row["path"]))
            or ("documentation" if row["path"].endswith(".md") else "not read by the code (kept for provenance)")))
    lines += ["", "## Processed files", "", "| file | produced by | read by |", "|---|---|---|"]
    for f in sorted(PROCESSED.glob("*.csv")):
        prod = f"scripts/{PRODUCERS[f.name]}"
        others = [r for r in readers(f"data/processed/{f.name}") if r != prod]
        lines.append(f"| `data/processed/{f.name}` | `{prod}` | " + (", ".join(f"`{r}`" for r in others) or "") + " |")
    return "\n".join(lines) + "\n"


def main():
    missing = sorted({f.name for f in PROCESSED.glob("*.csv")} - set(PRODUCERS))
    if missing:
        raise SystemExit(f"no producer listed for {missing}")
    OUT.write_text(render(), encoding="utf-8")
    print(f"wrote {OUT.relative_to(REPO)}")


if __name__ == "__main__":
    main()
