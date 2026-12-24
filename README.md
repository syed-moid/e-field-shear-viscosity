# Electric-field tuning of Akhiezer shear viscosity in SrTiO₃

This repository accompanies the study by S. Moid. The field is along [001]. The low-temperature calculation
isolates the contribution of the soft modes near the zone centre. Occupation relaxation is the primary xy
calculation. Comparisons of xy and xz shear use the quantum Gaussian pair in both channels. A direct polar
relaxation term is estimated separately. The 300 K calculations impose two patterns of frequency shifts
on the finite mesh of the zero-field study. These are sensitivities, not bounds on the experimental response.

Archived on Zenodo: [10.5281/zenodo.25586863](https://doi.org/10.5281/zenodo.25586863) (all versions).

## Reproduce the results

From the repository root with Python 3.13 and [uv](https://docs.astral.sh/uv/), run the following in a fresh
checkout. The rebuild overwrites generated tables and figures. It requires no source PDFs.

```bash
uv sync --locked
uv run --locked python scripts/rebuild_release.py
uv run --locked python -m pytest -q
git diff --exit-code -- data
```

The study uses processed inputs and includes one optional test of raw isotope-mode files from Paper 1.
That test is skipped when the files are absent. The numerical ledger is in
`data/processed/numbers_ledger.csv`. The manuscript source is separate from the software archive.
The figure scripts write PNG and PDF files to `figures/`. See [the data catalogue](data/README.md)
for sources, checksums and table producers and [the interpretation guide](data/processed/README.md)
for the cutoff test, normalisation and variant definitions.

| Result | Files under data/processed |
|---|---|
| Gap and dispersion calibration | landau_qpe_calibration.csv, landau_qpe_checks.csv, zero_field_dispersion_fits.csv |
| Near-centre shear response | field_sector_xy.csv, field_sector_xz.csv and their validity tables |
| Domain dependence | field_sector_tetragonal.csv, anisotropy_polar.csv and their validity tables |
| Sensitivities | gap_sensitivity.csv, cutoff_vs_D.csv, ys_marker_sensitivity.csv |
| Mesh and cancellation tests | field_bound_baselines.csv, field_bound_mesh.csv, cancellation.csv |

The optional [Jacobsen extraction](data/literature/STO/jacobsen_2024/README.md) needs the original vector
figures and the published PDF in the locations listed in `scripts/extract_jacobsen_vector.py`. To repeat it,
run `uv run --locked --group extract python scripts/extract_jacobsen_vector.py` with those files in place.
The three input CSVs and two extraction diagnostics are included for readers without those files.

## Sources and reuse

The software is licensed under [MIT](LICENSE). The data catalogue gives file-specific provenance.
See [literature credits](data/literature/README.md) for the scope of CC BY 4.0 and the attribution
of extracted measurements. Source articles and figure files are outside the archive.

The zero-field study is S. Moid, “Strain couplings and Akhiezer shear viscosity in cubic SrTiO₃”,
[Eur. Phys. J. B **99**, 187 (2026)](https://doi.org/10.1140/epjb/s10051-026-01298-w).
See [code v3.1](https://github.com/syed-moid/lattice-shear-viscosity/tree/v3.1),
[archive](https://doi.org/10.5281/zenodo.23025569) and [provenance](PROVENANCE.md).
