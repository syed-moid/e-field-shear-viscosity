# e-field-shear-viscosity

How does a static electric field along [001] change the Akhiezer shear viscosity of SrTiO₃? This repository
starts from the soft-mode sector, measured spectra and a symmetry analysis of the shear derivative, and uses the four
zero-field values of the earlier study as fixed anchors. The quantity throughout is the Akhiezer-type relaxational
shear viscosity in the mode-diagonal occupation approximation, the dissipative response of phonon populations to a
slowly varying shear. It is not the hydrodynamic phonon viscosity.

The zero-field reference, code and data come from

> S. Moid, "Strain couplings and Akhiezer shear viscosity in cubic SrTiO₃", *Eur. Phys. J. B* **99**, 187 (2026),
> https://doi.org/10.1140/epjb/s10051-026-01298-w

with code at https://github.com/syed-moid/lattice-shear-viscosity (tag `v3.1`) and data at
https://doi.org/10.5281/zenodo.23025569.

**Status:** Work in progress; results are not final.

## Layout

| Path | Contents |
|---|---|
| `src/latvisc/` | Package from the zero-field study, vendored unchanged from `v3.1` (see `src/latvisc/VENDORED.md`) |
| `src/efshear/` | Code for this study: Landau sensitivity screen (`landau.py`) and field-response kernels (`kernels.py`) |
| `data/paper1/` | Unchanged copies of zero-field processed data from `v3.1` |
| `data/literature/` | Tabulated and digitised literature inputs with citations and licence (see its `README.md`) |
| `data/raw/` | Not distributed; `MANIFEST.md` says where the raw calculations are archived |
| `data/processed/` | Outputs of the scripts in this repository |
| `provenance/inputs.csv` | Source, commit and SHA-256 of every copied input file |
| `scripts/` | Command-line scripts, one per table or check |
| `figures/` | Generated figures (image files are not tracked) |
| `tests/` | Tests, including the zero-field tests in `tests/paper1/` |

## Quickstart

Requires [uv](https://docs.astral.sh/uv/) and Python 3.13.

```bash
uv sync
uv run pytest
uv run python scripts/landau_screen_300K.py
uv run python scripts/check_field_kernels.py
```

## Licence

Code: MIT (`LICENSE`). Literature extractions in `data/literature/`: CC BY 4.0, see `data/literature/README.md`.
