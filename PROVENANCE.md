# Provenance

## Vendored code

`src/latvisc/` is an unmodified copy of the `latvisc` package from
https://github.com/syed-moid/lattice-shear-viscosity at tag `v3.1` (commit `204e23e`), archived as
https://doi.org/10.5281/zenodo.23025569. File checksums are in `src/latvisc/VENDORED.md`. The tests in
`tests/paper1/` are unmodified copies from the same tag; tests that need scripts or raw files not present here were
not copied.

## Data

Every copied input file is listed in `provenance/inputs.csv` with its source repository, tag, commit, source path,
SHA-256, size, units and role; `tests/test_provenance.py` checks the checksums.

- `data/paper1/`: processed zero-field data from the same tag `v3.1`. The raw calculation files are not copied
  (see `data/raw/MANIFEST.md`).
- Vogt and Yamada–Shirane folders under `data/literature/STO/` and `data/literature/TC_*.md`: literature extractions from
  https://github.com/syed-moid/ferroelectric-soft-mode-transport at tag `v4.0.0` (commit `423e0ff`), CC BY 4.0
  (see `data/literature/README.md`).

## New code

`src/efshear/landau.py` and `src/efshear/kernels.py` were ported from the author's working scripts of
21 December 2026 (`landau_screen.py`, `field_shear_checks.py`). Formulae and constants are unchanged; the port
changes structure, names and docstrings only.

The Jacobsen numerical readings and their comparison with the CC BY 4.0 article are documented in
[data/literature/STO/jacobsen_2024/README.md](data/literature/STO/jacobsen_2024/README.md).
See [data/README.md](data/README.md) for generated tables and [provenance/README.md](provenance/README.md)
for the distinction between archived inputs and upstream-only material.
