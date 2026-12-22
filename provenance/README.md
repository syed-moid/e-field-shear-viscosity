# provenance

`inputs.csv` lists every file copied into this repository from another source, one row per file:

`path,source_repo,source_tag,source_commit,source_path,sha256,bytes,units_note,role,status`

`role` is one of:

| role | meaning |
|---|---|
| `zero-field anchor` | published zero-field viscosity values and their mesh qualification |
| `mode data` | mode-resolved frequencies, linewidths, couplings and weights |
| `control` | symmetry, degeneracy or benchmark checks used to validate other inputs |
| `external measurement` | measured literature data |
| `model input` | computed or model values from the literature or from the zero-field study |
| `documentation` | README files and extraction logs that describe other rows |

`status` is `unchanged copy` for every file: the bytes match the source at the listed tag, as checked by
`tests/test_provenance.py`.
