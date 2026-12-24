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

`status` is one of:

| status | meaning |
|---|---|
| `unchanged copy` | the bytes match the source at the listed tag |
| `template` | an empty digitisation template written in this repository (header only, no data rows); `source_path` names the figure panel to be read |
| `extracted` | values read in this repository from a vector figure file by a committed script; `source_tag` is the source version, `source_commit` the SHA-256 of the figure file, `source_path` the file and panel |

The SHA-256 and size of every row are checked by `tests/test_provenance.py`. When a template is filled, its row gets
the new checksum and size and a new status.

## Scope

The five Paper 1 context tables are coupling_constructions_allmodes, multiplet_classes, degeneracy_gap_check,
energy_projection_check_300K and softmode_scph_omega_T_SrTiO3. They document the origin and checks of the
zero-field model. The current scripts use other inputs for the field results.

`upstream_only.csv` records the former paths and original checksums for eight unused CSV files and the
Fauqué README in the transport repository, tag v4.0.0. The status column describes the original imports.
Those files are outside this release. The active manifest and tests cover files shipped here.
