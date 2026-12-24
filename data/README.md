# data

Produced by `scripts/build_data_inventory.py` from `provenance/inputs.csv`; do not edit by hand.
Raw calculation files of the zero-field study are not copied (`data/raw/MANIFEST.md`). Source PDFs and figures
of literature works are not distributed. Conventions and column notes are in `data/literature/README.md` and
`data/processed/README.md`.

Reader lists come from filenames in the code. The five Paper 1 CSVs without a named reader
are supporting checks only. See [provenance](../provenance/README.md) for upstream-only files.
A blank downstream reader for a processed table can indicate a final output.

## Input files

| file | origin | source | licence | SHA-256 | read by |
|---|---|---|---|---|---|
| `data/paper1/eta_SrTiO3.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/eta_SrTiO3.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `6af4547df3c3f708f2e1bc754de8dcd654a0f2e8a12cc1e7385c149bea4a1273` | `scripts/build_numbers_ledger.py` |
| `data/paper1/table1_convergence_SrTiO3.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/table1_convergence_SrTiO3.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `2e2fef2c2943822219e15cd0ff06cf37365f74a5d9237623b125afd90ff5641b` | `scripts/build_numbers_ledger.py` |
| `data/paper1/coupling_constructions_SrTiO3.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/coupling_constructions_SrTiO3.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `4df5de7169b227aaeda13c52f4dea3d8ff9f8b01dd09ce808c30fdbfcab944d0` | `scripts/build_numbers_ledger.py` |
| `data/paper1/mode_table_SrTiO3_300K_v6.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/v3_diagnostics/mode_table_SrTiO3_300K_v6.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `4983417ca8eb03be29150f07a51ccf89602873682039ed282bc5a16764f7f2b1` | `scripts/build_numbers_ledger.py`, `scripts/sector_weights_300K.py`, `scripts/softmode_weight_vs_T.py`, `scripts/xz_coupling_consistency.py`, `src/efshear/paper1_modes.py` |
| `data/paper1/coupling_constructions_allmodes.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/v3_diagnostics/coupling_constructions_allmodes.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `a55230bc2c04c30ba29c44a38c471d5cee8bd87d38789108e34c227733b69b2b` | not read by the code (kept for provenance) |
| `data/paper1/multiplet_classes.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/v3_diagnostics/multiplet_classes.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `628ac746ca7ec6eab54ac54437fb6ae441ac1fa39b667ea6f84d91a3ced89854` | not read by the code (kept for provenance) |
| `data/paper1/degeneracy_gap_check.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/v3_diagnostics/degeneracy_gap_check.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `1b894fdc72354c1027950fc721c899e77804ee6f015b12524da2452c6dccc4ae` | not read by the code (kept for provenance) |
| `data/paper1/strain_symmetry_check.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/v3_diagnostics/strain_symmetry_check.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `ad1b41094be9878fad77731b9806fc7479af045e2d2ae41bcc86b7706ff815e4` | `scripts/symmetry_control_paper1.py` |
| `data/paper1/energy_projection_check_300K.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/v3_diagnostics/energy_projection_check_300K.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `84d141c2c2b53855dcc5be5f45d98d64e15ceeec3ec78f15897692032efa19fd` | not read by the code (kept for provenance) |
| `data/paper1/softmode_inputs_SrTiO3.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/softmode_inputs_SrTiO3.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `e642850e0d56690b20a2dd1d091898175271b83683e78fa751ae7866528b7ed9` | `scripts/build_numbers_ledger.py`, `scripts/calibrate_landau_qpe.py`, `scripts/compare_vogt_digitisations.py`, `scripts/field_sector_xy.py`, `scripts/fig_manuscript.py`, `scripts/softmode_weight_vs_T.py`, `src/efshear/landau_qpe.py`, `src/efshear/softmode_inputs.py`, `src/efshear/tetragonal.py` |
| `data/paper1/softmode_scph_omega_T_SrTiO3.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/softmode_scph_omega_T_SrTiO3.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `383cb81e789e94599aea48da6b701132833960584b779c6344e84eb6c30cff45` | not read by the code (kept for provenance) |
| `data/paper1/dispersion_hybrid_SrTiO3.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/dispersion_hybrid_SrTiO3.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `b27199dca0cc3c7945a63846f2e6d755b3c26b4bb61abcc0548392711780106a` | `scripts/sector_vs_mesh_300K.py` |
| `data/paper1/sound_velocities.csv` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/sound_velocities.csv` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `578978cbd4d7c761ee6f1b496de65da34a203cb73796b717113bf54e009fcb84` | `scripts/estimate_polar_xz.py`, `scripts/xz_coupling_consistency.py` |
| `data/paper1/v3_diagnostics_README.md` | https://github.com/syed-moid/lattice-shear-viscosity v3.1, `data/processed/v3_diagnostics/README.md` | zero-field study, S. Moid, Eur. Phys. J. B 99, 187 (2026) | MIT (zero-field study repository, tag v3.1) | `f284628e4c9aae00dc169a6da2eae9c36c91f2251b58246b428647d88089808a` | documentation |
| `data/literature/STO/yamada_shirane_1969/omega_T.csv` | https://github.com/syed-moid/ferroelectric-soft-mode-transport v4.0.0, `data/literature/STO/yamada_shirane_1969/omega_T.csv` | Y. Yamada and G. Shirane, J. Phys. Soc. Jpn. 26, 396 (1969), Table II (p. 399) and Figs. 2-3 (p. 398) | CC BY 4.0 (transport study, `DATA_LICENSE.md`) | `ba5c59212452457060969e878683aafc3718632990f8c9848f68e7d73716d976` | `scripts/build_numbers_ledger.py`, `scripts/calibrate_landau_qpe.py`, `scripts/fig_manuscript.py`, `scripts/fit_zero_field_dispersion.py`, `src/efshear/softmode_inputs.py` |
| `data/literature/STO/yamada_shirane_1969/gamma_T.csv` | https://github.com/syed-moid/ferroelectric-soft-mode-transport v4.0.0, `data/literature/STO/yamada_shirane_1969/gamma_T.csv` | Y. Yamada and G. Shirane, J. Phys. Soc. Jpn. 26, 396 (1969), Fig. 6 | CC BY 4.0 (transport study, `DATA_LICENSE.md`) | `4c453d5b839ffa031956c00e7742fa52f4c4d6c6b95b3818fb79727e422a662b` | `src/efshear/softmode_inputs.py` |
| `data/literature/STO/vogt_1995/omega_T.csv` | https://github.com/syed-moid/ferroelectric-soft-mode-transport v4.0.0, `data/literature/STO/vogt_1995/omega_T.csv` | H. Vogt, Phys. Rev. B 51, 8046 (1995), Fig. 6 | CC BY 4.0 (transport study, `DATA_LICENSE.md`) | `c005702c0da6d93d871d985e56e0c5fdf3ebb64275ef627007445a4b846d0e05` | `src/efshear/softmode_inputs.py` |
| `data/literature/STO/vogt_1995/gamma_T.csv` | https://github.com/syed-moid/ferroelectric-soft-mode-transport v4.0.0, `data/literature/STO/vogt_1995/gamma_T.csv` | H. Vogt, Phys. Rev. B 51, 8046 (1995), Fig. 6 | CC BY 4.0 (transport study, `DATA_LICENSE.md`) | `335f3620ac42ffa2a6b5f3129491965d4b4e8323fcd05c6c9c783e330c004de2` | `src/efshear/softmode_inputs.py` |
| `data/literature/TC_provenance_table.md` | https://github.com/syed-moid/ferroelectric-soft-mode-transport v4.0.0, `data/literature/provenance_table.md` | extraction notes of the transport study | CC BY 4.0 (transport study, `DATA_LICENSE.md`) | `0285317d9273fd0f3b8effa028705010b2c43c674b9c6ae0298fd31798105d65` | documentation |
| `data/literature/TC_extraction_log.md` | https://github.com/syed-moid/ferroelectric-soft-mode-transport v4.0.0, `data/literature/extraction_log.md` | extraction notes of the transport study | CC BY 4.0 (transport study, `DATA_LICENSE.md`) | `cd9a32c89e4e2e5f7def75ded73800ded8c8b2e3078d9d86032aaff5dd5c08d5` | documentation |
| `data/literature/STO/jacobsen_2024/fig5a_gap_vs_field.csv` | https://arxiv.org/abs/2404.16334 v2, `Fig5.pdf, panel (a)` | H. Jacobsen et al., Phys. Rev. B 110, 054302 (2024); arXiv:2404.16334v2, Fig. 5 | numeric readings checked against the [CC BY 4.0 article](https://doi.org/10.1103/PhysRevB.110.054302), [credit and method](literature/STO/jacobsen_2024/README.md) | `d0bc1c5277c556249c570d42982b027d34f1a59d46c361de2aaddc06e26f806d` | `scripts/calibrate_landau_qpe.py`, `scripts/extract_jacobsen_vector.py`, `scripts/fig_manuscript.py`, `scripts/fit_zero_field_dispersion.py`, `scripts/landau_shifts_vs_T.py`, `src/efshear/landau_qpe.py`, `tests/test_release_data.py` |
| `data/literature/STO/jacobsen_2024/fig5b_C_vs_field.csv` | https://arxiv.org/abs/2404.16334 v2, `Fig5.pdf, panel (b)` | H. Jacobsen et al., Phys. Rev. B 110, 054302 (2024); arXiv:2404.16334v2, Fig. 5 | numeric readings checked against the [CC BY 4.0 article](https://doi.org/10.1103/PhysRevB.110.054302), [credit and method](literature/STO/jacobsen_2024/README.md) | `27f1edf31c6c0968da7d493fb3b793419984c04816be2440bac8a64fd6610fa9` | `scripts/extract_jacobsen_vector.py`, `scripts/fit_zero_field_dispersion.py` |
| `data/literature/STO/jacobsen_2024/fig4_dispersion.csv` | https://arxiv.org/abs/2404.16334 v2, `Fig4.pdf` | H. Jacobsen et al., Phys. Rev. B 110, 054302 (2024); arXiv:2404.16334v2, Fig. 4 | numeric readings checked against the [CC BY 4.0 article](https://doi.org/10.1103/PhysRevB.110.054302), [credit and method](literature/STO/jacobsen_2024/README.md) | `85f5dcd077990629d896ff0220ad7dc0c725955ae7f53f9df045169c4da64be3` | `scripts/extract_jacobsen_vector.py`, `scripts/fit_zero_field_dispersion.py` |
| `data/literature/electrostriction.csv` | this repository | Y. L. Li et al., Phys. Rev. B 73, 184112 (2006), Table II | MIT (this repository); cite the original source | `0e8ad33d6f086058310a7fed1013ce49ac0bc2ff9e826a38509f91dff9e2b5d8` | `scripts/build_numbers_ledger.py`, `scripts/estimate_polar_xz.py`, `scripts/xz_coupling_consistency.py`, `tests/test_polar_xz.py` |
| `data/literature/transverse_coefficient.csv` | this repository | G. Bai et al., J. Adv. Dielectr. 5, 1550031 (2015), Table 1; G. Sheng et al., J. Appl. Phys. 108, 084113 (2010), ref. 30 | MIT (this repository); cite the original source | `dded9da438bdf453bfe3d24441dc1c74151540c0428c50f935639d5797f5bc3a` | `scripts/build_numbers_ledger.py`, `src/efshear/landau_qpe.py` |
| `data/literature/STO/ys1969_marker_readings.csv` | this repository | manual reading of Yamada and Shirane (1969), Figs. 2-3, p. 398 | MIT (this repository); cite the original source | `fdb4ccf30ced707300e771af2eee483e3aa791ac8e4ac75b7f5a080d5d305d05` | `scripts/ys_marker_sensitivity.py` |

## Processed files

| file | produced by | read by |
|---|---|---|
| `data/processed/anisotropy_polar.csv` | `scripts/anisotropy_polar.py` | `scripts/build_numbers_ledger.py`, `tests/test_anisotropy_polar.py` |
| `data/processed/anisotropy_polar_validity.csv` | `scripts/anisotropy_polar.py` |  |
| `data/processed/cancellation.csv` | `scripts/cancellation.py` | `scripts/build_numbers_ledger.py`, `tests/test_cancellation.py` |
| `data/processed/cancellation_curve.csv` | `scripts/cancellation.py` | `scripts/fig_manuscript.py`, `tests/test_figure_kernel_consistency.py` |
| `data/processed/cutoff_vs_D.csv` | `scripts/cutoff_vs_D.py` | `scripts/build_numbers_ledger.py`, `tests/test_cutoff_vs_D.py` |
| `data/processed/field_bound_baselines.csv` | `scripts/field_bound_mesh.py` | `scripts/build_numbers_ledger.py` |
| `data/processed/field_bound_mesh.csv` | `scripts/field_bound_mesh.py` | `scripts/build_numbers_ledger.py`, `scripts/estimate_polar_xz.py`, `tests/test_field_sector.py`, `tests/test_figure_kernel_consistency.py`, `tests/test_landau_qpe.py` |
| `data/processed/field_sector_tetragonal.csv` | `scripts/field_sector_tetragonal.py` | `scripts/build_numbers_ledger.py`, `tests/test_tetragonal.py` |
| `data/processed/field_sector_tetragonal_geometry.csv` | `scripts/field_sector_tetragonal.py` |  |
| `data/processed/field_sector_tetragonal_validity.csv` | `scripts/field_sector_tetragonal.py` | `scripts/build_numbers_ledger.py` |
| `data/processed/field_sector_xy.csv` | `scripts/field_sector_xy.py` | `scripts/build_numbers_ledger.py`, `scripts/cancellation.py`, `scripts/estimate_polar_xz.py`, `tests/test_field_sector.py`, `tests/test_gap_sensitivity.py` |
| `data/processed/field_sector_xy_2K_scenario.csv` | `scripts/field_sector_xy.py` | `scripts/build_numbers_ledger.py` |
| `data/processed/field_sector_xy_ratio_points.csv` | `scripts/field_sector_xy.py` | `scripts/fig_manuscript.py`, `tests/test_field_sector.py` |
| `data/processed/field_sector_xy_validity.csv` | `scripts/field_sector_xy.py` | `scripts/build_numbers_ledger.py`, `scripts/fig_manuscript.py`, `tests/test_cutoff_vs_D.py`, `tests/test_field_sector.py` |
| `data/processed/field_sector_xz.csv` | `scripts/field_sector_xz.py` | `scripts/build_numbers_ledger.py`, `tests/test_field_sector_xz.py` |
| `data/processed/field_sector_xz_validity.csv` | `scripts/field_sector_xz.py` | `scripts/build_numbers_ledger.py`, `scripts/fig_manuscript.py` |
| `data/processed/gap_sensitivity.csv` | `scripts/gap_sensitivity.py` | `scripts/anisotropy_polar.py`, `scripts/build_numbers_ledger.py`, `tests/test_gap_sensitivity.py` |
| `data/processed/gap_sensitivity_validity.csv` | `scripts/gap_sensitivity.py` |  |
| `data/processed/jacobsen_fig4_curve_fits.csv` | `scripts/extract_jacobsen_vector.py` |  |
| `data/processed/jacobsen_vector_extraction_log.csv` | `scripts/extract_jacobsen_vector.py` |  |
| `data/processed/landau_qpe_calibration.csv` | `scripts/calibrate_landau_qpe.py` | `scripts/build_numbers_ledger.py`, `scripts/xz_coupling_consistency.py`, `src/efshear/landau_qpe.py`, `tests/test_landau_qpe.py` |
| `data/processed/landau_qpe_checks.csv` | `scripts/calibrate_landau_qpe.py` | `scripts/build_numbers_ledger.py` |
| `data/processed/landau_screen_300K.csv` | `scripts/landau_screen_300K.py` |  |
| `data/processed/landau_shifts_vs_T.csv` | `scripts/landau_shifts_vs_T.py` |  |
| `data/processed/landau_vs_measured.csv` | `scripts/landau_shifts_vs_T.py` | `tests/test_release_data.py` |
| `data/processed/numbers_ledger.csv` | `scripts/build_numbers_ledger.py` | `scripts/check_manuscript_numbers.py`, `tests/test_numbers_ledger.py` |
| `data/processed/polar_xz_estimate.csv` | `scripts/estimate_polar_xz.py` | `scripts/build_numbers_ledger.py`, `tests/test_anisotropy_polar.py`, `tests/test_polar_xz.py` |
| `data/processed/polar_xz_variants.csv` | `scripts/anisotropy_polar.py` | `scripts/build_numbers_ledger.py`, `tests/test_anisotropy_polar.py` |
| `data/processed/sector_vs_mesh_300K.csv` | `scripts/sector_vs_mesh_300K.py` | `scripts/sector_zero_field_vs_T.py` |
| `data/processed/sector_weights_300K.csv` | `scripts/sector_weights_300K.py` | `scripts/build_numbers_ledger.py`, `scripts/sector_vs_mesh_300K.py` |
| `data/processed/sector_zero_field_vs_T.csv` | `scripts/sector_zero_field_vs_T.py` |  |
| `data/processed/soft_branch_velocity_fit.csv` | `scripts/sector_vs_mesh_300K.py` |  |
| `data/processed/softmode_weight_vs_T.csv` | `scripts/softmode_weight_vs_T.py` | `scripts/sector_zero_field_vs_T.py` |
| `data/processed/vogt_digitisation_comparison.csv` | `scripts/compare_vogt_digitisations.py` |  |
| `data/processed/xz_coupling_consistency.csv` | `scripts/xz_coupling_consistency.py` | `scripts/build_numbers_ledger.py`, `tests/test_xz_coupling_consistency.py` |
| `data/processed/ys_dispersion_4p5K.csv` | `scripts/fit_zero_field_dispersion.py` | `scripts/ys_marker_sensitivity.py`, `tests/test_ys_dispersion_inputs.py` |
| `data/processed/ys_marker_sensitivity.csv` | `scripts/ys_marker_sensitivity.py` | `scripts/build_numbers_ledger.py`, `tests/test_ys_marker_sensitivity.py` |
| `data/processed/zero_field_dispersion_fits.csv` | `scripts/fit_zero_field_dispersion.py` | `scripts/build_numbers_ledger.py`, `scripts/cutoff_vs_D.py`, `scripts/field_sector_xy.py`, `tests/test_ys_marker_sensitivity.py` |
