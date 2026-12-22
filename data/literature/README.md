# data/literature

Tabulated and digitised literature inputs. Each value is derived from a published source; cite the original paper
when using it. Source PDFs are not distributed.

## Files copied from the transport study

The files under `STO/` and the two `TC_*.md` files are unchanged copies from
https://github.com/syed-moid/ferroelectric-soft-mode-transport at tag `v4.0.0` (commit `423e0ff`). Source paths and
SHA-256 are listed in `provenance/inputs.csv`. Extraction details are in `TC_provenance_table.md` and
`TC_extraction_log.md` (these two files describe the whole extraction set of that study, including materials and
files not copied here).

| Folder | Source | Content |
|---|---|---|
| `STO/yamada_shirane_1969/` | Y. Yamada and G. Shirane, J. Phys. Soc. Jpn. 26, 396 (1969) | Soft-mode Ω(T), dispersion at 4.5 K, Γ(T) |
| `STO/vogt_1995/` | H. Vogt, Phys. Rev. B 51, 8046 (1995) | Hyper-Raman Ω(T) and γ(T) |
| `STO/fauque_2022/` | B. Fauqué et al., Phys. Rev. B 106, L140301 (2022) | DHO fits at Γ, R, M; 300 K dispersion |
| `STO/verdi_2023/` | C. Verdi et al., Phys. Rev. Materials 7, L030801 (2023) | 1/ε(T), SSCHA Ω(T), dispersion |
| `STO/tadano_2015/` | T. Tadano and S. Tsuneyuki, Phys. Rev. B 92, 054301 (2015) | SCPH Ω(T), dispersion, convergence at 300 K (digitised from the published figures and table) |

Conventions: the damping column of `STO/vogt_1995/gamma_T.csv` is the plotted γ, which the extraction log reads as a
full width; `data/paper1/softmode_inputs_SrTiO3.csv` stores the halved value (HWHM). The two files are independent
digitisations of the same figure and are not interchangeable without that conversion.

The zero-field study's reading is the reference wherever a damping enters a calculation. The second reading's
difference (second/reference HWHM ratio 0.890 on average, range 0.823–1.021 over 11–298 K; computed by
`scripts/compare_vogt_digitisations.py`, output `data/processed/vogt_digitisation_comparison.csv`) is recorded as a
digitisation sensitivity, not as an alternative model.

`STO/yamada_shirane_1969/gamma_T.csv` is ħΓ of Yamada and Shirane (1969) Fig. 6, a half width at half maximum
(their Eq. 7, Lorentzian Γ/[(ω − ω₁)² + Γ²]).

`STO/yamada_shirane_1969/omega_T.csv` also contains BaTiO₃ rows marked "schematic" (copied unchanged from the
transport study). Any reader in `efshear` must filter `material == "SrTiO3"` explicitly.

### Licence (from the transport study's `DATA_LICENSE.md`)

> Unless otherwise noted, the generated synthetic datasets, post-processed numerical results, figure data,
> configuration files, literature-extraction notes, and documentation in this repository are licensed under the
> Creative Commons Attribution 4.0 International License (CC BY 4.0).
>
> License: https://creativecommons.org/licenses/by/4.0/
>
> This license does not apply to third-party publications, figures, or source materials cited in the manuscript.
> Literature-derived numerical anchors included in this repository are provided as derived notes/extractions for
> reproducibility and should be cited through their original sources.

## Still to extract

Not extracted yet. Digitised data, when extracted, go here with a per-figure README.

- H. Jacobsen et al., Phys. Rev. B 110, 054302 (2024): gaps and dispersion by polarisation under field (empty
  templates and the instrument mapping in `STO/jacobsen_2024/`)
- J. M. Worlock and P. A. Fleury, Phys. Rev. Lett. 19, 1176 (1967)
- P. A. Fleury and J. M. Worlock, Phys. Rev. 174, 613 (1968)
- I. A. Akimov et al., Phys. Rev. Lett. 84, 4625 (2000) (thin films; different mechanical constraints)
- H. Vogt, Phys. Rev. B 51, 8046 (1995) (field-relevant data beyond the Fig. 6 series above)
- K. A. Müller and H. Burkard, Phys. Rev. B 19, 3593 (1979)
- G. Bai et al., J. Adv. Dielectr. 5, 1550031 (2015), Table 1 (coefficients currently entered as constants in
  `src/efshear/landau.py`)
