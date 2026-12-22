# Jacobsen et al. 2024: soft TO mode of SrTiO₃ under a [001] electric field (digitised)

Reference: H. Jacobsen et al., Phys. Rev. B 110, 054302 (2024); arXiv:2404.16334. Inelastic neutron scattering at
2 K, fields along cubic [001] up to about 9 kV/cm, thermal TAS EIGER and cold TAS TASP (PSI). Source PDFs are not
distributed; values are read from the published figures. Cite the original paper when using them. Quotations
below are from the arXiv version.

## Files

| File | Source panel | Content |
|---|---|---|
| `fig5a_gap_vs_field.csv` | Fig. 5(a) | gap Δ of Eq. (2), TO polarisation parallel to the field, vs field |
| `fig5b_C_vs_field.csv` | Fig. 5(b) | amplitude C of Eq. (2) vs field |
| `fig4_dispersion.csv` | Fig. 4 | TO dispersion points (approximate peak positions), parallel polarisation |

Eq. (2) of the paper: ħω_TO ≈ Δ/2 + √((Δ/2)² + C² sin²(D|q|)). The paper gives no value or unit for D, and D is not
among the fitted parameters it lists; `efshear.dispersion` states the unit assumption used here.

The paper fits the perpendicular branch only at zero field: "To describe the data in applied fields, we fixed the
background parameters and parameters for the modes with polarization perpendicular to the electric field to the values
found in zero field, and allowed only the optic and acoustic modes parallel to the electric field to vary." All
field-dependent values in these files are therefore for the parallel polarisation.

## Instrument of each point (fill the `instrument` column with this)

From Sect. II and the appendix of the paper:

- TASP (cold, [100]/[001] scattering plane, constant-E scans along (H,0,2)): 0, 3.4 and 6.8 kV/cm. "Fig. 8 shows our
  constant energy measurements from TASP at 3.4 kV/cm and 6.8 kV/cm"; Fig. 3 caption: "in zero field, measured at
  TASP".
- EIGER (thermal, [110]/[001] scattering plane, constant-E scans along (H,H,2)): 0, 4.5 and 9 kV/cm. "Fig. 7 shows
  our constant energy measurements from EIGER data at 0 V/cm, 4.5 kV/cm and 9 kV/cm"; "The data at the highest applied
  electric field, 9 kV/cm, were obtained at EIGER, with the sample rotated to measure along (H,H,2)."

So in Fig. 5 the points at 3.4 and 6.8 kV/cm are TASP and those at 4.5 and 9 kV/cm are EIGER. Fig. 5 has two points
at 0 kV/cm, one per instrument; the caption and text do not say which is which. The 0 kV/cm curve in Fig. 4, which is
drawn with the TASP (H,0,2) points, has its minimum near 1.4 meV, which suggests that the lower zero-field Δ in
Fig. 5(a) is TASP and the higher one EIGER. This is a reading of the figure, not a statement of the paper: mark the
two zero-field rows `TASP?` and `EIGER?` in the `note` column unless checked otherwise, and record the check here.
The pairing of the two zero-field C values in Fig. 5(b) with the instruments is not determined by the figures.

Working default for the field series: the zero-field reference is the point from the same instrument and scan type as
the field points; the other zero-field point is used only as an instrument-offset check.

## Extraction record

The values were not digitised by hand. They were read from the vector drawings of the figures by
`scripts/extract_jacobsen_vector.py` (PyMuPDF, optional dependency group `extract`), on 22 December 2026:

| Source | File | SHA-256 |
|---|---|---|
| arXiv:2404.16334v2 (2 July 2024; e-print source, latest version at download) | `Fig4.pdf` | `e3502351d2eccde4a2c73954fc7be4c2001dde32d937be4725f88ab0cf272077` |
| same | `Fig5.pdf` | `d763ada634c0f198896f2fefecdf0ba5b6808f77e5497118f25f941986db4082` |
| Phys. Rev. B 110, 054302 (2024), published PDF, page 4 (Figs. 4 and 5) | `Jacobsen-2024-Phonon_dispersion_of_quantum_paraelectric-(published_version).pdf` | `441ffefb4caa90643ae4a92153fa56b56dbc204fc375c0a82848b984f605cb7e` |

None of these files is distributed here.

- Axes: linear transform fitted to the tick-mark paths of each axis. Largest tick residual: 1.2e-5 of the span
  (Fig. 5) and 4.3e-6 (Fig. 4); limit 2e-3. Fig. 4 tick labels are text. Fig. 5 tick labels are glyph outlines:
  their values were read from the rendered figure, and equal digits were checked to have identical outlines on the
  x and y axes of panel (a). Per-axis results are in `data/processed/jacobsen_vector_extraction_log.csv`.
- Markers: Fig. 5(a,b) filled blue discs (6 per panel); Fig. 4 open circles (0 kV/cm, 10), squares (3.4, 6), open
  triangles (6.8, 6), filled triangles (9, 10). Legends contain lines only, and the fitted curves are separate
  polylines, so markers cannot be confused with either.
- Error bars: each is drawn as two halves from the data point. In Fig. 4 the shared start point of the two halves is
  taken as the data point (triangle outlines are not centred on it). In Fig. 5 the error is the mean half length.
  The upper half of the 0 kV/cm C = 20.71 meV bar is clipped at the panel frame; its error comes from the lower half.
- Field values: Fig. 5 plots V/d (for example 9.0909 = 2 kV / 2.2 mm). `field_kV_cm` keeps the plotted value, and
  `field_nominal_kV_cm` the value named in the text.
- Verification: the same extraction on the published PDF agrees with the arXiv files for all 44 points. The largest
  differences are 1.3e-4 meV and 3.6e-6 r.l.u. Tolerance: the larger of the axis-fit residual and three 0.001 pt
  coordinate quanta of the published file, which stores coordinates to three decimals. Reason: the arXiv and published
  files place the same marks with different coordinate precision. A literal axis-residual tolerance would therefore
  test the rounding of the published file, not its content. Three coordinate steps (about 0.001 pt each) cover that
  rounding and stay far below any visible difference. Against the axis residual alone,
  39 of 44 points would fall outside, which reflects that rounding, not a difference between the versions.
- Overlay checks (not distributed): `figures/check_jacobsen_overlay_fig{4,5}_{arxiv,published}.png`.

**Upper axis of Fig. 4.** The (H,H,2) axis carries tick marks at the lower-axis positions but no tick labels. The
9 kV/cm points are therefore given on the lower-axis scale (`q_rlu`), and the `note` column says so; no (H,H,2) scale
is assumed.

**Fitted curves of Fig. 4** (`data/processed/jacobsen_fig4_curve_fits.csv`). The four drawn curves (0, 3.4, 6.8 and
9 kV/cm) are Eq. (2) to within 4e-5 meV. Their Δ and C equal the Fig. 5 values at 0 (Δ = 1.3788, C = 20.7105), 3.4,
6.8 and 9 kV/cm. All four use the same D·2π/a = 4.44289 per lower-axis r.l.u., which is √2π to 2e-6, that is
D = a/√2 = 2.7507 Å with |q| in inverse angstrom. The 9 kV/cm curve uses the same factor on the same horizontal
scale. The zero-field pairing (TASP: Δ = 1.379, C = 20.711; EIGER: Δ = 1.760, C = 19.347) follows from the 0 kV/cm
curve, which is drawn with the TASP (H,0,2) points. It is still an inference, so those rows are marked `TASP?` and
`EIGER?`.
