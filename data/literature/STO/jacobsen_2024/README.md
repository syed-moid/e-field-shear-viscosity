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

## Digitisation record (to be completed by the reader)

| Field | Fig. 5(a) | Fig. 5(b) | Fig. 4 |
|---|---|---|---|
| Tool and version (WebPlotDigitizer x.y) | | | |
| Source file and resolution (published PDF page, dpi) | | | |
| Axis calibration points (x1, x2, y1, y2 with values) | | | |
| Marker location method (manual centre / automatic) | | | |
| Reader | | | |
| Date | | | |
| Repeat reading, largest difference | | | |
