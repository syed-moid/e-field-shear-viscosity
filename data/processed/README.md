# data/processed

Derived tables. Each file is written by the script named in its header, and the header lists its inputs. Sector
quantities are labelled "sector". Values from the finite-mesh model of S. Moid, Eur. Phys. J. B 99, 187 (2026) are
"finite-mesh model results".

## Field-induced change of eta_xyxy: regimes

The field result is given only where a method in this repository determines it. Each regime has its own method, and
results from different regimes are never mixed or interpolated.

**Kernel columns.** The primary column is the occupation coefficient with the occupation relaxation time τ = 1/(2Γ),
the relaxation time that belongs to the occupation coefficient. The stress-correlator time τ_σ = 1/(2Γ) + 2Γ/ω² (the
zero-field study's production kernel) is kept as a continuity column (ledger keys with suffix `_stress`). Wherever xy
and xz are compared, both channels use the quantum Gaussian pair. Absolute 300 K changes in Pa s
(`delta_eta_*_stress_Pas` in `field_bound_mesh.csv`) stay on the stress-kernel production anchor of the zero-field
study; the relative 300 K changes of the two kernels agree to the printed precision except where noted in the ledger.

| Regime | Method | File |
|---|---|---|
| 15–30 K (10 K: no measured damping, skipped) | near-Γ xy soft sector, valid points only (window per quantity and dispersion source in `field_sector_xy_validity.csv`) | `field_sector_xy.csv` |
| 2 K | sector scenario with Γ = 0.2 meV HWHM (fixed in the source's fits, not measured) | `field_sector_xy_2K_scenario.csv` |
| about 40–250 K | **not determined** | — |
| 300 K | two imposed shifts on the finite mesh, at fixed L and Γ | `field_bound_mesh.csv` |

**Dispersion.** The sector uses the measured dispersion form of Jacobsen et al. (2024), Eq. (2),
ħω = Δ/2 + √(Δ²/4 + C² sin²(Dq)), with C and D from `zero_field_dispersion_fits.csv` (central: Jacobsen's D; sensitivity:
the Yamada–Shirane D). The isotropic form ω² = Δ² + v²q² with ħv = CD (intermediate slope) and ħv = √2·CD (small-q
curvature) are sensitivity columns; neither is wrong, they match different regions of q.

**Calibration of the field response.** Each curve uses one continuous model over the whole field axis. The central
a11 comes from one common zero-field gap and one a11 fitted to all six parallel gaps of Jacobsen et al. (2024)
Fig. 5(a) (`landau_qpe_calibration.csv`: χ², degrees of freedom, χ² profile interval). Fits of each instrument with its
own zero-field point are sensitivities to fixing the two inferred baselines, not a measured instrument systematic.
The measured ratios appear only as ratio-derived scenario points (`field_sector_xy_ratio_points.csv`), never stitched
into a curve.

**Transverse coefficient.** The central perpendicular shift uses a12/a11 = 1.37/1.70 (Bai et al. 2015). The columns
`*_a12_sheng` (xy, xz and tetragonal files) transfer the ratio 4.85/2.10 listed in Sheng et al., J. Appl. Phys. 108, 084113 (2010), ref. 30, at the same fitted a11
(`data/literature/transverse_coefficient.csv`): a transferred-ratio sensitivity, not a calibration. P_z and the
parallel gap are unchanged; at equal reference gaps the ratio of squared-gap increments is a12/(6 a11) (0.134 central,
0.385 sensitivity), a direct experimental test of the transverse extrapolation.

**Cutoff test on every reported observable.** The near-Γ continuum sector holds only where the soft gap is small
compared with the dispersion energy at the cutoff (Δ⊥ ≪ v·q_c). For each quantity quoted (the zero-field sector value
B, the change D = η(E) − η(0), the fraction R = D/B, and for xz the anisotropy) the value is recomputed with q_c at 1,
1.5 and 2 times the reference cutoff (1/11)(2π/a), and S[X] = (max − min)/|X(1)|. A (T, v) point is valid for a
quantity if every row of that point passes S ≤ 5 %. An exactly vanishing change (zero field, zero-hardening case,
equal gaps in the pair term) is zero by identity and passes; any other non-finite value is an error. B is a
diagnostic. The worst row and the number of
passing rows are in `field_sector_xy_validity.csv` and `field_sector_xz_validity.csv`. The test measures sensitivity
to the integration domain only; it does not validate the dispersion, polarisation, linewidth or coupling. Values that
fail are left empty ("not determined by the sector model").

**Cutoff test against the dispersion length.** `cutoff_vs_D.csv` (`scripts/cutoff_vs_D.py`) repeats the group test
with the Jacobsen dispersion length at its fit value and ±1 conditional standard error (C fixed). At 30 K the nominal
worst change spread is 4.987 % (parallel-like control, occupation kernel, 9 kV/cm; central case alone 3.285 %), a
marginal pass; it crosses 5 % about 0.003 Å below the nominal length. The classification at 30 K is therefore
sensitive to the dispersion length, while the central fraction itself moves little. 15 and 20 K pass for both
dispersion fits.

**About 40–250 K: not determined.** No method in this repository covers this range:
- The sector model fails its cutoff test. With the central dispersion (Jacobsen Eq. (2) form, Jacobsen's D) the change
  and the fraction pass up to 30 K and fail at 40 K; with the Yamada–Shirane D they already fail at 25 K.
- The zero-field study gives converged strained and unstrained inputs only from 250 K upwards.
- Paper 1 committed per-mode data only at 300 K, so the mesh calculation is available only at 300 K, not at 250 K.

The table therefore has a gap between the low-temperature sector and the 300 K scenarios. No value there is
interpolated.

## Zero-field gap sensitivity

`gap_sensitivity.csv` (`scripts/gap_sensitivity.py`) tests the zero-field gap, which the model places below the
Yamada–Shirane neutron peak energies in the same temperature window (1.35 vs 1.9 ± 0.3 meV at 15 K). Each variant
states what it holds fixed: (i) the neutron peak substituted at fixed quartic coefficients (a diagnostic: it combines
that gap with a coefficient fitted to a different sample's field data and so changes the fitted field-response shape
b/a³); (ii) the same gap with b/a³ held at the central value at each matched temperature; (iii) a full recalibration on the Yamada–Shirane temperature
series, and the field-fit intercept tied to the model 2 K gap. Two auxiliary refits (no 2 K neutron anchor; the
higher zero-field point as anchor) are included. The full group cutoff test is applied per variant before any value is
used. Quote the range across variants, never one variant alone; a neutron peak, a hyper-Raman oscillator frequency
and a single-domain branch need not coincide.

## xz channel (pair term) and shear anisotropy

`field_sector_xz.csv` evaluates the xz sector as a pair term: the field-parallel singlet coupled to one member of the
perpendicular pair, with a cubic (equal-gap) zero-field reference. Both channels use the same statistics. The primary
model is the quantum Gaussian pair (`efshear.kernels.pair_quantum`: independent oscillators with Ohmic damping, thermal
weight inside the frequency integral); for xy it is the doublet as one pair with identical spectra, which differs from
the occupation result by a factor of 1.004–1.007 and from the stress interpolation by 1.0004–1.0008 in the absolute change (see `gauss_over_occupation` and `gauss_over_stress` at passing points in `field_sector_xy.csv`). The
classical pair term is kept as a diagnostic (suffix `_cl`). At zero field xz equals xy in each model (tested). The
field-induced anisotropy is A(E) = [η_xz(E) − η_xz(0)] − [η_xy(E) − η_xy(0)], with one common denominator η_xy(0).

The classical xz change fails the cutoff test at every (T, v) point: the field detunes the pair by
(Δ∥² − Δ⊥²)/(2vq), which stays much larger than the linewidth up to the cutoff, and classical weights have no
Boltzmann cutoff. The quantum weight removes most of that tail; see `field_sector_xz_validity.csv` for the window of
each quantity. The cubic reference is a consistency limit, not the low-temperature material reference.

The direct polar xz term is excluded from the pair-only results. Its scale estimate is in `polar_xz_estimate.csv`: per Q² with break-even values, and as a literature scenario with Q_eng = 0.01914 m⁴ C⁻² (engineering shear; Li et al., Phys. Rev. B 73, 184112 (2006), Eq. (7) and Table II, a model parameter; conversion in `data/literature/electrostriction.csv`). Its ratio to a reference change is a ratio of magnitudes, never a fraction of the xz loss.

## Tetragonal zero-field reference with domains

`field_sector_tetragonal.csv`, `field_sector_tetragonal_validity.csv` and `field_sector_tetragonal_geometry.csv` come
from `scripts/field_sector_tetragonal.py` and `src/efshear/tetragonal.py`. Below the antiferrodistortive transition the
zero-field polar branches are Vogt's E_u (perpendicular to the tetragonal axis c) and A_2u (along c), interpolated and
never extrapolated (E_u 11.5–80.5 K, A_2u 11.1–79.9 K). With c along the field (4mm) the field-parallel mode is A_2u;
with c perpendicular to the field (mm2) it is E_u-like, and the shear channels xz and yz are no longer equivalent within
one domain. Three calibration treatments (column treatment): "free_scale", the common-gap fit with a free intercept
at the 2 K stiffness of each geometry's field-parallel mode (the A_2u value at 2 K is a Barrett-model value); this fit
fixes only a11/a1³, so the two geometry values (factor 24.8, the cube of the stiffness ratio) are not independent
measurements; "shared_b", one a11 for every geometry; "tied_scale", each intercept tied to the geometry's model 2 K gap.
`landau_qpe_calibration.csv` lists the fits (b/a³, model gaps, tied-scale χ²). All channels use the quantum Gaussian
pair statistics.

The domain-averaged coefficients use a fraction f of c-along-field domains: f = 1/3 (unbiased), 0 and 1. The
field-cooled population is not measured; Jacobsen et al. (2024) state that it is not affected by the field when cooling
through the transition and only weakly affected at 9 kV/cm, without a value. At f = 1/3 the zero-field xy and xz
coefficients are equal (the average restores the cubic pairing). The mixture is formed in absolute units before any
normalisation, 𝒜(f) = (1 − f)𝒜(0) + f𝒜(1), so the sign changes at f* = −𝒜(0)/[𝒜(1) − 𝒜(0)] (column f_star; an
illustrative model output, no measured domain fraction implied). Percentages use the common denominator η_xy(0);
delta_eta_xz_own_rel gives the xz change relative to its own baseline. The geometry file is a diagnostic without
validity screening.

## Anisotropy with the direct polar term

`anisotropy_polar.csv` and `anisotropy_polar_validity.csv` (`scripts/anisotropy_polar.py`) add the direct polar xz
term of `polar_xz_estimate.csv` to the tetragonal field-induced anisotropy for each calibration treatment and domain
fraction: 𝒜 without and 𝒜 + η_polar with it, both in Pa s and relative to η_xy(0), and f* for each. The polar term is
a separate mechanism, excluded from every occupation coefficient, and under the centred Gaussian assumption it adds to η_xz and can affect the measured
xz − xy difference; it has no xy counterpart at linear order. Within a domain xz couples to the x polar mode and yz to
the y mode (field-dressed gaps, the domain's own P_z); domains are weighted as in the sector model. The term is a
scale estimate (literature Q, clamped curvature, electrical boundary condition of the ac strain not derived), so the
"with" column is a sensitivity to an additional mechanism, not a corrected anisotropy. Where 𝒜 + η_polar is close to
zero its cutoff spread fails and the value is blank (not determined). `polar_xz_variants.csv` gives η_polar for the
cubic-like reference under the zero-field gap variants (P_z depends on a1 and b/a³) and its ratio to the same variant's
|Δη_xy|.

## Cancellation thresholds

`cancellation.csv` and `cancellation_curve.csv` come from `scripts/cancellation.py`. For each frequency-only change
R_fixed (L and Γ held fixed) they give the coupling multiplier ℓ = (1 + R_fixed)^(−1/2) and the width ratio
Γ(E)/Γ(0) that would cancel it, one at a time, and the curve of combined (ℓ, width ratio) pairs that leave η unchanged.
For the occupation kernel the width ratio is 1 + R_fixed; for the stress-correlator kernel it is recomputed, and a
second, broadening root in the overdamped range is listed separately. These are thresholds, not predictions: no field
dependence of L or Γ is computed. Low-temperature rows are reported only where R_fixed and the threshold itself pass
the cutoff test; 300 K rows are imposed-shift sensitivity calculations on paper 1's finite-mesh mode table.

**Graphical-reading sensitivity (`ys_marker_sensitivity.csv`).** `scripts/ys_marker_sensitivity.py` refits the
Yamada-Shirane [100] dispersion length with the gap and C fixed for three inputs: the inherited coordinates
(`ys_dispersion_4p5K.csv`, central) and an independent manual reading of the plotted symbols
(`data/literature/STO/ys1969_marker_readings.csv`) at the nominal and at the read wave vectors. D = 2.1243 / 2.1296 /
2.1128 A; the central xy fraction at 15 K, 9 kV/cm changes by less than 0.02 percentage points. The inherited
coordinates stay central; the readings are graphical estimates without independent errors.

**xz coupling consistency (`xz_coupling_consistency.csv`).** `scripts/xz_coupling_consistency.py` expresses the
electrostrictive coupling c44 Q_eng of the direct polar term as a mode-coordinate coupling k_el = c44 Q_eng kappa/2,
using the calibrated model's Omega^2 = kappa a1 (Zbar^2/V_c = kappa/2), and compares it with the lattice |k44| of the
zero-field study that enters the pair term. The ratio is model internal; the polar-to-pair ratio scales as its square.
The zero-field study's committed data contain no soft-mode effective charge, mass or Born charges, so the
first-principles route is not evaluated.

## Historical diagnostics

`landau_shifts_vs_T.csv` and `landau_vs_measured.csv` test the initial, uncalibrated cubic polynomial.
Blank model entries at 2 K follow from its negative quadratic coefficient. The nominal zero-field points
have small nonzero digitisation residuals on the field axis. Use `landau_qpe_calibration.csv` and
`landau_qpe_checks.csv` for the calibrated model underlying the paper.
