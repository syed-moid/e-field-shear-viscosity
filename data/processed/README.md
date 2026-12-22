# data/processed

Derived tables. Each file is written by the script named in its header, and the header lists its inputs. Sector
quantities are labelled "sector". Values from the finite-mesh model of S. Moid, Eur. Phys. J. B 99, 187 (2026) are
"finite-mesh model results".

## Field-induced change of eta_xyxy: regimes

The field result is given only where a method in this repository determines it. Each regime has its own method, and
results from different regimes are never mixed or interpolated.

| Regime | Method | File |
|---|---|---|
| 15–40 K (10 K: no measured damping, skipped) | near-Γ xy soft sector, valid points only | `field_sector_xy.csv` |
| 2 K | sector scenario with Γ = 0.2 meV HWHM (fixed in the source's fits, not measured) | `field_sector_xy_2K_scenario.csv` |
| about 50–250 K | **not determined** | — |
| 300 K | upper bound from the finite-mesh model, at fixed L and Γ | `field_bound_mesh.csv` |

**Validity of the sector model.** The near-Γ continuum sector holds only where the soft gap is small compared with
the dispersion energy at the cutoff (Δ⊥ ≪ v·q_c). It is tested by recomputing the field-induced change Δη with
q_c at 1, 1.5 and 2 times the reference cutoff (1/11)(2π/a). A (T, v) point is valid if the spread is at most 5 %.
Invalid points keep their inputs, but carry no Δη ("not determined by the sector model").

**About 50–250 K: not determined.** No method in this repository covers this range:
- The sector model fails its validity test. With the central velocity it passes up to 40 K and fails at 50 K, and with
  the alternative velocity it already fails at 30 K. The spread grows to about 200 % at 300 K.
- The finite-mesh model of the zero-field study has no stable solution below 250 K.
- Paper 1 committed per-mode data only at 300 K, so the mesh bound is available only at 300 K, not at 250 K.

The table therefore has a gap between the low-temperature sector and the 300 K bound. No value there is
interpolated.
