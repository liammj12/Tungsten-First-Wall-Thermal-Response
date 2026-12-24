# Dataset README: full factorial tungsten thermal-response sweep

- **Sweep ID:** `SWEEP-20261221T224103Z`
- **Rows:** 18; all 18 factor combinations are present exactly once.
- **Design:** 2 heat fluxes × 3 thicknesses × 3 cooling multipliers.
- **Material:** conventional tungsten baseline (`W`) only.
- **Replicates:** one per condition; one fixed seed (20261213).
- **Stochastic transients/disruptions:** zero events in every row.
- **Thermal schedule:** 400 s prescribed heating + 400 s cooldown (800 s total).
- **Local patch area used for energy bookkeeping:** 1.0 m².
- **Wall discretization:** 52 graded cells; 20,000 base steps per 400 s phase (0.02 s base step).
- **Coolant boundary:** 70 °C; nominal h = 25,000 W/(m² K), scaled to 40%, 60%, or 80%.
- **Boundary heat flux:** prescribed locally, not calculated from plasma particle hits or global alpha-power division.

## Interpretation of factors

- `heat_flux_MW_m2`: prescribed local surface heat-flux boundary (2.0 or 4.7 MW/m²).
- `thickness_mm`: homogeneous 1-D slab thickness (2, 3, or 4 mm).
- `cooling_h_multiplier_percent`: multiplier applied to the nominal backside heat-transfer coefficient, not a direct fraction of heat removed. For example, 60% means `h_eff = 0.60 × h_nominal`.

## Main reported responses

- Peak surface temperature: maximum reconstructed plasma-facing surface temperature over the 800 s history.
- Time-mean surface temperature: arithmetic mean of the recorded surface temperature history across the heating and cooldown phases; it is not a spatial average through the wall.
- Peak backside temperature: maximum reconstructed backside temperature over the 800 s history.
- Peak thermal-stress proxy: maximum value of the scalar constrained-thermoelastic approximation; it is not a finite-element stress result.
- Relative energy-balance error: numerical accounting residual normalized by the largest energy term.

## Data quality checks

- No duplicate parameter combinations; all expected combinations are present.
- All rows report `thermal_property_range_ok = True`.
- Maximum absolute relative energy-balance error: `3.7353e-13`.
- Maximum absolute energy residual: `0.000647268 J`.
- The 3 mm / 2.0 MW/m² / 60% reference condition is present.

## Important limitations

This is one deterministic simulation per factorial cell, not 18 physical experiments. All event counts are zero; the repeated seed does not produce statistical replication. No inferential p-values, confidence intervals, or population-level uncertainty estimates are appropriate. Main-effect means and conditional contrasts are descriptive sensitivity measures only.

The wall is a homogeneous 1-D slab, not an actual ITER first-wall finger or multi-layer panel. The local heat flux is imposed as a boundary condition. The plasma diagnostic and wall patch are not coupled by a self-consistent SOL heat-flux model. The whole-blanket equivalent power field is a scale diagnostic and shows that the imposed local panel flux must not be interpreted as a uniform blanket-wide load.

Coffin-Manson-Basquin fatigue life/damage, sputtering erosion, neutron DPA, candidate-specific recrystallization, and wall lifetime are not computed. The current output is not evidence that tungsten is safe, that a design meets an ITER requirement, or that a wall lasts a particular number of cycles or years.
