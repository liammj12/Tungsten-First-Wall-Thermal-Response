# Technical Report: Full Factorial Thermal-Response Analysis of a Reduced-Order Tungsten Wall Model

**Prepared:** 22 December 2026  
**Dataset:** SWEEP-20261221T224103Z  


## Executive summary

This report documents a deterministic 2 × 3 × 3 parameter sweep of a reduced-order, one-dimensional tungsten slab thermal model. The study varies a prescribed local heat flux (2.0/4.7 MW/m²), wall thickness (2/3/4 mm), and a backside heat-transfer-coefficient multiplier (40/60/80%). All 18 combinations are present exactly once. The heating interval is 400 s followed by a 400 s cooldown. Results show that heat flux and thickness increase the modelled peak temperature and scalar stress proxy, while a larger cooling multiplier decreases them. Strong conditional interactions are present. These outputs characterize the model, not an actual ITER component. No lifetime, fatigue, erosion, DPA, or strengthened-material conclusion is supported.

## 1. Research objective and scope

**Objective:** quantify how three imposed thermal-boundary/design variables influence the transient thermal response of a generic tungsten reference slab. The immediate goal is to establish a controlled, reproducible baseline before adding grade-specific material data and attempting a component-relevant model.

**Scope:** 18 deterministic computational cases. This is not a physical experiment, material qualification test, or full-device simulation.

## 2. Dataset audit

- Design: 2 heat-flux levels × 3 thickness levels × 3 cooling levels = 18 expected configurations.
- Observed: 18 unique configurations, zero duplicates, zero missing cells.
- One run per condition; common seed 20261213; transient and disruption event counts are zero.
- Heating 400 s; cooldown 400 s; wall-model total time 800 s.
- Material label is conventional W; W-ZrC and W-Y2O3 are not part of this sweep.
- Local patch area for energy bookkeeping is 1.0 m².
- Wall mesh: 52 graded finite-volume cells; 20,000 base steps per 400 s phase (0.02 s per step). Coolant temperature: 70 °C. Nominal backside h: 25,000 W/(m² K), scaled to 40%, 60%, and 80%.

## 3. Model definition

### 3.1 Thermal equation and boundary conditions

The code uses an implicit finite-volume discretization of one-dimensional transient heat conduction through a homogeneous slab. Cell energy storage is balanced against conductive fluxes at neighboring faces. Temperature-dependent conductivity and heat capacity are iterated within the implicit step. A prescribed local surface heat flux is applied for 400 s. The backside boundary is convective to a fixed coolant temperature, with effective coefficient h_eff = f_cool h_nominal. The cooldown is simulated for a further 400 s at zero applied surface flux.

The 2.0 and 4.7 MW/m² cases are reference loading magnitudes corresponding to ITER normal/enhanced first-wall panel classes [1,2]. A 2026 study discusses these same stationary heat-load classes in the context of the planned actively cooled tungsten first wall, noting that the detailed new tungsten design was still in development [6]. ITER's 2024 baseline changed the planned armour from beryllium to tungsten [7]. The temporary tungsten first wall for Start of Research Operations is a distinct inertially cooled design described with 12-20 mm armour [8]. The present 2-4 mm homogeneous, backside-cooled slab is not a geometric or thermal replica of either the temporary wall or the planned final actively cooled component.

### 3.2 Stress and strain outputs

The stress output is a scalar thermoelastic constraint proxy calculated from a prescribed restraint fraction, Young modulus, expansion coefficient, Poisson ratio, and reconstructed surface-to-backside temperature difference. It is not a full stress tensor or a finite-element prediction. The exported strain values are elastic-only proxies and are not accepted as validated fatigue inputs.

### 3.3 Outputs intentionally unavailable

Fatigue damage/life, erosion, DPA, JMAK recrystallization fraction within the modeled temperature range, and calendar wall lifetime are not calculated. The model returns unavailable values because required material coefficients or environmental distributions are absent. An unavailable field does not mean zero damage or infinite lifetime.

## 4. Results

### 4.1 Response ranges

- Peak surface temperature: 194.78 to 683.60 °C.
- Time-mean surface temperature: 132.39 to 376.75 °C.
- Peak backside temperature: 168.07 to 537.26 °C.
- Peak scalar stress proxy: 31.37 to 181.65 MPa.

The maximum peak-surface temperature and maximum stress proxy both occur at q=4.7 MW/m², thickness=4 mm, and cooling multiplier=40%. The minimum values occur at q=2.0 MW/m², thickness=2 mm, and cooling multiplier=80%.

### 4.2 Marginal main-effect means

All means below are simple arithmetic marginal means over the other two factors. They are descriptive summaries, not estimated population means.

| Factor level | Peak surface (°C) | Peak backside (°C) | Peak stress proxy (MPa) |
|---|---:|---:|---:|
| Prescribed local heat flux (MW/m²) = 2 MW/m² | 252.86 | 212.96 | 48.62 |
| Prescribed local heat flux (MW/m²) = 4.7 MW/m² | 510.82 | 405.57 | 128.26 |
| Wall thickness (mm) = 2 mm | 358.18 | 310.16 | 58.51 |
| Wall thickness (mm) = 3 mm | 381.74 | 309.26 | 88.32 |
| Wall thickness (mm) = 4 mm | 405.60 | 308.37 | 118.48 |
| Cooling h multiplier (%) = 40% | 478.44 | 402.17 | 92.92 |
| Cooling h multiplier (%) = 60% | 362.61 | 290.68 | 87.65 |
| Cooling h multiplier (%) = 80% | 304.48 | 234.93 | 84.74 |

### 4.3 Conditional contrasts (interaction indicators)

**Heat-flux contrast (4.7 minus 2.0 MW/m²), averaged over cooling levels at each thickness:**
- 2 mm: 236.49 °C peak-surface difference; 52.50 MPa stress-proxy difference.
- 3 mm: 257.83 °C peak-surface difference; 79.48 MPa stress-proxy difference.
- 4 mm: 279.57 °C peak-surface difference; 106.93 MPa stress-proxy difference.

**Cooling contrast (80% minus 40%), averaged over thickness at each heat flux:**
- 2 MW/m²: -102.36 °C peak-surface difference; -2.99 MPa stress-proxy difference.
- 4.7 MW/m²: -245.56 °C peak-surface difference; -13.38 MPa stress-proxy difference.

**Thickness contrast (4 mm minus 2 mm), averaged over cooling at each heat flux:**
- 2 MW/m²: 25.89 °C peak-surface difference; 32.75 MPa stress-proxy difference.
- 4.7 MW/m²: 68.96 °C peak-surface difference; 87.18 MPa stress-proxy difference.

### 4.4 Interpretation

Heat flux produces the largest marginal increase in peak temperature and stress proxy across the tested levels. Thickness increases the mean peak temperature more modestly but strongly increases the stress proxy in this particular slab closure. The effect of heat flux itself grows with thickness: the averaged high-minus-low heat-flux contrast in peak surface temperature rises from approximately 236.5 °C at 2 mm to approximately 279.6 °C at 4 mm. The corresponding stress contrast rises from approximately 52.5 to 106.9 MPa. This is evidence of a model interaction, not proof of a universal physical law.

Cooling reduces peak surface and backside temperatures. Its influence on the stress proxy is smaller in the marginal averages because the stress closure responds to the surface-to-backside temperature difference, not absolute surface temperature alone. However, stronger cooling reduces the stress proxy more at the 4.7 MW/m² load than at 2.0 MW/m².

### 4.5 Full configuration results

| Scenario | q (MW/m²) | t (mm) | Cooling (%) | Peak surface (°C) | Mean surface (°C) | Peak back (°C) | Stress proxy (MPa) |
|---:|---:|---:|---:|---:|---:|---:|---:|
| 1 | 2.0 | 2 | 40 | 296.36 | 183.18 | 268.97 | 33.37 |
| 2 | 2.0 | 2 | 60 | 228.66 | 149.33 | 202.35 | 32.06 |
| 3 | 2.0 | 2 | 80 | 194.78 | 132.39 | 169.04 | 31.37 |
| 4 | 2.0 | 3 | 40 | 309.68 | 189.84 | 268.46 | 50.23 |
| 5 | 2.0 | 3 | 60 | 241.47 | 155.73 | 201.86 | 48.27 |
| 6 | 2.0 | 3 | 80 | 207.32 | 138.66 | 168.55 | 47.24 |
| 7 | 2.0 | 4 | 40 | 323.11 | 196.54 | 267.95 | 67.21 |
| 8 | 2.0 | 4 | 60 | 254.38 | 162.19 | 201.36 | 64.60 |
| 9 | 2.0 | 4 | 80 | 219.97 | 144.98 | 168.07 | 63.23 |
| 10 | 4.7 | 2 | 40 | 610.87 | 340.42 | 537.26 | 89.69 |
| 11 | 4.7 | 2 | 60 | 449.64 | 259.81 | 380.77 | 83.91 |
| 12 | 4.7 | 2 | 80 | 368.76 | 219.38 | 302.54 | 80.69 |
| 13 | 4.7 | 3 | 40 | 647.00 | 358.48 | 535.89 | 135.39 |
| 14 | 4.7 | 3 | 60 | 483.55 | 276.76 | 379.49 | 126.79 |
| 15 | 4.7 | 3 | 80 | 401.43 | 235.71 | 301.31 | 121.99 |
| 16 | 4.7 | 4 | 40 | 683.60 | 376.75 | 534.52 | 181.65 |
| 17 | 4.7 | 4 | 60 | 517.96 | 293.95 | 378.21 | 170.27 |
| 18 | 4.7 | 4 | 80 | 434.61 | 252.29 | 300.08 | 163.92 |

## 5. Numerical verification and energy accounting

The maximum absolute `wall_energy_balance_relative_error` across the 18 cases is 3.7353e-13. The largest absolute energy residual is 0.000647268 J. The model reports the thermal-property range check true for all cases. These checks support internal numerical energy accounting and domain checks; they do not demonstrate that the boundary conditions or model geometry reproduce a real wall panel.

The 1 m² local patch receives 2.0 or 4.7 MW during the 400 s heating interval, corresponding to 0.80 or 1.88 GJ. Extending the prescribed local flux uniformly over a 600 m² blanket area would require 1,200 or 2,820 MW, respectively. The dataset flags this as greater than the simplified alpha power after radiation. This is a warning against uniform whole-blanket extrapolation, not a claim that the local patch boundary condition is itself a self-consistent total-reactor power balance.

## 6. Limitations and non-claims

1. The model is a homogeneous one-dimensional slab, not an ITER first-wall finger or multilayer armour/interlayer/heat-sink assembly. It omits coolant channels, bond/interface resistance, contact conditions, pressure/flow, three-dimensional spreading, structural support, and geometry-specific stress concentrations.
2. Heat flux is prescribed locally. The plasma particle ensemble is diagnostic-only and is not an absolute heat-flux source. The model does not solve a full scrape-off-layer or field-line heat-deposition problem.
3. The scalar stress proxy is a reduced thermoelastic closure. It does not calculate tensor stress, plasticity, creep, residual stress, cracking, delamination, fracture, or fatigue crack growth.
4. Thermal properties are generic W reference correlations. The dataset does not identify a specific industrial grade, processing route, texture, grain size, surface finish, or irradiation state.
5. The factorial design has one deterministic run per cell and no stochastic loading events. There is no residual estimate for inferential ANOVA; no p-values, confidence intervals, or statistical significance claims should be reported.
6. CMB coefficients are missing, and the elastic-only strain proxy is not a validated total-strain fatigue history. Fatigue life/damage is therefore unavailable.
7. Ion flux/energy/species/angle distributions and material-specific sputtering yields are absent; erosion is unavailable.
8. Neutron spectra and displacement cross-sections are absent; DPA is unavailable.
9. Peak surface temperatures remain below the lowest temperature of the cited JMAK fit. The code therefore does not extrapolate recrystallization in these runs. This is not evidence that recrystallization or microstructural evolution can never occur under other conditions.
10. The 2200 °C code screening threshold is not a design allowable or safety limit. `temperature_limit_screen_fail=False` is not a safety certification.
11. No W-ZrC or W-Y2O3 candidate-specific material property sets are compared in this sweep. No advanced tungsten alloy conclusion follows.
12. The alpha-power/600 m² diagnostic is not a self-consistent reactor energy balance. The local prescribed flux is not uniformly applied to the blanket.

## 7. Recommended next research steps

1. **Freeze and archive this dataset.** Preserve the raw input CSV, code commit/hash, configuration, seed, and analysis script. Do not overwrite this run.
2. **Reproduce the analysis.** Run `analysis/reproduce_analysis.py` using its separate analysis requirements. Confirm the 18 cells, summary outputs, and figures regenerate.
3. **Validate against independent data.** Select a published high-heat-flux test with matching tungsten grade, sample/component geometry, boundary condition, heat-flux duration, and cooling. Do not tune against the same dataset used to claim validation; hold out data where possible.
4. **Improve geometry.** Replace the homogeneous slab with a component-relevant layered geometry or compare against an independently verified finite-element model.
5. **Create a parameter provenance ledger.** Record source page/table, units, uncertainty, grade/process, temperature range, and whether each property is measured, fitted, assumed, or calibrated.
6. **Only then start material comparison.** Add W–ZrC and W–Y2O3 property curves supported by grade- and process-matched publications. Compare thermal conductivity, expansion, modulus, fatigue, recrystallization, sputtering, D retention and irradiation response as a multi-metric vector.
7. **Ask experts for review.** Share code, model assumptions, and one or two precise technical questions. Treat replies as feedback, not validation unless independently tested.

## 8. Publication and repository status

This package is a technical-report/manuscript draft and a reproducibility bundle. It has not been peer reviewed, accepted by a journal, or assigned a DOI. Before public release, complete the author details, ORCID if desired, code license selection, reference verification, and a fresh clean-environment run. Do not label a repository release as a journal publication.

## References

[1] ITER Organization, “Blanket technology approved,” https://www.iter.org/iter-blanket-technology-approved
[2] H. Anand et al., “Model-based real-time power flux estimator for the ITER first wall,” Fusion Engineering and Design 137 (2018), 143-151. DOI: 10.1016/j.fusengdes.2018.08.019.
[3] J. Habainy et al., “Fatigue properties of tungsten from two different processing routes,” Journal of Nuclear Materials 506 (2018), 83-91. DOI: 10.1016/j.jnucmat.2017.10.061.
[4] J. L. Milner, P. Karkos, and J. J. Bowers, Space Nuclear Propulsion Material Property Handbook, NASA SNP-HDBK-0008 (2024). https://ntrs.nasa.gov/citations/20240004217
[5] V. Shah et al., “Recrystallization behaviour of high-flux hydrogen plasma exposed tungsten,” Journal of Nuclear Materials 545 (2021), 152748. DOI: 10.1016/j.jnucmat.2020.152748.

[6] S. Ratynskaia et al., “Thermal resilience of the ITER tungsten first wall to runaway electron impact,” *Plasma Physics and Controlled Fusion*, vol. 68, 025024 (2026). https://doi.org/10.1088/1361-6587/ae41e5.
[7] ITER Organization, “ITER Blanket,” ITER Machine Systems. https://www.iter.org/machine/blanket.
[8] A. Shea, “Trial by plasma,” ITER Organization, 7 December 2026. https://www.iter.org/node/20687/trial-plasma.
