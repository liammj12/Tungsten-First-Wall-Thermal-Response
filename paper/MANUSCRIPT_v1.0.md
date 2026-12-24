# Parametric Thermal-Response Study of a Reduced-Order Tungsten Plasma-Facing Wall Model

**Author:** Liam Mathews-Jamison  
**Affiliation:** Independent student researcher  
**Version:** Manuscript 1.0 - 22 December 2026  
**Status:** Computational technical manuscript; not peer reviewed

## Abstract

Tungsten is used as armour material in fusion plasma-facing components because of its high melting point and favourable thermophysical properties, although local heat loading and thermo-mechanical response remain important design constraints. This study uses a reduced-order, one-dimensional transient thermal model to examine how prescribed local heat flux, homogeneous wall thickness, and backside cooling influence the thermal response of a tungsten reference slab. A full factorial computational sweep considered two heat-flux levels (2.0 and 4.7 MW m-2), three thicknesses (2, 3, and 4 mm), and three multipliers on the nominal backside heat-transfer coefficient (40%, 60%, and 80%), yielding 18 unique configurations. Each configuration was run once with a common seed; stochastic transient and disruption events were disabled. Each thermal history comprised 400 s of prescribed heating followed by 400 s of cooldown. Across the 18 simulated cases, peak surface temperature ranged from 194.78 to 683.60 °C, peak backside temperature from 168.07 to 537.26 °C, and the modelled scalar thermoelastic stress proxy from 31.37 to 181.65 MPa. Marginal means indicate that increasing local heat flux from 2.0 to 4.7 MW m-2 increased mean peak surface temperature by 258.0 °C (102.0%) and mean peak stress proxy by 79.6 MPa (163.8%). Increasing thickness from 2 to 4 mm increased those marginal means by 47.4 °C (13.2%) and 60.0 MPa (102.5%), respectively. Increasing the cooling-coefficient multiplier from 40% to 80% decreased the marginal mean peak surface temperature by 174.0 °C (36.4%), while decreasing the marginal mean stress proxy by 8.2 MPa (8.8%). The effects are conditional: heat-flux sensitivity increased with thickness, and cooling reduced stress more strongly at the higher heat-flux level. These are deterministic outputs of the specified reduced-order model, not measurements or validated predictions for an ITER component. Fatigue life, erosion, neutron displacement damage, recrystallization kinetics in this temperature range, and total wall lifetime were not calculated. The results provide a reproducible thermal-sensitivity baseline, not evidence of a material lifetime improvement.

**Keywords:** tungsten; plasma-facing components; transient heat conduction; thermal stress; factorial parameter study; reduced-order model; fusion materials.

## 1. Introduction

Plasma-facing components (PFCs) must accommodate heat fluxes while maintaining structural and thermal integrity. ITER documentation specifies normal and enhanced first-wall panel loading classes of 2 and 4.7 MW m⁻² [1,2]; a 2026 analysis discusses these same classes for the planned actively cooled tungsten wall [6]. The planned armour changed from beryllium to tungsten in the 2024 baseline [7]. The temporary Start of Research Operations wall is a distinct inertially cooled design with 12-20 mm tungsten armour [8]. The 2-4 mm homogeneous slab in this study reproduces neither ITER assembly. These are local loads, not blanket-wide averages. Actual local deposition depends on SOL power, heat-flux width, field pitch, incidence geometry and wetted area [2].

Tungsten is a relevant armour material, but its thermomechanical response depends on temperature, processing route, microstructure, irradiation state, and component geometry. Published fatigue work shows that measured fatigue behaviour differs between tungsten processing routes [3]. Consequently, a generic tungsten slab model cannot be used to infer the lifetime of all tungsten grades or strengthened tungsten candidates.

The present work has a narrower purpose than lifetime prediction. It quantifies the sensitivity of a reduced-order thermal model to three controllable inputs: prescribed local heat flux, homogeneous slab thickness, and a multiplier on the backside heat-transfer coefficient. The intent is to establish a documented computational baseline before adding candidate-specific properties or attempting lifetime calculations.

## 2. Model and methods

### 2.1 Design and boundary conditions

The model uses a homogeneous, one-dimensional tungsten-like slab, with temperature-dependent thermal conductivity and heat capacity represented by the property correlations described in the project documentation [4]. The wall solver is an implicit finite-volume transient conduction model. A prescribed heat flux is applied at the plasma-facing surface, and the backside exchanges heat with a fixed-temperature coolant through an effective convective boundary condition.

The factorial design contained 18 unique configurations:

- Local heat flux, q'': 2.0 and 4.7 MW m-2.
- Slab thickness, L: 2, 3, and 4 mm.
- Backside heat-transfer multiplier, f_h: 40%, 60%, and 80%.

For each case, the heating duration was 400 s and the subsequent cooldown duration was 400 s. The local patch area used for energy accounting was 1.0 m2. The 1-D wall used 52 graded cells and 20,000 base steps per 400 s phase (0.02 s per base step). The coolant boundary temperature was 70 °C and the nominal backside heat-transfer coefficient was 25,000 W m-2 K-1; the three multipliers therefore corresponded to 10,000, 15,000, and 20,000 W m-2 K-1. The selected cooling percentage multiplies the nominal backside heat-transfer coefficient, h_eff = f_h h_nominal; it is not the fraction of the applied power removed. All simulations used the same random seed, and both transient-event and disruption-event counts were zero. Because no stochastic event was activated, there was one deterministic calculation per design cell and no statistical replication.

### 2.2 Reported outputs

The primary responses were peak surface temperature, time-mean surface temperature across the recorded 800 s history, peak backside temperature, and peak thermoelastic stress proxy. The stress proxy used by the model is a scalar constrained-thermoelastic approximation,

\[
\sigma_{proxy}=\frac{f_c E\alpha (T_s-T_b)}{1-\nu},
\]

where f_c is a prescribed restraint fraction, E is Young's modulus, alpha is the thermal expansion coefficient, nu is Poisson's ratio, and T_s - T_b is the reconstructed through-thickness temperature difference. It is not a stress tensor or a finite-element solution. The code's strain outputs are elastic-only proxies and were not used to calculate fatigue life.

### 2.3 Analysis

Marginal means were calculated for each factor by averaging across the other two factors. Conditional contrasts were used to inspect interactions: the 4.7-minus-2.0 MW m-2 heat-flux contrast at each thickness/cooling pair; the 4-minus-2 mm thickness contrast at each heat-flux/cooling pair; and the 80%-minus-40% cooling contrast at each heat-flux/thickness pair. Because there is one deterministic result per cell, these descriptive contrasts are not accompanied by p-values or confidence intervals.

## 3. Results

### 3.1 Overall response range

Across all 18 configurations, peak surface temperature ranged from 194.78 to 683.60 °C; time-mean surface temperature ranged from 132.39 to 376.75 °C; peak backside temperature ranged from 168.07 to 537.26 °C; and peak stress proxy ranged from 31.37 to 181.65 MPa. The maximum-temperature and maximum-stress case occurred at 4.7 MW m-2, 4 mm, and 40% cooling. The minimum-temperature and minimum-stress case occurred at 2.0 MW m-2, 2 mm, and 80% cooling.

### 3.2 Marginal main effects

| Factor level | Marginal mean peak surface (°C) | Marginal mean peak backside (°C) | Marginal mean peak stress proxy (MPa) |
|---|---:|---:|---:|
| Heat flux 2.0 MW m-2 | 252.86 | 212.96 | 48.62 |
| Heat flux 4.7 MW m-2 | 510.82 | 405.57 | 128.26 |
| Thickness 2 mm | 358.18 | 310.16 | 58.51 |
| Thickness 3 mm | 381.74 | 309.26 | 88.32 |
| Thickness 4 mm | 405.60 | 308.37 | 118.48 |
| Cooling 40% | 478.44 | 402.17 | 92.92 |
| Cooling 60% | 362.61 | 290.68 | 87.65 |
| Cooling 80% | 304.48 | 234.93 | 84.74 |

Averaged across thickness and cooling, increasing heat flux from 2.0 to 4.7 MW m-2 increased peak surface temperature by 257.96 °C (102.0%), peak backside temperature by 192.61 °C (90.4%), and peak stress proxy by 79.64 MPa (163.8%). Averaged across heat flux and cooling, increasing thickness from 2 to 4 mm increased peak surface temperature by 47.43 °C (13.2%) and stress proxy by 59.97 MPa (102.5%). Averaged across heat flux and thickness, increasing the cooling multiplier from 40% to 80% decreased peak surface temperature by 173.96 °C (36.4%), peak backside temperature by 167.24 °C (41.6%), and stress proxy by 8.18 MPa (8.8%).

### 3.3 Conditional effects and interactions

The heat-flux effect on peak surface temperature became larger as thickness increased. Averaged over cooling levels, the 4.7-minus-2.0 MW m-2 contrast was approximately 236.5 °C at 2 mm, 257.8 °C at 3 mm, and 279.6 °C at 4 mm. The corresponding stress-proxy contrast increased from approximately 52.5 MPa at 2 mm to 79.5 MPa at 3 mm and 106.9 MPa at 4 mm. This indicates a heat-flux-by-thickness interaction in the modelled responses; a single additive ranking of the factors would conceal this conditional behaviour.

Increasing cooling from 40% to 80% lowered peak surface temperature by approximately 102 °C across the 2.0 MW m-2 cases, but by approximately 242-249 °C across the 4.7 MW m-2 cases. The stress-proxy reduction over the same cooling change was about 2-4 MPa at 2.0 MW m-2 and about 9-18 MPa at 4.7 MW m-2, with the exact value depending on thickness. Thus, stronger cooling had a greater stress-proxy effect under the higher imposed heat flux.

### 3.4 Numerical energy accounting

All rows reported valid thermal-property ranges. The largest absolute relative energy-balance error was 3.74 x 10-13, and the largest absolute energy residual was approximately 6.47 x 10-4 J. This indicates close numerical closure of the model's stated input, cooling-removal, and stored-energy accounting. It does not validate the heat-load boundary condition, material correlations, geometry, or real-component response.

## 4. Discussion

The model predicts that prescribed local heat flux is the strongest of the three investigated inputs for peak temperature and peak stress proxy over the selected ranges. Thickness has a relatively modest marginal effect on peak surface temperature but a much larger effect on the stress proxy. In this particular homogeneous slab formulation, increasing thickness lengthens the conductive path and increases the surface-to-backside temperature difference, to which the scalar stress proxy is directly proportional. This should not be generalized to a real multilayer panel without modelling its armour, interlayer, heat sink, bonds, cooling channels, contact resistance, and three-dimensional heat spreading.

The cooling parameter has the strongest direct effect on peak temperatures. Its effect on the scalar stress proxy is smaller in marginal averages because cooling changes both surface and backside temperatures, while the stress closure depends on their difference. The interaction analysis shows that this stress reduction becomes more pronounced at the higher imposed heat flux. These observations describe the equations and assumptions currently implemented; they do not show that a real increase in coolant performance will have the same quantitative effect.

A further distinction concerns local and global power. The heat flux in this study is prescribed at a 1 m2 patch. The dataset's diagnostic field indicates that extending 2.0 or 4.7 MW m-2 uniformly over 600 m2 would imply 1,200 or 2,820 MW of deposited power, respectively, exceeding the simplified alpha power remaining after radiation. This is not a contradiction for a local patch, but it is a warning against scaling the patch boundary condition across the full blanket. More realistic local loading requires a self-consistent scrape-off-layer power balance, heat-flux width, magnetic geometry, field incidence, and wetted-area calculation [2].

The model does not compute a material-life result. Material-specific Coffin-Manson-Basquin coefficients are absent; the elastic-only strain proxy is not a validated fatigue input; ion energy/species/angle distributions and sputtering yields are absent; and neutron energy-group fluxes and displacement cross-sections are absent. The maximum simulated surface temperature, 683.60 °C, is below the lowest temperature of the cited JMAK data set (1200 °C), so the model reports no extrapolated recrystallization. The 2200 °C temperature-screen flag is an internal screening criterion, not an allowable temperature or safety certification. No conclusion about component safety, lifetime, erosion rate, irradiation damage, or superiority of strengthened tungsten candidates is supported.

## 5. Limitations

1. **One-dimensional homogeneous slab:** no real ITER first-wall finger, multilayer armour/interlayer/heat-sink assembly, coolant channels, bond interfaces, pressure/flow solution, geometric stress concentration, or multidimensional spreading.
2. **Prescribed heat flux:** local loads of 2.0 and 4.7 MW m-2 are boundary scenarios, not derived from an internally solved plasma-edge/SOL model or measurements for the simulated geometry.
3. **Thermoelastic stress proxy:** scalar restraint closure only; no tensor stress, plasticity, creep, residual stress, fracture, cracking, delamination, or validated FEA.
4. **Generic tungsten properties:** the model uses a generic tungsten thermal-property baseline and does not identify a particular grade, manufacturing route, grain structure, texture, or irradiation condition.
5. **Single deterministic run per cell:** no replicate-based uncertainty, stochastic loading statistics, or formal inference. Main effects and interactions are descriptive only.
6. **No fatigue life:** CMB coefficients are not available for the material grade and state; the reduced elastic-only strain proxy is not accepted as a calibrated fatigue input.
7. **No erosion or DPA:** ion sputtering distributions/yields and neutron group flux/displacement cross-sections are missing.
8. **No candidate comparison:** W-ZrC and W-Y2O3 were not included in this sweep; candidate-specific properties have not been populated.
9. **No global reactor energy balance:** the local patch model and plasma-wide diagnostic are not coupled through a complete power-deposition model.

## 6. Conclusions

For this reduced-order tungsten slab model and the examined design space, increasing local heat flux increased peak surface temperature and the thermoelastic stress proxy; increasing slab thickness also increased both responses; and increasing the backside heat-transfer coefficient multiplier lowered temperatures and reduced the stress proxy more modestly. The magnitude of these effects depended on the other factors, especially the interaction between heat flux and thickness. The 18-case factorial dataset is complete and numerically energy-balanced within the model's accounting tolerance. It should be treated as a reproducible sensitivity study, not as experimental validation or a prediction of real ITER panel performance. The next phase should validate the thermal model against independent high-heat-flux test data and replace the homogeneous slab/stress proxy with a model that represents the target component geometry before attempting material lifetime comparisons.

## References

[1] ITER Organization, “Blanket technology approved,” ITER, describing 440 blanket modules covering approximately 600 m2 and normal/enhanced first-wall panel heat-flux classes of 2.0 and 4.7 MW m-2. https://www.iter.org/iter-blanket-technology-approved

[2] H. Anand, J. A. Snipes, R. A. Pitts, P. C. De Vries, L. Zabeo, Y. Gribov, C. Galperti, and S. Coda, “Model-based real-time power flux estimator for the ITER first wall,” *Fusion Engineering and Design*, vol. 137, pp. 143-151, 2018. https://doi.org/10.1016/j.fusengdes.2018.08.019

[3] J. Habainy, A. Lövberg, S. Iyengar, Y. Lee, and Y. Dai, “Fatigue properties of tungsten from two different processing routes,” *Journal of Nuclear Materials*, vol. 506, pp. 83-91, 2018. https://doi.org/10.1016/j.jnucmat.2017.10.061

[4] J. L. Milner, P. Karkos, and J. J. Bowers, *Space Nuclear Propulsion Material Property Handbook*, NASA Technical Report SNP-HDBK-0008, 2024. https://ntrs.nasa.gov/citations/20240004217

[5] V. Shah, J. T. S. Beune, Y. Li, Th. Loewenhoff, M. Wirtz, T. W. Morgan, and J. A. W. van Dommelen, “Recrystallization behaviour of high-flux hydrogen plasma exposed tungsten,” *Journal of Nuclear Materials*, vol. 545, article 152748, 2021. https://doi.org/10.1016/j.jnucmat.2020.152748


[6] S. Ratynskaia et al., “Thermal resilience of the ITER tungsten first wall to runaway electron impact,” *Plasma Physics and Controlled Fusion*, vol. 68, 025024 (2026). Discusses the two planned actively cooled tungsten first-wall variants and their 2 and 4.7 MW m-2 stationary heat-load classes; the detailed new tungsten design was still in development. https://doi.org/10.1088/1361-6587/ae41e5.
[7] ITER Organization, “ITER Blanket,” ITER Machine Systems, describing the decision to replace beryllium with tungsten as first-wall armour. https://www.iter.org/machine/blanket.
[8] A. Shea, “Trial by plasma,” ITER Organization, 7 December 2026. Describes the temporary Start of Research Operations first wall and 12-20 mm inertially cooled tungsten armour. https://www.iter.org/node/20687/trial-plasma.
