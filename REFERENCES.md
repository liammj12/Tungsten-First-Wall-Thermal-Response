# References and data provenance

These references inform the model structure or supply selected reference data. They do **not** validate the complete v4 program or establish a predicted reactor-component lifetime.

## Tungsten thermophysical and mechanical properties

1. Milner, J. L., Karkos, P., and Bowers, J. J. (2024), *Space Nuclear Propulsion Material Property Handbook*, NASA Technical Report. Room-temperature reference tungsten values include density, heat capacity, thermal conductivity, thermal expansion, Young's modulus and Poisson's ratio. [NASA NTRS PDF](https://ntrs.nasa.gov/api/citations/20240004217/downloads/SNP-HDBK-0008_SNP-Material-Handbook.pdf)
2. Idaho National Laboratory, TMAP8 / MOOSE, *Tungsten Thermal Properties Material*. Implements temperature-dependent tungsten thermal-conductivity, heat-capacity and density relationships attributed to Milner et al. (2024); v4 uses the high-temperature k(T) and cp(T) correlations for its homogeneous W-like thermal slab. [INL TMAP8 documentation](https://tmap8.inl.gov/docs/PRs/451/site/source/materials/TungstenThermalPropertiesMaterial.html)
3. IAEA (2008), *Thermophysical Properties of Materials for Nuclear Engineering: A Tutorial and Collection of Data*, IAEA-THPH. Includes a reference table for room-temperature tungsten (density, cp, k and diffusivity). [IAEA PDF](https://www-pub.iaea.org/MTCD/Publications/PDF/IAEA-THPH_web.pdf)

## ITER first wall and local heat loading

4. ITER, *Part I: Consequences of Changing the First Wall Material in ITER*, ITR-24-004 (2024 baseline report). Discusses the change to tungsten first-wall armour and the 2024 baseline context. [ITER report](https://www.iter.org/sites/default/files/media/2024-04/itr-24-004-baseline-ok.pdf)
5. ITER, *Blanket technology approved*. Describes 440 blanket modules covering approximately 600 m² and distinguishes normal heat-flux panels designed up to 2 MW/m² from enhanced heat-flux panels designed up to 4.7 MW/m². [ITER article](https://www.iter.org/iter-blanket-technology-approved)
6. *Thermal resilience of the ITER tungsten first wall to runaway electron impact* (2026). Describes the 2024 re-baseline's two first-wall variants and the actively cooled W first-wall panel load classes (2 and 4.7 MW/m²). [DOI: 10.1088/1361-6587/ae41e5](https://doi.org/10.1088/1361-6587/ae41e5)
7. *Model-based real-time power flux estimator for the ITER first wall*. Describes how local first-wall deposition depends on scrape-off-layer power, heat-flux width, toroidal/poloidal field pitch and location, rather than an alpha-power/total-area division. [ScienceDirect article](https://www.sciencedirect.com/science/article/pii/S0920379618306094)

## Recrystallization and microstructure

8. Shah et al. (2021), *Recrystallization behaviour of tungsten under high-flux hydrogen plasma exposure*, Journal of Nuclear Materials 545, 152748. Modified JMAK equation and temperature-dependent parameters for a specific sintered and bi-directionally forged tungsten product at 1200–1450 °C. The v4 values are an analogue dataset, not universal W constants and not candidate-alloy constants. [DOI: 10.1016/j.jnucmat.2020.152748](https://doi.org/10.1016/j.jnucmat.2020.152748)
9. *W–0.5 wt.% ZrC dispersion-strengthened tungsten for fusion plasma-facing applications*, Journal of Nuclear Materials. Relevant microstructural, mechanical, recrystallization and thermal-shock context; properties must be extracted for a matching composition and process before assigning candidate-specific coefficients. [DOI: 10.1016/j.jnucmat.2017.09.022](https://doi.org/10.1016/j.jnucmat.2017.09.022)

## Fatigue and thermo-mechanics

10. Habainy et al. (2018), *Fatigue properties of tungsten from two different processing routes*, Journal of Nuclear Materials. Demonstrates the relevance of processing route and grade to tungsten fatigue performance; it does not provide a turnkey, universally applicable CMB coefficient set for the current v4 material definitions. [DOI: 10.1016/j.jnucmat.2017.10.061](https://doi.org/10.1016/j.jnucmat.2017.10.061)
11. Wang et al. (2018), *Thermal Shock Behavior Analysis of Tungsten-Armored Plasma-Facing Components*, Journal of Materials Engineering and Performance. Thermal shock and simplified fatigue estimates for a specified component/test context; do not transfer its life predictions directly to this 1-D wall. [DOI: 10.1007/s40195-018-0721-9](https://doi.org/10.1007/s40195-018-0721-9)
12. UKAEA-CCFE-PR(19)26, *Towards reliable design-by-analysis for divertor plasma-facing components – guidelines for inelastic assessment*. Useful for understanding why component-level strain histories, elastoplasticity, material state and geometry matter. [UKAEA report](https://scientific-publications.ukaea.uk/wp-content/uploads/UKAEA-CCFE-PR-19-26.pdf)

## Erosion and sputtering

13. *Sputtering of iron, chromium and tungsten by energetic deuterium ion bombardment* (2016), Nuclear Materials and Energy 8, 1–7. Experimental D-on-W sputtering yields measured over 60–2000 eV/D, with comparisons to semi-empirical Bohdansky/Eckstein/Yamamura relationships and SDTrimSP/SRIM. The applicable yield depends on energy and surface conditions. [DOI: 10.1016/j.nme.2016.05.016](https://doi.org/10.1016/j.nme.2016.05.016)

## Neutron damage / DPA

14. OECD Nuclear Energy Agency, *Primary Radiation Damage in Materials* (NEA/NSC/DOC(2015)9). Explains that DPA requires an energy-dependent neutron flux spectrum and material-specific atomic displacement cross-section; the DPA rate is the integral of flux times displacement cross-section. [OECD-NEA report](https://harbor.oecd-nea.org/upload/docs/application/pdf/2020-01/nsc-doc2015-9.pdf)

## D–T fusion reactivity

15. Bosch, H.-S. and Hale, G. M. (1992), “Improved formulas for fusion cross-sections and thermal reactivities,” *Nuclear Fusion* 32, 611–631. The Bosch–Hale Maxwellian D–T reactivity fit is implemented in `plasma.py`; the source fit is valid for 0.2–100 keV. [DOI: 10.1088/0029-5515/32/4/I07](https://doi.org/10.1088/0029-5515/32/4/I07)
16. MIT Plasma Science and Fusion Center, *Magnetic Fusion Energy Formulary*, Chapter 9, Section 9.8. Provides the Bosch–Hale expression, coefficients and a tabulated D–T reference value (10 keV: approximately 1.136×10⁻²² m³/s). [PDF](https://www-internal.psfc.mit.edu/research/MFEFormulary/files/MFEFormulary.pdf)

## Current ITER tungsten first-wall configuration (context)

17. Ratynskaia, S. et al. (2026), “Thermal resilience of the ITER tungsten first wall to runaway electron impact,” *Plasma Physics and Controlled Fusion* 68, 025024. Discusses the planned actively cooled tungsten first-wall variants and their stationary load classes. [DOI: 10.1088/1361-6587/ae41e5](https://doi.org/10.1088/1361-6587/ae41e5)
18. ITER Organization, *ITER Blanket*, ITER Machine Systems. States that the first-wall armour planned for ITER has been changed from beryllium to tungsten. [ITER page](https://www.iter.org/machine/blanket)
19. Shea, A. (7 December 2026), “Trial by plasma,” ITER Organization. Describes the temporary Start of Research Operations first wall, including inertially cooled tungsten armour in the 12-20 mm thickness range. [ITER article](https://www.iter.org/node/20687/trial-plasma)

## Important use note

Reference values must be transferred only when the material grade, processing route, temperature, irradiation state, test geometry and loading history are sufficiently comparable. Keep source page/table, units, uncertainty and range in the material input ledger. Where data are not comparable, retain `None` / “not computed” rather than filling the gap with a guessed coefficient.
