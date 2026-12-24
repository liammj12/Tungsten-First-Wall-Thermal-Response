# References used for the model structure

The simulation is a reduced-order research model. These sources motivate the baseline machine parameters, transport/heat-exhaust structure, and material/fatigue directions; they do not validate the numerical predictions produced by this Python code.

1. ITER, Blanket: https://www.iter.org/machine/blanket
   - 600 m² blanket area; active cooling; 70 °C, 4 MPa water design; up to 736 MW thermal removal; tungsten first-wall armour decision.

2. ITER, Divertor: https://www.iter.org/machine/divertor
   - Tungsten divertor armour; estimated 10 MW/m² steady-state and 20 MW/m² slow-transient heat loads.

3. ITER, Baseline 2024 support: https://www.iter.org/node/20687/support-baseline-approach
   - Baseline 2024; tungsten first wall; full magnetic energy/current plans; disruption mitigation.

4. ITER, Disruption mitigation: https://www.iter.org/machine/supporting-systems/disruption-mitigation
   - Disruptions can cause rapid loss of confinement and severe thermal/mechanical loading.

5. MIT PSFC, SPARC: https://www-new.psfc.mit.edu/sparc
   - High-field tokamak reference: R=1.85 m, a=0.57 m, B=12.2 T, Ip=8.7 MA.

6. MIT PSFC, Edge plasma modelling for SPARC: https://www.psfc.mit.edu/research-areas/plasma-science/modelling-plasma-for-sparc/
   - SOL/divertor modeling, heat/particle exhaust, impurity/radiator injection, drift effects, PFC limits.

7. MIT PSFC, SPARC heat-exhaust asymmetries: https://www.psfc.mit.edu/research-areas/fusion-energy/sparc-heat-exhaust-asymmetries/
   - Numerical modeling of heat transport from the plasma edge to PFCs and power/temperature asymmetries.

8. MIT PSFC, Confinement and transport: https://www2.psfc.mit.edu/research/physics_research/fusion_theory/research3Transport.html
   - Gyrokinetic turbulence, neoclassical transport, particle/momentum transport and magnetic-topology sensitivity.

9. IPB98(y,2) confinement scaling source: https://doi.org/10.1088/1741-4326/adf126
   - IPB98(y,2) H-mode confinement scaling used as a diagnostic closure in the model.

10. Impact of tungsten recrystallization on ITER-like components for lifetime estimation: https://doi.org/10.1016/j.fusengdes.2018.11.003
    - Uses temperature-dependent mechanical behavior and Manson-Coffin fatigue to estimate tungsten component life.

11. Thermal shock behavior of tungsten-armored PFCs: https://doi.org/10.1007/s40195-018-0721-9
    - Thermal-stress modeling and Manson-Coffin lifetime assessment for tungsten-armored PFCs.

12. W-0.5 wt% ZrC dispersion-strengthened tungsten: https://doi.org/10.1016/j.jnucmat.2017.09.022
    - Recrystallization, mechanical properties, conductivity and transient thermal-shock testing of W-ZrC for fusion-facing use.

13. Recrystallization suppression through dispersion-strengthening of tungsten: https://doi.org/10.1016/j.jnucmat.2020.153111
    - Second-phase dispersions can delay recrystallization/grain growth, with possible surface-chemistry tradeoffs.

14. Consideration of tungsten recrystallization in PFC design: https://doi.org/10.1016/j.fusengdes.2023.114162
    - Recrystallization changes hardness, strength and thermal-shock resistance and affects lifetime assessment.
