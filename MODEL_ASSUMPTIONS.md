# Model scope, assumptions and validation status — v4

## 1. Scope

v4 is a reduced-order computational research model focused on the thermal response of a local plasma-facing material patch. It is not a whole-device tokamak code, a neutronics solver, a plasma-edge code, a component finite-element model, a materials qualification tool or a lifetime certification method.

## 2. Plasma-side diagnostic

- Geometry is axisymmetric and elongated with an analytical toroidal field \(B_\phi\sim B_0R_0/R\) and a simple poloidal-field estimate.
- The particle model integrates a small representative guiding-centre-like ensemble over a short window (default 5 ms). It does not resolve gyro-orbits, full guiding-centre equations, MHD equilibrium, gyrokinetics, neoclassical transport, SOLPS-ITER/EIRENE or actual measured plasma profiles.
- The ensemble particles are not weighted macro-particles. Their hit energies/counts are diagnostic only and are **not converted into absolute wall power**.
- D-T reactivity uses the Bosch–Hale Maxwellian fit over 0.2–100 keV. The default `fusion_profile_factor=1.0` assumes uniform ion density and temperature; it is not an ITER profile reconstruction. A realistic profile calculation requires integrating `n_D(r)n_T(r)<σv>(T_i(r))` over the plasma volume. Fusion power is a contextual diagnostic, not a validation of the edge heat-load boundary condition.
- The particle model uses stochastic diffusion, a geometric r=0 reflection and an approximate velocity-relaxation closure. It does not calculate full guiding-centre drifts, gyro-orbits, MHD instability or a physical confinement time. `H98` is therefore not computed.

## 3. Heat-load boundary

- `first_wall_heat_flux_MW_m2` is the prescribed local heat-flux boundary condition (default 2 MW/m²). A local 4.7 MW/m² reference case can be selected. These two levels correspond to ITER normal/enhanced first-wall panel loading categories, also discussed in 2026 literature for the planned actively cooled tungsten first wall. They are local loading magnitudes only, not a complete reconstruction of the new tungsten panel design.
- ITER changed the planned first-wall armour from beryllium to tungsten in its 2024 baseline. Its temporary Start of Research Operations first wall is described as an inertially cooled configuration with 12-20 mm tungsten armour. The 2-4 mm homogeneous slab in this project is not a replica of that temporary component or the final actively cooled wall.
- The panel boundary flux is not derived from alpha power divided by total blanket area.
- The diagnostic blanket-wide average from alpha power is still reported for transparency. It is not the prescribed local wall flux. The corrected Bosch–Hale fit and revised uniform-profile assumption change this diagnostic from the legacy v3 value; the old 0.122 MW/m² result must not be treated as a v4 baseline.
- The local patch area defaults to 1 m² only for energy reporting. It does not imply that the entire first wall is 1 m² or that this one patch represents all panel locations.
- Local first-wall flux depends on the separatrix/SOL power, heat-flux width, field pitch/incidence, surface shape, radiative and charge-exchange components, and poloidal/toroidal location. Those are not fully solved here.

## 4. Wall thermal model

The wall is a 1-D cell-centred finite-volume slab with graded cells near the plasma-facing surface. A backward-Euler implicit conduction step solves

\[
\rho c_p(T)\,\Delta x_i\,\frac{T_i^{n+1}-T_i^n}{\Delta t}
= q_{i-1/2}^{n+1}-q_{i+1/2}^{n+1}.
\]

A prescribed surface heat flux forms the front boundary; optional event rates default to zero without a supported event scenario. Disruption counts alone do not define deposited energy, so disruption heat flux remains unset unless explicitly entered. backside cooling uses

\[
q''_{cool}=h_{eff}(T_{back}-T_{coolant}),\quad h_{eff}=h_{nominal}\,f_{cool}.
\]

Temperature-dependent tungsten thermal conductivity and heat capacity use the correlations described in the INL TMAP8 implementation of Milner et al. (2024), within their documented temperature domain. Room-temperature tungsten density, modulus, Poisson ratio and expansion coefficient are taken from reference handbooks; alpha is held constant in the stress proxy. The wall layers use the same baseline-W property set pending verified candidate-specific data.

The pulse heating window advances exactly 400 s by default. A separate 400 s cooldown is simulated to provide a full load/unload thermal history. Thus `wall_model_total_time_s` is 800 s, while the operating heat pulse itself remains 400 s. The particle diagnostic window is separate and remains 5 ms; it must not be confused with the wall thermal time.

## 5. Thermal stress and strain

The stress proxy is

\[
\sigma_{proxy}=\frac{f_c E(T)\alpha(T)(T_s-T_b)}{1-\nu},
\]

where \(f_c\) is an explicit restraint fraction. This is a plane-strain-like, scalar constraint proxy. It is not a finite-element stress tensor and omits the actual multilayer wall, substrate, joints, geometry, residual stress, plasticity, creep, crack growth and thermal contact resistance.

The strain bookkeeping is

\[
\epsilon_{total}=\epsilon_{thermal}+\epsilon_{elastic}+\epsilon_{plastic}.
\]

In the current elastic trial proxy, \(\epsilon_{thermal}=\alpha(T_s-T_{ref})\), \(\epsilon_{elastic}=-\sigma_{proxy}/E\), and \(\epsilon_{plastic}=0\) is an explicit elastic-only assumption. Since no grade-specific yield/hardening law has been supplied, this total strain proxy is not approved as a calibrated fatigue input. The code logs thermal strain and total elastic-only proxy separately.

## 6. Fatigue

The full Coffin–Manson–Basquin relationship is implemented:

\[
\frac{\Delta\epsilon}{2}=\frac{\sigma_f'}{E}(2N_f)^b+\epsilon_f'(2N_f)^c.
\]

The strain history is reduced to reversals and rainflow cycle ranges; increments below 1e-12 absolute strain are treated as unresolved numerical jitter, preventing solver noise on steady plateaus from becoming artificial cycles. Miner damage sums each counted cycle fraction. The equation is solved numerically in logarithmic reversals. The four coefficients \(\sigma_f',b,\epsilon_f',c\) must be derived/fitted from suitable total-strain-controlled fatigue test data for the actual material grade, processing route, temperature and irradiation condition. They are intentionally blank in the supplied material definitions. Therefore fatigue cycles/damage are returned as unavailable until qualified values are supplied. A published plastic-strain-only curve is not enough to determine the full CMB elastic-plus-plastic equation.

## 7. Recrystallization

The modified JMAK form is

\[
X(t,T)=1-\exp[-b(T)(t-t_{inc}(T))^n],\quad t>t_{inc}.
\]

The table in `materials.py` is from Shah et al. (2021) and pertains to a specific commercially manufactured, sintered and bi-directionally forged tungsten product under high-flux hydrogen plasma, with fitted data over 1200–1450 °C. A cumulative temperature-dose extension is implemented for non-isothermal histories using a fixed reference exponent \(n=1.4\); this is explicitly approximate. The model does not extrapolate below 1200 °C or above 1450 °C. Candidate W–ZrC and W–Y₂O₃ have no transferable JMAK coefficients in v4, so their recrystallized fraction is unavailable.

## 8. Erosion

The physical sputtering recession relation is

\[
\dot h=\frac{Y\,\Gamma_i\,M_{target}}{\rho\,N_A},
\quad \Gamma_i=\frac{q''_i}{E_i}.
\]

Here \(Y\) is sputtered target atoms per incident ion, \(\Gamma_i\) is ion flux, \(M_{target}\) is the mean molar mass per mole of target atoms, \(\rho\) is density, and \(N_A\) is Avogadro's constant. `q_i` must be the ion-carried heat flux, not total thermal/radiative wall flux. Yield depends on incident species, energy, angle, surface temperature/composition/roughness and plasma conditions. With no suitable incident distribution and material-specific yield in the uploaded project, erosion is not computed.

## 9. Irradiation damage / DPA

For energy-group data,

\[
\dot D=\sum_g\Phi_g\sigma_{d,g};\qquad
D(t)=\int\dot D\,dt.
\]

The continuous-energy form is \(\dot D=\int\Phi_n(E)\sigma_d(E)dE\). Both neutron flux and displacement cross-section must be specified. The latter must state the displacement convention (e.g. NRT or arc-dpa) and threshold displacement energy. Heat flux is not a proxy for neutron displacement damage. Because the input data are absent, DPA-dependent material degradation is disabled and the output is `None`.

## 10. Failure and lifetime

There is no arbitrary 20-year (or huge-number substitute) cap. A single lifetime number is not returned because fatigue, sputtering/erosion, neutron damage, recrystallization, fracture, delamination and temperature allowables are not all quantified. `None` means not computed, not infinite life. A thermal screening temperature is included solely as a screening flag and is not a material allowable.

## 11. Verification performed

- Unit tests of Bosch–Hale D–T reactivity at 10 keV, magnetic-axis reflection, CMB root solving, JMAK constant-temperature reference form, DPA units and sputtering recession units.
- Integrated test confirms 400 s heating + 400 s cooldown, applied average heat flux and wall energy balance.
- Matched-seed comparison confirms identical boundary-load/stochastic events for W, W–ZrC and W–Y₂O₃ when no candidate-specific material data distinguish them.
- Preliminary wall mesh/time refinement: at q=2 MW/m² without transients, refining 5,000→20,000 base steps left peak surface temperature constant to displayed precision. Changing mesh layers 40/52/64 changed peak surface temperature only about 0.06 °C. One 1 ms, 20 MW/m² transient case changed peak temperature by about 0.05 °C from 40 to 64 layers. Energy residual remained below 4e-6 in these checks.

These are numerical verification checks of the implemented reduced-order model, not physical validation against a real ITER panel or high-heat-flux test.


## 12. External data templates

The CSV files under `data/` are input templates only; the application does not yet parse them automatically. DPA and sputtering calculations are exposed as explicit input interfaces and return unavailable values when required arrays/parameters are omitted. Before wiring a data file into a run, add schema validation, source/provenance checks and unit checks, then add regression tests using independently documented example values.
