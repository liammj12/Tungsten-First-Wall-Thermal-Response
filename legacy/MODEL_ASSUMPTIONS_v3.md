# Scientific scope and assumptions

## What this model is

A stochastic, reduced-order tokamak and plasma-facing-component research simulation. It is designed to explore parameter sensitivity, uncertainty, material tradeoffs and computational workflows.

## What it is not

It is not a validated reactor-design, safety, licensing, lifetime-certification, neutronics, CFD, finite-element, gyrokinetic, MHD, SOLPS-ITER or EIRENE replacement.

## Physics implemented

- ITER-Baseline-2024-inspired geometry and operating reference.
- Position-dependent toroidal field B_phi ~ B0 R0/R.
- Plasma-current-linked poloidal-field estimate and edge safety-factor diagnostic.
- Guiding-center particle ensemble, rather than direct ion gyro-orbit resolution.
- Maxwellian-like initial ion velocities.
- Stochastic cross-field diffusion, collisions/scattering and curvature/grad-B drift proxy.
- Pulse-scale stochastic ELM-like and disruption-like event occurrence.
- IPB98(y,2) H-mode energy-confinement diagnostic.
- D-T fusion reactivity interpolation and alpha-particle power accounting.
- First-wall heat-flux and power-partition closure.
- 1-D transient through-thickness heat conduction in the armour.
- Effective convective heat removal representing internal cooling channels.
- Temperature/damage-dependent thermal conductivity.
- Thermal expansion and constrained-stress proxy.
- Manson-Coffin fatigue with Miner-style cumulative damage.
- Local millisecond-scale thermal shock approximation for transient fatigue damage.
- Temperature/time-dependent recrystallization state.
- Simplified DPA/irradiation degradation.
- Simplified sputtering/erosion proxy.
- Three material models: W, W-ZrC and W-Y2O3.
- Order-of-magnitude first-wall cost model.
- Append-only manual experimental log and independent parameter sweep.

## Key numerical interpretation

The kinetic particle integration uses a short physical time window to resolve guiding-center transport efficiently. Full-pulse stochastic event rates and first-wall thermal response are handled separately at pulse scale. The code therefore does not claim that every numerical timestep represents a 400 s reactor pulse.

The reported lifetime is an **equivalent operational lifetime** derived from modeled fatigue/erosion/microstructure damage and the configured pulses-per-year. It is not a direct prediction of calendar life.

The advanced materials are intentionally hypotheses. Their parameters are literature-informed placeholders/ranges collapsed into transparent model constants. They should not be presented as experimentally validated reactor materials.
