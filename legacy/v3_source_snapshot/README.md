# Tokamak Research Simulation v3

A reduced-order, stochastic, literature-informed tokamak/PFC research simulation for presentation and computational experimentation. It is **not** a reactor design, licensing, safety, lifetime-certification, or power-plant prediction code.

## Manual experiment workflow

Run:

```powershell
python main.py
```

You will be asked for:

- wall thickness (mm)
- cooling (%)
- random seed
- experiment notes

Those exact inputs are applied to all three material models:

1. Conventional W
2. W-0.5 wt% ZrC dispersion-strengthened W
3. W-Y2O3 oxide-dispersion-strengthened W

The program appends **three rows per experiment** to `tokamak_output/manual_experiment_log.csv` and `manual_experiment_log.xlsx`. Each row contains the exact input values and all major outputs.

## Parameter sweep

The sweep is separate from the manual experiment. Run:

```powershell
python main.py --sweep-only
```

or run a manual case followed by a sweep:

```powershell
python main.py --with-sweep
```

The sweep values live in `config.py` and do not alter manual input.

## Main physics approximations

- ITER-Baseline-2024-inspired macroscopic geometry and plasma current/B-field.
- Position-dependent toroidal and poloidal magnetic fields.
- Guiding-center particle ensemble rather than explicitly resolving every ion gyroperiod.
- Maxwellian-like thermal ensemble, collisional scattering, cross-field stochastic transport and radial drift proxy.
- Stochastic transient heat events and rare disruption-like events.
- 1-D transient through-thickness heat conduction through the tungsten armor.
- Temperature/damage-dependent thermal conductivity.
- Thermal expansion and constrained thermal-stress proxy.
- Manson-Coffin fatigue with cumulative Miner-style damage.
- Recrystallization state affecting mechanical strength.
- Simplified DPA/irradiation degradation.
- Simplified sputtering/erosion model.
- D-T fusion reactivity table with fusion-power accounting.
- Separate gross fusion Q and whole-system electrical efficiency.
- Order-of-magnitude wall material/fabrication/cooling cost model.

## Important scientific limitations

The simulation is intentionally reduced-order. It does not solve full nonlinear MHD, gyrokinetics, SOLPS-ITER/EIRENE edge transport, neutronics, detailed plasma-wall chemistry, radiation hydrodynamics, finite-element thermo-mechanics, or experimentally validated alloy irradiation kinetics. The advanced W materials are research hypotheses informed by published materials literature; their modeled properties are uncertain. See REFERENCES.md and MODEL_ASSUMPTIONS.md for scope and provenance.

## Research references used to set the model direction

- ITER machine / blanket / divertor / Baseline 2024 material change.
- ITER technical report on the 2024 baseline and research plan.
- MIT PSFC SPARC and edge/divertor simulation research.
- MIT PSFC confinement/transport research on gyrokinetics and neoclassical transport.
- Published tungsten PFC fatigue/recrystallization studies using Manson-Coffin approaches.
- Published W-ZrC dispersion-strengthened tungsten fusion-PFC research.
- Published work on tungsten recrystallization suppression by second-phase dispersion.

These sources motivate the model structure; they do not validate the numerical outputs of this Python simulation.

## Important calibration note

The `fusion_profile_factor` is an explicit reduced-order closure representing the difference between a uniform-density/uniform-temperature volume and a peaked realistic plasma profile. The baseline value is chosen so that the simplified ITER-like case falls in the neighborhood of the ITER Q~10/500 MW reference rather than overpredicting fusion power by assuming the full line-average density exists uniformly throughout the full plasma volume. It is a model closure, not an experimentally universal constant.

The 20 MW/m² transient first-wall heat-flux value is a localized short-duration research-model event, not an ITER steady-state first-wall rating. ITER publishes about 2 MW/m² for normal heat-flux first-wall panels and 4.7 MW/m² for enhanced heat-flux panels in the actively cooled design context; ITER divertor targets are a separate component with much higher design heat flux.
