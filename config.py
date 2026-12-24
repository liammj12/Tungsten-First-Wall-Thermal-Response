from dataclasses import dataclass
from pathlib import Path

PROJECT_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = PROJECT_DIR / "tokamak_output"

@dataclass
class SimConfig:
    # ITER-inspired *reference* plasma inputs. Several remain reduced-order
    # closures; they are not an ITER discharge reconstruction.
    R0_m: float = 6.2
    a_m: float = 2.0
    elongation: float = 1.70
    B0_T: float = 5.3
    plasma_current_MA: float = 15.0
    plasma_volume_m3: float = 840.0
    plasma_temperature_keV: float = 10.0
    plasma_density_m3: float = 1.0e20
    fusion_fuel_fraction: float = 0.5
    fusion_profile_factor: float = 1.0  # uniform-profile integral; replace with profile integration when profiles exist
    alpha_heating_fraction: float = 0.20
    radiative_power_fraction: float = 0.25
    q_shape_factor: float = 1.50

    # Diagnostic guiding-centre-like particle ensemble; this is not normalized
    # to represent the complete plasma particle inventory or absolute wall flux.
    n_particles: int = 800
    dt_s: float = 2.0e-6
    n_steps: int = 2500
    random_seed: int = 20260826
    cross_field_diffusion_m2_s: float = 0.015
    turbulence_diffusion_m2_s: float = 0.0  # optional stochastic cross-field diffusivity; no default turbulence claim
    edge_loss_scale: float = 0.040
    # Event rates default to zero until sourced from a defined operating scenario.
    transient_rate_per_s: float = 0.0
    disruption_rate_per_s: float = 0.0

    # Local first-wall panel / representative 1-D material patch.
    # 2 and 4.7 MW/m2 are local design-load scenarios, not 600 m2 averages.
    first_wall_heat_flux_MW_m2: float = 2.0
    first_wall_transient_heat_flux_MW_m2: float = 20.0
    disruption_heat_flux_MW_m2: float | None = None  # deliberately unset: no localized disruption load profile
    transient_duration_s: float = 1.0e-3
    wall_patch_area_m2: float = 1.0
    reference_wall_area_m2: float = 600.0  # device-scale context only; never multiply local q to infer alpha power

    # 1-D homogeneous slab, not the actual W/Cu/CuCrZr multilayer panel.
    wall_thickness_m: float = 0.003
    wall_layers: int = 52
    wall_time_steps: int = 20000  # 400 s / 20,000 = 0.02 s base step; transients substep locally
    pulse_duration_s: float = 400.0
    coolant_temperature_C: float = 70.0
    coolant_h_W_m2K: float = 25000.0
    cooling_fraction: float = 0.60
    thermal_constraint_fraction: float = 0.50  # explicit reduced-order stress/strain closure
    thermal_failure_screen_C: float = 2200.0  # screening threshold only; not design allowable

    # Operational conversion used only for a conditional equivalent fatigue-life
    # calculation after CMB constants have been supplied and validated.
    pulses_per_year: float = 250.0
    auxiliary_heating_MW: float = 50.0
    accept_reduced_strain_proxy_for_fatigue: bool = False
    remaining_wall_thickness_fraction: float = 0.80

    # Experiment settings; 2 replicates is a development smoke-test, not statistics.
    sweep_replicates: int = 30
    sweep_n_particles: int = 300
    sweep_n_steps: int = 700
    sweep_thicknesses_mm: tuple = (3.0, 6.0, 9.0)
    sweep_cooling_percent: tuple = (40.0, 60.0, 80.0)
    experiment_notes: str = "Research v4 local first-wall patch case"

    def validate(self):
        if self.R0_m <= self.a_m or self.a_m <= 0:
            raise ValueError("Require R0_m > a_m > 0 for this tokamak geometry")
        if self.B0_T <= 0 or self.plasma_current_MA <= 0 or self.plasma_volume_m3 <= 0:
            raise ValueError("Magnetic field, plasma current and plasma volume must be positive")
        if not (0 < self.fusion_fuel_fraction <= 0.5):
            raise ValueError("fusion_fuel_fraction must be in (0, 0.5]; equal D/T fractions use 0.5")
        if not (0 <= self.radiative_power_fraction <= 1):
            raise ValueError("radiative_power_fraction must be between 0 and 1")
        if not (0 <= self.alpha_heating_fraction <= 1):
            raise ValueError("alpha_heating_fraction must be in [0,1]")
        if not (0 <= self.cooling_fraction <= 1):
            raise ValueError("cooling_fraction must be between 0 and 1")
        if not (0.0005 <= self.wall_thickness_m <= 0.050):
            raise ValueError("wall_thickness_m must be between 0.5 mm and 50 mm")
        if self.wall_layers < 6 or self.wall_time_steps < 100:
            raise ValueError("Use at least 6 wall layers and 100 thermal time steps")
        if self.pulse_duration_s <= 0 or self.transient_duration_s <= 0 or self.transient_duration_s > self.pulse_duration_s:
            raise ValueError("Transient duration must be positive and no longer than the heating pulse")
        if self.transient_rate_per_s < 0 or self.disruption_rate_per_s < 0:
            raise ValueError("Event rates cannot be negative")
        if self.cross_field_diffusion_m2_s < 0 or self.turbulence_diffusion_m2_s < 0:
            raise ValueError("Cross-field diffusion coefficients cannot be negative")
        if not (0.2 < self.plasma_temperature_keV < 100.0):
            raise ValueError("Bosch-Hale D-T reactivity requires 0.2 < plasma_temperature_keV < 100")
        if self.fusion_profile_factor <= 0:
            raise ValueError("fusion_profile_factor must be positive")
        if not (0 <= self.thermal_constraint_fraction <= 1):
            raise ValueError("thermal_constraint_fraction must be between 0 and 1")
        if self.coolant_h_W_m2K < 0:
            raise ValueError("coolant heat-transfer coefficient cannot be negative")
        if self.first_wall_heat_flux_MW_m2 < 0 or self.first_wall_transient_heat_flux_MW_m2 < 0:
            raise ValueError("Heat fluxes cannot be negative")
        if self.disruption_heat_flux_MW_m2 is not None and self.disruption_heat_flux_MW_m2 < 0:
            raise ValueError("Disruption heat flux cannot be negative")
        if self.wall_patch_area_m2 <= 0 or self.reference_wall_area_m2 <= 0:
            raise ValueError("Areas must be positive")
        if self.dt_s <= 0 or self.n_steps <= 10 or self.n_particles < 50:
            raise ValueError("Particle model requires positive dt, >10 steps and at least 50 particles")
        if self.pulses_per_year <= 0:
            raise ValueError("pulses_per_year must be positive")
        if not (0 < self.remaining_wall_thickness_fraction <= 1):
            raise ValueError("remaining_wall_thickness_fraction must be in (0, 1]")

def default_config() -> SimConfig:
    cfg = SimConfig()
    cfg.validate()
    return cfg
