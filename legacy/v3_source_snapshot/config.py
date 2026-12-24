from dataclasses import dataclass, field
from pathlib import Path

# ITER Baseline-2024-inspired reference values.
# The 2024 ITER baseline changed the first-wall armour from Be to W and
# includes an initially inertially cooled wall before later actively cooled components.
PROJECT_DIR = Path(__file__).resolve().parent
OUTPUT_DIR = PROJECT_DIR / "tokamak_output"
LOG_CSV = OUTPUT_DIR / "manual_experiment_log.csv"
LOG_XLSX = OUTPUT_DIR / "manual_experiment_log.xlsx"

@dataclass
class SimConfig:
    # Tokamak geometry / plasma reference
    R0_m: float = 6.2
    a_m: float = 2.0
    elongation: float = 1.70
    B0_T: float = 5.3
    plasma_current_MA: float = 15.0
    plasma_volume_m3: float = 840.0
    plasma_temperature_keV: float = 10.0
    plasma_density_m3: float = 1.0e20
    ion_fraction: float = 0.5
    electron_fraction: float = 0.5
    fusion_fuel_fraction: float = 0.5  # equal D/T ion fraction for D-T fuel
    fusion_profile_factor: float = 0.075  # volume/temperature profile factor; prevents uniform-density overprediction
    alpha_heating_fraction: float = 0.20
    first_wall_heat_flux_MW_m2: float = 2.0
    first_wall_transient_heat_flux_MW_m2: float = 20.0
    transient_duration_s: float = 1.0e-3
    radiative_power_fraction: float = 0.25
    q_shape_factor: float = 1.50

    # Numerical population model
    n_particles: int = 800
    dt_s: float = 2.0e-6
    n_steps: int = 2500
    random_seed: int = 20260826

    # User-controlled first-wall inputs
    wall_thickness_m: float = 0.003
    cooling_fraction: float = 0.60

    # Stochastic plasma / edge transport controls
    cross_field_diffusion_m2_s: float = 0.015
    turbulence_level: float = 0.025
    edge_loss_scale: float = 0.040
    transient_rate_per_s: float = 0.0035
    transient_energy_multiplier: float = 6.0
    disruption_rate_per_s: float = 0.00015
    disruption_energy_multiplier: float = 25.0

    # Wall / heat-transfer controls
    coolant_temperature_C: float = 70.0
    coolant_h_W_m2K: float = 25000.0
    radiative_emissivity: float = 0.35
    reference_wall_area_m2: float = 600.0
    normal_heat_flux_MW_m2: float = 2.0
    divertor_heat_flux_MW_m2: float = 10.0

    # Operational accounting
    pulse_duration_s: float = 400.0  # seconds 
    pulses_per_year: float = 250.0
    electrical_conversion_efficiency: float = 0.40
    auxiliary_heating_MW: float = 50.0
    magnet_power_MW: float = 100.0
    balance_of_plant_MW: float = 20.0

    # Monte-Carlo / sweep behavior
    fatigue_reference_cycles: int = 100_000
    max_reported_lifetime_years: float = 10000000000000000000000000
    sweep_replicates: int = 2
    sweep_n_particles: int = 300
    sweep_n_steps: int = 700
    sweep_thicknesses_mm: tuple = (3.0, 6.0, 9.0)
    sweep_cooling_percent: tuple = (40.0, 60.0, 80.0)

    # Experimental metadata
    experiment_notes: str = "Manual research run"

    def validate(self):
        if not (0.0005 <= self.wall_thickness_m <= 0.050):
            raise ValueError("wall_thickness_m must be between 0.5 mm and 50 mm")
        if not (0.0 <= self.cooling_fraction <= 1.0):
            raise ValueError("cooling_fraction must be between 0 and 1")
        if self.n_particles < 50:
            raise ValueError("n_particles must be at least 50")
        if self.dt_s <= 0 or self.n_steps <= 10:
            raise ValueError("dt_s and n_steps must be positive")
        if self.plasma_current_MA <= 0 or self.B0_T <= 0:
            raise ValueError("B0_T and plasma_current_MA must be positive")


def default_config() -> SimConfig:
    cfg = SimConfig()
    cfg.validate()
    return cfg
