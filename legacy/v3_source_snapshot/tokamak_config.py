"""
TOKAMAK RESEARCH SIMULATION - CONFIGURATION

This file contains ALL user-facing controls.
The manual experiment and parameter sweeps are intentionally separate.
Changing sweep values never changes the manual experiment.

This is a reduced-order research/educational simulation, not a reactor
engineering, safety, materials qualification, or power-plant design code.
"""

from dataclasses import dataclass, asdict
from typing import Dict, List


# -----------------------------
# Baseline: ITER-like reference
# -----------------------------
ITER_LIKE_MAJOR_RADIUS_M = 6.2
ITER_LIKE_MINOR_RADIUS_M = 2.0
ITER_LIKE_TOROIDAL_FIELD_T = 5.3
ITER_LIKE_PLASMA_CURRENT_A = 15e6
ITER_LIKE_DENSITY_M3 = 1.0e20
ITER_LIKE_PLASMA_VOLUME_M3 = 840.0
ITER_LIKE_REFERENCE_HEATING_W = 50e6


@dataclass
class SimConfig:
    # Geometry
    major_radius_m: float = ITER_LIKE_MAJOR_RADIUS_M
    minor_radius_m: float = ITER_LIKE_MINOR_RADIUS_M
    wall_offset_m: float = 0.005
    first_wall_area_m2: float = 600.0
    poloidal_shape_kappa: float = 1.7

    # Magnetic / plasma controls
    toroidal_field_t: float = ITER_LIKE_TOROIDAL_FIELD_T
    plasma_current_a: float = ITER_LIKE_PLASMA_CURRENT_A
    plasma_temperature_kev: float = 10.0
    electron_temperature_kev: float = 10.0
    density_m3: float = ITER_LIKE_DENSITY_M3
    ionization_fraction: float = 1.0
    impurity_fraction: float = 0.003

    # Particle simulation
    particle_count: int = 1000
    simulation_time_s: float = 1.0e-5
    timestep_s: float = 1.0e-8
    particles_temperature_fraction: float = 1.0
    collision_model_strength: float = 1.0
    stochastic_field_noise: float = 0.0015
    stochastic_velocity_kick: float = 0.003
    cross_field_diffusion_m2s: float = 30.0
    initial_random_seed: int = 20260823

    # Wall / cooling - MANUAL TEST CASE
    wall_thickness_m: float = 0.003
    cooling_fraction: float = 0.65
    coolant_inlet_temperature_k: float = 343.15  # 70 C, ITER-like reference
    wall_initial_temperature_k: float = 500.0
    wall_surface_emissivity: float = 0.32

    # Fusion / energy model
    dt_bulk_s: float = 1.0e-3
    thermal_to_electric_efficiency: float = 0.40
    fusion_power_coupling_efficiency: float = 0.95
    heating_power_w: float = ITER_LIKE_REFERENCE_HEATING_W
    magnet_power_w: float = 8.0e6
    auxiliary_power_w: float = 5.0e6
    cooling_baseline_power_w: float = 2.0e6
    cooling_max_power_w: float = 25.0e6

    # Materials: tungsten first-wall properties
    tungsten_density_kg_m3: float = 19250.0
    tungsten_specific_heat_j_kgk: float = 134.0
    tungsten_conductivity_w_mk: float = 120.0
    tungsten_emissivity: float = 0.32
    stefan_boltzmann_w_m2k4: float = 5.670374419e-8

    # Simplified damage model
    wall_damage_reference_temp_k: float = 1200.0
    wall_damage_temperature_scale_k: float = 400.0
    wall_damage_reference_life_years: float = 20.0
    wall_failure_damage: float = 1.0

    # Cost model - intentionally transparent proxies, not procurement quotes
    tungsten_material_cost_usd_kg: float = 300.0
    tungsten_fabrication_multiplier: float = 6.0
    wall_support_cost_usd_m2: float = 8500.0
    cooling_system_cost_usd_per_mw: float = 3.0e6
    installation_factor: float = 0.35

    # Output / plotting
    output_directory: str = "tokamak_output"
    save_plots: bool = True
    save_particle_sample: bool = True


# -----------------------------
# MANUAL EXPERIMENT CONTROLS
# -----------------------------
# Change THESE when you want to test a specific wall/cooling combination.
MANUAL = SimConfig(
    wall_thickness_m=0.004,     # Example manual test: 3 mm
    cooling_fraction=0.60,      # 0.00 to 1.00 of configured maximum cooling
    initial_random_seed=20260824,
)


# -----------------------------
# PARAMETER SWEEP CONTROLS
# -----------------------------
# These are completely independent from MANUAL.
ENABLE_SWEEP = True
SWEEP_WALL_THICKNESSES_M: List[float] = [0.003, 0.004, 0.006, 0.008, 0.010]
SWEEP_COOLING_FRACTIONS: List[float] = [0.30, 0.50, 0.70, 1.00]
SWEEP_REPLICATES_PER_POINT = 2
SWEEP_SEED_OFFSET = 100000
# Sweep runs are deliberately smaller so the full experiment remains interactive.
SWEEP_PARTICLE_COUNT = 250
SWEEP_SIMULATION_TIME_S = 2.5e-6
SWEEP_TIMESTEP_S = 1.0e-8


# -----------------------------
# Derived / export helpers
# -----------------------------
def validate_config(cfg: SimConfig) -> None:
    if not (0.001 <= cfg.wall_thickness_m <= 0.10):
        raise ValueError("wall_thickness_m should be between 1 mm and 100 mm.")
    if not (0.0 <= cfg.cooling_fraction <= 1.0):
        raise ValueError("cooling_fraction must be between 0 and 1.")
    if cfg.particle_count < 100:
        raise ValueError("particle_count should be at least 100.")
    if cfg.timestep_s <= 0 or cfg.simulation_time_s <= 0:
        raise ValueError("Simulation time and timestep must be positive.")
    if cfg.minor_radius_m <= 0 or cfg.major_radius_m <= cfg.minor_radius_m:
        raise ValueError("Tokamak radii are invalid.")
    if cfg.density_m3 <= 0 or cfg.plasma_temperature_kev <= 0:
        raise ValueError("Density and plasma temperature must be positive.")


def config_to_dict(cfg: SimConfig) -> Dict:
    return asdict(cfg)
