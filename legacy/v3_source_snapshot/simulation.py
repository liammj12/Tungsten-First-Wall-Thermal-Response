from dataclasses import asdict
from datetime import datetime
from pathlib import Path
import json
import numpy as np

from plasma import simulate_plasma
from wall import WallModel


def run_material(cfg, material, seed_offset=0):
    cfg = type(cfg)(**asdict(cfg))
    cfg.random_seed += seed_offset
    rng = np.random.default_rng(cfg.random_seed)
    wall = WallModel(cfg, material, rng)

    plasma = simulate_plasma(cfg, rng, wall, material)
    wall_result = wall.run_thermal_cycle(
        plasma.mean_edge_heat_flux_MW_m2,
        max(plasma.peak_event_heat_flux_MW_m2, cfg.first_wall_transient_heat_flux_MW_m2),
        transient_events=plasma.transient_events,
        disruption_events=plasma.disruption_events,
    )

    fusion_energy_J = plasma.fusion_power_W * cfg.pulse_duration_s
    auxiliary_J = cfg.auxiliary_heating_MW * 1e6 * cfg.pulse_duration_s
    magnet_J = cfg.magnet_power_MW * 1e6 * cfg.pulse_duration_s
    bop_J = cfg.balance_of_plant_MW * 1e6 * cfg.pulse_duration_s
    input_J = auxiliary_J + magnet_J + bop_J
    thermal_output_J = fusion_energy_J * cfg.electrical_conversion_efficiency
    net_electric_J = thermal_output_J - magnet_J - bop_J
    gross_fusion_gain = fusion_energy_J / max(auxiliary_J, 1.0)
    system_efficiency = 100.0 * net_electric_J / max(input_J, 1.0)

    # Cost is an order-of-magnitude material/system model. It deliberately does not
    # claim a vendor quotation for reactor-grade PFC manufacturing.
    tungsten_mass_kg = material.density_kg_m3 * cfg.reference_wall_area_m2 * cfg.wall_thickness_m
    material_cost = tungsten_mass_kg * 300.0 * material.cost_multiplier
    fabrication = 2.5 * material_cost
    cooling_infrastructure = 15_000_000.0 * (0.5 + cfg.cooling_fraction)
    supporting_structure = 0.8 * material_cost
    wall_system_cost = material_cost + fabrication + cooling_infrastructure + supporting_structure

    r = {
        "material": material.short_name,
        "material_name": material.name,
        "wall_thickness_mm": cfg.wall_thickness_m * 1000.0,
        "cooling_percent": cfg.cooling_fraction * 100.0,
        "plasma_current_MA": cfg.plasma_current_MA,
        "toroidal_field_T": cfg.B0_T,
        "temperature_keV": cfg.plasma_temperature_keV,
        "density_m^-3": cfg.plasma_density_m3,
        "particle_count": cfg.n_particles,
        "seed": cfg.random_seed,
        "instability_events": plasma.instability_events,
        "major_instability_events": plasma.major_instability_events,
        "transient_events": plasma.transient_events,
        "disruption_events": plasma.disruption_events,
        "wall_hits": plasma.wall_hits,
        "particle_losses": plasma.particle_losses,
        "confinement_percent": plasma.confinement_fraction * 100.0,
        "edge_q": plasma.q_edge,
        "tau_E_IPB98_s": plasma.tau_E_IPB98_s,
        "H98_proxy": plasma.H98_proxy,
        "SOL_power_MW": plasma.SOL_power_MW,
        "kinetic_model_window_s": plasma.kinetic_model_window_s,
        "beta_proxy_percent": plasma.beta_proxy * 100.0,
        "fusion_power_MW": plasma.fusion_power_W / 1e6,
        "fusion_Q": gross_fusion_gain,
        "system_efficiency_percent": system_efficiency,
        "net_electric_output_MW": net_electric_J / cfg.pulse_duration_s / 1e6,
        "mean_wall_heat_flux_MW_m2": plasma.mean_edge_heat_flux_MW_m2,
        "peak_transient_heat_flux_MW_m2": plasma.peak_event_heat_flux_MW_m2,
        "peak_surface_temp_C": wall_result.peak_surface_temp_C,
        "mean_surface_temp_C": wall_result.mean_surface_temp_C,
        "peak_back_temp_C": wall_result.peak_back_temp_C,
        "peak_thermal_stress_MPa": wall_result.peak_thermal_stress_MPa,
        "fatigue_cycles_to_failure": wall_result.fatigue_cycles_to_failure,
        "fatigue_damage_per_modeled_pulse": wall_result.fatigue_damage,
        "estimated_wall_lifetime_years": wall_result.lifetime_years,
        "failure_mode": wall_result.failure_mode,
        "erosion_mm_per_modeled_pulse": wall_result.erosion_mm,
        "fatigue_strain_amplitude": wall_result.fatigue_strain_amplitude,
        "thermal_cycle_stress_range_MPa": wall_result.thermal_cycle_stress_range_MPa,
        "dpa_equivalent": wall_result.dpa,
        "recrystallized_fraction_percent": wall_result.recrystallized_fraction * 100.0,
        "tungsten_mass_kg": tungsten_mass_kg,
        "estimated_wall_system_cost_USD": wall_system_cost,
        "notes": cfg.experiment_notes,
    }
    return r, plasma, wall_result
