from dataclasses import asdict
import numpy as np

from plasma import simulate_plasma
from wall import WallModel


def run_material(cfg, material, seed_offset=0, wall_inputs=None):
    """Run one stochastic plasma diagnostic and one complete heat/cool wall cycle."""
    local_cfg = type(cfg)(**asdict(cfg))
    # The comparison runner passes the same seed for each material so every
    # candidate sees the same particle/event realization (common random numbers).
    local_cfg.random_seed += int(seed_offset)
    local_cfg.validate()
    rng = np.random.default_rng(local_cfg.random_seed)
    plasma = simulate_plasma(local_cfg, rng)
    wall_model = WallModel(local_cfg, material, rng)
    extra = wall_inputs or {}
    wall = wall_model.run_thermal_cycle(
        transient_events=plasma.transient_events,
        disruption_events=plasma.disruption_events,
        **extra,
    )

    fusion_MW = plasma.fusion_power_W/1e6
    alpha_MW = plasma.alpha_power_W/1e6
    result = {
        "material": material.short_name,
        "material_name": material.name,
        "material_data_status": material.material_data_status,
        "wall_thickness_mm": local_cfg.wall_thickness_m*1000.0,
        "cooling_percent": local_cfg.cooling_fraction*100.0,
        "prescribed_local_wall_heat_flux_MW_m2": local_cfg.first_wall_heat_flux_MW_m2,
        "wall_patch_area_m2": local_cfg.wall_patch_area_m2,
        "pulse_heating_duration_s": wall.simulated_heating_duration_s,
        "cooldown_duration_s": wall.simulated_cooldown_duration_s,
        "wall_model_total_time_s": wall.simulated_total_duration_s,
        "plasma_particle_model_window_s": plasma.kinetic_model_window_s,
        "particle_count_diagnostic_only": local_cfg.n_particles,
        "seed": local_cfg.random_seed,
        "edge_population_threshold_events_diagnostic": plasma.edge_population_threshold_events,
        "major_edge_population_threshold_events_diagnostic": plasma.major_edge_population_threshold_events,
        "transient_events": plasma.transient_events,
        "disruption_events": plasma.disruption_events,
        "wall_hits_diagnostic_only": plasma.wall_hits,
        "particle_losses_diagnostic_only": plasma.particle_losses,
        "diagnostic_particle_survival_fraction": plasma.diagnostic_particle_survival_fraction,
        "edge_safety_factor_proxy": plasma.edge_safety_factor_proxy,
        "tau_E_IPB98_proxy_s": plasma.tau_E_IPB98_s,
        "H98_proxy": plasma.H98_proxy,
        "H98_status": "NOT_COMPUTED: no simulated/observed energy confinement time is available for a valid H98 ratio",
        "SOL_power_proxy_MW": plasma.SOL_power_MW,
        "beta_proxy": plasma.beta_proxy,
        "fusion_power_MW": fusion_MW,
        "alpha_power_MW": alpha_MW,
        "alpha_after_radiation_MW": plasma.alpha_power_after_radiation_W/1e6,
        "plasma_Q_Pfusion_over_Paux": fusion_MW/max(local_cfg.auxiliary_heating_MW, 1e-30),
        "alpha_based_blanket_average_flux_MW_m2": plasma.alpha_based_blanket_average_flux_MW_m2,
        "local_patch_power_MW": plasma.local_patch_power_W/1e6,
        "600m2_uniform_panel_load_power_MW_diagnostic": plasma.blanket_area_equivalent_power_W/1e6,
        "600m2_uniform_load_exceeds_alpha_after_radiation": plasma.global_wall_load_exceeds_alpha_power,
        "mean_applied_wall_heat_flux_MW_m2": wall.mean_applied_heat_flux_MW_m2,
        "peak_applied_wall_heat_flux_MW_m2": wall.peak_applied_heat_flux_MW_m2,
        "peak_surface_temp_C": wall.peak_surface_temp_C,
        "mean_surface_temp_C": wall.mean_surface_temp_C,
        "peak_back_temp_C": wall.peak_back_temp_C,
        "peak_thermal_stress_proxy_MPa": wall.peak_thermal_stress_proxy_MPa,
        "thermal_stress_range_proxy_MPa": wall.thermal_stress_range_proxy_MPa,
        "thermal_strain_amplitude_proxy": wall.thermal_strain_amplitude_proxy,
        "total_strain_amplitude_proxy_elastic_only": wall.total_strain_amplitude_proxy,
        "equivalent_thermal_cycles_to_failure": wall.equivalent_thermal_cycles_to_failure,
        "fatigue_damage_per_heat_cool_cycle": wall.fatigue_damage_per_heat_cool_cycle,
        "rainflow_cycles_counted_equivalent": wall.rainflow_cycles_counted,
        "rainflow_ranges_counted": wall.rainflow_ranges_counted,
        "fatigue_status": wall.fatigue_status,
        "erosion_m_per_pulse": wall.erosion_m_per_pulse,
        "erosion_status": wall.erosion_status,
        "dpa_per_pulse": wall.dpa_per_pulse,
        "dpa_status": wall.dpa_status,
        "recrystallized_fraction": wall.recrystallized_fraction,
        "recrystallization_status": wall.recrystallization_status,
        "estimated_wall_lifetime_years": wall.lifetime_years,
        "lifetime_status": wall.lifetime_status,
        "temperature_limit_screen_fail": wall.temperature_limit_screen_fail,
        "wall_input_energy_J_local_patch": wall.input_energy_J,
        "wall_cooling_removed_J_local_patch": wall.cooling_removed_J,
        "wall_stored_energy_change_J_local_patch": wall.stored_energy_change_J,
        "wall_energy_balance_residual_J_local_patch": wall.energy_balance_residual_J,
        "wall_energy_balance_relative_error": wall.energy_balance_relative_error,
        "thermal_property_range_ok": wall.thermal_property_range_ok,
        "notes": local_cfg.experiment_notes,
    }
    return result, plasma, wall
