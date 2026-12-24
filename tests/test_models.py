import math
import unittest
import numpy as np

from config import default_config
from materials import CMBParameters, MATERIALS, JMAKPoint
from physics_models import (
    AVOGADRO, JMAKTracker, coffin_manson_basquin_life_cycles,
    dpa_rate_per_s, rainflow_counting_ranges, sputtering_erosion_rate_m_s,
)
from simulation import run_material
from wall import WallModel
from plasma import dt_reactivity_dt_m3_s, reflect_minor_radius_at_axis


class ConstitutiveModelTests(unittest.TestCase):
    def test_bosch_hale_dt_reactivity_reference_point(self):
        # Bosch-Hale tabulation gives 1.136e-22 m^3/s at 10 keV.
        self.assertAlmostEqual(dt_reactivity_dt_m3_s(10.0), 1.136e-22, delta=1.0e-25)

    def test_bosch_hale_rejects_out_of_range_temperature(self):
        with self.assertRaises(ValueError):
            dt_reactivity_dt_m3_s(100.0)

    def test_axis_reflection_preserves_radius_and_poloidal_geometry(self):
        radius, theta = reflect_minor_radius_at_axis([-0.25, 0.40], [0.0, 1.0])
        self.assertAlmostEqual(radius[0], 0.25)
        self.assertAlmostEqual(theta[0], math.pi)
        self.assertAlmostEqual(radius[1], 0.40)
        self.assertAlmostEqual(theta[1], 1.0)

    def test_full_cmb_solver_round_trip(self):
        params = CMBParameters(sigma_f_prime_MPa=800.0, b=-0.10,
                               epsilon_f_prime=0.5, c=-0.50)
        E = 400000.0
        cycles = 1000.0
        reversals = 2.0*cycles
        eps = (params.sigma_f_prime_MPa/E)*reversals**params.b + params.epsilon_f_prime*reversals**params.c
        found = coffin_manson_basquin_life_cycles(eps, E, params)
        self.assertAlmostEqual(found, cycles, delta=cycles*1e-7)

    def test_cmb_missing_coefficients_returns_none(self):
        self.assertIsNone(coffin_manson_basquin_life_cycles(1e-3, 400000, CMBParameters()))

    def test_rainflow_simple_full_cycle(self):
        cycles = rainflow_counting_ranges([0.0, 1.0, 0.0])
        self.assertAlmostEqual(sum(count for _, count in cycles), 1.0)
        self.assertAlmostEqual(sum(rng*count for rng, count in cycles), 1.0)

    def test_rainflow_ignores_subtolerance_steady_plateau_jitter(self):
        history = [0.0, 1e-4, 2e-4, 3e-4,
                   3e-4 + 2e-14, 3e-4 - 1e-14, 3e-4 + 1e-14,
                   3e-4, 2e-4, 1e-4, 0.0]
        cycles = rainflow_counting_ranges(history, reversal_tolerance=1e-12)
        self.assertAlmostEqual(sum(count for _, count in cycles), 1.0)
        self.assertAlmostEqual(sum(rng*count for rng, count in cycles), 3e-4, delta=1e-12)

    def test_jmak_constant_temperature_reference(self):
        point = JMAKPoint(1350.0, 1.95e-4, 1.4, 1.2e-6)
        tracker = JMAKTracker((point,))
        tracker.update(1350.0, 100.0)
        expected = 1.0-math.exp(-1.95e-4*(100.0-1.2e-6)**1.4)
        self.assertAlmostEqual(tracker.fraction, expected, places=10)

    def test_jmak_does_not_extrapolate_below_data_range(self):
        tracker = JMAKTracker((JMAKPoint(1200.0,1e-5,1.4,500),))
        self.assertIsNone(tracker.update(900.0, 400.0))
        self.assertFalse(tracker.has_valid_data)

    def test_dpa_units_and_rate(self):
        rate = dpa_rate_per_s([1e18, 2e18], [1e-27, 3e-27])
        self.assertAlmostEqual(rate, 7e-9)

    def test_sputtering_recession_formula(self):
        q = 1e6
        energy_eV = 100.0
        yield_atoms = 1e-2
        molar_mass = 0.18384
        density = 19250.0
        rate = sputtering_erosion_rate_m_s(q, energy_eV, yield_atoms, molar_mass, density)
        expected = yield_atoms*(q/(energy_eV*1.602176634e-19))*molar_mass/(density*AVOGADRO)
        self.assertAlmostEqual(rate, expected, delta=expected*1e-12)


class IntegratedModelTests(unittest.TestCase):
    def test_wall_advances_full_400_second_heat_and_cool_windows(self):
        cfg = default_config()
        cfg.n_particles = 50
        cfg.n_steps = 20
        cfg.wall_time_steps = 1000
        cfg.first_wall_heat_flux_MW_m2 = 2.0
        cfg.transient_rate_per_s = 0.0
        cfg.disruption_rate_per_s = 0.0
        cfg.validate()
        row, plasma, wall = run_material(cfg, MATERIALS[0])
        self.assertAlmostEqual(wall.simulated_heating_duration_s, 400.0)
        self.assertAlmostEqual(wall.simulated_cooldown_duration_s, 400.0)
        self.assertAlmostEqual(wall.simulated_total_duration_s, 800.0)
        self.assertAlmostEqual(row["mean_applied_wall_heat_flux_MW_m2"], 2.0, places=10)
        self.assertLess(wall.energy_balance_relative_error, 1e-4)
        self.assertIsNone(wall.equivalent_thermal_cycles_to_failure)
        self.assertIsNone(wall.dpa_per_pulse)
        self.assertIsNone(wall.erosion_m_per_pulse)
        self.assertIsNone(wall.lifetime_years)

    def test_transient_is_locally_resolved_and_captured_in_peak_outputs(self):
        cfg = default_config()
        cfg.wall_layers = 6
        cfg.wall_time_steps = 100
        cfg.validate()
        model = WallModel(cfg, MATERIALS[0], np.random.default_rng(17))
        wall = model.run_thermal_cycle(transient_events=1)
        self.assertAlmostEqual(wall.simulated_heating_duration_s, 400.0)
        self.assertAlmostEqual(wall.simulated_total_duration_s, 800.0)
        self.assertAlmostEqual(wall.peak_applied_heat_flux_MW_m2, 20.0)
        self.assertGreater(wall.mean_applied_heat_flux_MW_m2, 2.0)
        self.assertGreater(wall.peak_surface_temp_C, 241.0)
        self.assertLess(wall.energy_balance_relative_error, 1e-4)

    def test_material_comparison_uses_same_stochastic_seed(self):
        cfg = default_config()
        cfg.n_particles = 50
        cfg.n_steps = 20
        cfg.wall_time_steps = 300
        cfg.validate()
        results = [run_material(cfg, m)[0] for m in MATERIALS]
        for key in ("transient_events", "disruption_events", "mean_applied_wall_heat_flux_MW_m2"):
            self.assertEqual(results[0][key], results[1][key])
            self.assertEqual(results[1][key], results[2][key])
        # Candidate alloys have no unsupported material-property premium in this version.
        for key in ("peak_surface_temp_C", "peak_thermal_stress_proxy_MPa"):
            self.assertAlmostEqual(results[0][key], results[1][key], places=7)
            self.assertAlmostEqual(results[1][key], results[2][key], places=7)


if __name__ == "__main__":
    unittest.main(verbosity=2)
