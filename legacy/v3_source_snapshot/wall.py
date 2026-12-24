from dataclasses import dataclass
from math import exp, log
import numpy as np

SIGMA = 5.670374419e-8

@dataclass
class WallResult:
    peak_surface_temp_C: float
    mean_surface_temp_C: float
    peak_back_temp_C: float
    peak_thermal_stress_MPa: float
    fatigue_cycles_to_failure: float
    fatigue_damage: float
    erosion_mm: float
    fatigue_strain_amplitude: float
    thermal_cycle_stress_range_MPa: float
    dpa: float
    recrystallized_fraction: float
    lifetime_years: float
    fatigue_fail: bool
    erosion_fail: bool
    temperature_limit_fail: bool
    failure_mode: str
    total_wall_energy_J: float
    cooling_removed_J: float

class WallModel:
    def __init__(self, cfg, material, rng):
        self.cfg = cfg
        self.material = material
        self.rng = rng
        self.thickness_m = cfg.wall_thickness_m
        self.n_layers = int(np.clip(round(self.thickness_m / 0.00025), 6, 40))
        self.dx = self.thickness_m / self.n_layers
        self.T = np.full(self.n_layers, cfg.coolant_temperature_C + 120.0, dtype=float)
        self.t_peak = self.T.copy()
        self.damage_fatigue = 0.0
        self.erosion_m = 0.0
        self.dpa = 0.0
        self.recrystallized_fraction = 0.0
        self.total_energy_J = 0.0
        self.cooling_energy_J = 0.0
        self.max_stress_MPa = 0.0
        self.heat_events = []

        # Material and coolant geometry use a representative blanket area.
        self.area = cfg.reference_wall_area_m2
        self.coolant_temp_C = cfg.coolant_temperature_C

    def _surface_heating(self, heat_flux_MW_m2, duration_s):
        q = max(0.0, heat_flux_MW_m2) * 1e6
        self.heat_events.append((q, duration_s))
        energy = q * self.area * duration_s
        self.total_energy_J += energy
        return q

    def record_particle_hits(self, deposited_energies_J, equivalent_duration_s):
        if len(deposited_energies_J) == 0:
            return
        E = float(np.sum(deposited_energies_J))
        q = E / max(self.area * max(equivalent_duration_s, 1e-9), 1e-9)
        self._surface_heating(q / 1e6, equivalent_duration_s)

    def record_transient_heat_flux(self, heat_flux_MW_m2, duration_s, multiplier):
        self._surface_heating(heat_flux_MW_m2 * max(multiplier, 1.0), max(duration_s, 1e-5))

    def run_thermal_cycle(self, plasma_mean_heat_flux_MW_m2, plasma_peak_flux_MW_m2, transient_events=0, disruption_events=0):
        # The simulation resolves the thermal response within one representative
        # pulse, then applies fatigue damage ONCE per pulse. This avoids the major
        # numerical error of counting every thermal time-step as an independent
        # fatigue cycle.
        dt_step = self.cfg.pulse_duration_s / self.cfg.n_steps
        min_stress = float("inf")
        max_stress = 0.0
        max_surface_T = self.coolant_temp_C
        

        for step in range(self.cfg.n_steps):
            phase = step / max(self.cfg.n_steps - 1, 1)
            pulse_shape = 0.55 + 0.45 * np.sin(np.pi * phase)**2
            stochastic = max(0.05, self.rng.normal(1.0, 0.06))
            q_MW_m2 = plasma_mean_heat_flux_MW_m2 * pulse_shape * stochastic
            if self.rng.random() < self.cfg.transient_rate_per_s * dt_step:
                q_MW_m2 = max(q_MW_m2, plasma_peak_flux_MW_m2)
            q = q_MW_m2 * 1e6
            k = self.material.conductivity(float(self.T.mean()), self.dpa)

            alpha = k / (self.material.density_kg_m3 * self.material.cp_J_kgK)
            stable_dt = 0.35 * self.dx * self.dx / max(alpha, 1e-15)
            requested_dt = dt_step / self.cfg.n_steps
            substeps = max(1, int(np.ceil(requested_dt / max(stable_dt, 1e-9))))
            sub_dt = requested_dt / substeps
            for _ in range(substeps):
                Told = self.T.copy()
                self.T[0] = Told[0] + sub_dt/(self.material.density_kg_m3*self.material.cp_J_kgK) * (
                    q/self.dx + k*(Told[1]-Told[0])/self.dx**2
                )
                if self.n_layers > 2:
                    self.T[1:-1] = Told[1:-1] + alpha*sub_dt*(Told[2:]-2*Told[1:-1]+Told[:-2])/self.dx**2
                h_eff = self.cfg.coolant_h_W_m2K * (0.20 + 0.80*self.cfg.cooling_fraction)
                self.T[-1] = Told[-1] + sub_dt/(self.material.density_kg_m3*self.material.cp_J_kgK) * (
                    k*(Told[-2]-Told[-1])/self.dx**2
                    - h_eff*(Told[-1]-self.coolant_temp_C)/self.dx
                )
                self.T = np.maximum(self.T, self.coolant_temp_C)

            self.t_peak = np.maximum(self.t_peak, self.T)
            T_surface = float(self.T[0])
            T_back = float(self.T[-1])
            max_surface_T = max(max_surface_T, T_surface)
            dT = max(0.0, T_surface - T_back)
            alpha_T = self.material.thermal_expansion_1K
            E_GPa = self.material.youngs_modulus_GPa
            stress_MPa = E_GPa * 1000.0 * alpha_T * dT / max(1.0 - self.material.poisson, 0.1)
            strength = self.material.yield_strength(T_surface, self.recrystallized_fraction)
            stress_MPa = min(stress_MPa, 3.0*strength)
            min_stress = min(min_stress, stress_MPa)
            max_stress = max(max_stress, stress_MPa)
            self.max_stress_MPa = max(self.max_stress_MPa, stress_MPa)

            # Recrystallization / irradiation state evolves over the representative pulse.
            rec_rate = self.material.recrystallization_rate_per_s(T_surface)
            self.recrystallized_fraction = min(1.0, self.recrystallized_fraction + rec_rate * requested_dt)
            dpa_rate_year = 2.0 * (1.0 + 0.5*(plasma_peak_flux_MW_m2/max(self.cfg.normal_heat_flux_MW_m2, 0.1)))
            self.dpa += dpa_rate_year * requested_dt / (365.25*24*3600)

            erosion_rate_m_s = 2.0e-12 * self.material.erosion_yield_factor * (q_MW_m2/1e6) ** 1.2
            self.erosion_m += erosion_rate_m_s * requested_dt

            h_eff = self.cfg.coolant_h_W_m2K * (0.20 + 0.80*self.cfg.cooling_fraction)
            cool_power = h_eff * self.area * max(0.0, self.T[-1]-self.coolant_temp_C)
            self.cooling_energy_J += cool_power * requested_dt

        # One thermal loading cycle per operational pulse. The Manson-Coffin law
        # uses the plastic strain amplitude; the elastic range is used here as a
        # reduced-order proxy when detailed constitutive data are unavailable.
        cycle_stress_range = max(0.0, max_stress - min_stress)
        E_GPa = self.material.youngs_modulus_GPa
        elastic_range = cycle_stress_range / max(E_GPa*1000.0, 1.0)
        yield_at_peak = self.material.yield_strength(max_surface_T, self.recrystallized_fraction)
        plastic_range = max(0.0, (max_stress - yield_at_peak) / max(E_GPa*1000.0, 1.0))
        strain_amplitude = max(1e-8, 0.5*(elastic_range + plastic_range))

        eps_f = self.material.fatigue_eps_f
        b = self.material.fatigue_b
        fatigue_cycles = 0.5 * (strain_amplitude/eps_f) ** (1.0/b)
        fatigue_cycles = float(np.clip(fatigue_cycles, 1.0, 1e10))
        self.damage_fatigue = 1.0 / fatigue_cycles

        # Localized millisecond-scale thermal shocks are evaluated separately using
        # a semi-infinite conduction approximation. This captures the sharp thermal
        # gradient that a coarse 400 s pulse grid cannot resolve. Each transient is
        # counted as one additional fatigue cycle for Miner accumulation.
        shock_duration = self.cfg.transient_duration_s
        k_peak = self.material.conductivity(max_surface_T, self.dpa)
        alpha_peak = k_peak / (self.material.density_kg_m3*self.material.cp_J_kgK)
        shock_delta_T = (2.0 * plasma_peak_flux_MW_m2 * 1e6 * np.sqrt(alpha_peak*shock_duration)
                         / max(k_peak*np.sqrt(np.pi), 1e-12))
        shock_stress = self.material.youngs_modulus_GPa*1000.0 * self.material.thermal_expansion_1K * shock_delta_T / max(1.0-self.material.poisson, 0.1)
        shock_stress = min(shock_stress, 3.0*self.material.yield_strength(max_surface_T, self.recrystallized_fraction))
        shock_strain = max(1e-8, shock_stress/(self.material.youngs_modulus_GPa*1000.0))
        shock_Nf = 0.5*(shock_strain/max(self.material.fatigue_eps_f,1e-12))**(1.0/self.material.fatigue_b)
        shock_Nf = float(np.clip(shock_Nf, 1.0, 1e10))
        shock_damage = transient_events/max(shock_Nf,1.0) + disruption_events/max(0.1*shock_Nf,1.0)
        self.damage_fatigue += shock_damage
        self.max_stress_MPa = max(self.max_stress_MPa, shock_stress)

        # Convert representative-pulse damage to equivalent operational pulse life.
        # The accumulated fatigue damage during this representative pulse is scaled
        # to a full operational campaign by the user's pulse frequency.
        fatigue_cycles = 1.0 / max(self.damage_fatigue, 1e-18)
        fatigue_life_years = fatigue_cycles / max(self.cfg.pulses_per_year, 1.0)
        fatigue_life_years = min(self.cfg.max_reported_lifetime_years, fatigue_life_years)

        erosion_mm = self.erosion_m * 1000.0
        available_thickness_m = self.thickness_m * 0.8
        erosion_life_years = (available_thickness_m / max(self.erosion_m, 1e-15)) / max(self.cfg.pulses_per_year, 1.0)
        erosion_life_years = min(self.cfg.max_reported_lifetime_years, erosion_life_years)

        temp_limit_C = 2200.0
        thermal_fail = float(self.T.max()) >= temp_limit_C
        fatigue_fail = fatigue_life_years <= 1.0
        erosion_fail = erosion_life_years <= 1.0

        candidates = {
            "fatigue": fatigue_life_years,
            "erosion": erosion_life_years,
            "thermal_limit": 0.5 if thermal_fail else self.cfg.max_reported_lifetime_years,
            "irradiation/microstructure": max(0.5, self.cfg.max_reported_lifetime_years*(1.0-self.recrystallized_fraction*0.8)),
        }
        life = min(candidates.values())
        failure_mode = min(candidates, key=candidates.get)

        return WallResult(
            peak_surface_temp_C=float(self.T.max()),
            mean_surface_temp_C=float(np.mean(self.t_peak)),
            peak_back_temp_C=float(self.t_peak[-1]),
            peak_thermal_stress_MPa=float(self.max_stress_MPa),
            fatigue_cycles_to_failure=fatigue_cycles,
            fatigue_damage=float(self.damage_fatigue),
            erosion_mm=erosion_mm,
            fatigue_strain_amplitude=float(strain_amplitude),
            thermal_cycle_stress_range_MPa=float(cycle_stress_range),
            dpa=float(self.dpa),
            recrystallized_fraction=float(self.recrystallized_fraction),
            lifetime_years=float(life),
            fatigue_fail=fatigue_fail,
            erosion_fail=erosion_fail,
            temperature_limit_fail=thermal_fail,
            failure_mode=failure_mode,
            total_wall_energy_J=float(self.total_energy_J),
            cooling_removed_J=float(self.cooling_energy_J),
        )
