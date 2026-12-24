"""
TOKAMAK RESEARCH SIMULATION - PHYSICS ENGINE

Reduced-order model containing:
- toroidal + plasma-current-generated poloidal magnetic fields
- relativistic-safe (non-relativistic here, with speed limiting) Lorentz dynamics
- stochastic particle collisions / velocity-space diffusion
- stochastic magnetic perturbations
- particle-wall interactions
- bulk DT fusion-rate estimate using a tabulated thermal reactivity curve
- tungsten first-wall thermal model
- cooling load model
- cumulative wall damage / equivalent-life estimate
- transparent cost model

The model is intentionally designed for experimentation and presentation,
not for reactor design or safety qualification.
"""

from __future__ import annotations

import math
from dataclasses import dataclass, asdict
from typing import Dict, Tuple, List

import numpy as np

MU0 = 4.0 * math.pi * 1.0e-7
E_CHARGE = 1.602176634e-19
M_DEUTERON = 3.3435837724e-27
M_TRITON = 5.0073567446e-27
K_B = 1.380649e-23
E_FUSION_J = 17.6e6 * E_CHARGE
E_ALPHA_J = 3.5e6 * E_CHARGE
M_ALPH = 6.644657230e-27


# Approximate DT reactivity values based on standard fusion reactivity curves.
# Values are order-of-magnitude reference points and are interpolated in log-space.
DT_T_KEV = np.array([1, 2, 3, 5, 7, 10, 12, 15, 20, 30, 40, 60, 80, 100], dtype=float)
#Should peak around 10-20 KEV
DT_REACTIVITY_M3S = np.array([
    1.0e-25, 1.0e-24, 5.0e-24, 1.0e-23, 4.0e-23, 1.0e-22,
    1.4e-22, 1.8e-22, 2.5e-22, 3.0e-22, 3.2e-22,
    3.0e-22, 2.6e-22, 2.3e-22, 1.0e-22, 9.5e-21, 8.5e-21, 7.5e-21, 4.5e-21, 2.5e-21, 1.0e-21
])
#Should peak around 1.0e-22 - 1.0e-21 M3s

def dt_reactivity_m3s(temperature_kev: float) -> float:
    """Log-interpolated approximate Maxwellian-averaged DT reactivity."""
    t = max(float(temperature_kev), DT_T_KEV[0])
    t = min(t, DT_T_KEV[-1])
    return float(np.exp(np.interp(np.log(t), np.log(DT_T_KEV), np.log(DT_REACTIVITY_M3S))))


def unit_vector(v: np.ndarray) -> np.ndarray:
    n = np.linalg.norm(v, axis=-1, keepdims=True)
    return v / np.maximum(n, 1e-30)


class TokamakField:
    def __init__(self, cfg):
        self.R0 = cfg.major_radius_m
        self.a = cfg.minor_radius_m
        self.B0 = cfg.toroidal_field_t
        self.Ip = cfg.plasma_current_a
        self.kappa = cfg.poloidal_shape_kappa
        self.noise = cfg.stochastic_field_noise
        self.rng = np.random.default_rng(cfg.initial_random_seed + 17)

    
def components(self, xyz: np.ndarray, noisy: bool = True) -> np.ndarray:
    """Return B(x,y,z) in Tesla using an ITER-like toroidal field + plasma-current poloidal field."""
    x, y, z = xyz[:, 0], xyz[:, 1], xyz[:, 2]

    # Actual cylindrical radius; no artificial minimum.
    R = np.hypot(x, y)

    # The toroidal field is singular at R = 0.
    # Do not silently substitute an artificial radius.
    if np.any(R == 0):
        raise ValueError(
            "Toroidal magnetic field is undefined at R = 0."
        )

    phi_cos = x / R
    phi_sin = y / R

    # Toroidal field approximately scales as R0/R.
    Bphi = self.B0 * self.R0 / R
    e_phi = np.column_stack((-phi_sin, phi_cos, np.zeros_like(R)))
    B_tor = Bphi[:, None] * e_phi

    # Local minor-radius coordinates.
    dR = R - self.R0
    rho = np.sqrt(dR * dR + (z / max(self.kappa, 1e-6)) ** 2)
    rho_safe = np.maximum(rho, 1e-5)

    # Linear-inside / 1/r-outside approximation to the poloidal field.
    Bp_edge = MU0 * self.Ip / (2.0 * math.pi * self.a)
    Bp = np.where(
        rho <= self.a,
        Bp_edge * rho / self.a,
        Bp_edge * self.a / rho_safe
    )

    # e_theta in the R-Z cross-section.
    e_R = np.column_stack((phi_cos, phi_sin, np.zeros_like(R)))
    e_Z = np.column_stack((np.zeros_like(R), np.zeros_like(R), np.ones_like(R)))

    theta_R = -(z / max(self.kappa, 1e-6)) / rho_safe
    theta_Z = dR / rho_safe

    e_theta = theta_R[:, None] * e_R + theta_Z[:, None] * e_Z
    B_pol = Bp[:, None] * e_theta

    B = B_tor + B_pol

    if noisy and self.noise > 0:
        perturb = self.rng.normal(0.0, self.noise, size=B.shape)
        B = B * (1.0 + perturb)

    return B


@dataclass
class ParticleState:
    xyz: np.ndarray
    velocity: np.ndarray
    energy_j: np.ndarray
    alive: np.ndarray
    wall_hit_count: np.ndarray


class ParticleSimulator:
    def __init__(self, cfg, field: TokamakField):
        self.cfg = cfg
        self.field = field
        self.rng = np.random.default_rng(cfg.initial_random_seed)
        self.q = E_CHARGE
        self.m = M_DEUTERON
        self.boundary_minor = cfg.minor_radius_m + cfg.wall_offset_m

    def initial_state(self) -> ParticleState:
        n = self.cfg.particle_count
        # Quasi-uniform sampling in the cross-section, then mapped toroidally.
        u = self.rng.random(n)
        rho = self.cfg.minor_radius_m * np.sqrt(u) * 0.995
        theta = self.rng.random(n) * 2.0 * np.pi
        phi = self.rng.random(n) * 2.0 * np.pi

        R = self.cfg.major_radius_m + rho * np.cos(theta)
        z = rho * np.sin(theta) * self.cfg.poloidal_shape_kappa
        x = R * np.cos(phi)
        y = R * np.sin(phi)
        xyz = np.column_stack((x, y, z))

        # Maxwellian-like 3D velocity distribution for deuterons.
        # 1D thermal standard deviation: sqrt(kT/m), with T converted from keV.
        thermal_j = self.cfg.plasma_temperature_kev * 1e3 * E_CHARGE
        sigma = math.sqrt(thermal_j / self.m) * math.sqrt(self.cfg.particles_temperature_fraction)
        velocity = self.rng.normal(0.0, sigma, size=(n, 3))

        #Add toroidal bulk velocity with plasma rotation 
        R = np.hypot(x,y)

        if np.any(R==0):
            raise ValueError(
                "Toroidal rotation direction is undefined at R=0"
            )
        phi_hat = np.column_stack((-y/R, x/R, np.zeros(n)))

        rotation_speed = min(
            0.08 * 299792458.0,
            0.02 * self.cfg.plasma_current_a / 1e7 * 2997924.58
        )

        velocity += phi_hat * rotation_speed

        speed = np.linalg.norm(velocity, axis=1)
        max_speed = 0.12 * 299792458.0
        velocity *= np.minimum(1.0, max_speed / np.maximum(speed, 1e-30))[:, None]
        energy = 0.5 * self.m * np.sum(velocity * velocity, axis=1)
        return ParticleState(xyz, velocity, energy, np.ones(n, dtype=bool), np.zeros(n, dtype=int))


    def _minor_radius(self, xyz: np.ndarray) -> np.ndarray:
        R = np.sqrt(xyz[:, 0] ** 2 + xyz[:, 1] ** 2)
        return np.sqrt((R - self.cfg.major_radius_m) ** 2 + (xyz[:, 2] / self.cfg.poloidal_shape_kappa) ** 2)

    def _collision_rate(self, speed: np.ndarray) -> np.ndarray:
        # Reduced collision-frequency model scaling roughly as n/T^(3/2), with speed dependence.
        t = max(self.cfg.plasma_temperature_kev, 0.5)
        base = 3.0e4 * (self.cfg.density_m3 / 1.0e20) * (10.0 / t) ** 1.5
        return base * self.cfg.collision_model_strength * (1.0 + 0.15 * (speed / 1e7))

    def _rhs(self, xyz: np.ndarray, v: np.ndarray) -> np.ndarray:
        B = self.field.components(xyz, noisy=True)
        return (self.q / self.m) * np.cross(v, B)

    def _boris_magnetic_push(self, xyz: np.ndarray, v: np.ndarray, dt: float) -> Tuple[np.ndarray, np.ndarray]:
        """Boris-style pusher for motion in a magnetic field with E=0.

        The Boris rotation is substantially more stable than a basic explicit
        integrator for strongly magnetized charged particles and is therefore
        used here for the representative plasma population.
        """
        B = self.field.components(xyz, noisy=True)
        t = (self.q * B / self.m) * (0.5 * dt)
        t2 = np.sum(t * t, axis=1, keepdims=True)
        s = 2.0 * t / (1.0 + t2)

        v_minus = v
        v_prime = v_minus + np.cross(v_minus, t)
        v_plus = v_minus + np.cross(v_prime, s)

        new_x = xyz + v_plus * dt
        return new_x, v_plus

    def run(self) -> Dict:
        state = self.initial_state()
        n_steps = int(math.ceil(self.cfg.simulation_time_s / self.cfg.timestep_s))
        sample_stride = max(1, n_steps // 200)

        instability_events = 0
        major_instabilities = 0
        wall_energy_j = 0.0
        particle_wall_hits = 0
        lost_particles = 0
        radial_excursion_sum = 0.0
        radial_excursion_count = 0
        max_excursion = 0.0
        was_moderately_unstable = np.zeros(self.cfg.particle_count, dtype=bool)
        was_severely_unstable = np.zeros(self.cfg.particle_count, dtype=bool)
        history = []
        particle_sample = []

        for step in range(n_steps):
            alive_idx = np.where(state.alive)[0]
            if alive_idx.size == 0:
                break

            xyz = state.xyz[alive_idx]
            v = state.velocity[alive_idx]
            new_x, new_v = self._boris_magnetic_push(xyz, v, self.cfg.timestep_s)

            # Cross-field stochastic diffusion represents unresolved turbulence / transport.
            # It is applied only in the local R-Z cross-section so particles still follow the
            # toroidal/poloidal magnetic geometry while gaining physically motivated radial randomness.
            R_now = np.sqrt(new_x[:, 0]**2 + new_x[:, 1]**2)
            radial_hat = np.column_stack((new_x[:, 0] / np.maximum(R_now, 1e-12),
                                          new_x[:, 1] / np.maximum(R_now, 1e-12),
                                          np.zeros_like(R_now)))
            vertical_hat = np.column_stack((np.zeros_like(R_now), np.zeros_like(R_now), np.ones_like(R_now)))
            sigma_r = math.sqrt(max(2.0 * self.cfg.cross_field_diffusion_m2s * self.cfg.timestep_s, 0.0))
            dr = self.rng.normal(0.0, sigma_r, size=new_x.shape[0])
            dz = self.rng.normal(0.0, sigma_r, size=new_x.shape[0])
            new_x += radial_hat * dr[:, None] + vertical_hat * dz[:, None]

            # Stochastic collisional diffusion.
            speed = np.linalg.norm(new_v, axis=1)
            nu = self._collision_rate(speed)
            kick_sigma = np.sqrt(np.maximum(2.0 * nu * self.cfg.timestep_s, 0.0))
            random_dirs = self.rng.normal(0.0, 1.0, size=new_v.shape)
            random_dirs = unit_vector(random_dirs)
            new_v += random_dirs * speed[:, None] * kick_sigma[:, None] * self.cfg.stochastic_velocity_kick

            # Weak stochastic magnetic perturbation translated into a velocity-space perturbation.
            if self.cfg.stochastic_field_noise > 0:
                new_v += self.rng.normal(0, np.maximum(speed[:, None], 1.0) * self.cfg.stochastic_field_noise * 1e-4, new_v.shape)

            # Keep the representative-particle population non-relativistic.
            speed = np.linalg.norm(new_v, axis=1)
            vmax = 0.12 * 299792458.0
            new_v *= np.minimum(1.0, vmax / np.maximum(speed, 1e-30))[:, None]

            rminor = self._minor_radius(new_x)
            excursion = rminor / self.cfg.minor_radius_m
            radial_excursion_sum += float(np.sum(excursion))
            radial_excursion_count += excursion.size
            max_excursion = max(max_excursion, float(np.max(excursion)))

            # Instability: statistical excursion / concentrated loss criterion.
            moderate = excursion > 1.0025
            severe = excursion > 1.015
            current_ids = alive_idx
            newly_moderate = moderate & ~was_moderately_unstable[current_ids]
            newly_severe = severe & ~was_severely_unstable[current_ids]
            instability_events += int(np.count_nonzero(newly_moderate))
            major_instabilities += int(np.count_nonzero(newly_severe))
            was_moderately_unstable[current_ids] = moderate
            was_severely_unstable[current_ids] = severe

            # Wall hits. Only a thin offset separates the plasma boundary from the first-wall surface.
            hit = rminor >= self.boundary_minor
            if np.any(hit):
                ids = alive_idx[hit]
                before_e = 0.5 * self.m * np.sum(state.velocity[ids] ** 2, axis=1)
                incidence = np.linalg.norm(new_v[hit], axis=1)
                deposited = before_e * (0.35 + 0.65 * np.clip(incidence / 1e7, 0.0, 1.0))
                wall_energy_j += float(np.sum(deposited))
                particle_wall_hits += int(np.count_nonzero(hit))
                state.wall_hit_count[ids] += 1
                state.alive[ids] = False
                lost_particles += int(np.count_nonzero(hit))

            state.xyz[alive_idx] = new_x
            state.velocity[alive_idx] = new_v
            state.energy_j[alive_idx] = 0.5 * self.m * np.sum(new_v * new_v, axis=1)

            if step % sample_stride == 0:
                sample_idx = alive_idx[: min(75, alive_idx.size)]
                history.append({
                    "time_s": step * self.cfg.timestep_s,
                    "alive_fraction": float(np.mean(state.alive)),
                    "mean_energy_j": float(np.mean(state.energy_j[state.alive])) if np.any(state.alive) else 0.0,
                    "mean_minor_radius_m": float(np.mean(self._minor_radius(state.xyz[state.alive]))) if np.any(state.alive) else 0.0,
                    "max_minor_radius_m": float(np.max(self._minor_radius(state.xyz[state.alive]))) if np.any(state.alive) else 0.0,
                })
                if len(particle_sample) < 5 and sample_idx.size:
                    particle_sample.append(state.xyz[sample_idx].copy())

        surviving = int(np.count_nonzero(state.alive))
        confinement_fraction = surviving / max(self.cfg.particle_count, 1)
        avg_excursion = radial_excursion_sum / max(radial_excursion_count, 1)

        return {
            "instability_events": instability_events,
            "major_instabilities": major_instabilities,
            "particle_wall_hits": particle_wall_hits,
            "lost_particles": lost_particles,
            "surviving_particles": surviving,
            "confinement_fraction": confinement_fraction,
            "average_radial_excursion_ratio": avg_excursion,
            "max_radial_excursion_ratio": max_excursion,
            "wall_deposited_energy_j": wall_energy_j,
            "history": history,
            "particle_sample": particle_sample,
        }


class WallThermalModel:
    def __init__(self, cfg, particle_result: Dict):
        self.cfg = cfg
        self.particle_result = particle_result
        self.surface_area_m2 = cfg.first_wall_area_m2
        self.wall_volume_m3 = self.surface_area_m2 * cfg.wall_thickness_m
        self.wall_mass_kg = self.wall_volume_m3 * cfg.tungsten_density_kg_m3
        self.heat_capacity_j_k = self.wall_mass_kg * cfg.tungsten_specific_heat_j_kgk

    def cooling_power_w(self) -> float:
        return self.cfg.cooling_baseline_power_w + self.cfg.cooling_fraction * self.cfg.cooling_max_power_w

    def simulate(self) -> Dict:
        # Translate per-particle deposited energy into an equivalent operational wall heat pulse.
        deposited = self.particle_result["wall_deposited_energy_j"]
        pulse_factor = 5.0e7  # scale representative-particle energy to bulk plasma wall power.
        wall_input_w = deposited / max(self.cfg.simulation_time_s, 1e-12) * pulse_factor

        # Also include an ITER-like background wall load. Use 4.7 MW/m2 as a high-load reference.
        background_flux_w_m2 = 4.7e6
        background_w = background_flux_w_m2 * self.surface_area_m2 * 0.12
        total_wall_input_w = wall_input_w + background_w

        T = self.cfg.wall_initial_temperature_k
        dt = max(self.cfg.dt_bulk_s, 1e-4)
        bulk_duration = max(self.cfg.simulation_time_s, 1e-3)
        n = int(max(10, min(10000, math.ceil(bulk_duration / dt))))
        dt = bulk_duration / n

        max_T = T
        damage = 0.0
        cooling_w = self.cooling_power_w()
        hit_density = self.particle_result["particle_wall_hits"] / max(self.cfg.particle_count, 1)
        temp_history: List[Tuple[float, float, float, float]] = []

        for i in range(n):
            radiative = self.cfg.tungsten_emissivity * self.cfg.stefan_boltzmann_w_m2k4 * self.surface_area_m2 * (T**4 - self.cfg.coolant_inlet_temperature_k**4)
            conduction_limit = self.cfg.tungsten_conductivity_w_mk * self.surface_area_m2 * max(T - self.cfg.coolant_inlet_temperature_k, 0) / max(self.cfg.wall_thickness_m, 1e-6)
            effective_cooling = min(cooling_w, max(0.0, conduction_limit) + 0.4 * radiative)
            dE = (total_wall_input_w - max(effective_cooling, 0.0) - max(radiative, 0.0)) * dt
            T += dE / max(self.heat_capacity_j_k, 1.0)
            T = max(T, self.cfg.coolant_inlet_temperature_k)
            max_T = max(max_T, T)

            # Temperature-sensitive comparative degradation proxy.
            # The exponential increases with temperature, rather than using the
            # physically opposite sign that would make cold material degrade fastest.
            base_rate = 1.0 / (self.cfg.wall_damage_reference_life_years * 365.25 * 24 * 3600)
            temperature_factor = math.exp((T - self.cfg.wall_damage_reference_temp_k) / max(self.cfg.wall_damage_temperature_scale_k, 1.0))
            temperature_factor = float(np.clip(temperature_factor, 0.01, 1.0e6))
            rate = base_rate * temperature_factor
            rate *= 1.0 + 4.0 * min(hit_density, 1.0)
            damage += rate * dt

            if i % max(1, n // 200) == 0:
                temp_history.append((i * dt, T, effective_cooling, damage))

        # Use damage + event rate to form a comparative equivalent-life estimate.
        hit_density = self.particle_result["particle_wall_hits"] / max(self.cfg.particle_count, 1)
        normalized_damage_rate = max(damage / max(bulk_duration, 1e-9), 1e-16)
        event_factor = 1.0 + 4.0 * min(hit_density, 1.0)
        damage_rate = normalized_damage_rate * event_factor
        reference_life_s = 15_000.0 * 3600.0  # one ITER-like design-life proxy in full-power-cycle terms
        equivalent_life_s = self.cfg.wall_failure_damage / max(damage_rate, 1e-16)
        equivalent_life_years = equivalent_life_s / (365.25 * 24 * 3600)

        # Bound the visualization metric to avoid meaningless astronomical values.
        equivalent_life_years = float(np.clip(equivalent_life_years, 0.001, 1.0e6))

        return {
            "surface_area_m2": self.surface_area_m2,
            "wall_volume_m3": self.wall_volume_m3,
            "wall_mass_kg": self.wall_mass_kg,
            "wall_input_power_w": total_wall_input_w,
            "cooling_power_w": cooling_w,
            "peak_wall_temperature_k": max_T,
            "peak_wall_temperature_c": max_T - 273.15,
            "cumulative_damage": damage,
            "equivalent_life_years": equivalent_life_years,
            "reference_cycle_life_proxy_hours": reference_life_s,
            "temperature_history": temp_history,
        }


class EnergyModel:
    def __init__(self, cfg, particle_result: Dict, wall_result: Dict):
        self.cfg = cfg
        self.p = particle_result
        self.w = wall_result

    def calculate(self) -> Dict:
        confinement = self.p["confinement_fraction"]
        stability_factor = math.exp(-self.p["major_instabilities"] / max(self.cfg.particle_count, 1) * 0.75)
        effective_temperature = self.cfg.plasma_temperature_kev * (0.65 + 0.35 * confinement) * stability_factor
        reactivity = dt_reactivity_m3s(effective_temperature)

        n_total = self.cfg.density_m3 * self.cfg.ionization_fraction
        n_d = 0.5 * (1.0 - self.cfg.impurity_fraction) * n_total
        n_t = n_d
        V = 2.0 * math.pi**2 * self.cfg.major_radius_m * self.cfg.minor_radius_m**2 * self.cfg.poloidal_shape_kappa
        V = min(V * 0.98, 840.0 * (self.cfg.major_radius_m / 6.2))
        reaction_rate = n_d * n_t * reactivity * V * confinement
        fusion_power_w = reaction_rate * E_FUSION_J * self.cfg.fusion_power_coupling_efficiency
        electric_output_w = fusion_power_w * self.cfg.thermal_to_electric_efficiency

        cooling_power = self.w["cooling_power_w"]
        total_input_w = self.cfg.heating_power_w + self.cfg.magnet_power_w + self.cfg.auxiliary_power_w + cooling_power
        useful_fusion_gain = fusion_power_w / max(self.cfg.heating_power_w, 1.0)
        net_electric_w = electric_output_w - (self.cfg.magnet_power_w + self.cfg.auxiliary_power_w + cooling_power)
        net_electric_efficiency = 100.0 * net_electric_w / max(total_input_w, 1.0)
        gross_useful_efficiency = 100.0 * electric_output_w / max(total_input_w, 1.0)

        duration = self.cfg.simulation_time_s
        return {
            "effective_temperature_kev": effective_temperature,
            "dt_reactivity_m3s": reactivity,
            "reaction_rate_per_s": reaction_rate,
            "fusion_power_w": fusion_power_w,
            "fusion_power_mw": fusion_power_w / 1e6,
            "gross_electric_output_w": electric_output_w,
            "gross_electric_output_mw": electric_output_w / 1e6,
            "total_input_power_w": total_input_w,
            "total_input_power_mw": total_input_w / 1e6,
            "fusion_q": useful_fusion_gain,
            "gross_useful_efficiency_pct": gross_useful_efficiency,
            "net_electric_power_w": net_electric_w,
            "net_electric_power_mw": net_electric_w / 1e6,
            "net_electric_efficiency_pct": net_electric_efficiency,
            "fusion_energy_over_run_j": fusion_power_w * duration,
            "input_energy_over_run_j": total_input_w * duration,
            "gross_electric_energy_over_run_j": electric_output_w * duration,
        }


class CostModel:
    def __init__(self, cfg, wall_result: Dict):
        self.cfg = cfg
        self.w = wall_result

    def calculate(self) -> Dict:
        material_cost = self.w["wall_mass_kg"] * self.cfg.tungsten_material_cost_usd_kg
        fabricated_tungsten = material_cost * self.cfg.tungsten_fabrication_multiplier
        support_cost = self.w["surface_area_m2"] * self.cfg.wall_support_cost_usd_m2
        cooling_cost = (self.w["cooling_power_w"] / 1e6) * self.cfg.cooling_system_cost_usd_per_mw
        subtotal = fabricated_tungsten + support_cost + cooling_cost
        installation = subtotal * self.cfg.installation_factor
        total = subtotal + installation
        return {
            "tungsten_material_cost_usd": material_cost,
            "fabricated_tungsten_cost_usd": fabricated_tungsten,
            "wall_support_cost_usd": support_cost,
            "cooling_system_cost_usd": cooling_cost,
            "installation_allowance_usd": installation,
            "estimated_wall_system_cost_usd": total,
            "cost_model_basis": "Transparent order-of-magnitude proxy using current tungsten market/supplier references plus configurable fabrication/support multipliers; not a procurement quote.",
        }


def edge_safety_factor(cfg) -> float:
    """Approximate tokamak edge safety factor q = 2*pi*a^2*B_t/(mu0*R*I_p)."""
    circular_q = (2.0 * math.pi * cfg.minor_radius_m**2 * cfg.toroidal_field_t) / (
        MU0 * cfg.major_radius_m * max(cfg.plasma_current_a, 1.0)
    )
    shape_factor = 0.5 * (1.0 + cfg.poloidal_shape_kappa**2)
    return circular_q * shape_factor


def run_physics(cfg) -> Dict:
    field = TokamakField(cfg)
    particles = ParticleSimulator(cfg, field)
    particle_result = particles.run()
    wall_result = WallThermalModel(cfg, particle_result).simulate()
    energy_result = EnergyModel(cfg, particle_result, wall_result).calculate()
    cost_result = CostModel(cfg, wall_result).calculate()

    return {
        "diagnostics": {"edge_safety_factor_q": edge_safety_factor(cfg)},
        "particle": particle_result,
        "wall": wall_result,
        "energy": energy_result,
        "cost": cost_result,
    }
