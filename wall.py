from __future__ import annotations
from dataclasses import dataclass
import math
import numpy as np

from physics_models import (JMAKTracker, coffin_manson_basquin_life_cycles,
                             rainflow_counting_ranges, strain_components)

@dataclass
class WallResult:
    simulated_heating_duration_s: float
    simulated_cooldown_duration_s: float
    simulated_total_duration_s: float
    mean_applied_heat_flux_MW_m2: float
    peak_applied_heat_flux_MW_m2: float
    peak_surface_temp_C: float
    mean_surface_temp_C: float
    peak_back_temp_C: float
    peak_thermal_stress_proxy_MPa: float
    thermal_stress_range_proxy_MPa: float
    thermal_strain_amplitude_proxy: float
    total_strain_amplitude_proxy: float
    equivalent_thermal_cycles_to_failure: float | None
    fatigue_damage_per_heat_cool_cycle: float | None
    rainflow_cycles_counted: float
    rainflow_ranges_counted: int
    fatigue_status: str
    erosion_m_per_pulse: float | None
    erosion_status: str
    dpa_per_pulse: float | None
    dpa_status: str
    recrystallized_fraction: float | None
    recrystallization_status: str
    lifetime_years: float | None
    lifetime_status: str
    temperature_limit_screen_fail: bool
    input_energy_J: float
    cooling_removed_J: float
    stored_energy_change_J: float
    energy_balance_residual_J: float
    energy_balance_relative_error: float
    thermal_property_range_ok: bool
    history: list


def _thomas_solve(lower, diag, upper, rhs):
    """Solve a tridiagonal linear system in O(n)."""
    n = len(diag)
    c = np.zeros(n, dtype=float)
    d = np.zeros(n, dtype=float)
    c[0] = upper[0]/diag[0] if n > 1 else 0.0
    d[0] = rhs[0]/diag[0]
    for i in range(1, n):
        denom = diag[i]-lower[i]*c[i-1]
        if abs(denom) < 1e-30:
            raise ArithmeticError("Singular tridiagonal thermal system")
        c[i] = upper[i]/denom if i < n-1 else 0.0
        d[i] = (rhs[i]-lower[i]*d[i-1])/denom
    out = np.empty(n, dtype=float)
    out[-1] = d[-1]
    for i in range(n-2, -1, -1):
        out[i] = d[i]-c[i]*out[i+1]
    return out


class WallModel:
    """1-D cell-centred finite-volume slab with implicit conduction.

    Surface heat flux is imposed on a local, homogeneous W-like patch. Backside
    heat removal is a Robin convection boundary. This is NOT the ITER multilayer
    W/Cu/CuCrZr component, coolant channel CFD, contact resistance or 2-D FEA.
    """
    def __init__(self, cfg, material, rng):
        self.cfg, self.material, self.rng = cfg, material, rng
        self.coolant = cfg.coolant_temperature_C
        self.area = cfg.wall_patch_area_m2
        self.n = int(cfg.wall_layers)
        # Geometrically graded mesh resolves the first few micrometres where
        # millisecond surface heat pulses deposit energy. Widths sum exactly L.
        widths = 5.0e-6 * 1.08**np.arange(self.n)
        self.dx = widths * (cfg.wall_thickness_m/float(np.sum(widths)))
        self.centres = np.cumsum(self.dx)-0.5*self.dx
        self.T = np.full(self.n, self.coolant, dtype=float)
        self.h_eff = cfg.coolant_h_W_m2K*cfg.cooling_fraction
        self.jmak = JMAKTracker(material.jmak_points) if material.jmak_points else None
        self.history = []
        self.input_energy_areal = 0.0
        self.cooling_energy_areal = 0.0
        self.stored_energy_areal = 0.0
        self.max_stress = 0.0
        self.min_stress = float("inf")
        self.max_flux = 0.0
        self.integrated_flux_J_m2 = 0.0
        self.surface_temperatures = []
        self.back_temperatures = []
        self.stresses = []
        self.total_strain_proxies = []
        self.thermal_strain_proxies = []
        self.property_range_ok = True

    def _check_property_temperature_ranges(self, temperatures_C):
        temps_K = np.asarray(temperatures_C, dtype=float) + 273.15
        if np.any((temps_K < 55.0) | (temps_K > 3653.0)):
            self.property_range_ok = False
        if np.any((temps_K < 293.0) | (temps_K > 3700.0)):
            self.property_range_ok = False

    def _advance(self, dt, q_W_m2):
        """Advance one nonlinear implicit finite-volume conduction step.

        Temperature-dependent conductivity and heat capacity are updated with
        Picard iterations. cp is evaluated at the old/new midpoint so the
        transient energy increment is consistent with the energy ledger to
        the accuracy of the midpoint enthalpy approximation.
        """
        Told = self.T.copy()
        rho = self.material.density_kg_m3
        Tguess = Told.copy()
        converged = False
        max_iterations = 30
        temperature_tolerance_C = 1.0e-9

        for iteration in range(max_iterations):
            Tmid = 0.5*(Told + Tguess)
            self._check_property_temperature_ranges(Tmid)
            self._check_property_temperature_ranges(Tguess)
            k = np.array([self.material.conductivity_W_mK(float(t)) for t in Tguess])
            cp = np.array([self.material.heat_capacity_J_kgK(float(t)) for t in Tmid])
            cap = rho*cp*self.dx
            kface = 2.0*k[:-1]*k[1:]/np.maximum(k[:-1]+k[1:], 1e-30)
            dist = 0.5*(self.dx[:-1]+self.dx[1:])
            conductance = kface/dist

            lower = np.zeros(self.n)
            diag = np.ones(self.n)
            upper = np.zeros(self.n)
            rhs = Told.copy()
            for i in range(self.n):
                if i > 0:
                    gl = conductance[i-1]
                    rleft = dt*gl/cap[i]
                    lower[i] = -rleft
                    diag[i] += rleft
                if i < self.n-1:
                    gr = conductance[i]
                    rright = dt*gr/cap[i]
                    upper[i] = -rright
                    diag[i] += rright
            rhs[0] += dt*q_W_m2/cap[0]
            back_r = dt*self.h_eff/cap[-1]
            diag[-1] += back_r
            rhs[-1] += back_r*self.coolant

            Tcandidate = _thomas_solve(lower, diag, upper, rhs)
            if not np.all(np.isfinite(Tcandidate)):
                raise FloatingPointError("Non-finite wall temperature; inspect time step and material properties")
            error = float(np.max(np.abs(Tcandidate-Tguess)))
            Tguess = Tcandidate
            if error <= temperature_tolerance_C:
                converged = True
                break

        if not converged:
            raise RuntimeError(f"Nonlinear thermal-property iteration failed to converge after {max_iterations} iterations")
        self.T = Tguess

        # Energy accounting per unit surface area. Midpoint cp approximates
        # Δh = integral(cp(T)dT) over this one thermal update.
        Tmid = 0.5*(Told+self.T)
        cp_mid = np.array([self.material.heat_capacity_J_kgK(float(t)) for t in Tmid])
        dU = float(np.sum(rho*cp_mid*self.dx*(self.T-Told)))
        Tback_mid = 0.5*(Told[-1]+self.T[-1])
        qcool = self.h_eff*max(0.0, Tback_mid-self.coolant)
        Ecool = qcool*dt
        Ein = q_W_m2*dt
        self.input_energy_areal += Ein
        self.cooling_energy_areal += Ecool
        self.stored_energy_areal += dU
        self.integrated_flux_J_m2 += Ein
        self.max_flux = max(self.max_flux, q_W_m2/1e6)

        # Reconstruct boundary temperatures from cell-centre values and half-cell
        # conduction drops. This is a 1-D continuum approximation.
        k_surface = float(self.material.conductivity_W_mK(float(self.T[0])))
        k_back = float(self.material.conductivity_W_mK(float(self.T[-1])))
        Ts = float(self.T[0] + q_W_m2*self.dx[0]/(2.0*k_surface))
        qback = self.h_eff*max(0.0, float(self.T[-1]-self.coolant))
        Tb = float(self.T[-1] - qback*self.dx[-1]/(2.0*k_back))
        self._check_property_temperature_ranges([Ts, Tb])

        # Reduced thermoelastic constraint proxy. This is not a tensor solution,
        # does not include a substrate/interface and has no elastoplastic yield law.
        Tgrad = max(0.0, Ts-Tb)
        E_MPa = self.material.youngs_modulus_GPa*1000.0
        alpha = self.material.alpha_1K(Ts)
        sigma = (self.cfg.thermal_constraint_fraction * E_MPa * alpha * Tgrad /
                 max(1.0-self.material.poisson, 1e-6))
        components = strain_components(alpha, Ts, self.coolant, sigma, E_MPa, plastic_strain=0.0)
        self.surface_temperatures.append(Ts)
        self.back_temperatures.append(Tb)
        self.stresses.append(sigma)
        self.thermal_strain_proxies.append(components["thermal"])
        self.total_strain_proxies.append(components["total"])
        self.max_stress = max(self.max_stress, sigma)
        self.min_stress = min(self.min_stress, sigma)

        if self.jmak is not None:
            self.jmak.update(Ts, dt)

        return Ts, Tb, sigma

    def run_thermal_cycle(self, transient_events=0, disruption_events=0,
                          neutron_group_flux_m2_s=None,
                          displacement_cross_sections_m2=None,
                          ion_heat_flux_W_m2=None, ion_energy_eV=None,
                          sputtering_yield_atoms_per_ion=None,
                          target_mean_atomic_molar_mass_kg_mol=None):
        cfg = self.cfg
        heat_duration = cfg.pulse_duration_s
        cool_duration = cfg.pulse_duration_s
        nbase = cfg.wall_time_steps
        dtbase = heat_duration/nbase
        event_schedule = []
        for _ in range(max(0, int(transient_events))):
            start = float(self.rng.uniform(0.0, heat_duration-cfg.transient_duration_s))
            event_schedule.append((start, start+cfg.transient_duration_s, cfg.first_wall_transient_heat_flux_MW_m2*1e6))
        # A disruption count alone does not define deposited energy, duration,
        # footprint or radial profile. Do not invent a heat flux when unset.
        if cfg.disruption_heat_flux_MW_m2 is not None:
            for _ in range(max(0, int(disruption_events))):
                start = float(self.rng.uniform(0.0, heat_duration-cfg.transient_duration_s))
                event_schedule.append((start, start+cfg.transient_duration_s, cfg.disruption_heat_flux_MW_m2*1e6))
        event_schedule.sort()

        # Heat phase: exactly pulse_duration_s, not pulse_duration/n_steps^2.
        for i in range(nbase):
            t0, t1 = i*dtbase, (i+1)*dtbase
            interval_energy_before = self.input_energy_areal
            interval_peak_flux = cfg.first_wall_heat_flux_MW_m2
            interval_peak_surface = -float("inf")
            interval_peak_stress = 0.0
            cuts = {t0, t1}
            for start, end, _ in event_schedule:
                if start < t1 and end > t0:
                    cuts.add(max(t0, start)); cuts.add(min(t1, end))
            cuts = sorted(cuts)
            for a, b in zip(cuts[:-1], cuts[1:]):
                mid = 0.5*(a+b)
                q = cfg.first_wall_heat_flux_MW_m2*1e6
                active_event = False
                for start, end, qevent in event_schedule:
                    if start <= mid < end:
                        q = max(q, qevent)
                        active_event = True
                interval_peak_flux = max(interval_peak_flux, q/1e6)
                seg = b-a
                if active_event:
                    # Resolve each 1 ms event with a local substep. Spatial mesh
                    # is graded to the near-surface diffusion length; this remains
                    # a reduced 1-D model, not a plasma-facing transient qualification.
                    alpha_est = 6.0e-5
                    dt_event = min(1.0e-7, self.dx[0]**2/(4.0*alpha_est))
                    nsub = max(1, int(math.ceil(seg/max(dt_event, 1e-12))))
                else:
                    nsub = 1
                dt = seg/nsub
                for _ in range(nsub):
                    Ts, Tb, sigma = self._advance(dt, q)
                    interval_peak_surface = max(interval_peak_surface, Ts)
                    interval_peak_stress = max(interval_peak_stress, sigma)
            # Store interval-mean load and transient peaks at each base interval.
            # This preserves event information that would disappear if only the
            # final substep (usually after the event) were written.
            interval_q_average = (self.input_energy_areal-interval_energy_before)/(t1-t0)
            self.history.append({"time_s": t1, "phase": "heating", "q_wall_MW_m2": interval_q_average/1e6,
                                 "q_wall_peak_MW_m2": interval_peak_flux,
                                 "surface_temp_C": self.surface_temperatures[-1],
                                 "surface_temp_peak_in_interval_C": interval_peak_surface,
                                 "back_temp_C": self.back_temperatures[-1],
                                 "thermal_stress_proxy_MPa": self.stresses[-1],
                                 "thermal_stress_peak_in_interval_MPa": interval_peak_stress,
                                 "thermal_strain_proxy": self.thermal_strain_proxies[-1],
                                 "total_strain_proxy": self.total_strain_proxies[-1]})

        # Cooldown phase is included so one thermal excursion has a load/unload
        # strain history. It is explicitly reported separately from the 400 s pulse.
        for i in range(nbase):
            dt = cool_duration/nbase
            Ts, Tb, sigma = self._advance(dt, 0.0)
            t = heat_duration+(i+1)*dt
            self.history.append({"time_s": t, "phase": "cooldown", "q_wall_MW_m2": 0.0,
                                 "q_wall_peak_MW_m2": 0.0,
                                 "surface_temp_C": Ts, "surface_temp_peak_in_interval_C": Ts,
                                 "back_temp_C": Tb,
                                 "thermal_stress_proxy_MPa": sigma,
                                 "thermal_stress_peak_in_interval_MPa": sigma,
                                 "thermal_strain_proxy": self.thermal_strain_proxies[-1],
                                 "total_strain_proxy": self.total_strain_proxies[-1]})

        history_q_avg = self.integrated_flux_J_m2/heat_duration
        surface = np.asarray(self.surface_temperatures)
        back = np.asarray(self.back_temperatures)
        stress = np.asarray(self.stresses)
        eps_th = np.asarray(self.thermal_strain_proxies)
        eps_total = np.asarray(self.total_strain_proxies)
        strain_amp = 0.5*float(np.max(eps_th)-np.min(eps_th))
        total_strain_amp_proxy = 0.5*float(np.max(eps_total)-np.min(eps_total))

        # Full CMB equation is implemented; it is intentionally not evaluated
        # unless both the candidate has verified CMB constants AND the caller
        # elects to accept this reduced total-strain proxy as the CMB input.
        rainflow_cycles = rainflow_counting_ranges(eps_total)
        equivalent_cycles = None
        fatigue_damage = None
        if self.material.cmb.complete and cfg.accept_reduced_strain_proxy_for_fatigue:
            fatigue_damage = 0.0
            for strain_range, cycle_count in rainflow_cycles:
                Nf = coffin_manson_basquin_life_cycles(0.5*strain_range,
                        self.material.youngs_modulus_GPa*1000.0, self.material.cmb)
                if Nf is not None:
                    fatigue_damage += cycle_count/Nf
            if fatigue_damage > 0.0:
                equivalent_cycles = 1.0/fatigue_damage
            else:
                fatigue_damage = None
            fatigue_status = ("CMB + rainflow/Miner damage calculated using supplied material constants and "
                              "the explicitly accepted reduced strain proxy")
        else:
            if not self.material.cmb.complete:
                fatigue_status = "NOT_COMPUTED: four material/temperature-specific Coffin-Manson-Basquin coefficients are not supplied"
            else:
                fatigue_status = "NOT_COMPUTED: reduced strain proxy not approved as local total strain; obtain FEA/measurement strain history"

        # DPA cannot be inferred from wall heat flux. Material-specific neutron
        # group spectra and damage cross-sections are deliberately required.
        if neutron_group_flux_m2_s is not None and displacement_cross_sections_m2 is not None:
            from physics_models import dpa_rate_per_s
            dpa_per_pulse = dpa_rate_per_s(neutron_group_flux_m2_s, displacement_cross_sections_m2)*heat_duration
            dpa_status = "Calculated from supplied groupwise neutron flux and displacement cross-sections"
        else:
            dpa_per_pulse = None
            dpa_status = ("NOT_COMPUTED: no material-specific neutron spectrum and displacement cross-section "
                          "(NRT/arc-dpa convention and threshold displacement energy required)")

        # Physical sputtering erosion is enabled only when the ion-carried heat
        # flux, ion impact energy and yield for the surface condition are supplied.
        if all(v is not None for v in (ion_heat_flux_W_m2, ion_energy_eV, sputtering_yield_atoms_per_ion, target_mean_atomic_molar_mass_kg_mol)):
            from physics_models import sputtering_erosion_rate_m_s
            erosion_rate = sputtering_erosion_rate_m_s(ion_heat_flux_W_m2, ion_energy_eV,
                              sputtering_yield_atoms_per_ion, target_mean_atomic_molar_mass_kg_mol,
                              density_kg_m3=self.material.density_kg_m3)
            erosion_per_pulse = erosion_rate*heat_duration
            erosion_status = "Calculated from supplied ion power flux, impact energy and sputtering yield"
        else:
            erosion_per_pulse = None
            erosion_status = ("NOT_COMPUTED: total thermal heat flux is not ion flux; require ion species/energy/angle "
                              "distribution, target mean atomic molar mass and material/surface-specific sputtering yield")

        if self.jmak is None:
            recryst, recryst_status = None, "NOT_COMPUTED: no material-specific JMAK kinetics loaded for this candidate"
        else:
            recryst = self.jmak.fraction if self.jmak.has_valid_data else None
            recryst_status = self.jmak.status

        thermal_fail = float(np.max(surface)) >= cfg.thermal_failure_screen_C
        # A calendar lifetime is not emitted while major mechanisms remain unmodelled.
        life_years = None
        life_status = ("NOT_COMPUTED: a total lifetime requires qualified fatigue, erosion, irradiation and "
                       "temperature/failure criteria; absent mechanisms are not treated as infinite life")
        if equivalent_cycles is not None and erosion_per_pulse is not None and dpa_per_pulse is not None:
            # A future validated version may construct mode-specific lives here.
            life_status = "PARTIAL: inputs exist, but failure criteria and component geometry still require qualification"

        # Areal energy terms × local patch area. Relative residual is the key check.
        input_J = self.input_energy_areal*self.area
        cooling_J = self.cooling_energy_areal*self.area
        stored_J = self.stored_energy_areal*self.area
        residual_J = input_J-cooling_J-stored_J
        denom = max(abs(input_J), abs(cooling_J)+abs(stored_J), 1.0)
        rel_err = abs(residual_J)/denom
        mean_surface = float(np.mean([item["surface_temp_C"] for item in self.history]))
        return WallResult(
            simulated_heating_duration_s=float(heat_duration), simulated_cooldown_duration_s=float(cool_duration),
            simulated_total_duration_s=float(heat_duration+cool_duration),
            mean_applied_heat_flux_MW_m2=float(history_q_avg/1e6), peak_applied_heat_flux_MW_m2=float(self.max_flux),
            peak_surface_temp_C=float(np.max(surface)), mean_surface_temp_C=mean_surface,
            peak_back_temp_C=float(np.max(back)), peak_thermal_stress_proxy_MPa=float(np.max(stress)),
            thermal_stress_range_proxy_MPa=float(np.max(stress)-np.min(stress)),
            thermal_strain_amplitude_proxy=strain_amp, total_strain_amplitude_proxy=total_strain_amp_proxy,
            equivalent_thermal_cycles_to_failure=equivalent_cycles,
            fatigue_damage_per_heat_cool_cycle=fatigue_damage,
            rainflow_cycles_counted=float(sum(count for _, count in rainflow_cycles)),
            rainflow_ranges_counted=len(rainflow_cycles),
            fatigue_status=fatigue_status,
            erosion_m_per_pulse=erosion_per_pulse, erosion_status=erosion_status,
            dpa_per_pulse=dpa_per_pulse, dpa_status=dpa_status,
            recrystallized_fraction=recryst, recrystallization_status=recryst_status,
            lifetime_years=life_years, lifetime_status=life_status,
            temperature_limit_screen_fail=bool(thermal_fail), input_energy_J=float(input_J),
            cooling_removed_J=float(cooling_J), stored_energy_change_J=float(stored_J),
            energy_balance_residual_J=float(residual_J), energy_balance_relative_error=float(rel_err),
            thermal_property_range_ok=bool(self.property_range_ok), history=self.history,
        )
