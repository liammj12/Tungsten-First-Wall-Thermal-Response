"""Independent, unit-explicit constitutive helpers used by the v4 model."""
from __future__ import annotations
from dataclasses import dataclass
from math import exp, log
from typing import Optional, Sequence
import numpy as np
from materials import CMBParameters, JMAKPoint

AVOGADRO = 6.02214076e23
EV_J = 1.602176634e-19


def coffin_manson_basquin_life_cycles(strain_amplitude: float, E_MPa: float,
                                      params: CMBParameters) -> Optional[float]:
    """Solve the full Coffin-Manson-Basquin equation for cycles to failure.

    ε_a = (σ'f/E)(2Nf)^b + ε'f(2Nf)^c. Returns None when any coefficient
    is missing. Uses bisection in log(2Nf); Nf is cycles, not reversals.
    """
    if not params.complete:
        return None
    if strain_amplitude <= 0 or E_MPa <= 0:
        raise ValueError("strain_amplitude and E_MPa must be positive")
    sf, b, ef, c = params.sigma_f_prime_MPa, params.b, params.epsilon_f_prime, params.c
    if sf <= 0 or ef <= 0 or b >= 0 or c >= 0:
        raise ValueError("CMB requires positive strength/ductility coefficients and negative b,c")
    elastic_coeff = sf / E_MPa

    def rhs(log_rev):
        rev = exp(log_rev)
        return elastic_coeff * exp(b * log_rev) + ef * exp(c * log_rev)

    target = strain_amplitude
    lo, hi = log(2.0), log(2.0e16)
    if rhs(lo) < target:
        return 1.0
    if rhs(hi) > target:
        return 1.0e16
    for _ in range(160):
        mid = 0.5 * (lo + hi)
        if rhs(mid) > target:
            lo = mid
        else:
            hi = mid
    reversals = exp(0.5*(lo+hi))
    return reversals / 2.0


def strain_components(alpha_1K: float, T_C: float, T_ref_C: float,
                      sigma_thermal_MPa: float, E_MPa: float,
                      plastic_strain: Optional[float] = 0.0) -> dict:
    """Return reduced uniaxial strain components under an elastic constraint proxy.

    ε_total = ε_thermal + ε_elastic + ε_plastic. The elastic term is signed as
    the mechanical strain opposing free thermal expansion under restraint.
    plastic_strain=None means no constitutive model/data exist, so ε_total is
    unavailable rather than silently assuming elastic-only response.
    """
    eps_th = alpha_1K * (T_C - T_ref_C)
    eps_e = -sigma_thermal_MPa / E_MPa
    eps_p = plastic_strain
    eps_total = None if eps_p is None else eps_th + eps_e + eps_p
    return {"thermal": eps_th, "elastic": eps_e, "plastic": eps_p, "total": eps_total}


def sputtering_erosion_rate_m_s(q_ion_W_m2: float, ion_energy_eV: float,
                                yield_atoms_per_ion: float,
                                target_mean_atomic_molar_mass_kg_mol: float,
                                density_kg_m3: float = 19250.0) -> float:
    """Physical sputtering recession rate: Y Γ_i M/(ρ N_A), with q_i=Γ_i E_i.

    q_ion must be the ion-carried component of heat flux, not total wall heat
    flux. Yield is atoms ejected per incident ion for the incident species,
    energy, angle, surface state and temperature. No implicit defaults are used.
    """
    if q_ion_W_m2 < 0 or ion_energy_eV <= 0 or yield_atoms_per_ion < 0:
        raise ValueError("Invalid ion flux inputs")
    energy_J = ion_energy_eV * EV_J
    ion_flux_m2_s = q_ion_W_m2 / energy_J
    if target_mean_atomic_molar_mass_kg_mol <= 0 or density_kg_m3 <= 0:
        raise ValueError("Target mean atomic molar mass and density must be positive")
    return (yield_atoms_per_ion * ion_flux_m2_s * target_mean_atomic_molar_mass_kg_mol /
            (density_kg_m3 * AVOGADRO))


def dpa_rate_per_s(neutron_group_flux_m2_s: Sequence[float],
                   displacement_cross_section_m2: Sequence[float]) -> float:
    """Groupwise DPA rate Σ_g Φ_g σ_d,g [s⁻¹]. Both arrays must be material-specific.

    For continuous neutron energy, the corresponding expression is
    dpa/dt = ∫ Φ_n(E) σ_d(E) dE. σ_d must state its convention (e.g. NRT or
    athermal-recombination-corrected/arc-dpa) and threshold displacement energy.
    """
    flux = np.asarray(neutron_group_flux_m2_s, dtype=float)
    sigma = np.asarray(displacement_cross_section_m2, dtype=float)
    if flux.ndim != 1 or sigma.ndim != 1 or len(flux) != len(sigma) or len(flux) == 0:
        raise ValueError("Flux and displacement cross-section must be nonempty 1-D arrays of equal length")
    if np.any(flux < 0) or np.any(sigma < 0):
        raise ValueError("Neutron flux and displacement cross-section cannot be negative")
    return float(np.dot(flux, sigma))


class JMAKTracker:
    """Modified JMAK tracker for the specific published forged-W data table.

    The source data are isothermal. This tracker uses a time-temperature-dose
    extension for a varying surface-temperature history: incubation dose is
    accumulated as dt/t_inc(T), then an equivalent JMAK clock is accumulated
    using a fixed n_ref=1.4. Constant-T behaviour reproduces the 1350 C fit
    exactly and approximates other listed temperatures. Non-isothermal use is
    an explicit approximation requiring independent validation.
    """
    def __init__(self, points: Sequence[JMAKPoint]):
        self.points = tuple(points)
        self.incubation_dose = 0.0
        self.jmak_clock_s = 0.0
        self.fraction = 0.0
        self.has_valid_data = False
        self.n_ref = 1.4
        self.b_ref = 1.95e-4
        self.status = "No applicable temperature data yet"

    def _interpolated(self, T_C: float):
        if not self.points or T_C < self.points[0].temperature_C or T_C > self.points[-1].temperature_C:
            return None
        temps = np.array([p.temperature_C for p in self.points])
        bvals = np.log([p.b_s_minus_n for p in self.points])
        nvals = np.array([p.n for p in self.points])
        ivals = np.log([p.incubation_s for p in self.points])
        b = float(np.exp(np.interp(T_C, temps, bvals)))
        n = float(np.interp(T_C, temps, nvals))
        incubation = float(np.exp(np.interp(T_C, temps, ivals)))
        return b, n, incubation

    def update(self, T_C: float, dt_s: float) -> Optional[float]:
        if dt_s < 0:
            raise ValueError("dt_s cannot be negative")
        vals = self._interpolated(T_C)
        if vals is None:
            if T_C < 1200.0:
                note = "Current temperature below the lowest published JMAK fit (1200 C); no new kinetics extrapolated"
            else:
                note = "Current temperature outside the published JMAK interval (1200–1450 C); no new kinetics extrapolated"
            self.status = note if not self.has_valid_data else note + "; prior accumulated JMAK estimate retained"
            return self.fraction if self.has_valid_data else None
        self.has_valid_data = True
        b, n, incubation = vals
        previous = self.incubation_dose
        dose_increment = dt_s / incubation
        self.incubation_dose += dose_increment
        if previous < 1.0 <= self.incubation_dose:
            remaining_incubation_s = (1.0 - previous) * incubation
            active_dt = max(0.0, dt_s - remaining_incubation_s)
        elif previous >= 1.0:
            active_dt = dt_s
        else:
            active_dt = 0.0
        # Normalize to the reference n=1.4, preserving the exact isothermal
        # 1350 C coefficient and approximating the other fitted exponents.
        self.jmak_clock_s += active_dt * (b / self.b_ref) ** (1.0 / self.n_ref)
        self.fraction = max(self.fraction, 1.0 - exp(-self.b_ref * self.jmak_clock_s**self.n_ref))
        self.status = ("APPROXIMATE_NONISOTHERMAL_JMAK: literature isothermal fits; "
                       "n(T) mapped to n_ref=1.4 for cumulative temperature-dose integration")
        return self.fraction


def rainflow_counting_ranges(series: Sequence[float], reversal_tolerance: float = 1.0e-12):
    """Return (strain_range, cycle_count) pairs using a compact four-point stack.

    Full cycles have count 1; residual half-cycles have count 0.5. Before
    extracting reversals, increments with magnitude <= reversal_tolerance are
    treated as unresolved numerical jitter. The default 1e-12 strain cutoff is
    far below ordinary engineering fatigue strains but prevents convergence-
    tolerance noise on a steady thermal plateau from becoming thousands of
    fictitious fatigue cycles. Set a smaller value only if the numerical solver
    and strain instrumentation can resolve it.
    """
    values = np.asarray(series, dtype=float)
    if values.ndim != 1 or len(values) < 2 or not np.all(np.isfinite(values)):
        raise ValueError("Rainflow input must be a finite one-dimensional history with >=2 points")
    if reversal_tolerance < 0:
        raise ValueError("reversal_tolerance cannot be negative")

    increments = np.diff(values)
    directions = np.sign(increments)
    directions[np.abs(increments) <= reversal_tolerance] = 0.0
    moving = np.flatnonzero(directions)
    if len(moving) == 0:
        return []

    # Keep endpoints and the last resolved point before each direction change.
    reversals = [float(values[0])]
    previous_index = int(moving[0])
    previous_direction = directions[previous_index]
    for index in moving[1:]:
        index = int(index)
        direction = directions[index]
        if direction != previous_direction:
            extremum = float(values[previous_index + 1])
            if abs(extremum - reversals[-1]) > reversal_tolerance:
                reversals.append(extremum)
            previous_direction = direction
        previous_index = index
    final_value = float(values[-1])
    if abs(final_value - reversals[-1]) > reversal_tolerance:
        reversals.append(final_value)

    if len(reversals) < 2:
        return []
    if len(reversals) == 2:
        return [(abs(reversals[-1] - reversals[0]), 0.5)]

    stack = []
    cycles = []
    for point in reversals:
        stack.append(point)
        while len(stack) >= 3:
            older = abs(stack[-2]-stack[-3])
            newer = abs(stack[-1]-stack[-2])
            if newer + reversal_tolerance < older:
                break
            if len(stack) == 3:
                if older > reversal_tolerance:
                    cycles.append((older, 0.5))
                stack.pop(0)
            else:
                if older > reversal_tolerance:
                    cycles.append((older, 1.0))
                last = stack.pop()
                stack.pop()
                stack.pop()
                stack.append(last)
    for a, b in zip(stack[:-1], stack[1:]):
        if abs(b-a) > reversal_tolerance:
            cycles.append((abs(b-a), 0.5))
    return cycles

