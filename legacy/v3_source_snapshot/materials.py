from dataclasses import dataclass
from math import exp

@dataclass(frozen=True)
class Material:
    name: str
    short_name: str
    density_kg_m3: float
    cp_J_kgK: float
    k_ref_W_mK: float
    thermal_expansion_1K: float
    youngs_modulus_GPa: float
    poisson: float
    yield_strength_MPa: float
    recrystallization_onset_C: float
    fatigue_eps_f: float
    fatigue_b: float
    erosion_yield_factor: float
    irradiation_damage_factor: float
    recrystallization_resistance: float
    cost_multiplier: float
    notes: str

    def conductivity(self, T_C: float, dpa: float) -> float:
        # Reduced-order degradation law: conductivity falls with temperature
        # and accumulated displacement damage. Values are calibrated as a
        # transparent model parameter, not a universal materials correlation.
        temp_factor = max(0.35, 1.0 - 0.00025 * max(0.0, T_C - 25.0))
        irr_factor = max(0.45, 1.0 - self.irradiation_damage_factor * min(dpa, 10.0))
        return self.k_ref_W_mK * temp_factor * irr_factor

    def yield_strength(self, T_C: float, recrystallized_fraction: float) -> float:
        temp_softening = max(0.15, 1.0 - 0.00045 * max(0.0, T_C - 100.0))
        rec_softening = max(0.35, 1.0 - 0.55 * recrystallized_fraction)
        return self.yield_strength_MPa * temp_softening * rec_softening

    def recrystallization_rate_per_s(self, T_C: float) -> float:
        # Arrhenius-style reduced-order kinetics. The factor
        # recrystallization_resistance shifts the onset/rate for advanced alloys.
        T_K = T_C + 273.15
        if T_C < self.recrystallization_onset_C:
            return 0.0
        # Chosen to produce meaningful evolution over long equivalent service
        # without claiming predictive microstructure kinetics.
        activation_K = 13000.0
        rate = 5.0e-7 * exp(-activation_K / max(T_K, 1.0)) * (T_C - self.recrystallization_onset_C) ** 1.4
        return max(0.0, rate / self.recrystallization_resistance)

MATERIALS = [
    Material(
        name="Conventional tungsten",
        short_name="W",
        density_kg_m3=19300.0,
        cp_J_kgK=134.0,
        k_ref_W_mK=170.0,
        thermal_expansion_1K=4.5e-6,
        youngs_modulus_GPa=400.0,
        poisson=0.28,
        yield_strength_MPa=700.0,
        recrystallization_onset_C=1200.0,
        fatigue_eps_f=0.018,
        fatigue_b=-0.52,
        erosion_yield_factor=1.00,
        irradiation_damage_factor=0.035,
        recrystallization_resistance=1.0,
        cost_multiplier=1.0,
        notes="Reference tungsten model; temperature- and damage-dependent properties are approximate.",
    ),
    Material(
        name="W-0.5 wt% ZrC dispersion-strengthened tungsten",
        short_name="W-ZrC",
        density_kg_m3=18600.0,
        cp_J_kgK=150.0,
        k_ref_W_mK=135.0,
        thermal_expansion_1K=4.7e-6,
        youngs_modulus_GPa=395.0,
        poisson=0.29,
        yield_strength_MPa=1050.0,
        recrystallization_onset_C=1350.0,
        fatigue_eps_f=0.025,
        fatigue_b=-0.49,
        erosion_yield_factor=1.05,
        irradiation_damage_factor=0.030,
        recrystallization_resistance=2.0,
        cost_multiplier=1.60,
        notes="Literature-informed hypothetical/research candidate. ZrC dispersion can suppress grain growth/recrystallization, but plasma-interaction tradeoffs remain uncertain.",
    ),
    Material(
        name="W-Y2O3 oxide-dispersion-strengthened tungsten",
        short_name="W-Y2O3",
        density_kg_m3=18500.0,
        cp_J_kgK=150.0,
        k_ref_W_mK=130.0,
        thermal_expansion_1K=4.7e-6,
        youngs_modulus_GPa=395.0,
        poisson=0.29,
        yield_strength_MPa=1000.0,
        recrystallization_onset_C=1400.0,
        fatigue_eps_f=0.024,
        fatigue_b=-0.50,
        erosion_yield_factor=1.04,
        irradiation_damage_factor=0.028,
        recrystallization_resistance=2.2,
        cost_multiplier=1.75,
        notes="Literature-informed research candidate; improved high-temperature microstructural stability is modeled, but fusion-PFC qualification is unresolved.",
    ),
]

BY_SHORT_NAME = {m.short_name: m for m in MATERIALS}
