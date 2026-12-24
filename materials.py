from dataclasses import dataclass
from typing import Optional
import math

@dataclass(frozen=True)
class CMBParameters:
    """Strain-life coefficients for Δε/2 = (σ'f/E)(2Nf)^b + ε'f(2Nf)^c.

    Populate only from total-strain-controlled fatigue data for the actual
    tungsten grade/process, temperature and irradiation state being modelled.
    """
    sigma_f_prime_MPa: Optional[float] = None
    b: Optional[float] = None
    epsilon_f_prime: Optional[float] = None
    c: Optional[float] = None

    @property
    def complete(self) -> bool:
        values = (self.sigma_f_prime_MPa, self.b, self.epsilon_f_prime, self.c)
        return all(v is not None for v in values)

@dataclass(frozen=True)
class JMAKPoint:
    temperature_C: float
    b_s_minus_n: float
    n: float
    incubation_s: float

# Shah et al. (2021), J. Nucl. Mater. 545, 152748, DOI 10.1016/j.jnucmat.2020.152748.
# Isothermal fits for a specific commercially manufactured, sintered and
# bi-directionally forged W bar under high-flux hydrogen plasma. These are NOT
# universal W constants and are not transferable to W-ZrC or W-Y2O3.
DEFORMED_W_JMAK = (
    JMAKPoint(1200.0, 1.02e-5, 1.30, 500.0),
    JMAKPoint(1250.0, 3.85e-5, 1.20, 138.0),
    JMAKPoint(1300.0, 1.24e-4, 1.50, 0.76),
    JMAKPoint(1350.0, 1.95e-4, 1.40, 1.2e-6),
    JMAKPoint(1450.0, 2.54e-3, 1.61, 0.95),
)

@dataclass(frozen=True)
class Material:
    name: str
    short_name: str
    density_kg_m3: float = 19250.0
    youngs_modulus_GPa: float = 399.6
    poisson: float = 0.249
    thermal_expansion_1K: float = 4.58e-6
    cmb: CMBParameters = CMBParameters()
    jmak_points: tuple = ()
    material_data_status: str = "Candidate-specific thermophysical/mechanical data not populated; baseline-W proxy only."
    notes: str = ""

    def conductivity_W_mK(self, T_C: float) -> float:
        """Milner et al. (2024) correlation as implemented in INL TMAP8/MOOSE.

        Valid for 55 K <= T <= 3653 K. Outside this range, clamp to endpoint
        for numerical stability but mark the run out-of-range in the output.
        """
        T_K = min(max(T_C + 273.15, 55.0), 3653.0)
        x = T_K / 1000.0
        b0, b1, b2, b3 = -3.679, 118.1, 58.79, 2.867
        c0, c1 = -2.052e-2, 4.741e-1
        return (b0 + b1*x + b2*x*x + b3*x*x*x) / (c0 + c1*x + x*x)

    def heat_capacity_J_kgK(self, T_C: float) -> float:
        """Milner et al. (2024) high-temperature cp correlation (293–3700 K)."""
        T_K = min(max(T_C + 273.15, 293.0), 3700.0)
        x = T_K / 1000.0
        # The final term is B/x^2; units are converted from J/g-K to J/kg-K.
        cp_J_gK = 0.1301 + 0.02225*x - 0.007224*x*x + 0.003539*x**3 - 3.061e-4/(x*x)
        return max(1.0, cp_J_gK * 1000.0)

    def alpha_1K(self, T_C: float) -> float:
        # The NASA 2024 handbook gives a room-temperature W linear expansion
        # coefficient; a constant alpha is retained as an explicitly limited
        # thermoelastic approximation, not a high-temperature constitutive law.
        return self.thermal_expansion_1K

MATERIALS = [
    Material(
        name="Conventional tungsten (baseline reference)", short_name="W",
        jmak_points=DEFORMED_W_JMAK,
        material_data_status=("Thermophysical baseline uses published generic W correlations. JMAK uses a single "
                              "published forged-W analogue; no grade equivalence is assumed. CMB constants absent."),
        notes="Reference W. Actual grade, processing route, grain size, texture and stress-relief condition must be specified.",
    ),
    Material(
        name="W–0.5 wt.% ZrC carbide-dispersion-strengthened tungsten", short_name="W-ZrC",
        material_data_status=("No verified candidate-specific k(T), cp(T), fatigue, irradiation, erosion or JMAK data "
                              "loaded. Uses W thermophysical proxy only; do not infer performance advantage."),
        notes="Carbide-dispersion-strengthened W; candidate microstructure and processing must be specified.",
    ),
    Material(
        name="Y2O3 oxide-dispersion-strengthened tungsten (composition/process to be specified)", short_name="W-Y2O3",
        material_data_status=("No verified candidate-specific k(T), cp(T), fatigue, irradiation, erosion or JMAK data "
                              "loaded. Uses W thermophysical proxy only; do not infer performance advantage."),
        notes="Oxide-dispersion-strengthened W; exact Y2O3 fraction and processing route are not specified in v4.",
    ),
]
BY_SHORT_NAME = {m.short_name: m for m in MATERIALS}
