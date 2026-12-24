from dataclasses import dataclass
from math import pi
import numpy as np

E_CHARGE = 1.602176634e-19
MU0 = 4.0 * pi * 1e-7
M_DEUTERON = 3.3435837724e-27

@dataclass
class PlasmaResult:
    edge_population_threshold_events: int
    major_edge_population_threshold_events: int
    wall_hits: int
    particle_losses: int
    diagnostic_particle_survival_fraction: float
    fusion_power_W: float
    fusion_reactions_s: float
    alpha_power_W: float
    alpha_power_after_radiation_W: float
    prescribed_wall_heat_flux_MW_m2: float
    local_patch_power_W: float
    blanket_area_equivalent_power_W: float
    alpha_based_blanket_average_flux_MW_m2: float
    global_wall_load_exceeds_alpha_power: bool
    edge_safety_factor_proxy: float
    beta_proxy: float
    energy_stored_MJ: float
    tau_E_IPB98_s: float
    H98_proxy: float | None
    SOL_power_MW: float
    transient_events: int
    disruption_events: int
    kinetic_model_window_s: float


def dt_reactivity_dt_m3_s(T_keV: float) -> float:
    """Bosch-Hale Maxwellian D-T reactivity, in m^3/s.

    Input is ion temperature in keV. The parameterization is valid for
    0.2 < T_i < 100 keV. Coefficients are the D-T branch values from
    Bosch & Hale (1992); C3=7.51886e-2 is important (not 7.51886e-3).
    """
    if not 0.2 < T_keV < 100.0:
        raise ValueError("Bosch-Hale D-T fit valid for 0.2 < T_keV < 100")
    bg = 34.3827                 # keV^(1/2)
    reduced_mass_c2_keV = 1_124_656.0
    c1 = 1.17302e-9
    c2, c3 = 1.51361e-2, 7.51886e-2
    c4, c5 = 4.60643e-3, 1.35000e-2
    c6, c7 = -1.06750e-4, 1.36600e-5
    T = float(T_keV)
    theta = T / (1.0 - T * (c2 + T * (c4 + T*c6)) /
                 (1.0 + T * (c3 + T * (c5 + T*c7))))
    xi = (bg*bg/(4.0*theta))**(1.0/3.0)
    # Bosch-Hale gives cm^3/s; multiply by 1e-6 for m^3/s.
    value_cm3_s = c1*theta*np.sqrt(xi/(reduced_mass_c2_keV*T**3))*np.exp(-3.0*xi)
    return float(value_cm3_s*1.0e-6)


def reflect_minor_radius_at_axis(radius_m, theta_rad):
    """Reflect a signed radial Brownian step through r=0 geometrically.

    A negative signed minor-radius step is represented by |r| and a pi shift
    in poloidal angle. Clipping negative values to zero would artificially
    accumulate particles on the magnetic axis.
    """
    r = np.asarray(radius_m, dtype=float).copy()
    theta = np.asarray(theta_rad, dtype=float).copy()
    if r.shape != theta.shape:
        raise ValueError("radius and theta arrays must have matching shapes")
    mask = r < 0.0
    r[mask] *= -1.0
    theta[mask] = np.mod(theta[mask] + np.pi, 2.0*np.pi)
    return r, theta


def toroidal_field(R: float, R0: float, B0: float) -> float:
    if R <= 0:
        raise ValueError("Major-radius coordinate R must be positive")
    return B0 * R0 / R


def poloidal_field(r: float, R0: float, Ip_A: float) -> float:
    return MU0 * Ip_A * max(r, 0.02) / (2.0 * pi * R0 * R0)


def safety_factor(r: float, R0: float, a: float, B0: float, Ip_A: float,
                  shape_factor: float = 1.50, elongation: float = 1.7) -> float:
    q = 2.0 * pi * max(r, 0.02)**2 * B0 * elongation / max(MU0 * R0 * Ip_A, 1e-20)
    return float(q * shape_factor)


def ipb98y2_tau_E(cfg, loss_power_MW: float, mass_amu: float = 2.5) -> float:
    ne19 = cfg.plasma_density_m3 / 1e19
    eps = cfg.a_m / cfg.R0_m
    return 0.0562 * cfg.plasma_current_MA**0.93 * cfg.B0_T**0.15 * ne19**0.41 * max(loss_power_MW, 1e-3)**-0.69 * cfg.R0_m**1.97 * mass_amu**0.19 * cfg.elongation**0.78 * eps**0.58


def sample_initial_particles(cfg, rng):
    # Area-uniform sampling in a circular cross-section of the elongated plasma.
    rho = np.sqrt(rng.random(cfg.n_particles))
    theta = rng.uniform(0.0, 2*pi, cfg.n_particles)
    phi = rng.uniform(0.0, 2*pi, cfg.n_particles)
    r = rho * cfg.a_m
    R = cfg.R0_m + r * np.cos(theta)
    Z = cfg.elongation * r * np.sin(theta)
    T_J = cfg.plasma_temperature_keV * 1e3 * E_CHARGE
    vth = np.sqrt(2.0 * T_J / M_DEUTERON)
    v_parallel = rng.normal(0.0, vth / np.sqrt(2.0), cfg.n_particles)
    return R, Z, theta, phi, v_parallel


def simulate_plasma(cfg, rng) -> PlasmaResult:
    """Short-window guiding-centre-like diagnostic ensemble.

    Crucial separation: the representative-particle hit count is diagnostic
    only. The particles have no physical macro-particle weights, so their
    kinetic energy MUST NOT be converted into absolute wall heat flux.
    """
    R, Z, theta, phi, vpar = sample_initial_particles(cfg, rng)
    active = np.ones(cfg.n_particles, dtype=bool)
    wall_hits = losses = instabilities = major_instabilities = 0
    was_unstable = False
    Ip_A = cfg.plasma_current_MA * 1e6

    for _ in range(cfg.n_steps):
        idx = np.flatnonzero(active)
        if len(idx) == 0:
            break
        r = np.sqrt((R[idx] - cfg.R0_m)**2 + (Z[idx] / cfg.elongation)**2)
        Bt = np.array([toroidal_field(float(rv), cfg.R0_m, cfg.B0_T) for rv in R[idx]])
        Bp = np.array([poloidal_field(float(rv), cfg.R0_m, Ip_A) for rv in r])
        Btot = np.sqrt(Bt*Bt + Bp*Bp)
        vpa = vpar[idx]
        theta[idx] += (vpa * Bp / np.maximum(Btot, 1e-12)) * cfg.dt_s / np.maximum(r, 0.05)
        phi[idx] += (vpa * Bt / np.maximum(Btot, 1e-12)) * cfg.dt_s / np.maximum(R[idx], 0.5)

        # Cross-field stochastic transport is parameterized by diffusivities.
        # Both increments scale as sqrt(dt), avoiding timestep-dependent noise.
        diffusive = rng.normal(0.0, np.sqrt(2.0*cfg.cross_field_diffusion_m2_s*cfg.dt_s), len(idx))
        turbulent = rng.normal(0.0, np.sqrt(2.0*cfg.turbulence_diffusion_m2_s*cfg.dt_s), len(idx))
        new_r = r + diffusive + turbulent
        # No arbitrary outer-radius cap. Reflect signed steps through the axis
        # by shifting poloidal angle pi; particles reaching r>=a are edge losses.
        new_r, new_theta = reflect_minor_radius_at_axis(new_r, theta[idx])
        theta[idx] = new_theta
        R[idx] = cfg.R0_m + new_r*np.cos(theta[idx])
        Z[idx] = cfg.elongation*new_r*np.sin(theta[idx])

        # Ornstein-Uhlenbeck relaxation maintains a Maxwellian parallel-velocity
        # variance. nu_c is an explicitly approximate collision-frequency closure,
        # not a Coulomb-logarithm-resolved Fokker-Planck collision operator.
        nu_c = 2.0e-4*(cfg.plasma_density_m3/1e20)*(10.0/max(cfg.plasma_temperature_keV, 0.5))**1.5
        decay = np.exp(-nu_c*cfg.dt_s)
        vth_parallel = np.sqrt(cfg.plasma_temperature_keV*1.0e3*E_CHARGE/M_DEUTERON)
        vpar[idx] = decay*vpa + vth_parallel*np.sqrt(max(0.0, 1.0-decay*decay))*rng.normal(size=len(idx))

        strikes = new_r >= cfg.a_m
        if np.any(strikes):
            hit_idx = idx[strikes]
            wall_hits += len(hit_idx)
            losses += len(hit_idx)
            active[hit_idx] = False

        q95 = safety_factor(0.95*cfg.a_m, cfg.R0_m, cfg.a_m, cfg.B0_T, Ip_A,
                            cfg.q_shape_factor, cfg.elongation)
        edge_fraction = float(np.mean(new_r > 0.92*cfg.a_m))
        if edge_fraction > cfg.edge_loss_scale:
            if not was_unstable:
                instabilities += 1
                if edge_fraction > 2.0*cfg.edge_loss_scale:
                    major_instabilities += 1
            was_unstable = True
        else:
            was_unstable = False

    transient_events = int(rng.poisson(max(0.0, cfg.transient_rate_per_s*cfg.pulse_duration_s)))
    disruption_events = int(rng.poisson(max(0.0, cfg.disruption_rate_per_s*cfg.pulse_duration_s)))
    # Plasma edge-threshold diagnostics are kept separate from imposed event
    # counts. Neither constitutes a validated MHD instability prediction.
    if disruption_events:
        estimated_disruption_losses = min(cfg.n_particles, max(1, int(0.01*disruption_events*cfg.n_particles)))
        losses = min(cfg.n_particles, losses + estimated_disruption_losses)
        wall_hits += estimated_disruption_losses

    nD = cfg.plasma_density_m3*cfg.fusion_fuel_fraction
    nT = cfg.plasma_density_m3*cfg.fusion_fuel_fraction
    reactivity = dt_reactivity_dt_m3_s(cfg.plasma_temperature_keV)
    reactions_s = nD*nT*reactivity*cfg.plasma_volume_m3*cfg.fusion_profile_factor
    fusion_power_W = reactions_s*17.6e6*E_CHARGE
    alpha_power_W = cfg.alpha_heating_fraction*fusion_power_W
    alpha_after_rad_W = alpha_power_W*(1.0-cfg.radiative_power_fraction)

    # The wall model uses a local imposed engineering boundary condition.
    # It is not back-calculated from alpha power spread over the whole blanket.
    local_q = cfg.first_wall_heat_flux_MW_m2
    local_patch_power = local_q*1e6*cfg.wall_patch_area_m2
    blanket_equiv_power = local_q*1e6*cfg.reference_wall_area_m2
    alpha_based_average = alpha_after_rad_W/max(cfg.reference_wall_area_m2, 1e-30)/1e6
    global_exceeds = blanket_equiv_power > alpha_after_rad_W

    T_J = cfg.plasma_temperature_keV*1e3*E_CHARGE
    beta_proxy = 2.0*cfg.plasma_density_m3*T_J/max(cfg.B0_T**2/(2.0*1.2566370614e-6), 1e-20)
    energy_stored = 1.5*(2.0*cfg.plasma_density_m3)*T_J*cfg.plasma_volume_m3/1e6
    confinement_fraction = max(0.0, 1.0-losses/max(cfg.n_particles, 1))
    # Reduced power-balance inputs: auxiliary power plus alpha power remaining
    # after the configured radiative fraction. Ohmic power and dW/dt are omitted.
    loss_power_MW = max(alpha_power_W*(1.0-cfg.radiative_power_fraction)/1e6 +
                        cfg.auxiliary_heating_MW, 1.0)
    tau98 = ipb98y2_tau_E(cfg, loss_power_MW)
    H98 = None  # No simulated experimental tau_E exists, so H98 cannot be evaluated.
    sol_power_MW = loss_power_MW  # power crossing into SOL is only a coarse proxy here

    return PlasmaResult(
        edge_population_threshold_events=int(instabilities),
        major_edge_population_threshold_events=int(major_instabilities),
        wall_hits=int(wall_hits), particle_losses=int(losses),
        diagnostic_particle_survival_fraction=float(confinement_fraction),
        fusion_power_W=float(fusion_power_W), fusion_reactions_s=float(reactions_s),
        alpha_power_W=float(alpha_power_W), alpha_power_after_radiation_W=float(alpha_after_rad_W),
        prescribed_wall_heat_flux_MW_m2=float(local_q), local_patch_power_W=float(local_patch_power),
        blanket_area_equivalent_power_W=float(blanket_equiv_power),
        alpha_based_blanket_average_flux_MW_m2=float(alpha_based_average),
        global_wall_load_exceeds_alpha_power=bool(global_exceeds),
        edge_safety_factor_proxy=float(q95), beta_proxy=float(beta_proxy), energy_stored_MJ=float(energy_stored),
        tau_E_IPB98_s=float(tau98), H98_proxy=H98, SOL_power_MW=float(sol_power_MW),
        transient_events=int(transient_events), disruption_events=int(disruption_events),
        kinetic_model_window_s=float(cfg.dt_s*cfg.n_steps),
    )
