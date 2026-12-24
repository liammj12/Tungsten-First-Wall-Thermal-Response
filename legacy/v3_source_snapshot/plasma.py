from dataclasses import dataclass
from math import pi, sqrt, exp
import numpy as np

E_CHARGE = 1.602176634e-19
MU0 = 4.0 * pi * 1e-7
M_DEUTERON = 3.3435837724e-27

@dataclass
class PlasmaResult:
    instability_events: int
    major_instability_events: int
    wall_hits: int
    particle_losses: int
    confinement_fraction: float
    fusion_power_W: float
    fusion_reactions_s: float
    particle_heat_to_wall_W: float
    mean_edge_heat_flux_MW_m2: float
    peak_event_heat_flux_MW_m2: float
    q_edge: float
    beta_proxy: float
    energy_stored_MJ: float
    tau_E_IPB98_s: float
    H98_proxy: float
    SOL_power_MW: float
    transient_events: int
    disruption_events: int
    kinetic_model_window_s: float


def dt_reactivity_dt_m3_s(T_keV: float) -> float:
    # Smooth interpolation of representative Bosch-Hale-scale D-T reactivity.
    # Values are deliberately stored as a small table rather than a misleading
    # single power law. They are approximate research-model values.
    T = np.array([1, 2, 3, 5, 8, 10, 12, 15, 20, 30, 40, 60, 80, 100], dtype=float)
    sigmav = np.array([
        2.0e-24, 1.8e-23, 9.0e-23, 1.2e-22, 7.0e-22, 1.1e-21,
        1.7e-21, 2.6e-21, 3.6e-21, 5.0e-21, 5.5e-21, 5.4e-21,
        4.9e-21, 4.5e-21
    ])
    return float(np.exp(np.interp(np.log(max(T_keV, T[0])), np.log(T), np.log(sigmav))))


def toroidal_field(R: float, R0: float, B0: float) -> float:
    return B0 * R0 / np.maximum(R, 1.0)


def poloidal_field(r: float, R0: float, Ip_A: float) -> float:
    return MU0 * Ip_A * max(r, 0.02) / (2.0 * pi * R0 * R0)


def safety_factor(r: float, R0: float, a: float, B0: float, Ip_A: float, shape_factor: float = 1.50) -> float:
    # Large-aspect-ratio elongated-plasma estimate. The shape factor is chosen so
    # the ITER reference case gives an edge q of order a few rather than the
    # uncorrected circular-cylinder value.
    Bt = B0
    kappa = 1.7
    q = 2.0 * pi * max(r, 0.02)**2 * Bt * kappa / max(MU0 * R0 * Ip_A, 1e-20)
    q *= shape_factor
    return float(q)


def ipb98y2_tau_E(cfg, loss_power_MW: float, mass_amu: float = 2.5) -> float:
    ne19 = cfg.plasma_density_m3 / 1e19
    eps = cfg.a_m / cfg.R0_m
    return 0.0562 * (cfg.plasma_current_MA**0.93) * (cfg.B0_T**0.15) * (ne19**0.41) * (max(loss_power_MW, 1e-3)**-0.69) * (cfg.R0_m**1.97) * (mass_amu**0.19) * (cfg.elongation**0.78) * (eps**0.58)


def sample_initial_particles(cfg, rng):
    # Guiding-center ensemble in normalized toroidal geometry.
    rho = np.sqrt(rng.random(cfg.n_particles))
    theta = rng.uniform(0.0, 2*pi, cfg.n_particles)
    phi = rng.uniform(0.0, 2*pi, cfg.n_particles)
    r = np.minimum(rho * cfg.a_m, 0.995 * cfg.a_m)
    R = cfg.R0_m + r * np.cos(theta)
    Z = cfg.elongation * r * np.sin(theta)
    # Thermal parallel velocity plus random drift perturbations.
    T_J = cfg.plasma_temperature_keV * 1e3 * E_CHARGE
    vth = np.sqrt(2.0 * T_J / M_DEUTERON)
    v_parallel = rng.normal(0.0, vth / np.sqrt(2.0), cfg.n_particles)
    return R, Z, theta, phi, v_parallel


def simulate_plasma(cfg, rng, wall_model, material):
    R, Z, theta, phi, vpar = sample_initial_particles(cfg, rng)
    active = np.ones(cfg.n_particles, dtype=bool)
    wall_hits = 0
    losses = 0
    instabilities = 0
    major_instabilities = 0
    transient_events = 0
    disruption_events = 0
    edge_energy = 0.0
    heat_events = []
    max_flux = 0.0
    was_unstable = False

    Ip_A = cfg.plasma_current_MA * 1e6
    a = cfg.a_m

    for step in range(cfg.n_steps):
        if not np.any(active):
            break
        idx = np.where(active)[0]
        n = len(idx)
        r = np.sqrt((R[idx] - cfg.R0_m)**2 + (Z[idx] / cfg.elongation)**2)

        # Position-dependent magnetic field and q profile.
        Bt = toroidal_field(cfg.R0_m + (R[idx] - cfg.R0_m), cfg.R0_m, cfg.B0_T)
        Bp = np.array([poloidal_field(float(rv), cfg.R0_m, Ip_A) for rv in r])
        Btot = np.sqrt(Bt*Bt + Bp*Bp)

        # Guiding-center toroidal/poloidal motion. We intentionally do not
        # resolve the ion gyro-period directly; this keeps the model tractable
        # while retaining magnetic geometry and stochastic transport.
        vpar_active = vpar[idx]
        vtheta = vpar_active * (Bp / np.maximum(Btot, 1e-12))
        vphi = vpar_active * (Bt / np.maximum(Btot, 1e-12))
        dtheta = vtheta * cfg.dt_s / np.maximum(r, 0.05)
        dphi = vphi * cfg.dt_s / np.maximum(R[idx], 0.5)
        theta[idx] += dtheta
        phi[idx] += dphi

        # Curvature/grad-B radial drift proxy, scaled to preserve directionality.
        curvature_sign = np.sign(vpar_active + 1e-9)
        drift = 0.015 * (vpar_active / 1e6)**2 / np.maximum(cfg.B0_T, 0.1) * curvature_sign
        thermal_kick = rng.normal(0.0, np.sqrt(2.0 * cfg.cross_field_diffusion_m2_s * cfg.dt_s), n)
        turbulence_kick = rng.normal(0.0, cfg.turbulence_level * 0.02, n)
        new_r = r + drift * cfg.dt_s + thermal_kick + turbulence_kick
        new_r = np.clip(new_r, 0.0, 1.35*a)

        # Reconstruct position while allowing stochastic radial motion.
        R[idx] = cfg.R0_m + new_r * np.cos(theta[idx])
        Z[idx] = cfg.elongation * new_r * np.sin(theta[idx])

        # Collision/scattering relaxation. Randomness is physical-modelled
        # collisionality rather than numerical noise alone.
        nu_c = 2.0e-4 * (cfg.plasma_density_m3 / 1e20) * (10.0 / max(cfg.plasma_temperature_keV, 0.5))**1.5
        vpar[idx] += -nu_c * vpar_active * cfg.dt_s + rng.normal(0.0, 0.02*np.sqrt(np.mean(vpar_active*vpar_active)), n)

        # Plasma-wall interactions occur at r >= a. Strike energy is based on
        # each particle's local kinetic energy plus an edge-temperature proxy.
        strikes = new_r >= a
        if np.any(strikes):
            strike_idx = idx[strikes]
            strike_r = new_r[strikes]
            kinetic_J = 0.5 * M_DEUTERON * vpar_active[strikes]**2
            deposited = np.maximum(kinetic_J, 0.25 * cfg.plasma_temperature_keV * 1e3 * E_CHARGE)
            # Small incidence-angle variability.
            incidence = np.clip(np.abs(np.sin(theta[strike_idx])) + 0.1, 0.1, 1.0)
            deposited *= incidence
            total_E = float(np.sum(deposited))
            edge_energy += total_E
            wall_hits += int(np.sum(strikes))
            losses += int(np.sum(strikes))
            wall_model.record_particle_hits(deposited, cfg.pulse_duration_s / cfg.n_steps)
            active[strike_idx] = False

        # Event occurrence is pulse-scale rather than tied to the microsecond
        # kinetic integration timestep. The kinetic solver samples a short window;
        # this Poisson draw represents the expected number of rare transients in one
        # full operational pulse and is handed to the wall model separately.
        # We intentionally do not add these event counts every kinetic step.

        # Instability monitor: radial excursions beyond an edge threshold,
        # not simply every wall contact.
        q95 = safety_factor(0.95*a, cfg.R0_m, a, cfg.B0_T, Ip_A, cfg.q_shape_factor)
        excursion_fraction = np.mean(new_r > 0.92*a)
        if excursion_fraction > cfg.edge_loss_scale:
            if not locals().get("was_unstable", False):
                instabilities += 1
                if excursion_fraction > 2.0*cfg.edge_loss_scale:
                    major_instabilities += 1
            was_unstable = True
        else:
            was_unstable = False

    transient_events = int(rng.poisson(max(0.0, cfg.transient_rate_per_s * cfg.pulse_duration_s)))
    disruption_events = int(rng.poisson(max(0.0, cfg.disruption_rate_per_s * cfg.pulse_duration_s)))
    major_instabilities += disruption_events
    instabilities += disruption_events
    if transient_events:
        instabilities += 1
    if disruption_events:
        losses += min(cfg.n_particles, max(1, int(0.01 * disruption_events * cfg.n_particles)))
        wall_hits += max(1, int(0.01 * disruption_events * cfg.n_particles))

    fusion_volume = cfg.plasma_volume_m3
    nD = cfg.plasma_density_m3 * cfg.fusion_fuel_fraction
    nT = cfg.plasma_density_m3 * cfg.fusion_fuel_fraction
    reactivity = dt_reactivity_dt_m3_s(cfg.plasma_temperature_keV)
    fusion_reactions_s = nD * nT * reactivity * fusion_volume * cfg.fusion_profile_factor
    fusion_power_W = fusion_reactions_s * 17.6e6 * E_CHARGE

    # Particle heat loading is a relatively small explicit component compared
    # with bulk plasma/SOL power. A fraction of fusion power is used for a
    # coarse edge heat-load estimate; event contributions are retained separately.
    alpha_power = cfg.alpha_heating_fraction * fusion_power_W
    first_wall_power = cfg.first_wall_heat_flux_MW_m2 * 1e6 * cfg.reference_wall_area_m2
    # The first wall receives only a modeled fraction of plasma power; the rest
    # is assigned to radiation/divertor/other channels at reduced order.
    particle_heat = min(first_wall_power, alpha_power * (1.0 - cfg.radiative_power_fraction))
    mean_flux = min(cfg.first_wall_heat_flux_MW_m2, particle_heat / max(cfg.reference_wall_area_m2, 1.0) / 1e6)
    peak_event = cfg.first_wall_transient_heat_flux_MW_m2 if transient_events else mean_flux
    if disruption_events:
        peak_event = max(peak_event, cfg.first_wall_transient_heat_flux_MW_m2 * cfg.disruption_energy_multiplier / cfg.transient_energy_multiplier)

    T_pa = cfg.plasma_temperature_keV * 1e3 * E_CHARGE
    beta_proxy = 2.0 * cfg.plasma_density_m3 * T_pa / max((cfg.B0_T**2)/(2*1.2566370614e-6), 1e-20)
    energy_stored = 1.5 * (2.0*cfg.plasma_density_m3) * T_pa * cfg.plasma_volume_m3 / 1e6

    confinement_fraction = max(0.0, 1.0 - losses / max(cfg.n_particles, 1))
    loss_power_MW = max(cfg.auxiliary_heating_MW + 0.2*fusion_power_W/1e6, 1.0)
    tau98 = ipb98y2_tau_E(cfg, loss_power_MW)
    H98 = 1.0 * (1.0 - min(0.25, max(0.0, beta_proxy-0.03)))
    sol_power_MW = max(loss_power_MW - cfg.radiative_power_fraction*loss_power_MW, 0.0)
    return PlasmaResult(
        instability_events=instabilities,
        major_instability_events=major_instabilities,
        wall_hits=wall_hits,
        particle_losses=losses,
        confinement_fraction=confinement_fraction,
        fusion_power_W=fusion_power_W,
        fusion_reactions_s=fusion_reactions_s,
        particle_heat_to_wall_W=particle_heat,
        mean_edge_heat_flux_MW_m2=mean_flux,
        peak_event_heat_flux_MW_m2=max(max_flux, peak_event),
        q_edge=q95,
        beta_proxy=beta_proxy,
        energy_stored_MJ=energy_stored,
        tau_E_IPB98_s=tau98,
        H98_proxy=H98,
        SOL_power_MW=sol_power_MW,
        transient_events=transient_events,
        disruption_events=disruption_events,
        kinetic_model_window_s=cfg.dt_s * cfg.n_steps,
    )
