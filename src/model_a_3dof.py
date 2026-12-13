"""Model A: 3-DOF Point-Mass Aerodynamic Glide & Bank Integrator (Fixed-Step RK4).

Genuinely independent point-mass flight-path formulation with exact compressible
airspeed, vertical wind-shear inertial coupling, and cumulative energy-work tracking.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

from .physics import (
    G0,
    KT_TO_MS,
    AircraftParams,
    WindProfile,
    best_glide_tas,
    cas_to_tas,
    tas_to_cas,
)


@dataclass(frozen=True)
class TrajectoryResult:
    model: str
    regime: str
    ground_range_m: float          # Straight-line horizontal distance from start
    cross_arc_m: float             # Projection along target outward arc normal azimuth
    flight_time_s: float
    final_tas_ms: float
    final_cas_kt: float
    final_mach: float
    max_cas_kt: float
    max_mach: float
    max_load_factor_g: float
    max_descent_rate_fpm: float
    max_bank_deg: float
    vmo_mmo_exceeded: bool
    structural_breakup: bool
    breakup_alt_m: float | None
    energy_residual_rel: float     # |Delta E_s + W_drag| / E_s0 (still-air check)


def _heading_unit(az_rad: float) -> tuple[float, float]:
    """Azimuth clockwise from North: returns (east, north)."""
    return math.sin(az_rad), math.cos(az_rad)


def simulate_3dof(
    regime: str,
    h0_m: float,
    v0_tas_ms: float,
    gamma0_rad: float = 0.0,
    chi0_rad: float = math.radians(125.0),
    arc_normal_rad: float = math.radians(125.0),
    params: AircraftParams = AircraftParams(),
    wind: WindProfile | None = None,
    dt_s: float = 0.25,
    max_time_s: float = 3600.0,
    # Regime-specific knobs
    target_cas_kt: float = 250.0,
    bank_deg: float = 0.0,
    spiral_phi0_deg: float = 2.0,
    spiral_tau_s: float = 25.0,
    spiral_max_bank_deg: float = 75.0,
    trim_cl: float | None = None,
    include_wave_drag: bool = True,
    stop_at_breakup: bool = False,
) -> TrajectoryResult:
    """Integrate 3-DOF point-mass equations of motion from h0_m to sea level (h=0)."""
    if wind is None:
        wind = WindProfile.still_air()

    # Initial trim CL if not provided (level cruise trim at h0, v0)
    _, _, rho0, _ = wind.atmo_at(h0_m)
    q0 = 0.5 * rho0 * v0_tas_ms * v0_tas_ms
    cl_trim = trim_cl if trim_cl is not None else min(
        params.cl_max_clean * 0.9,
        max(0.10, (params.mass_kg * G0) / max(q0 * params.wing_area_m2, 1.0)),
    )

    # State: [x, y, h, V, gamma, chi, work_drag_m]
    state = [0.0, 0.0, float(h0_m), float(v0_tas_ms), float(gamma0_rad), float(chi0_rad), 0.0]
    t = 0.0
    e_s0 = h0_m + (v0_tas_ms * v0_tas_ms) / (2.0 * G0)

    max_cas_kt = tas_to_cas(v0_tas_ms, h0_m, wind.atmo_at) / KT_TO_MS
    _, _, _, a0 = wind.atmo_at(h0_m)
    max_mach = v0_tas_ms / a0
    max_n = 1.0
    max_sink_ms = max(0.0, -v0_tas_ms * math.sin(gamma0_rad))
    max_bank_deg = abs(bank_deg)
    vmo_mmo_exceeded = False
    structural_breakup = False
    breakup_alt_m: float | None = None

    ax_e, ax_n = _heading_unit(arc_normal_rad)

    def control_cl_bank(t_now: float, h: float, v: float, gamma: float, chi: float) -> tuple[float, float, float]:
        _, _, rho, a = wind.atmo_at(h)
        q = 0.5 * rho * v * v
        q_s = max(q * params.wing_area_m2, 1.0)
        u_w, v_w = wind.wind_at(h)
        w_along = u_w * math.sin(chi) + v_w * math.cos(chi)

        if regime == "optimal_glide":
            phi = 0.0
            v_tgt = best_glide_tas(h, params, bank_rad=0.0, wind_along_ms=w_along, atmo_fn=wind.atmo_at)
            # Gentle energy-preserving speed-tracking pitch controller (avoids high-g induced-drag waste)
            dv = v - v_tgt
            n_cmd = math.cos(gamma) + 0.012 * dv
            n_cmd = min(max(n_cmd, 0.70), 1.35)
            cl = (n_cmd * params.mass_kg * G0) / q_s
        elif regime == "rat_only_glide":
            phi = math.radians(bank_deg)
            v_tgt = cas_to_tas(target_cas_kt * KT_TO_MS, h, wind.atmo_at)
            # Respect stall margin and Vmo/Mmo
            v_stall = math.sqrt(2.0 * params.mass_kg * G0 / (rho * params.wing_area_m2 * params.cl_max_clean * max(0.2, math.cos(phi))))
            v_tgt = max(v_tgt, 1.18 * v_stall)
            dv = v - v_tgt
            n_cmd = math.cos(gamma) / max(0.2, math.cos(phi)) + 0.012 * dv
            n_cmd = min(max(n_cmd, 0.65), 1.50)
            cl = (n_cmd * params.mass_kg * G0) / q_s
        elif regime == "unpowered_phugoid":
            phi = math.radians(bank_deg)
            cl = cl_trim
        elif regime == "spiral_dive":
            phi_deg = spiral_phi0_deg * math.exp(t_now / max(spiral_tau_s, 1.0))
            phi_deg = max(-spiral_max_bank_deg, min(spiral_max_bank_deg, phi_deg))
            phi = math.radians(phi_deg)
            cl = cl_trim
        else:
            raise ValueError(f"Unknown regime: {regime}")

        cl = min(max(cl, params.cl_min), params.cl_max_clean)
        cd = params.drag_coeff(cl, mach=v / a, include_wave=include_wave_drag)
        return cl, cd, phi

    def deriv(t_now: float, st: list[float]) -> list[float]:
        _, _, h, v, gamma, chi, _ = st
        v_safe = max(v, 25.0)
        h_safe = max(h, 0.0)
        _, _, rho, _ = wind.atmo_at(h_safe)
        u_w, v_w = wind.wind_at(h_safe)
        du_dh, dv_dh = wind.shear_at(h_safe)

        cl, cd, phi = control_cl_bank(t_now, h_safe, v_safe, gamma, chi)
        q = 0.5 * rho * v_safe * v_safe
        lift = q * params.wing_area_m2 * cl
        drag = q * params.wing_area_m2 * cd

        sin_g = math.sin(gamma)
        cos_g = math.cos(gamma)
        sin_c = math.sin(chi)
        cos_c = math.cos(chi)

        dh_dt = v_safe * sin_g
        dx_dt = v_safe * cos_g * sin_c + u_w
        dy_dt = v_safe * cos_g * cos_c + v_w

        # Wind acceleration experienced by aircraft due to altitude change through shear
        du_dt = du_dh * dh_dt
        dv_dt = dv_dh * dh_dt
        w_par = du_dt * sin_c + dv_dt * cos_c
        w_perp = du_dt * cos_c - dv_dt * sin_c

        dv_air_dt = -drag / params.mass_kg - G0 * sin_g - w_par * cos_g
        dgamma_dt = (lift * math.cos(phi) / params.mass_kg - G0 * cos_g + w_par * sin_g) / v_safe
        cos_g_safe = max(abs(cos_g), 0.05) * (1.0 if cos_g >= 0 else -1.0)
        dchi_dt = (lift * math.sin(phi) / params.mass_kg - w_perp) / (v_safe * cos_g_safe)

        # Specific drag work rate dW_D/dt = (D * V) / (m * g) [m/s]
        dw_dt = (drag * v_safe) / (params.mass_kg * G0)
        return [dx_dt, dy_dt, dh_dt, dv_air_dt, dgamma_dt, dchi_dt, dw_dt]

    while t < max_time_s and state[2] > 0.0:
        prev = state.copy()
        k1 = deriv(t, state)
        s2 = [state[i] + 0.5 * dt_s * k1[i] for i in range(7)]
        k2 = deriv(t + 0.5 * dt_s, s2)
        s3 = [state[i] + 0.5 * dt_s * k2[i] for i in range(7)]
        k3 = deriv(t + 0.5 * dt_s, s3)
        s4 = [state[i] + dt_s * k3[i] for i in range(7)]
        k4 = deriv(t + dt_s, s4)

        nxt = [state[i] + (dt_s / 6.0) * (k1[i] + 2.0 * k2[i] + 2.0 * k3[i] + k4[i]) for i in range(7)]
        nxt[4] = max(-math.radians(85.0), min(math.radians(85.0), nxt[4]))

        if nxt[2] <= 0.0:
            # Linear interpolation to exact h = 0 impact
            frac = prev[2] / max(prev[2] - nxt[2], 1e-9)
            state = [prev[i] + frac * (nxt[i] - prev[i]) for i in range(7)]
            state[2] = 0.0
            t += frac * dt_s
        else:
            state = nxt
            t += dt_s

        # Diagnostics & envelope checks
        h_cur, v_cur, g_cur, chi_cur = state[2], max(state[3], 1.0), state[4], state[5]
        _, _, rho, a = wind.atmo_at(h_cur)
        q = 0.5 * rho * v_cur * v_cur
        mach = v_cur / a
        cas_kt = tas_to_cas(v_cur, h_cur, wind.atmo_at) / KT_TO_MS
        cl, _, phi = control_cl_bank(t, h_cur, v_cur, g_cur, chi_cur)
        n_load = (q * params.wing_area_m2 * cl) / (params.mass_kg * G0)

        max_cas_kt = max(max_cas_kt, cas_kt)
        max_mach = max(max_mach, mach)
        max_n = max(max_n, abs(n_load))
        max_sink_ms = max(max_sink_ms, -v_cur * math.sin(g_cur))
        max_bank_deg = max(max_bank_deg, abs(math.degrees(phi)))

        if cas_kt > params.vmo_kt_cas or mach > params.mmo:
            vmo_mmo_exceeded = True

        if (not structural_breakup) and (
            q > params.q_breakup_pa
            or mach > params.m_breakup
            or n_load > params.n_ult_pos
            or n_load < params.n_ult_neg
        ):
            structural_breakup = True
            breakup_alt_m = h_cur
            if stop_at_breakup:
                break

    x_f, y_f, h_f, v_f, _, _, work_drag_m = state
    ground_range = math.hypot(x_f, y_f)
    cross_arc = x_f * ax_e + y_f * ax_n
    _, _, _, a_f = wind.atmo_at(h_f)
    e_sf = h_f + (v_f * v_f) / (2.0 * G0)
    energy_res = abs((e_sf - e_s0) + work_drag_m) / max(e_s0, 1.0)

    return TrajectoryResult(
        model="ModelA_3DOF_RK4",
        regime=regime,
        ground_range_m=ground_range,
        cross_arc_m=cross_arc,
        flight_time_s=t,
        final_tas_ms=v_f,
        final_cas_kt=tas_to_cas(v_f, h_f, wind.atmo_at) / KT_TO_MS,
        final_mach=v_f / a_f,
        max_cas_kt=max_cas_kt,
        max_mach=max_mach,
        max_load_factor_g=max_n,
        max_descent_rate_fpm=max_sink_ms * 196.8503937,
        max_bank_deg=max_bank_deg,
        vmo_mmo_exceeded=vmo_mmo_exceeded,
        structural_breakup=structural_breakup,
        breakup_alt_m=breakup_alt_m,
        energy_residual_rel=energy_res,
    )
