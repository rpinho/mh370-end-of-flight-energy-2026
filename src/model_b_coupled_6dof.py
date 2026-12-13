"""Model B: Coupled Longitudinal Phugoid + Lateral-Directional Spiral-Dive Rigid-Body ODE Solver.

Genuinely independent 12-state rigid-body flight-dynamics formulation using widebody
transport (B777-200ER) inertia and aerodynamic stability derivatives, integrated with
scipy.integrate.solve_ivp (8th-order Dormand-Prince DOP853).

Unlike Model A, spiral bank divergence and longitudinal phugoid oscillations emerge
directly from the coupled rotational-translational differential equations.
"""

from __future__ import annotations

import math
from dataclasses import dataclass

import numpy as np
from scipy.integrate import solve_ivp

from .model_a_3dof import TrajectoryResult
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
class StabilityDerivatives:
    """Swept-wing widebody transport (Boeing 777-200ER class) aerodynamic derivatives."""

    # Longitudinal
    cl_alpha: float = 5.20        # 1/rad
    cl0: float = 0.12
    cm_alpha: float = -1.25       # 1/rad (statically stable)
    cm_q: float = -22.0           # 1/rad
    cm_alphadot: float = -6.0     # 1/rad
    cm_de: float = -1.40          # 1/rad

    # Lateral-directional (bare-airframe yaw-damper-off spiral divergence: Cl_r*Cn_beta > Cl_beta*Cn_r)
    cy_beta: float = -0.85
    cy_dr: float = 0.18
    cl_beta: float = -0.085       # dihedral effect
    cl_p: float = -0.45           # roll damping
    cl_r: float = 0.26            # roll due to yaw rate (scales with CL)
    cl_da: float = 0.12
    cn_beta: float = 0.16         # weathercock stability
    cn_p: float = -0.05
    cn_r: float = -0.14           # bare-airframe yaw damping (yaw damper unpowered)
    cn_dr: float = -0.11


def simulate_coupled_6dof(
    regime: str,
    h0_m: float,
    v0_tas_ms: float,
    gamma0_rad: float = 0.0,
    chi0_rad: float = math.radians(125.0),
    arc_normal_rad: float = math.radians(125.0),
    params: AircraftParams = AircraftParams(),
    derivs: StabilityDerivatives = StabilityDerivatives(),
    wind: WindProfile | None = None,
    max_time_s: float = 3600.0,
    # Regime-specific knobs
    target_cas_kt: float = 250.0,
    bank_deg: float = 0.0,
    phi0_deg: float = 0.0,
    cl_asym: float = 0.0,
    cn_asym: float = 0.0,
    include_wave_drag: bool = True,
    stop_at_breakup: bool = False,
    return_history: bool = False,
) -> TrajectoryResult | tuple[TrajectoryResult, dict]:
    """Integrate 12-state coupled longitudinal/lateral-directional ODEs via DOP853."""
    if wind is None:
        wind = WindProfile.still_air()

    _, _, rho0, _ = wind.atmo_at(h0_m)
    q0 = 0.5 * rho0 * v0_tas_ms * v0_tas_ms
    cl_trim = min(
        params.cl_max_clean * 0.9,
        max(0.10, (params.mass_kg * G0) / max(q0 * params.wing_area_m2, 1.0)),
    )
    alpha_trim = (cl_trim - derivs.cl0) / derivs.cl_alpha

    phi_init = math.radians(phi0_deg if regime == "spiral_dive" else bank_deg)
    # State: [x, y, h, V, alpha, gamma, q, beta, phi, p, r, chi, work_drag_m]
    y0 = np.array(
        [
            0.0,
            0.0,
            float(h0_m),
            float(v0_tas_ms),
            alpha_trim,
            float(gamma0_rad),
            0.0,
            0.0,
            phi_init,
            0.0,
            0.0,
            float(chi0_rad),
            0.0,
        ],
        dtype=float,
    )

    e_s0 = h0_m + (v0_tas_ms * v0_tas_ms) / (2.0 * G0)
    ax_e, ax_n = math.sin(arc_normal_rad), math.cos(arc_normal_rad)

    def controls(h: float, v: float, alpha: float, gamma: float, q_rate: float, beta: float, phi: float, p_rate: float, r_rate: float, chi: float) -> tuple[float, float, float]:
        _, _, rho, _ = wind.atmo_at(max(h, 0.0))
        u_w, v_w = wind.wind_at(max(h, 0.0))
        w_along = u_w * math.sin(chi) + v_w * math.cos(chi)

        if regime == "optimal_glide":
            v_tgt = best_glide_tas(max(h, 0.0), params, bank_rad=0.0, wind_along_ms=w_along, atmo_fn=wind.atmo_at)
            # Compute target CL and alpha for V_tgt (gentle energy-preserving gain)
            q_dyn = 0.5 * rho * v * v
            dv = v - v_tgt
            n_cmd = min(max(math.cos(gamma) + 0.012 * dv, 0.70), 1.35)
            cl_cmd = min(max((n_cmd * params.mass_kg * G0) / max(q_dyn * params.wing_area_m2, 1.0), params.cl_min), params.cl_max_clean)
            alpha_cmd = (cl_cmd - derivs.cl0) / derivs.cl_alpha
            # Exact trim feedforward + pitch PD controller on elevator (cm_de < 0)
            de_ff = -(derivs.cm_alpha / derivs.cm_de) * (alpha_cmd - alpha_trim)
            de = de_ff - 2.2 * (alpha_cmd - alpha) + 0.6 * q_rate
            de = float(np.clip(de, -0.35, 0.35))
            # Wings-level bank & yaw damper
            da = float(np.clip(-1.8 * phi - 0.8 * p_rate, -0.30, 0.30))
            dr = float(np.clip(1.2 * beta + 0.8 * r_rate, -0.30, 0.30))
            return de, da, dr

        if regime == "rat_only_glide":
            phi_tgt = math.radians(bank_deg)
            v_tgt = cas_to_tas(target_cas_kt * KT_TO_MS, max(h, 0.0), wind.atmo_at)
            v_stall = math.sqrt(2.0 * params.mass_kg * G0 / (rho * params.wing_area_m2 * params.cl_max_clean * max(0.2, math.cos(phi_tgt))))
            v_tgt = max(v_tgt, 1.18 * v_stall)
            q_dyn = 0.5 * rho * v * v
            dv = v - v_tgt
            n_cmd = min(max(math.cos(gamma) / max(0.2, math.cos(phi_tgt)) + 0.012 * dv, 0.65), 1.50)
            cl_cmd = min(max((n_cmd * params.mass_kg * G0) / max(q_dyn * params.wing_area_m2, 1.0), params.cl_min), params.cl_max_clean)
            alpha_cmd = (cl_cmd - derivs.cl0) / derivs.cl_alpha
            de_ff = -(derivs.cm_alpha / derivs.cm_de) * (alpha_cmd - alpha_trim)
            de = float(np.clip(de_ff - 2.2 * (alpha_cmd - alpha) + 0.6 * q_rate, -0.35, 0.35))
            da = float(np.clip(-1.8 * (phi - phi_tgt) - 0.8 * p_rate, -0.30, 0.30))
            dr = float(np.clip(1.2 * beta + 0.8 * r_rate, -0.30, 0.30))
            return de, da, dr

        if regime == "unpowered_phugoid":
            # Fixed elevator (zero pitch input); lateral wings-level stabilizer isolates longitudinal phugoid
            phi_tgt = math.radians(bank_deg)
            da = float(np.clip(-1.8 * (phi - phi_tgt) - 0.8 * p_rate, -0.30, 0.30))
            dr = float(np.clip(1.2 * beta + 0.8 * r_rate, -0.30, 0.30))
            return 0.0, da, dr

        if regime == "spiral_dive":
            # Completely uncommanded surfaces (autopilot disconnect, fixed trim)
            return 0.0, 0.0, 0.0

        raise ValueError(f"Unknown regime: {regime}")

    def rhs(_t: float, st: np.ndarray) -> np.ndarray:
        _, _, h, v, alpha, gamma, q_rate, beta, phi, p_rate, r_rate, chi, _ = st
        h_s = max(float(h), 0.0)
        v_s = max(float(v), 25.0)
        gamma_s = float(np.clip(gamma, -1.45, 1.45))
        phi_s = float(np.clip(phi, -1.45, 1.45))
        alpha_s = float(np.clip(alpha, -0.25, 0.30))
        beta_s = float(np.clip(beta, -0.40, 0.40))

        _, _, rho, a = wind.atmo_at(h_s)
        u_w, v_w = wind.wind_at(h_s)
        du_dh, dv_dh = wind.shear_at(h_s)

        de, da, dr = controls(h_s, v_s, alpha_s, gamma_s, q_rate, beta_s, phi_s, p_rate, r_rate, chi)

        q_dyn = 0.5 * rho * v_s * v_s
        cl = float(np.clip(derivs.cl0 + derivs.cl_alpha * alpha_s, params.cl_min, params.cl_max_clean))
        cd = params.drag_coeff(cl, mach=v_s / a, include_wave=include_wave_drag)
        cy = derivs.cy_beta * beta_s + derivs.cy_dr * dr

        lift = q_dyn * params.wing_area_m2 * cl
        drag = q_dyn * params.wing_area_m2 * cd
        side = q_dyn * params.wing_area_m2 * cy

        sin_g, cos_g = math.sin(gamma_s), math.cos(gamma_s)
        sin_c, cos_c = math.sin(chi), math.cos(chi)
        sin_p, cos_p = math.sin(phi_s), math.cos(phi_s)

        dh_dt = v_s * sin_g
        dx_dt = v_s * cos_g * sin_c + u_w
        dy_dt = v_s * cos_g * cos_c + v_w

        du_dt = du_dh * dh_dt
        dv_dt = dv_dh * dh_dt
        w_par = du_dt * sin_c + dv_dt * cos_c
        w_perp = du_dt * cos_c - dv_dt * sin_c

        dv_air_dt = -drag / params.mass_kg - G0 * sin_g - w_par * cos_g
        dgamma_dt = (lift * cos_p / params.mass_kg - G0 * cos_g + w_par * sin_g) / v_s
        cos_g_safe = max(abs(cos_g), 0.05) * (1.0 if cos_g >= 0 else -1.0)
        dchi_dt = (lift * sin_p / params.mass_kg - w_perp) / (v_s * cos_g_safe)

        # Exact wing-plane angle-of-attack rate
        dalpha_dt = q_rate - (lift - params.mass_kg * G0 * cos_g * cos_p) / (params.mass_kg * v_s)

        # Pitching moment (trimmed at alpha_trim when de=0)
        cm = (
            derivs.cm_alpha * (alpha_s - alpha_trim)
            + derivs.cm_q * (q_rate * params.mac_m / (2.0 * v_s))
            + derivs.cm_alphadot * (dalpha_dt * params.mac_m / (2.0 * v_s))
            + derivs.cm_de * de
        )
        dq_dt = (q_dyn * params.wing_area_m2 * params.mac_m / params.iyy_kgm2) * cm

        # Lateral-directional equations
        dbeta_dt = (side / params.mass_kg + G0 * cos_g * sin_p) / v_s - r_rate * math.cos(alpha_s) + p_rate * math.sin(alpha_s)
        # Scale Cl_r slightly with CL/CL_ref (physical dihedral-lift coupling)
        cl_r_eff = derivs.cl_r * (cl / max(cl_trim, 0.25))
        c_roll = (
            derivs.cl_beta * beta_s
            + derivs.cl_p * (p_rate * params.wingspan_m / (2.0 * v_s))
            + cl_r_eff * (r_rate * params.wingspan_m / (2.0 * v_s))
            + derivs.cl_da * da
            + cl_asym
        )
        c_yaw = (
            derivs.cn_beta * beta_s
            + derivs.cn_p * (p_rate * params.wingspan_m / (2.0 * v_s))
            + derivs.cn_r * (r_rate * params.wingspan_m / (2.0 * v_s))
            + derivs.cn_dr * dr
            + cn_asym
        )
        dp_dt = (q_dyn * params.wing_area_m2 * params.wingspan_m / params.ixx_kgm2) * c_roll
        dr_dt = (q_dyn * params.wing_area_m2 * params.wingspan_m / params.izz_kgm2) * c_yaw
        dphi_dt = p_rate + (q_rate * sin_p + r_rate * cos_p) * math.tan(gamma_s)

        dw_dt = (drag * v_s) / (params.mass_kg * G0)
        return np.array(
            [dx_dt, dy_dt, dh_dt, dv_air_dt, dalpha_dt, dgamma_dt, dq_dt, dbeta_dt, dphi_dt, dp_dt, dr_dt, dchi_dt, dw_dt],
            dtype=float,
        )

    def hit_ground(_t: float, st: np.ndarray) -> float:
        return float(st[2])

    hit_ground.terminal = True  # type: ignore[attr-defined]
    hit_ground.direction = -1.0  # type: ignore[attr-defined]

    events = [hit_ground]
    if stop_at_breakup:
        def hit_breakup(_t: float, st: np.ndarray) -> float:
            h_s = max(float(st[2]), 0.0)
            v_s = max(float(st[3]), 1.0)
            _, _, rho, a = wind.atmo_at(h_s)
            q_dyn = 0.5 * rho * v_s * v_s
            cl = float(np.clip(derivs.cl0 + derivs.cl_alpha * st[4], params.cl_min, params.cl_max_clean))
            n_load = (q_dyn * params.wing_area_m2 * cl) / (params.mass_kg * G0)
            margin_q = params.q_breakup_pa - q_dyn
            margin_m = (params.m_breakup - v_s / a) * 1e5
            margin_n = (params.n_ult_pos - abs(n_load)) * 1e4
            return min(margin_q, margin_m, margin_n)

        hit_breakup.terminal = True  # type: ignore[attr-defined]
        hit_breakup.direction = -1.0  # type: ignore[attr-defined]
        events.append(hit_breakup)

    sol = solve_ivp(
        rhs,
        (0.0, max_time_s),
        y0,
        method="DOP853",
        events=events,
        rtol=1e-6,
        atol=1e-8,
        max_step=2.0,
    )

    # Evaluate diagnostics across solution knots
    ts = sol.t
    ys = sol.y
    max_cas_kt = 0.0
    max_mach = 0.0
    max_n = 0.0
    max_sink_ms = 0.0
    max_bank_deg = 0.0
    vmo_mmo_exceeded = False
    structural_breakup = False
    breakup_alt_m: float | None = None

    for k in range(ys.shape[1]):
        h_k = max(float(ys[2, k]), 0.0)
        v_k = max(float(ys[3, k]), 1.0)
        a_k_ang = float(ys[4, k])
        g_k = float(ys[5, k])
        phi_k = float(ys[8, k])
        _, _, rho, a = wind.atmo_at(h_k)
        q_dyn = 0.5 * rho * v_k * v_k
        mach = v_k / a
        cas_kt = tas_to_cas(v_k, h_k, wind.atmo_at) / KT_TO_MS
        cl = float(np.clip(derivs.cl0 + derivs.cl_alpha * a_k_ang, params.cl_min, params.cl_max_clean))
        n_load = (q_dyn * params.wing_area_m2 * cl) / (params.mass_kg * G0)

        max_cas_kt = max(max_cas_kt, cas_kt)
        max_mach = max(max_mach, mach)
        max_n = max(max_n, abs(n_load))
        max_sink_ms = max(max_sink_ms, -v_k * math.sin(g_k))
        max_bank_deg = max(max_bank_deg, abs(math.degrees(phi_k)))

        if cas_kt > params.vmo_kt_cas or mach > params.mmo:
            vmo_mmo_exceeded = True
        if (not structural_breakup) and (
            q_dyn > params.q_breakup_pa
            or mach > params.m_breakup
            or n_load > params.n_ult_pos
            or n_load < params.n_ult_neg
        ):
            structural_breakup = True
            breakup_alt_m = h_k

    st_f = ys[:, -1]
    x_f, y_f, h_f, v_f, work_drag_m = float(st_f[0]), float(st_f[1]), max(float(st_f[2]), 0.0), float(st_f[3]), float(st_f[12])
    ground_range = math.hypot(x_f, y_f)
    cross_arc = x_f * ax_e + y_f * ax_n
    _, _, _, a_f = wind.atmo_at(h_f)
    e_sf = h_f + (v_f * v_f) / (2.0 * G0)
    energy_res = abs((e_sf - e_s0) + work_drag_m) / max(e_s0, 1.0)

    res = TrajectoryResult(
        model="ModelB_Coupled6DOF_DOP853",
        regime=regime,
        ground_range_m=ground_range,
        cross_arc_m=cross_arc,
        flight_time_s=float(ts[-1]),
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
    if return_history:
        return res, {"t": ts, "h": ys[2], "v": ys[3], "gamma": ys[5], "phi_deg": np.degrees(ys[8]), "x": ys[0], "y": ys[1]}
    return res
