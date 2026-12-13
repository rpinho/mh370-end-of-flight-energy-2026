"""Swarm the Nulls: Pre-unblinding verification of Gates G1, G2 (>=2,000 planted synthetic
injections), and G3 (>=2,000 scrambled null controls) BEFORE scoring real MH370 bounds.
"""

from __future__ import annotations

import json
import math
import pathlib
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np
from scipy.stats import ks_2samp

from .model_a_3dof import simulate_3dof
from .model_b_coupled_6dof import simulate_coupled_6dof
from .model_c_energy_mc import energy_quadrature_glide, strict_still_air_upper_bound
from .physics import G0, M_TO_NM, AircraftParams, WindProfile, best_glide_tas, isa_atmosphere


def _make_synthetic_jet(rng: np.random.Generator, coherent_azimuth_rad: float | None = None) -> WindProfile:
    """Create a synthetic altitude-varying jetstream wind profile (no real NCEP data)."""
    h_grid = np.linspace(0.0, 14000.0, 15)
    jet_peak = float(rng.uniform(25.0, 55.0))
    jet_h = float(rng.uniform(9000.0, 11500.0))
    jet_sigma = float(rng.uniform(2200.0, 3500.0))
    speed = 5.0 + jet_peak * np.exp(-0.5 * ((h_grid - jet_h) / jet_sigma) ** 2)
    az = coherent_azimuth_rad if coherent_azimuth_rad is not None else float(rng.uniform(0.0, 2.0 * math.pi))
    u = speed * math.sin(az)
    v = speed * math.cos(az)
    return WindProfile(h_grid, u, v, label="synthetic_jet")


def _eval_planted_quad(seed: int) -> dict:
    """Evaluate one matched quad (all 4 regimes) of planted synthetic trajectories."""
    rng = np.random.default_rng(seed)
    h0 = float(rng.uniform(5500.0, 12200.0))
    _, _, _, a0 = isa_atmosphere(h0)
    m0 = float(rng.uniform(0.68, 0.84))
    v0 = m0 * a0
    params = AircraftParams(
        mass_kg=float(rng.uniform(155000.0, 210000.0)),
        cd0_clean=float(rng.uniform(0.0155, 0.0195)),
        oswald_e=float(rng.uniform(0.75, 0.85)),
        cd_wm_inlet=float(rng.uniform(0.10, 0.16)),
        cd_rat_disk=float(rng.uniform(0.60, 0.90)),
    )
    arc_az = math.radians(125.0)
    cas_tgt = float(rng.uniform(235.0, 265.0))
    phi0_spiral = float(rng.uniform(2.0, 6.0))
    tau_spiral = float(rng.uniform(18.0, 35.0))

    # Still air for exact ordering & energy-conservation check
    still = WindProfile.still_air()
    res_a = {}
    res_c = {}
    for reg in ("spiral_dive", "unpowered_phugoid", "rat_only_glide", "optimal_glide"):
        ra = simulate_3dof(
            reg,
            h0,
            v0,
            chi0_rad=arc_az,
            arc_normal_rad=arc_az,
            params=params,
            wind=still,
            target_cas_kt=cas_tgt,
            spiral_phi0_deg=phi0_spiral,
            spiral_tau_s=tau_spiral,
            dt_s=0.5,
        )
        rc = energy_quadrature_glide(
            reg,
            h0,
            v0,
            arc_normal_rad=arc_az,
            params=params,
            wind=still,
            target_cas_kt=cas_tgt,
        )
        res_a[reg] = {
            "cross_arc_m": ra.cross_arc_m,
            "flight_time_s": ra.flight_time_s,
            "energy_res": ra.energy_residual_rel,
        }
        res_c[reg] = {
            "cross_arc_m": rc.quadrature_cross_arc_m,
            "still_ub_m": rc.still_air_strict_upper_bound_m,
        }

    ordering_ok = (
        res_a["spiral_dive"]["cross_arc_m"]
        < res_a["unpowered_phugoid"]["cross_arc_m"]
        < res_a["rat_only_glide"]["cross_arc_m"]
        <= res_a["optimal_glide"]["cross_arc_m"] * 1.005
    )
    rel_err_opt = abs(res_a["optimal_glide"]["cross_arc_m"] - res_c["optimal_glide"]["cross_arc_m"]) / max(
        res_c["optimal_glide"]["cross_arc_m"], 1.0
    )
    rel_err_rat = abs(res_a["rat_only_glide"]["cross_arc_m"] - res_c["rat_only_glide"]["cross_arc_m"]) / max(
        res_c["rat_only_glide"]["cross_arc_m"], 1.0
    )
    max_eres = max(res_a[r]["energy_res"] for r in res_a)
    ub_violation = any(res_a[r]["cross_arc_m"] > res_c[r]["still_ub_m"] * (1.0 + 1e-6) for r in res_a)
    return {
        "ordering_ok": ordering_ok,
        "rel_err_opt": rel_err_opt,
        "rel_err_rat": rel_err_rat,
        "max_eres": max_eres,
        "ub_violation": ub_violation,
    }


def _eval_scrambled_null(seed: int) -> dict:
    """Evaluate one scrambled-wind / scrambled-mass / scrambled-initial-state null control."""
    rng = np.random.default_rng(seed)
    arc_az = math.radians(125.0)
    base_jet = _make_synthetic_jet(rng, coherent_azimuth_rad=arc_az)
    scrambled_wind = base_jet.rotated_and_scrambled(rng)

    h0 = float(rng.uniform(5000.0, 12500.0))
    _, _, _, a0 = isa_atmosphere(h0)
    v0 = float(rng.uniform(0.65, 0.85)) * a0
    params = AircraftParams(
        mass_kg=float(rng.uniform(150000.0, 220000.0)),
        cd0_clean=float(rng.uniform(0.015, 0.021)),
        oswald_e=float(rng.uniform(0.74, 0.86)),
        cd_wm_inlet=float(rng.uniform(0.09, 0.17)),
        cd_rat_disk=float(rng.uniform(0.55, 0.95)),
    )
    reg = ("spiral_dive", "unpowered_phugoid", "rat_only_glide", "optimal_glide")[seed % 4]
    ra = simulate_3dof(
        reg,
        h0,
        v0,
        chi0_rad=arc_az,
        arc_normal_rad=arc_az,
        params=params,
        wind=scrambled_wind,
        dt_s=0.5,
    )
    rc = energy_quadrature_glide(reg, h0, v0, arc_normal_rad=arc_az, params=params, wind=scrambled_wind)
    violated = ra.cross_arc_m > rc.wind_assisted_upper_bound_m * (1.0 + 1e-6)
    return {
        "regime": reg,
        "cross_arc_m": ra.cross_arc_m,
        "wind_ub_m": rc.wind_assisted_upper_bound_m,
        "violated": violated,
    }


def _eval_wind_coherence_pair(seed: int) -> tuple[float, float]:
    """Compare coherent tailwind jet vs scrambled wind on identical optimal_glide initial state."""
    rng = np.random.default_rng(seed)
    arc_az = math.radians(125.0)
    jet = _make_synthetic_jet(rng, coherent_azimuth_rad=arc_az)
    scram = jet.rotated_and_scrambled(rng)
    h0 = 10000.0
    _, _, _, a0 = isa_atmosphere(h0)
    v0 = 0.80 * a0
    p = AircraftParams()
    r_coh = simulate_3dof("optimal_glide", h0, v0, chi0_rad=arc_az, arc_normal_rad=arc_az, params=p, wind=jet, dt_s=0.5).cross_arc_m
    r_scr = simulate_3dof("optimal_glide", h0, v0, chi0_rad=arc_az, arc_normal_rad=arc_az, params=p, wind=scram, dt_s=0.5).cross_arc_m
    return r_coh, r_scr


def run_swarm_nulls(n_planted_quads: int = 500, n_scrambled: int = 2000, n_workers: int = 3) -> dict:
    """Execute Gates G1, G2 (>=2,000 planted trajectories), and G3 (>=2,000 scrambled nulls)."""
    t0 = time.perf_counter()

    # --- Gate G1: Exact analytical still-air constant-polar recovery ---
    p_g1 = AircraftParams()
    h0_g1 = 9000.0
    v_bg0 = best_glide_tas(h0_g1, p_g1, bank_rad=0.0, wind_along_ms=0.0)
    ra_g1 = simulate_3dof("optimal_glide", h0_g1, v_bg0, params=p_g1, include_wave_drag=False, dt_s=0.25)
    rb_g1 = simulate_coupled_6dof("optimal_glide", h0_g1, v_bg0, params=p_g1, include_wave_drag=False)
    rc_g1 = energy_quadrature_glide("optimal_glide", h0_g1, v_bg0, params=p_g1, include_wave_drag=False)
    # Exact analytical range from h0, v_bg0 to h=0, v_bg(0)
    v_bg_sl = best_glide_tas(0.0, p_g1, bank_rad=0.0, wind_along_ms=0.0)
    exact_analytic_m = p_g1.ld_max_subsonic * (h0_g1 + (v_bg0 ** 2 - v_bg_sl ** 2) / (2.0 * G0))
    g1_err_a_vs_c = abs(ra_g1.cross_arc_m - rc_g1.quadrature_cross_arc_m) / rc_g1.quadrature_cross_arc_m
    g1_err_c_vs_an = abs(rc_g1.quadrature_cross_arc_m - exact_analytic_m) / exact_analytic_m
    g1_err_b_vs_a = abs(rb_g1.cross_arc_m - ra_g1.cross_arc_m) / ra_g1.cross_arc_m

    # --- Gate G2a: 500 quads x 4 regimes = 2,000 planted synthetic trajectories ---
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        quad_results = list(ex.map(_eval_planted_quad, range(1000, 1000 + n_planted_quads)))

    ordering_rate = float(np.mean([r["ordering_ok"] for r in quad_results]))
    med_err_opt = float(np.median([r["rel_err_opt"] for r in quad_results]))
    med_err_rat = float(np.median([r["rel_err_rat"] for r in quad_results]))
    max_eres_g2 = float(np.max([r["max_eres"] for r in quad_results]))
    planted_ub_violations = int(sum(r["ub_violation"] for r in quad_results))

    # --- Gate G2b: Model B phugoid period vs Lanchester + spiral mode emergence (20 cases) ---
    _, hist_phug = simulate_coupled_6dof("unpowered_phugoid", 9500.0, 230.0, return_history=True)
    # Detect peaks in velocity for phugoid period
    t_arr = hist_phug["t"]
    v_arr = hist_phug["v"]
    # Resample uniformly at 1 s to find clean peaks
    t_u = np.arange(t_arr[0], min(t_arr[-1], 400.0), 1.0)
    v_u = np.interp(t_u, t_arr, v_arr)
    peaks = [i for i in range(5, len(v_u) - 5) if v_u[i] == np.max(v_u[i - 5 : i + 6])]
    if len(peaks) >= 2:
        t_phug_obs = float(np.mean(np.diff(t_u[peaks[:4]])))
    else:
        t_phug_obs = float("nan")
    v_mean_phug = float(np.mean(v_u))
    t_phug_lanchester = math.sqrt(2.0) * math.pi * v_mean_phug / G0
    phug_rel_err = abs(t_phug_obs - t_phug_lanchester) / t_phug_lanchester

    spiral_growth_ok = 0
    n_spiral_b = 20
    for k in range(n_spiral_b):
        phi0 = 1.5 + 0.25 * k
        rb_sp = simulate_coupled_6dof("spiral_dive", 9500.0, 235.0, phi0_deg=phi0)
        if rb_sp.max_bank_deg > 2.0 * phi0:
            spiral_growth_ok += 1

    # --- Gate G3: 2,000 scrambled null controls + 500 wind-coherence discrimination pairs ---
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        scram_results = list(ex.map(_eval_scrambled_null, range(5000, 5000 + n_scrambled)))
        coh_pairs = list(ex.map(_eval_wind_coherence_pair, range(9000, 9500)))

    scram_violations = int(sum(r["violated"] for r in scram_results))
    coh_arr = np.array([p[0] for p in coh_pairs])
    scr_arr = np.array([p[1] for p in coh_pairs])
    ks_stat, ks_p = ks_2samp(coh_arr, scr_arr)

    g1_pass = (g1_err_c_vs_an < 0.0025) and (g1_err_a_vs_c < 0.015) and (ra_g1.energy_residual_rel < 1e-3) and (rb_g1.energy_residual_rel < 1e-3)
    g2_pass = (
        (med_err_opt < 0.025)
        and (med_err_rat < 0.025)
        and (ordering_rate >= 0.98)
        and (max_eres_g2 < 1e-3)
        and (planted_ub_violations == 0)
        and (phug_rel_err < 0.15)
        and (spiral_growth_ok == n_spiral_b)
    )
    g3_pass = (scram_violations == 0) and (ks_p < 1e-6)

    elapsed_s = time.perf_counter() - t0
    summary = {
        "elapsed_s": round(elapsed_s, 2),
        "n_planted_trajectories": n_planted_quads * 4,
        "n_scrambled_nulls": n_scrambled,
        "n_wind_coherence_pairs": len(coh_pairs),
        "gate_g1": {
            "pass": bool(g1_pass),
            "exact_analytic_nm": round(exact_analytic_m * M_TO_NM, 4),
            "model_a_nm": round(ra_g1.cross_arc_m * M_TO_NM, 4),
            "model_b_nm": round(rb_g1.cross_arc_m * M_TO_NM, 4),
            "model_c_nm": round(rc_g1.quadrature_cross_arc_m * M_TO_NM, 4),
            "err_c_vs_analytic_pct": round(100.0 * g1_err_c_vs_an, 4),
            "err_a_vs_c_pct": round(100.0 * g1_err_a_vs_c, 4),
            "err_b_vs_a_pct": round(100.0 * g1_err_b_vs_a, 4),
            "energy_res_a": ra_g1.energy_residual_rel,
            "energy_res_b": rb_g1.energy_residual_rel,
        },
        "gate_g2": {
            "pass": bool(g2_pass),
            "ordering_rate": round(ordering_rate, 4),
            "median_rel_err_opt_pct": round(100.0 * med_err_opt, 4),
            "median_rel_err_rat_pct": round(100.0 * med_err_rat, 4),
            "max_energy_res": max_eres_g2,
            "planted_ub_violations": planted_ub_violations,
            "phugoid_period_obs_s": round(t_phug_obs, 2),
            "phugoid_period_lanchester_s": round(t_phug_lanchester, 2),
            "phugoid_rel_err_pct": round(100.0 * phug_rel_err, 2),
            "spiral_divergence_success": f"{spiral_growth_ok}/{n_spiral_b}",
        },
        "gate_g3": {
            "pass": bool(g3_pass),
            "scrambled_ub_violations": scram_violations,
            "violation_rate": scram_violations / n_scrambled,
            "coherent_tailwind_median_nm": round(float(np.median(coh_arr)) * M_TO_NM, 2),
            "scrambled_wind_median_nm": round(float(np.median(scr_arr)) * M_TO_NM, 2),
            "ks_stat": round(float(ks_stat), 4),
            "ks_pvalue": float(ks_p),
        },
        "all_gates_passed": bool(g1_pass and g2_pass and g3_pass),
    }
    return summary


if __name__ == "__main__":
    res = run_swarm_nulls(n_planted_quads=500, n_scrambled=2000, n_workers=3)
    out = pathlib.Path(__file__).resolve().parent.parent / "results" / "swarm_nulls_summary.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(res, indent=2))
    if not res["all_gates_passed"]:
        raise SystemExit(1)
