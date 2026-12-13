"""Score real MH370 (9M-MRO, Boeing 777-200ER, Trent 892) post-00:19 UTC / 7th-arc
cross-arc impact distance bounds across all 4 flight regimes and 3 independent models.

Executed ONLY after FREEZE.md commit and Swarm-the-Nulls (Gates G1-G3) verification.
"""

from __future__ import annotations

import json
import math
import pathlib
import time
from concurrent.futures import ProcessPoolExecutor

import numpy as np

from .model_a_3dof import simulate_3dof
from .model_b_coupled_6dof import simulate_coupled_6dof
from .model_c_energy_mc import energy_quadrature_glide
from .physics import (
    FT_TO_M,
    M_TO_NM,
    AircraftParams,
    WindProfile,
    isa_atmosphere,
    load_ncep_profiles,
    ncep_profile_at,
)

# Representative 7th-arc corridor coordinates (lat_deg, lon_deg, outward_arc_normal_deg)
ARC_CORRIDOR = [
    (-20.0, 102.5, 118.0),
    (-25.0, 99.5, 122.0),
    (-30.0, 96.0, 126.0),
    (-34.0, 92.5, 130.0),
    (-38.0, 88.5, 134.0),
    (-40.0, 86.0, 136.0),
]

REGIMES = ("spiral_dive", "unpowered_phugoid", "rat_only_glide", "optimal_glide")


def _mc_chunk_model_c(args: tuple[str, int, int]) -> list[dict]:
    """Run a chunk of Model C Monte Carlo quadrature draws for one regime over NCEP 7th arc."""
    regime, seed_start, n_draws = args
    ds = load_ncep_profiles()
    profiles = [(ncep_profile_at(ds, lat, lon), math.radians(az)) for lat, lon, az in ARC_CORRIDOR]
    rng = np.random.default_rng(seed_start)
    out = []
    for _ in range(n_draws):
        wp, az = profiles[int(rng.integers(0, len(profiles)))]
        h0_ft = float(rng.uniform(30000.0, 40000.0))
        h0_m = h0_ft * FT_TO_M
        _, _, _, a0 = wp.atmo_at(h0_m)
        m0 = float(rng.uniform(0.80, 0.85))
        v0 = m0 * a0
        params = AircraftParams(
            mass_kg=float(rng.uniform(174369.0, 175500.0)),
            cd0_clean=float(rng.uniform(0.0155, 0.0185)),
            oswald_e=float(rng.uniform(0.76, 0.84)),
            cd_wm_inlet=float(rng.uniform(0.10, 0.16)),
            cd_rat_disk=float(rng.uniform(0.60, 0.90)),
        )
        cas_tgt = float(rng.uniform(235.0, 270.0))
        bank = (
            float(rng.uniform(45.0, 75.0))
            if regime == "spiral_dive"
            else (float(rng.uniform(0.0, 10.0)) if regime == "rat_only_glide" else float(rng.uniform(0.0, 5.0)) if regime == "unpowered_phugoid" else 0.0)
        )
        rc = energy_quadrature_glide(
            regime,
            h0_m,
            v0,
            arc_normal_rad=az,
            params=params,
            wind=wp,
            target_cas_kt=cas_tgt,
            bank_deg=bank,
            n_slices=120,
        )
        out.append(
            {
                "cross_arc_nm": rc.quadrature_cross_arc_m * M_TO_NM,
                "air_range_nm": rc.quadrature_air_range_m * M_TO_NM,
                "still_ub_nm": rc.still_air_strict_upper_bound_m * M_TO_NM,
                "wind_ub_nm": rc.wind_assisted_upper_bound_m * M_TO_NM,
                "flight_time_s": rc.quadrature_flight_time_s,
            }
        )
    return out


def _mc_chunk_model_a(args: tuple[str, int, int]) -> list[dict]:
    """Run a chunk of Model A 3-DOF RK4 Monte Carlo trajectories over NCEP 7th arc."""
    regime, seed_start, n_draws = args
    ds = load_ncep_profiles()
    profiles = [(ncep_profile_at(ds, lat, lon), math.radians(az)) for lat, lon, az in ARC_CORRIDOR]
    rng = np.random.default_rng(seed_start)
    out = []
    for _ in range(n_draws):
        wp, az = profiles[int(rng.integers(0, len(profiles)))]
        h0_ft = float(rng.uniform(30000.0, 40000.0))
        h0_m = h0_ft * FT_TO_M
        _, _, _, a0 = wp.atmo_at(h0_m)
        m0 = float(rng.uniform(0.80, 0.85))
        v0 = m0 * a0
        params = AircraftParams(
            mass_kg=float(rng.uniform(174369.0, 175500.0)),
            cd0_clean=float(rng.uniform(0.0155, 0.0185)),
            oswald_e=float(rng.uniform(0.76, 0.84)),
            cd_wm_inlet=float(rng.uniform(0.10, 0.16)),
            cd_rat_disk=float(rng.uniform(0.60, 0.90)),
        )
        cas_tgt = float(rng.uniform(235.0, 270.0))
        bank = float(rng.uniform(0.0, 10.0)) if regime == "rat_only_glide" else (float(rng.uniform(0.0, 5.0)) if regime == "unpowered_phugoid" else 0.0)
        phi0_sp = float(rng.uniform(1.5, 8.0))
        tau_sp = float(rng.uniform(15.0, 35.0))
        ra = simulate_3dof(
            regime,
            h0_m,
            v0,
            chi0_rad=az,
            arc_normal_rad=az,
            params=params,
            wind=wp,
            target_cas_kt=cas_tgt,
            bank_deg=bank,
            spiral_phi0_deg=phi0_sp,
            spiral_tau_s=tau_sp,
            dt_s=0.5,
        )
        out.append(
            {
                "cross_arc_nm": ra.cross_arc_m * M_TO_NM,
                "ground_range_nm": ra.ground_range_m * M_TO_NM,
                "flight_time_s": ra.flight_time_s,
                "max_cas_kt": ra.max_cas_kt,
                "max_mach": ra.max_mach,
                "max_descent_fpm": ra.max_descent_rate_fpm,
                "vmo_mmo_exceeded": ra.vmo_mmo_exceeded,
                "structural_breakup": ra.structural_breakup,
            }
        )
    return out


def _percentiles(vals: list[float]) -> dict:
    arr = np.asarray(vals, dtype=float)
    return {
        "p05_nm": round(float(np.percentile(arr, 5)), 2),
        "p50_nm": round(float(np.percentile(arr, 50)), 2),
        "p95_nm": round(float(np.percentile(arr, 95)), 2),
        "p99_nm": round(float(np.percentile(arr, 99)), 2),
        "max_nm": round(float(np.max(arr)), 2),
        "min_nm": round(float(np.min(arr)), 2),
    }


def run_mh370_scoring(n_workers: int = 3) -> dict:
    t0 = time.perf_counter()
    ds = load_ncep_profiles()
    p_nom = AircraftParams()

    # 1. Deterministic 3-model comparison: FL350, M0.83, Still Air ISA
    h350 = 35000.0 * FT_TO_M
    _, _, _, a350 = isa_atmosphere(h350)
    v350 = 0.83 * a350
    az_nom = math.radians(130.0)
    still = WindProfile.still_air()

    det_still = {}
    for reg in REGIMES:
        ra = simulate_3dof(reg, h350, v350, chi0_rad=az_nom, arc_normal_rad=az_nom, params=p_nom, wind=still, spiral_phi0_deg=3.0, spiral_tau_s=25.0)
        rb = simulate_coupled_6dof(reg, h350, v350, chi0_rad=az_nom, arc_normal_rad=az_nom, params=p_nom, wind=still, phi0_deg=3.0)
        rc = energy_quadrature_glide(reg, h350, v350, arc_normal_rad=az_nom, params=p_nom, wind=still)
        det_still[reg] = {
            "model_a_nm": round(ra.cross_arc_m * M_TO_NM, 2),
            "model_b_nm": round(rb.cross_arc_m * M_TO_NM, 2),
            "model_c_nm": round(rc.quadrature_cross_arc_m * M_TO_NM, 2),
            "model_c_strict_ub_nm": round(rc.still_air_strict_upper_bound_m * M_TO_NM, 2),
            "flight_time_a_s": round(ra.flight_time_s, 1),
            "flight_time_b_s": round(rb.flight_time_s, 1),
            "vmo_mmo_exceeded_a": ra.vmo_mmo_exceeded,
            "structural_breakup_a": ra.structural_breakup,
            "vmo_mmo_exceeded_b": rb.vmo_mmo_exceeded,
            "structural_breakup_b": rb.structural_breakup,
            "max_bank_b_deg": round(rb.max_bank_deg, 1),
            "max_sink_a_fpm": round(ra.max_descent_rate_fpm, 0),
        }

    # 2. Deterministic 3-model comparison along NCEP 2014-03-08 00Z 7th arc (FL350, M0.83)
    det_ncep_by_lat = {}
    for lat, lon, az_deg in ARC_CORRIDOR:
        wp = ncep_profile_at(ds, lat, lon)
        az = math.radians(az_deg)
        _, _, _, a_loc = wp.atmo_at(h350)
        v_loc = 0.83 * a_loc
        row = {}
        for reg in REGIMES:
            ra = simulate_3dof(reg, h350, v_loc, chi0_rad=az, arc_normal_rad=az, params=p_nom, wind=wp, spiral_phi0_deg=3.0, spiral_tau_s=25.0)
            rb = simulate_coupled_6dof(reg, h350, v_loc, chi0_rad=az, arc_normal_rad=az, params=p_nom, wind=wp, phi0_deg=3.0)
            rc = energy_quadrature_glide(reg, h350, v_loc, arc_normal_rad=az, params=p_nom, wind=wp)
            row[reg] = {
                "model_a_nm": round(ra.cross_arc_m * M_TO_NM, 2),
                "model_b_nm": round(rb.cross_arc_m * M_TO_NM, 2),
                "model_c_nm": round(rc.quadrature_cross_arc_m * M_TO_NM, 2),
                "wind_ub_nm": round(rc.wind_assisted_upper_bound_m * M_TO_NM, 2),
            }
        det_ncep_by_lat[f"{lat:.0f}S_{lon:.1f}E"] = row

    # 3. Extreme Ceiling Physical Upper Bound (FL400, M0.85, best-case polar, 30S strongest NCEP jet)
    h400 = 40000.0 * FT_TO_M
    wp_30s = ncep_profile_at(ds, -30.0, 96.0)
    az_30s = math.radians(126.0)
    _, _, _, a400 = wp_30s.atmo_at(h400)
    v400 = 0.85 * a400
    p_best = AircraftParams(
        mass_kg=174369.0,
        cd0_clean=0.0155,
        oswald_e=0.84,
        cd_wm_inlet=0.10,
        cd_rat_disk=0.60,
    )
    ra_ext = simulate_3dof("optimal_glide", h400, v400, chi0_rad=az_30s, arc_normal_rad=az_30s, params=p_best, wind=wp_30s)
    rb_ext = simulate_coupled_6dof("optimal_glide", h400, v400, chi0_rad=az_30s, arc_normal_rad=az_30s, params=p_best, wind=wp_30s)
    rc_ext = energy_quadrature_glide("optimal_glide", h400, v400, arc_normal_rad=az_30s, params=p_best, wind=wp_30s)
    # Also still-air extreme ceiling
    ra_ext_still = simulate_3dof("optimal_glide", h400, 0.85 * isa_atmosphere(h400)[3], params=p_best, wind=still)
    rc_ext_still = energy_quadrature_glide("optimal_glide", h400, 0.85 * isa_atmosphere(h400)[3], params=p_best, wind=still)

    extreme_ceiling = {
        "ld_max_best_polar": round(p_best.ld_max_subsonic, 2),
        "still_air_model_a_nm": round(ra_ext_still.cross_arc_m * M_TO_NM, 2),
        "still_air_strict_ub_nm": round(rc_ext_still.still_air_strict_upper_bound_m * M_TO_NM, 2),
        "ncep_30S_model_a_nm": round(ra_ext.cross_arc_m * M_TO_NM, 2),
        "ncep_30S_model_b_nm": round(rb_ext.cross_arc_m * M_TO_NM, 2),
        "ncep_30S_model_c_nm": round(rc_ext.quadrature_cross_arc_m * M_TO_NM, 2),
        "ncep_30S_wind_strict_ub_nm": round(rc_ext.wind_assisted_upper_bound_m * M_TO_NM, 2),
        "flight_time_s": round(ra_ext.flight_time_s, 1),
    }

    # 4. High-descent-rate 00:19 UTC entry (consistent with steep BFO at 00:19:29-00:19:37 UTC)
    # Test representative states: (h0_ft, vz_fpm) at 34S NCEP wind
    wp_34s = ncep_profile_at(ds, -34.0, 92.5)
    az_34s = math.radians(130.0)
    steep_entries = {}
    for h_ft, vz_fpm in [(30000, -5000), (25000, -10000), (20000, -14000), (15000, -15000)]:
        hm = h_ft * FT_TO_M
        _, _, _, al = wp_34s.atmo_at(hm)
        vl = 0.82 * al
        vz_ms = vz_fpm / 196.8503937
        gamma0 = math.asin(max(-0.85, min(-0.02, vz_ms / vl)))
        key = f"FL{h_ft//100}_{abs(vz_fpm)}fpm"
        steep_entries[key] = {}
        for reg in ("spiral_dive", "unpowered_phugoid", "optimal_glide"):
            ra_s = simulate_3dof(reg, hm, vl, gamma0_rad=gamma0, chi0_rad=az_34s, arc_normal_rad=az_34s, params=p_nom, wind=wp_34s, spiral_phi0_deg=15.0, spiral_tau_s=15.0)
            steep_entries[key][reg] = {
                "model_a_nm": round(ra_s.cross_arc_m * M_TO_NM, 2),
                "flight_time_s": round(ra_s.flight_time_s, 1),
                "structural_breakup": ra_s.structural_breakup,
            }

    # 5. Monte Carlo Envelopes over NCEP 7th-Arc Corridor (Model C: 2,000 draws/regime; Model A: 150 draws/regime)
    mc_c_summary = {}
    mc_a_summary = {}
    with ProcessPoolExecutor(max_workers=n_workers) as ex:
        c_tasks = [(reg, 20000 + 1000 * i, 2000) for i, reg in enumerate(REGIMES)]
        c_res = list(ex.map(_mc_chunk_model_c, c_tasks))
        a_tasks = [(reg, 30000 + 1000 * i, 150) for i, reg in enumerate(REGIMES)]
        a_res = list(ex.map(_mc_chunk_model_a, a_tasks))

    for reg, draws_c, draws_a in zip(REGIMES, c_res, a_res):
        mc_c_summary[reg] = {
            "n_draws": len(draws_c),
            "cross_arc": _percentiles([d["cross_arc_nm"] for d in draws_c]),
            "air_range": _percentiles([d["air_range_nm"] for d in draws_c]),
            "strict_still_ub_max_nm": round(max(d["still_ub_nm"] for d in draws_c), 2),
            "strict_wind_ub_max_nm": round(max(d["wind_ub_nm"] for d in draws_c), 2),
        }
        mc_a_summary[reg] = {
            "n_draws": len(draws_a),
            "cross_arc": _percentiles([d["cross_arc_nm"] for d in draws_a]),
            "vmo_mmo_exceed_rate": round(float(np.mean([d["vmo_mmo_exceeded"] for d in draws_a])), 3),
            "breakup_rate": round(float(np.mean([d["structural_breakup"] for d in draws_a])), 3),
            "median_flight_time_s": round(float(np.median([d["flight_time_s"] for d in draws_a])), 1),
        }

    elapsed = time.perf_counter() - t0
    return {
        "elapsed_s": round(elapsed, 2),
        "nominal_aircraft": {
            "mass_kg": p_nom.mass_kg,
            "cd0_clean": p_nom.cd0_clean,
            "delta_cd_wm": round(p_nom.delta_cd_wm, 5),
            "delta_cd_rat": round(p_nom.delta_cd_rat, 5),
            "cd0_total_unpowered": round(p_nom.cd0_total, 5),
            "ld_max_unpowered": round(p_nom.ld_max_subsonic, 2),
        },
        "deterministic_fl350_still_air": det_still,
        "deterministic_fl350_ncep_by_lat": det_ncep_by_lat,
        "extreme_ceiling_fl400_best_polar": extreme_ceiling,
        "high_descent_rate_0019_entries": steep_entries,
        "mc_envelope_model_c_ncep": mc_c_summary,
        "mc_envelope_model_a_ncep": mc_a_summary,
    }


if __name__ == "__main__":
    res = run_mh370_scoring(n_workers=3)
    out = pathlib.Path(__file__).resolve().parent.parent / "results" / "mh370_7th_arc_bounds.json"
    out.parent.mkdir(parents=True, exist_ok=True)
    out.write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(res, indent=2))
