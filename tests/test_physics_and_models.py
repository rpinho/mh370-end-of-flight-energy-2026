"""Permanent pytest regression tests for Bugs #2-#4, physical counterexamples, and invariants."""

from __future__ import annotations

import math

import numpy as np

from src.model_a_3dof import simulate_3dof
from src.model_b_coupled_6dof import StabilityDerivatives, simulate_coupled_6dof
from src.model_c_energy_mc import energy_quadrature_glide, strict_still_air_upper_bound
from src.physics import (
    FT_TO_M,
    G0,
    AircraftParams,
    WindProfile,
    best_glide_tas,
    cas_to_tas,
    isa_atmosphere,
    tas_to_cas,
)


def test_compressible_cas_tas_roundtrip():
    """Exact isentropic compressible CAS <-> TAS round-trip across altitudes."""
    for h_m in (0.0, 3000.0, 8000.0, 10668.0, 12500.0):
        for v_tas in (110.0, 180.0, 240.0, 270.0):
            v_cas = tas_to_cas(v_tas, h_m)
            v_back = cas_to_tas(v_cas, h_m)
            assert abs(v_back - v_tas) < 1e-7


def test_bug2_model_b_bare_airframe_spiral_divergence():
    """Bug #2 regression: Model B bare-airframe spiral mode must naturally diverge in descent."""
    derivs = StabilityDerivatives()
    # Classical spiral instability criterion: Cl_r * Cn_beta > Cl_beta * Cn_r
    assert (derivs.cl_r * derivs.cn_beta) > (derivs.cl_beta * derivs.cn_r)

    h0 = 30000.0 * FT_TO_M
    v0 = 0.78 * isa_atmosphere(h0)[3]
    rb = simulate_coupled_6dof("spiral_dive", h0, v0, phi0_deg=3.0)
    assert rb.max_bank_deg > 25.0, f"Expected natural bank divergence > 25 deg, got {rb.max_bank_deg}"
    assert rb.energy_residual_rel < 1e-6


def test_bug3_model_a_optimal_glide_no_high_g_drag_waste():
    """Bug #3 regression: Model A optimal_glide must not pull >1.4g or lose >2.5% vs Model C."""
    p = AircraftParams()
    h0 = 35000.0 * FT_TO_M
    v0 = 0.83 * isa_atmosphere(h0)[3]
    ra = simulate_3dof("optimal_glide", h0, v0, params=p)
    rc = energy_quadrature_glide("optimal_glide", h0, v0, params=p)
    assert ra.max_load_factor_g <= 1.40
    rel_diff = abs(ra.cross_arc_m - rc.quadrature_cross_arc_m) / rc.quadrature_cross_arc_m
    assert rel_diff < 0.025
    assert ra.cross_arc_m <= rc.still_air_strict_upper_bound_m
    assert ra.energy_residual_rel < 1e-6


def test_bug4_model_b_trim_feedforward_eliminates_droop():
    """Bug #4 regression: Model B trim feedforward must match Model A within <0.5% on glide regimes."""
    p = AircraftParams()
    h0 = 30000.0 * FT_TO_M
    v0 = 0.78 * isa_atmosphere(h0)[3]
    for reg in ("optimal_glide", "rat_only_glide", "unpowered_phugoid"):
        ra = simulate_3dof(reg, h0, v0, params=p)
        rb = simulate_coupled_6dof(reg, h0, v0, params=p)
        rel_diff = abs(rb.cross_arc_m - ra.cross_arc_m) / ra.cross_arc_m
        assert rel_diff < 0.005, f"{reg}: Model A={ra.cross_arc_m:.1f}m vs Model B={rb.cross_arc_m:.1f}m ({rel_diff*100:.2f}%)"
        assert rb.energy_residual_rel < 1e-6


def test_analytic_constant_polar_still_air_exact_recovery():
    """All 3 models recover exact analytical still-air energy-glide distance within <0.25%."""
    p = AircraftParams()
    h0 = 9000.0
    v_bg0 = best_glide_tas(h0, p)
    v_bg_sl = best_glide_tas(0.0, p)
    exact_m = p.ld_max_subsonic * (h0 + (v_bg0 ** 2 - v_bg_sl ** 2) / (2.0 * G0))

    ra = simulate_3dof("optimal_glide", h0, v_bg0, params=p, include_wave_drag=False)
    rb = simulate_coupled_6dof("optimal_glide", h0, v_bg0, params=p, include_wave_drag=False)
    rc = energy_quadrature_glide("optimal_glide", h0, v_bg0, params=p, include_wave_drag=False)

    assert abs(ra.cross_arc_m - exact_m) / exact_m < 0.0025
    assert abs(rb.cross_arc_m - exact_m) / exact_m < 0.0025
    assert abs(rc.quadrature_cross_arc_m - exact_m) / exact_m < 0.0025
    assert ra.cross_arc_m <= strict_still_air_upper_bound(h0, v_bg0, p)


def test_phugoid_period_matches_lanchester():
    """Model B uncontrolled phugoid period must match Lanchester's sqrt(2)*pi*V/g within 5%."""
    _, hist = simulate_coupled_6dof("unpowered_phugoid", 9500.0, 230.0, return_history=True)
    t_u = np.arange(hist["t"][0], min(hist["t"][-1], 400.0), 1.0)
    v_u = np.interp(t_u, hist["t"], hist["v"])
    peaks = [i for i in range(5, len(v_u) - 5) if v_u[i] == np.max(v_u[i - 5 : i + 6])]
    assert len(peaks) >= 2
    t_obs = float(np.mean(np.diff(t_u[peaks[:4]])))
    t_lan = math.sqrt(2.0) * math.pi * float(np.mean(v_u)) / G0
    assert abs(t_obs - t_lan) / t_lan < 0.05


def test_counterexample_phugoid_can_exceed_fast_rat_glide_at_high_cl_trim():
    """Concrete counterexample: at high altitude & slow Mach where CL_trim ~ CL_bg,
    a strictly wings-level phugoid out-glides a fast 265 kt CAS RAT-only glide,
    while optimal_glide still strictly dominates both."""
    p = AircraftParams(mass_kg=195000.0)
    h0 = 11500.0
    v0 = 0.70 * isa_atmosphere(h0)[3]
    r_sp = simulate_3dof("spiral_dive", h0, v0, params=p, spiral_phi0_deg=3.0).cross_arc_m
    r_ph = simulate_3dof("unpowered_phugoid", h0, v0, params=p, bank_deg=0.0).cross_arc_m
    r_rat = simulate_3dof("rat_only_glide", h0, v0, params=p, target_cas_kt=265.0).cross_arc_m
    r_opt = simulate_3dof("optimal_glide", h0, v0, params=p).cross_arc_m
    assert r_ph > r_rat, "Expected counterexample: high-CL_trim wings-level phugoid > fast 265 kt RAT glide"
    assert r_sp < r_rat <= r_opt
    assert r_sp < r_ph <= r_opt * 1.005
