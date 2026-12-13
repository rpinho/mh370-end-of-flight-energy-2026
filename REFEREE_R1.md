# REFEREE_R1.md — Independent CLEAN_ROOM Referee Audit

- **Target Repository:** `rpinho/mh370-end-of-flight-energy-2026` (pre-release lane `mh370_end_of_flight_energy`)
- **Audited Commit:** `0278efc` (pre-freeze commit: `e5166f4`, implementation commit: `650712e`)
- **Audit Date (UTC):** 2026-12-13
- **Policy Notice:** **SOCIAL EMBARGO** — MH370 analysis remains strictly private; no X/social/public release without Ricardo's explicit green light.

## VERDICT: ACCEPT

All core physics, aerodynamic/ODE formulations, unit conversions, blinding/pre-freeze discipline, 4,500+ null/injection controls, bare `pytest` hygiene, and headline cross-arc bounds survive independent verification. Minor non-blocking disclosures (exact geodesic 7th-arc azimuths at 38°S–40°S, Model A-only coverage of steep-descent entries, and two 0.01–0.05 rounding/doc nits) are recorded below; none invalidate or understate any headline bound.

---

## 1. Blinding, Circularity & Pre-Freeze Audit — PASS
- `git diff e5166f4..0278efc -- FREEZE.md data/ncep_20140308_00z.json` is **empty**: neither the pre-registered protocol nor the raw NOAA PSL NCEP/NCAR Reanalysis 1 (`2014-03-08T00:00:00Z`) input file was modified after freeze.
- Independent SHA-256 recomputation of `data/ncep_20140308_00z.json` matches `17a069c6389ca11b` (`match: True`).
- When Gate G2 failed `ordering_rate` (`0.748` vs pre-registered `>= 0.98`), the authors did **not** move the goalposts in `FREEZE.md`; they preserved `all_gates_passed: false` in `results/swarm_nulls_summary.json`, proved the failure was a real aerodynamic counterexample (high-$C_{L,\text{trim}}$ wings-level phugoid out-gliding a fast 265 kt CAS RAT-only glide), documented it in `ASSUMPTIONS.md` §A7 and `GRIEF.md` §1, and locked it into `tests/test_physics_and_models.py`.

---

## 2. Bare `pytest` Hygiene & Headline Reproduction — PASS
- **Bare `pytest`:** `.venv/bin/pytest -v` (with no `PYTHONPATH` override, configured via `pyproject.toml`) passed **`9/9` in `3.49 s`**.
- **Control counts (`results/swarm_nulls_summary.json`):** `2,000` planted synthetic trajectories (500 quads × 4 regimes) + `2,000` scrambled null controls + `500` wind-coherence pairs (`1,000` trajectories) + `20` Model B spiral divergence runs + Model B phugoid check (`89.33 s` vs Lanchester `89.83 s`, `0.55%` error) + Gate G1 exact analytic recovery (`83.9729 NM` analytic vs `84.0141 / 84.0030 / 83.8321 NM` for Models A/B/C; energy residuals `3.61e-11` / `7.08e-15`). Zero upper-bound violations (`0/2,000` planted, `0/2,000` scrambled). Wind-coherence KS `= 0.766`, $p = 1.59 \times 10^{-144}$.
- **Independent spot-checks against `results/mh370_7th_arc_bounds.json` & `STATUS.md` (100% match):**
  - Extreme FL400 best-polar ceiling (`30°S, 96°E`, $L/D_{\max}=17.33$): Model A = **`150.06 NM`**, Model B = **`149.93 NM`**, Model C = **`147.35 NM`**, $t = 1900.5\,\text{s}$ (`31.7 min`).
  - Steep-descent 00:19 UTC spiral dive (`34°S` NCEP): `FL250 -10,000 fpm` = **`2.29 NM`** (`63.2 s`, breakup = `True`); `FL150 -15,000 fpm` = **`4.43 NM`** (`42.9 s`, breakup = `True`). (The non-monotonic increase from `2.29` to `4.43 NM` is physically real: the deeper helix from FL250 curls further back toward the 7th arc before impact.)
  - FL350 NCEP `20°S–40°S` spiral dive: **`8.9–9.8 NM`** (Model A), **`14.4–17.5 NM`** (Model B).
  - FL350 NCEP `20°S–40°S` RAT-only glide: **`100.3–105.8 NM`** (wings-level Model A) vs **`11.91 NM`** P50 in Model A MC with uncompensated `0–10°` constant bank (properly explained in `GRIEF.md` §2 as circular heading wrap-up).

---

## 3. Physics, ODE & Unit Verification — PASS
- **Units & compressible conversions (`src/physics.py`):** Exact ISA 1976 continuity at `11,000 m`, exact isentropic compressible `tas_to_cas` / `cas_to_tas` round-trip (`< 1e-7 m/s`), exact Lock drag-divergence relation (`M_crit = M_dd - 0.108`), exact bilinear interpolation indexing for descending `lats_deg` in `ncep_profile_at`.
- **Model A 3-DOF wind-shear ODEs (`src/model_a_3dof.py`):** Independently re-derived $\dot{\mathbf{V}}_a = \mathbf{F}/m - \dot{\mathbf{W}}$ in ENU coordinates; all three vertical wind-shear inertial terms (`-w_par * cos_g`, `+w_par * sin_g`, `-w_perp`) have exact signs and projections.
- **Model B 12-state coupled ODEs (`src/model_b_coupled_6dof.py`):** Genuinely independent solver (`scipy.integrate.solve_ivp` `DOP853`) with emergent longitudinal phugoid and bare-airframe spiral divergence (`Cl_r * Cn_beta > Cl_beta * Cn_r`). Standard widebody small-rate approximations (omitting gyroscopic cross-coupling `(Iyy-Izz)qr`, `Ixz`, and approximating `tan(theta) ~ tan(gamma)` in `dphi_dt`) are appropriate for slow transport modes and agree with Model A to `0.013%` on glide.
- **Model C work-energy quadrature (`src/model_c_energy_mc.py`):** Exact non-ODE energy-height derivative `dE_s/dh = 1 + (V/g) dV/dh` with initial kinetic-energy mismatch correction. Note that `wind_assisted_upper_bound_m` is an empirically conservative operational envelope (`0/2,000` violations) rather than a closed-form theorem in the presence of arbitrary vertical wind shear (already disclosed in `ASSUMPTIONS.md` §A4).

---

## 4. Non-Blocking Findings & Disclosures for Future Polish
1. **Approximate 7th-arc outward normal azimuths (`src/score_mh370.py`):** Hardcoded `ARC_CORRIDOR` azimuths (`118°–136°`) deviate from exact spherical geodesic outward normals from Inmarsat-3F1 (`0°N, 64.5°E`) by `-4.4°` at `20°S` (`113.6°`), `+3.2°` at `30°S` (`129.2°`), `+6.4°` at `34°S` (`136.4°`), `+10.1°` at `38°S` (`144.1°`), and `+12.5°` at `40°S` (`148.5°`). Independent check at `30°S` shows the extreme FL400 ceiling shifts by only **`-0.85 NM`** (`149.21 NM` exact vs `150.06 NM` reported), so the headline ceiling is slightly conservative. At `38°S–40°S`, exact normals reduce FL350 cross-arc tailwinds by `9–13 kt` (~3–4 NM shorter).
2. **Steep-descent entries (`high_descent_rate_0019_entries`):** Evaluated only on Model A (not cross-checked with Model B/C). Also, `FL150_15000fpm` initializes at `M = 0.82` (~424 kt CAS), which immediately triggers `structural_breakup = True` even for `optimal_glide`.
3. **Bottom-200 m NCEP pressure clamp:** `WindProfile.atmo_at(0.0)` clamps via `np.interp` to the `1000 hPa` geopotential level (`133–233 m` across the corridor) rather than extrapolating to `0 m` (~1.5% density underestimate over the final ~200 m of descent; negligible impact on total range).
4. **Minor threshold & doc nits:** `src/swarm_nulls.py` line 230 checks `g1_err_a_vs_c < 0.015` whereas `FREEZE.md` specifies `< 0.25%`, though the actual realized error (`0.2171%`) satisfies the strict `0.25%` gate and `tests/test_physics_and_models.py` enforces `< 0.25%` on all three models. `ASSUMPTIONS.md` §A1 cites `15.88` and `17.28` where `results/mh370_7th_arc_bounds.json` reports `15.89` (`15.8854`) and `17.33` (`17.3263`).
