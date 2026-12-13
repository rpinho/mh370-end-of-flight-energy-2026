# FREEZE.md — Pre-Registered Protocol & Pass Gates

**Timestamp (UTC):** 2026-12-13T15:02:00Z  
**Lane:** `mh370_end_of_flight_energy` (strictly blind, clean-room, private)  
**Blinding Status:** No target-scoring statistics on real MH370 7th-arc parameters have been executed prior to this commit. Only raw public NCEP/NCAR Reanalysis 1 atmospheric data (2014-03-08 00:00 UTC) has been downloaded and verified.

---

## 1. Scientific Question
Bound the exact maximum and regime-specific cross-arc impact distance from the 7th arc (post-fuel-exhaustion / post-00:19 UTC) for a Boeing 777-200ER (9M-MRO, Rolls-Royce Trent 892 engines) across four distinct flight regimes:
1. **Spiral dive** (uncontrolled lateral-directional bank divergence after autopilot disconnect)
2. **Unpowered phugoid** (uncontrolled longitudinal oscillation, wings-level or near-wings-level, fixed trim)
3. **RAT-only glide** (unpowered glide with dual windmilling Trent 892s + deployed RAT at operational best-glide/relight IAS schedule, shallow/zero bank)
4. **Pilot-controlled optimal L/D glide** (active optimal speed-to-fly schedule $V_{\text{opt}}(h, W)$ exploiting NCEP 2014-03-08 00Z Southern Indian Ocean winds, subject to aerodynamic and structural limits)

---

## 2. Frozen Public Inputs
- **Aircraft (Boeing 777-200ER, 9M-MRO):**
  - Wing area $S = 427.8\,\text{m}^2$, wingspan $b = 60.93\,\text{m}$, $AR = 8.678$, MAC $\bar{c} = 7.60\,\text{m}$
  - Zero Fuel Weight $m_{\text{ZFW}} = 174,369\,\text{kg}$; post-exhaustion mass $m \in [174,369, 175,500]\,\text{kg}$ (nominal $174,700\,\text{kg}$)
  - Structural limits: $V_{\text{mo}} = 330\,\text{kt CAS}$ ($169.77\,\text{m/s}$), $M_{\text{mo}} = 0.87$, dive/breakup envelope $V_D = 385\,\text{kt CAS}$, $M_D = 0.94$, ultimate load factor $n_{\text{ult}} = +3.75\,g / -1.5\,g$, dynamic-pressure breakup threshold $q_{\text{ult}} = \frac{1}{2}\rho_0 (220\,\text{m/s})^2 \approx 29,645\,\text{Pa}$ ($\approx 428\,\text{kt EAS}$)
  - Clean drag polar: $C_{D0,\text{clean}} = 0.0170 \pm 0.0015$, Oswald $e = 0.80 \pm 0.04$ ($k = 1/(\pi AR e)$), Lock 4th-power transonic wave drag above $M_{\text{crit}}$
  - Dual windmilling Trent 892 ($d_{\text{fan}} = 2.794\,\text{m}$, $2 A_{\text{fan}} = 12.262\,\text{m}^2$): $\Delta C_{D,\text{wm}} = (2 A_{\text{fan}}/S) C_{D,\text{inlet}}$ with $C_{D,\text{inlet}} = 0.13 \pm 0.03 \implies \Delta C_{D,\text{wm}} \approx 0.00373$
  - Deployed RAT ($d_{\text{RAT}} = 0.80\,\text{m}$, $A_{\text{RAT}} = 0.503\,\text{m}^2$): $\Delta C_{D,\text{RAT}} = (A_{\text{RAT}}/S) C_{D,\text{disk}}$ with $C_{D,\text{disk}} = 0.75 \pm 0.15 \implies \Delta C_{D,\text{RAT}} \approx 0.00088$
- **Atmosphere & Winds:**
  - ISA 1976 standard atmosphere (baseline still-air reference)
  - Raw NOAA PSL NCEP/NCAR Reanalysis 1 (`data/ncep_20140308_00z.json`, SHA-256 `17a069c6389ca11b...`) for `2014-03-08T00:00:00Z`, `lat` $-15^\circ$ to $-45^\circ$, `lon` $75^\circ\text{E}$ to $115^\circ\text{E}$, `level` $1000\text{–}150\,\text{hPa}$.
- **7th-Arc Initial Conditions (at 00:19:29 UTC):**
  - Baseline cruise-altitude envelope (if fuel exhaustion occurs at/near 7th arc): $h_0 \in [30,000, 40,000]\,\text{ft}$ (nominal FL350 = $35,000\,\text{ft} = 10,668\,\text{m}$), $M_0 \in [0.80, 0.85]$ (nominal $M_0 = 0.83$).
  - Steep-descent 7th-arc scenario (consistent with high-descent-rate BFO at 00:19:29–00:19:37 UTC): $h_0 \in [15,000, 35,000]\,\text{ft}$, initial descent rate $V_{z0} \in [-15,000, -3,000]\,\text{fpm}$.
  - Both initial-state scenarios are evaluated and reported separately so the upper bound is strictly unconditioned on BFO interpretation.

---

## 3. Three Genuinely Independent Models
1. **Model A (`src/model_a_3dof.py`):** 3-DOF point-mass equations of motion $(x, y, h, V, \gamma, \chi)$ with vertical wind shear, integrated via fixed-step 4th-order Runge-Kutta ($\Delta t = 0.25\,\text{s}$).
2. **Model B (`src/model_b_coupled_6dof.py`):** 12-state coupled longitudinal phugoid + lateral-directional spiral-dive rigid-body ODE solver $(x, y, h, V, \alpha, \theta, q, \beta, \phi, p, r, \psi)$ using B777-200ER inertia and aerodynamic stability derivatives, integrated via `scipy.integrate.solve_ivp(..., method="DOP853")`.
3. **Model C (`src/model_c_energy_mc.py`):** Non-ODE work-energy theorem upper-bound quadrature ($ds_{\text{air}} = \frac{1}{n}(L/D)(-dE_s)$) + altitude-sliced wind-assisted energy integral + Monte Carlo envelope estimator over bank/pitch/wind/drag distributions.

---

## 4. Pre-Registered Injection & Null Pass Gates (MUST PASS BEFORE REAL SCORING)
- **Gate G1 (Exact Energy Conservation & Analytical Still-Air Recovery):**
  - On constant-polar still-air synthetic injections, Model A and Model C must agree with the analytical energy-range solution to `< 0.25%` relative error.
  - Energy residual $|\Delta E_s + \frac{1}{mg}\int D\,ds| / E_{s,0} < 10^{-3}$ on all Model A and Model B still-air trajectories.
- **Gate G2 (Planted Synthetic Injection Swarm, $N \ge 2,000$):**
  - Across $N = 2,000$ synthetic planted trajectories spanning all 4 regimes (500 per regime):
    - Median absolute relative error between Model A and Model C on glide regimes (`rat_only_glide`, `optimal_glide`) must be `< 2.5%`.
    - Strict physical ordering (`spiral_dive < unpowered_phugoid < rat_only_glide <= optimal_glide` in still air for matched $(h_0, V_0, m)$) must hold on `>= 98%` of paired injections.
    - Model B uncontrolled phugoid period must match Lanchester's analytical approximation $T_{\text{ph}} \approx \sqrt{2}\pi V / g$ within `15%`, and spiral-dive mode must exhibit positive exponential bank growth ($\lambda_{\text{spiral}} > 0$) without prescribed $\phi(t)$.
- **Gate G3 (Scrambled Null Control Swarm, $N \ge 2,000$):**
  - Across $N = 2,000$ scrambled-wind / scrambled-mass / scrambled-initial-state null controls:
    - **Zero energy-bound violations:** `0 / 2,000` trajectories in Model A or Model B may exceed the Model C analytical energy upper bound (still-air or matched wind-envelope bound), i.e., `violation_rate == 0.0`.
    - **Wind-coherence discrimination:** Coherent SIO westerly jetstream tailwinds must produce statistically distinguishable cross-arc range shift relative to azimuth-scrambled wind nulls (two-sample KS $p < 10^{-6}$).

---

## 5. Pre-Registered Reporting Outputs
After all gates G1–G3 pass, run the frozen pipeline on the real MH370 7th-arc parameter space and report exact cross-arc distance bounds (in NM and km; median, P95, P99, and strict physical maximum) by:
- Flight regime (`spiral_dive`, `unpowered_phugoid`, `rat_only_glide`, `optimal_glide`)
- Model (Model A, Model B, Model C)
- Wind condition (still air vs. NCEP 2014-03-08 00Z SIO 7th-arc profiles)
- Initial state (FL350 cruise-entry vs. FL400 extreme-ceiling vs. high-descent-rate 00:19 UTC entry)
