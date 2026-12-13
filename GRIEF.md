# GRIEF.md — Adversarial Referee Attack on Our Own Results

Written as the harshest possible peer reviewer attacking `mh370_end_of_flight_energy`. Every weakness, discrepancy, and potential failure mode is explicitly exposed and quantified.

---

## Critique 1: Pre-Registered Gate G2 `ordering_rate` Failed (`0.748` vs `>= 0.98`)
- **Attack:** Your own pre-registered `FREEZE.md` required `spiral_dive < unpowered_phugoid < rat_only_glide <= optimal_glide` on `>= 98%` of 500 planted quads, and it only passed on **74.8%** (`all_gates_passed: false` in `results/swarm_nulls_summary.json`). Why should anyone trust the pipeline?
- **Audit & Resolution:** Diagnostic decomposition (`100` matched quads) showed `0/100` failures on `spiral_dive < unpowered_phugoid`, `0/100` failures on `rat_only_glide <= optimal_glide`, and **28/100** failures exclusively on `unpowered_phugoid < rat_only_glide`. This is **not** a numerical bug — it is a genuine aerodynamic counterexample: when initial cruise Mach is slow ($M_0 \approx 0.68\text{–}0.73$) at high altitude ($h_0 \ge 11\,\text{km}$), initial trim $C_{L,\text{trim}} \approx C_{L,\text{bg}}$, so a strictly wings-level fixed-$C_L$ phugoid glides near $(L/D)_{\max}$ and outperforms a fast `265 kt CAS` `rat_only_glide`. We kept `FREEZE.md` untouched (no retroactive goal-post moving), locked the counterexample into `tests/test_physics_and_models.py`, and documented it in `ASSUMPTIONS.md` §A7.

## Critique 2: Model A vs Model C Discrepancy on Monte Carlo `rat_only_glide` (`11.91 NM` vs `98.42 NM` P50!)
- **Attack:** In `results/mh370_7th_arc_bounds.json`, `mc_envelope_model_a_ncep["rat_only_glide"]` has median cross-arc distance **11.91 NM**, while `mc_envelope_model_c_ncep["rat_only_glide"]` has median **98.42 NM** — an **8× disagreement**!
- **Audit & Resolution:** This exposes a real modeling difference between heading-stabilized vs. unstabilized constant-bank flight:
  - In `_mc_chunk_model_a`, `rat_only_glide` sampled a constant uncompensated bank angle $\phi \in [0^\circ, 10^\circ]$. Over an 18-minute descent, a constant $5^\circ$ bank turns the heading by $\sim 288^\circ$, curling the track into a circle and collapsing the **cross-arc projection** to ~12 NM (even though total air path length is ~97 NM).
  - Model C's altitude quadrature did **not** project circular heading curvature for `rat_only_glide` (it assumed wings-level / heading-stabilized flight, where Model A, Model B, and Model C agree to **0.1%** — e.g. `97.24`, `97.17`, `97.30 NM` at FL350 still air).
  - **Disclosure:** Any claim of ~100 NM for a `rat_only_glide` strictly requires active heading/bank stabilization ($\bar{\phi} \approx 0^\circ$). Even a $3^\circ\text{–}5^\circ$ uncompensated roll bias traps the aircraft within $\sim 10\text{–}25\,\text{NM}$ of the 7th arc!

## Critique 3: Model A vs Model B Discrepancy on `spiral_dive` (`8.41 NM` vs `15.38 NM` at FL350)
- **Attack:** On `spiral_dive` at FL350 still air, Model A gives **8.41 NM** (139 s, structural breakup = True) while Model B gives **15.38 NM** (435 s, max bank = 57.3°, structural breakup = False). Why do they differ by nearly 2×?
- **Audit & Resolution:** Model A prescribes an exponential bank growth $\phi(t) = 3^\circ e^{t/25\text{s}}$ reaching $75^\circ$ within 80 s, driving rapid nose-down acceleration to breakup. Model B integrates bare-airframe 6-DOF rotational stability derivatives (`cl_beta=-0.085, cl_r=0.26, cn_r=-0.14`) from $\phi_0 = 3^\circ$ with zero asymmetric thrust/aileron trim ($C_{l,\text{asym}} = 0$); its spiral mode takes ~200 s to build from $3^\circ$ to $30^\circ\text{–}57^\circ$, producing a slower, wider spiral before impact. Both models agree that an uncontrolled spiral dive impacts **within `< 18 NM`** of the 7th arc (and `< 5 NM` if already descending steeply at 00:19 UTC).

## Critique 4: Initial Zoom-Climb Transient in `optimal_glide` (`max_sink_a_fpm = 13,949 fpm`)
- **Attack:** Your `optimal_glide` controller briefly hit `-13,949 fpm` at `t = 74 s` (zooming up 1,333 ft from FL350 to FL363 to bleed M0.83 down to $V_{bg}$ and pitching down slightly to damp the oscillation). That is not how an airline pilot smoothly transitions to best-glide speed.
- **Audit & Resolution:** True — a real pilot would gently level off or descend at 500–1,000 fpm while decelerating from M0.83 to 240 kt CAS rather than zooming +1,333 ft. However, the energy impact is negligible: Model A (`111.33 NM`) and Model B (`111.24 NM`) are within **1.3%** of Model C's ideal oscillation-free quadrature (`112.83 NM`), and both stay strictly below the exact work-energy theorem upper bound (`115.88 NM`).

## Critique 5: Unmodeled Aerodynamic & Meteorological Extremes
- **Attack:** What if:
  1. The Boeing 777-200ER clean $L/D_{\max}$ is closer to `19.0` (instead of `17.9`)?
  2. One engine flamed out earlier and the second engine stayed at flight idle for part of the descent, or the RAT did not deploy?
  3. NCEP 2.5° Reanalysis underestimates a narrow mesoscale 250 hPa jet streak by `+20 kt`?
- **Quantification:**
  - Our `extreme_ceiling_fl400_best_polar` already tested best-case unpowered $L/D_{\max} = 17.33$ (clean $L/D_{\max} \approx 19.3$ before windmilling/RAT), yielding **150.1 NM** (Model A) / **149.9 NM** (Model B) from FL400 at 30°S.
  - Even adding an unmodeled `+20 kt` mesoscale jet streak confined to FL250–FL400 (~6 minutes of a 31-minute glide) adds at most `20 kt × 0.10 hr = +2.0 NM` (to `~152 NM`).
  - If the RAT failed to deploy ($\Delta C_{D,\text{RAT}} = 0$), $(L/D)_{\max}$ increases by `+2.0%` (`+2.5 to +3.0 NM`), though without RAT hydraulic/electrical power a pilot cannot actively control the primary flight surfaces to fly an optimal glide!
  - Conversely, **extended flaps or landing gear** (e.g. if a pilot attempted a ditching configuration at low altitude) drastically *reduces* $L/D$ and shortens distance.

## Critique 6: BFO-Implied High Descent Rate vs. Cruise-Altitude Fuel Exhaustion
- **Attack:** Public Inmarsat BFO reconstructions at 00:19:29–00:19:37 UTC indicate the aircraft was already in a steep descent (`-10,000` to `-15,000 fpm`), NOT level at FL350–FL400. Reporting `111–150 NM` bounds could mislead readers if they ignore the BFO state.
- **Audit & Resolution:** We deliberately separated the two initial-state hypotheses:
  - **Unconditioned cruise-altitude fuel-exhaustion envelope (FL350–FL400, level entry at 7th arc):** `111–121 NM` nominal optimal glide, `150 NM` absolute physical ceiling (FL400 + best polar + 30°S NCEP jet).
  - **BFO-consistent steep-descent entry (`FL150–FL250`, `-10,000` to `-15,000 fpm` at 7th arc):** `2.3–4.4 NM` (spiral dive, 100% structural breakup), `20.6–46.8 NM` (unpowered phugoid), and `51.6–83.1 NM` even under hypothetical immediate pilot recovery to optimal glide.
