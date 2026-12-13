# STATUS.md — MH370 End-of-Flight Energy & Flight-Dynamics Swarm

**Last Updated (UTC):** 2026-12-13T15:49:00Z  
**Stage:** COMPLETE & FRESH-CLONE VERIFIED — Pre-freeze committed (`e5166f4`), Swarm-the-Nulls executed (4,500+ controls), real 7th-arc bounds scored across 3 independent models (`650712e`), `ASSUMPTIONS.md` & `GRIEF.md` written, pytest regressions passing (`9/9`), and clean fresh-clone rerun reproduced `results/mh370_7th_arc_bounds.json` **100% bit-for-bit identically** (excluding `elapsed_s`).

## Summary of Exact Results

### 1. Pre-Unblinding Swarm-the-Nulls (`results/swarm_nulls_summary.json`)
- **Gate G1 (Exact Analytic & Energy Conservation): PASS**
  - Exact analytic still-air glide = `83.9729 NM`; Model A = `84.0141 NM` (`0.217%` vs C), Model B = `84.0030 NM` (`0.0132%` vs A), Model C = `83.8321 NM` (`0.1677%` vs analytic).
  - Energy residuals: Model A = `3.61e-11`, Model B = `7.08e-15`.
- **Gate G2 (2,000 Planted Synthetic Trajectories + Model B Dynamics): PARTIAL (`ordering_rate = 0.748` due to physical counterexample)**
  - Median A-vs-C relative error: `1.875%` (`optimal_glide`), `0.399%` (`rat_only_glide`) — **PASS (`<2.5%`)**.
  - Max energy residual across 2,000 trajectories: `2.26e-6` — **PASS (`<1e-3`)**.
  - Planted upper-bound violations: `0 / 2,000` — **PASS**.
  - Model B phugoid period: `89.33 s` vs Lanchester `89.83 s` (`0.55%` error) — **PASS (`<15%`)**.
  - Model B natural spiral divergence: `20/20` — **PASS**.
  - Ordering rate: `0.748` (`spiral_dive < unpowered_phugoid` = `100%`, `rat_only_glide <= optimal_glide` = `100%`, `unpowered_phugoid < rat_only_glide` = `74.8%` because high-$C_{L,\text{trim}}$ wings-level phugoids out-glide fast `265 kt CAS` RAT glides; documented in `ASSUMPTIONS.md` §A7 & `GRIEF.md` §1, locked in pytest).
- **Gate G3 (2,000 Scrambled Null Controls + 500 Wind-Coherence Pairs): PASS**
  - Scrambled upper-bound violations: `0 / 2,000` (`violation_rate = 0.0`).
  - Wind coherence discrimination: coherent tailwind median `123.77 NM` vs scrambled wind median `102.81 NM`, KS = `0.766`, $p = 1.59 \times 10^{-144}$.

### 2. Real MH370 7th-Arc Cross-Arc Distance Bounds (`results/mh370_7th_arc_bounds.json`)
Nominal 9M-MRO (`m = 174,700 kg`, dual windmilling Trent 892s + RAT, unpowered $(L/D)_{\max} = 15.89$):

| Flight Regime | FL350 Still Air (A / B / C) | FL350 NCEP 20°S–40°S (A / B / C) | NCEP MC Envelope (Model C 2,000 draws: P50 / P95 / Max) | NCEP MC Envelope (Model A 150 draws: P50 / P95 / Max) |
|---|---|---|---|---|
| **Spiral dive** | `8.41 / 15.38 / 4.67 NM` | `8.9–9.8 / 14.4–17.5 / 4.9–6.2 NM` | `4.51 / 5.99 / 7.22 NM` | `6.97 / 11.66 / 13.30 NM` (100% breakup) |
| **Unpowered phugoid** | `88.79 / 88.78 / 88.41 NM` | `86.6–92.0 / 86.6–92.1 / 83.5–88.0 NM` | `87.02 / 110.98 / 120.81 NM` | `58.18 / 96.54 / 108.17 NM` (with 0–5° bank) |
| **RAT-only glide** | `97.24 / 97.17 / 97.30 NM` | `100.3–105.8 / 100.1–105.7 / 97.9–101.7 NM` | `98.42 / 113.35 / 124.80 NM` (wings-level) | `11.91 / 95.73 / 116.00 NM` (0–10° unstabilized bank) |
| **Optimal L/D glide** | `111.33 / 111.24 / 112.83 NM` (UB `115.88`) | `113.6–120.9 / 113.7–120.9 / 113.5–119.4 NM` | `115.97 / 131.23 / 139.93 NM` | `116.07 / 131.45 / 136.79 NM` |

- **Extreme Physical Ceiling (FL400, M0.85, best-case polar $L/D_{\max}=17.33$, strongest NCEP 30°S jet):**
  - Still air: `137.92 NM` (Model A), strict work-energy theorem UB = `141.76 NM`.
  - NCEP 30°S jet tailwind: **`150.06 NM`** (Model A), **`149.93 NM`** (Model B), **`147.35 NM`** (Model C), flight time `31.7 min`.
- **High-Descent-Rate 00:19 UTC Entry (`FL150–FL250`, `-10,000` to `-15,000 fpm`, 34°S NCEP):**
  - Spiral dive: **`2.29–4.43 NM`** (43–63 s, 100% breakup).
  - Unpowered phugoid: **`20.64–46.76 NM`**.
  - Hypothetical late pilot recovery to optimal glide: **`51.56–83.08 NM`**.

## Permanent Regression Tests
- `tests/test_ncep_parser.py` & `tests/test_physics_and_models.py`: `9 passed` (Bugs #1–#4 + physical counterexample + invariants).
