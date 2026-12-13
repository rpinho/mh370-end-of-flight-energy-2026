# MH370 End-of-Flight Energy & Flight-Dynamics Bounds (7th Arc)

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25162220.svg)](https://doi.org/10.5281/zenodo.25162220)

Independent, pre-registered flight-dynamics and work-energy bounding of post-fuel-exhaustion / post-00:19 UTC cross-arc impact distance from the Inmarsat 7th arc for a Boeing 777-200ER (9M-MRO, Rolls-Royce Trent 892 engines) using real NOAA PSL NCEP/NCAR Reanalysis 1 Southern Indian Ocean winds (`2014-03-08 00:00 UTC`).

> **Scope & Status:** Computational flight-dynamics bounding study. Independent blind `CLEAN_ROOM` referee audit (`REFEREE_R1.md`) returned **`VERDICT: ACCEPT`**. This is **not** externally peer-reviewed and does **not** claim a specific crash location.
>
> **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.

---

## Summary of Results

All results are computed across three genuinely independent physical formulations for nominal 9M-MRO (`m = 174,700 kg`, dual windmilling Trent 892s + deployed RAT, unpowered $(L/D)_{\max} = 15.89$):

1. **Model A (`src/model_a_3dof.py`):** 3-DOF point-mass equations of motion with exact vertical wind-shear inertial terms (fixed-step RK4, $\Delta t = 0.25\,\text{s}$).
2. **Model B (`src/model_b_coupled_6dof.py`):** 12-state coupled longitudinal phugoid + bare-airframe lateral-directional spiral-dive ODE solver (`scipy.integrate.solve_ivp`, `DOP853`).
3. **Model C (`src/model_c_energy_mc.py`):** Non-ODE work-energy theorem quadrature + altitude-sliced wind-assisted energy integral + Monte Carlo envelope estimator.

### Real MH370 7th-Arc Cross-Arc Distance Bounds (`results/mh370_7th_arc_bounds.json`)

| Flight Regime | FL350 Still Air (A / B / C) | FL350 NCEP 20°S–40°S (A / B / C) | NCEP MC Envelope (Model C, 2,000 draws: P50 / P95 / Max) | NCEP MC Envelope (Model A, 150 draws: P50 / P95 / Max) |
|---|---|---|---|---|
| **Spiral dive** | `8.41 / 15.38 / 4.67 NM` | `8.9–9.8 / 14.4–17.5 / 4.9–6.2 NM` | `4.51 / 5.99 / 7.22 NM` | `6.97 / 11.66 / 13.30 NM` (100% breakup) |
| **Unpowered phugoid** | `88.79 / 88.78 / 88.41 NM` | `86.6–92.0 / 86.6–92.1 / 83.5–88.0 NM` | `87.02 / 110.98 / 120.81 NM` | `58.18 / 96.54 / 108.17 NM` (with 0–5° bank) |
| **RAT-only glide** | `97.24 / 97.17 / 97.30 NM` | `100.3–105.8 / 100.1–105.7 / 97.9–101.7 NM` | `98.42 / 113.35 / 124.80 NM` (wings-level) | `11.91 / 95.73 / 116.00 NM` (0–10° unstabilized bank) |
| **Optimal L/D glide** | `111.33 / 111.24 / 112.83 NM` (UB `115.88`) | `113.6–120.9 / 113.7–120.9 / 113.5–119.4 NM` | `115.97 / 131.23 / 139.93 NM` | `116.07 / 131.45 / 136.79 NM` |

- **Extreme Physical Ceiling (FL400, M0.85, best-case unpowered polar $(L/D)_{\max} = 17.33$, strongest NCEP 30°S jet):**
  - Still air: `137.92 NM` (Model A), strict work-energy theorem upper bound = `141.76 NM`.
  - NCEP 30°S jet tailwind: **`150.06 NM`** (Model A), **`149.93 NM`** (Model B), **`147.35 NM`** (Model C), flight time `31.7 min`.
- **BFO-Consistent High-Descent-Rate 00:19 UTC Entry (`FL150–FL250`, `-10,000` to `-15,000 fpm`, 34°S NCEP, Model A):**
  - Spiral dive: **`2.29–4.43 NM`** (`43–63 s`, 100% structural breakup).
  - Unpowered phugoid: **`20.64–46.76 NM`**.
  - Hypothetical immediate pilot recovery to optimal glide: **`51.56–83.08 NM`**.

### Pre-Unblinding Verification (`results/swarm_nulls_summary.json`)

- **Gate G1 (Exact Analytic & Energy Conservation): PASS** — Exact still-air glide `83.9729 NM` vs Model A `84.0141 NM`, Model B `84.0030 NM`, Model C `83.8321 NM`; energy residuals `3.61e-11` (Model A) and `7.08e-15` (Model B).
- **Gate G2 (2,000 Planted Synthetic Trajectories + Model B Dynamics): PARTIAL** — Zero upper-bound violations (`0/2,000`), median A-vs-C error `1.875%` (`optimal_glide`) and `0.399%` (`rat_only_glide`), Model B phugoid period `89.33 s` vs Lanchester `89.83 s` (`0.55%`), bare-airframe spiral divergence `20/20`. Pre-registered `ordering_rate` was `0.748` (vs `>= 0.98`) because of a real aerodynamic counterexample (high-$C_{L,\text{trim}}$ wings-level phugoid out-gliding a fast 265 kt CAS RAT-only glide); `FREEZE.md` was preserved untouched, and the counterexample is documented in `ASSUMPTIONS.md` §A7, `GRIEF.md` §1, and locked in `tests/test_physics_and_models.py`.
- **Gate G3 (2,000 Scrambled Null Controls + 500 Wind-Coherence Pairs): PASS** — `0/2,000` upper-bound violations; coherent tailwind median `123.77 NM` vs scrambled wind `102.81 NM` (KS `= 0.766`, $p = 1.59 \times 10^{-144}$).

---

## Repository Structure

- `FREEZE.md` — Pre-registered protocol, frozen inputs, and pass gates (committed before unblinding).
- `ASSUMPTIONS.md` — Explicit audit of every physical, aerodynamic, meteorological, and numerical assumption (proof or counterexample).
- `GRIEF.md` — Adversarial self-critique documenting discrepancies, limitations, and sensitivities.
- `REFEREE_R1.md` — Independent blind `CLEAN_ROOM` referee audit (`VERDICT: ACCEPT`).
- `STATUS.md` — Summary of exact numbers and reproducibility status.
- `LAUNCH_FACTS.md` — Verified release facts and embargo notice.
- `src/` — Independent flight-dynamics models (`model_a_3dof.py`, `model_b_coupled_6dof.py`, `model_c_energy_mc.py`), physics/ISA/NCEP utilities (`physics.py`, `fetch_ncep.py`), null/injection harness (`swarm_nulls.py`), and 7th-arc scorer (`score_mh370.py`).
- `tests/` — Permanent regression suite (`9/9` passing).
- `data/ncep_20140308_00z.json` — Bundled raw NOAA PSL NCEP/NCAR Reanalysis 1 (`2014-03-08T00:00:00Z`, SHA-256 `17a069c6389ca11b...`) for full offline reproducibility.
- `results/` — Exact machine-readable outputs (`swarm_nulls_summary.json`, `mh370_7th_arc_bounds.json`).

---

## Offline Reproduction

Requires Python 3.10+ with `numpy`, `scipy`, and `pytest`.

```bash
python3 -m venv .venv
source .venv/bin/activate
pip install numpy scipy pytest

# Run regression tests (9/9)
pytest -v

# Reproduce pre-unblinding null & injection controls
python -m src.swarm_nulls

# Reproduce real 7th-arc bounds (offline using bundled NCEP data)
python -m src.score_mh370
```

---

## License

Dual-licensed (see `LICENSE`):
- **Code** (`src/`, `tests/`, `pyproject.toml`): **MIT License**
- **Documentation & Data** (`*.md`, `data/`, `results/`): **CC-BY-4.0** (NCEP/NCAR Reanalysis 1 data provided by NOAA PSL, Boulder, Colorado, USA, public domain)

## Citation

If you use this software, data, or analysis, please cite:

> Pinho, R. (2026). *MH370 End-of-Flight Energy & Flight-Dynamics Bounds (7th Arc)* (Version 1.0.0). Zenodo. https://doi.org/10.5281/zenodo.25162220 (Concept DOI: `10.5281/zenodo.25162219`)

See `CITATION.cff` for machine-readable metadata.
