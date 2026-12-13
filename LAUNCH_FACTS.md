> **SOCIAL EMBARGO: no X/social until Ricardo's green light**

# LAUNCH_FACTS.md — MH370 End-of-Flight Energy & Flight-Dynamics Bounds

## Embargo & Communication Policy
- **SOCIAL EMBARGO: no X/social until Ricardo's green light.**
- Do **not** post to X, Instagram, TikTok, LinkedIn, or any other social media platform until Ricardo explicitly lifts the embargo.
- Do **not** contact any search operator, government agency, aviation authority, or family group.

## Verification & Authorship Facts
- **Author:** Ricardo Pinho (ORCID: `0009-0006-2744-2599`)
- **AI-Assistance Disclosure:** Directed by Ricardo Pinho; analysis and independent blind CLEAN_ROOM refereeing performed by AI agents; numbers reproduced bit-for-bit from a fresh clone. Not externally peer-reviewed.
- **Referee Verdict:** `VERDICT: ACCEPT` (`REFEREE_R1.md`, blind `CLEAN_ROOM` audit).
- **Regression Tests:** Bare `pytest -v` passes `9/9`.
- **Pre-Freeze Integrity:** `FREEZE.md` and `data/ncep_20140308_00z.json` (SHA-256 prefix `17a069c6389ca11b`) frozen prior to unblinding.
- **GitHub Repository:** https://github.com/rpinho/mh370-end-of-flight-energy-2026
- **Zenodo DOI:** https://doi.org/10.5281/zenodo.25162220 (Record: https://zenodo.org/records/25162220; Concept DOI: `10.5281/zenodo.25162219`)

## Key Verified Numbers (7th-Arc Cross-Arc Distance)
Nominal 9M-MRO (`m = 174,700 kg`, dual windmilling Trent 892s + deployed RAT, unpowered $(L/D)_{\max} = 15.89$):

- **FL350 still air (Models A / B / C):**
  - Spiral dive: `8.41 / 15.38 / 4.67 NM`
  - Unpowered phugoid: `88.79 / 88.78 / 88.41 NM`
  - RAT-only glide (wings-level): `97.24 / 97.17 / 97.30 NM`
  - Optimal L/D glide: `111.33 / 111.24 / 112.83 NM` (strict work-energy UB `115.88 NM`)
- **FL350 NCEP 2014-03-08 00Z (`20°S–40°S`, Models A / B / C):**
  - Spiral dive: `8.9–9.8 / 14.4–17.5 / 4.9–6.2 NM`
  - Unpowered phugoid: `86.6–92.0 / 86.6–92.1 / 83.5–88.0 NM`
  - RAT-only glide (wings-level): `100.3–105.8 / 100.1–105.7 / 97.9–101.7 NM`
  - Optimal L/D glide: `113.6–120.9 / 113.7–120.9 / 113.5–119.4 NM`
- **Extreme physical ceiling (`FL400`, `M0.85`, best-case polar $(L/D)_{\max} = 17.33$, strongest NCEP 30°S jet):**
  - Still air: `137.92 NM` (Model A), strict work-energy UB `141.76 NM`
  - NCEP 30°S tailwind: `150.06 NM` (Model A), `149.93 NM` (Model B), `147.35 NM` (Model C), flight time `31.7 min`
- **BFO-consistent steep-descent entry at 00:19 UTC (`FL150–FL250`, `-10,000` to `-15,000 fpm`, 34°S NCEP, Model A):**
  - Spiral dive: `2.29–4.43 NM` (`43–63 s`, 100% structural breakup)
  - Unpowered phugoid: `20.64–46.76 NM`
  - Hypothetical immediate pilot recovery to optimal glide: `51.56–83.08 NM`
- **Important disclosures (see `GRIEF.md` & `REFEREE_R1.md`):**
  - Gate G2 `ordering_rate = 0.748` (real aerodynamic counterexample: high-$C_{L,\text{trim}}$ wings-level phugoid out-gliding fast 265 kt CAS RAT-only glide; `FREEZE.md` kept untouched).
  - Unstabilized `0–10°` constant bank during RAT-only glide curls the heading and reduces Model A MC P50 cross-arc projection to `11.91 NM` (vs `98.42 NM` wings-level).
  - Exact spherical geodesic 7th-arc outward normals shift the 30°S FL400 extreme ceiling by `-0.85 NM` (`149.21 NM` vs `150.06 NM`), so the reported ceiling is slightly conservative.
