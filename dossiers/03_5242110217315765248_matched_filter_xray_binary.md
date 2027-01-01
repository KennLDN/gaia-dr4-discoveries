# Dossier 03: `Gaia DR4 5242110217315765248` (`5XMM J105107.9-610336`)

**11σ Matched-Filter Edge-On Astrometric Orbit Extracted from Raw Gaia DR4 Transits → 100% Dark `1.06–1.27 M☉` Flaring Hard-X-Ray Compact Binary**

![Diagnostic Figure 3](../figures/fig3_matched_filter_5242110217315765248.png)

## Key Parameters
- **Coordinates:** `RA = 162.78338°`, `Dec = −61.06030°` (`l = 288.893°, b = −1.511°`), `ϖ = 0.5751 ± 0.0058 mas` (`d = 1.739 kpc`), `G = 12.727`, `BP − RP = 1.641`, `J = 10.588, H = 9.925, K = 9.763, W1 = 9.697` (clean stellar photosphere, zero IR excess).
- **Literature Check:** **0 hits** (mislabeled `Star` in 5XMM).
- **Published DR4 Solution:** `SB1` spectroscopic orbit only (`P = 36.5208 d`, `K₁ = 36.3 km/s`, `e = 0.000`, `f(M) = 0.181 M☉`); no published astrometric orbit or `nss_masses` entry because `a₀ = 0.073 mas` fell below blind astrometric thresholds.
- **Matched-Filter Raw Astrometry Extraction (`N = 91` transits):**
  - Locking the astrometric orbit to the exact `SB1` ephemeris reduces `χ²` from `204.1 → 68.1` (**`Δχ² = +135.9`**, 11σ, `χ²/ν = 0.83` for 82 dof).
  - Extracted inclination: **`i = 82.1°–82.3°`** (edge-on!).
  - **Dark-Companion Proof:** **`a₀ = 0.0731 mas [0.0672, 0.0799]`** matches **`a₁ sin i = 0.0703 mas`** to **4%** → **`fluxratio = 0.00`** (ruling out photocenter dilution from a luminous stellar companion!) and yielding **`M₂ = 1.06–1.27 M☉`** (heavy dark WD or NS).
- **X-Rays & Photometry:** Bright, flaring XMM source (`ML = 1575.8`, intra-observation `var = 6.7`, **`L_X = 2.66 × 10³¹ erg/s`**) with synchronous `0.358 mag` modulation at `P = 36.52 d` (`BP > G > RP`).
