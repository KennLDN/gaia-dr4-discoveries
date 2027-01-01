# Dossier 03: `Gaia DR4 5242110217315765248` (`5XMM J105107.9-610336`)

**11σ Matched-Filter Edge-On Astrometric Orbit Extracted from Raw Gaia DR4 Transits → `1.06–1.27 M☉` Optically Faint Companion in an X-Ray Giant Binary**

![Diagnostic Figure 3](../figures/fig3_matched_filter_5242110217315765248.png)

## Key Parameters
- **Coordinates:** `RA = 162.78338°`, `Dec = −61.06030°` (`l = 288.893°, b = −1.511°`), `ϖ = 0.5751 ± 0.0058 mas` (`d = 1.739 kpc`), `G = 12.727`, `BP − RP = 1.641`, `J = 10.588, H = 9.925, K = 9.763, W1 = 9.697` (clean stellar photosphere, zero IR excess).
- **Literature Check:** **0 hits** (mislabeled `Star` in 5XMM).
- **Published DR4 Solution:** `SB1` spectroscopic orbit only (`P = 36.5208 d`, `K₁ = 36.3 km/s`, `e = 0.000`, `f(M) = 0.181 M☉`); no published astrometric orbit or `nss_masses` entry because `a₀ = 0.073 mas` fell below blind astrometric thresholds.
- **Matched-Filter Raw Astrometry Extraction (`N = 91` transits):**
  - Locking the astrometric orbit to the exact `SB1` ephemeris reduces `χ²` from `204.1 → 68.1` (**`Δχ² = +135.9`**, 11σ, `χ²/ν = 0.83` for 82 dof); independent blind astrometric search also recovers `P = 36.5 d`.
  - Extracted inclination: **`i = 82.1°–82.3°`** (edge-on!).
  - **Flux Ratio & Caveat:** **`a₀ = 0.0731 mas [0.0672, 0.0799]`** matches **`a₁ sin i = 0.0703 mas`** within 4% (`fluxratio ≲ 0.1` at 1σ), yielding **`M₂ = 1.06–1.27 M☉`**. Note: because the visible primary is a luminous giant (`G = 12.73` at `1.74 kpc`), an ordinary `~1.1 M☉` main-sequence F/G star would contribute only a few percent of the optical light and also fit within ~1σ; thus the companion could be either a **heavy WD/NS** or a **normal MS star in an active RS CVn giant binary**.
- **X-Rays & Photometry:** Bright, variable XMM source (`ML = 1575.8`, intra-observation `var = 6.7`, **`L_X = 2.66 × 10³¹ erg/s`**) with synchronous `0.358 mag` modulation at `P = 36.52 d` (`BP > G > RP`).
