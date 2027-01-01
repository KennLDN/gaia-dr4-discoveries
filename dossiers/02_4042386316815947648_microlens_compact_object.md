# Dossier 02: `Gaia DR4 4042386316815947648` (`OGLE-2015-BLG-0142`)

**Independent Raw-Transit Check of the Isolated Compact-Object / Black Hole Microlens Candidate `OGLE-2015-BLG-0142`**

![Diagnostic Figure 2](../figures/fig2_microlens_4042386316815947648.png)

## Prior Public Work & Attribution
- **OGLE-IV Discovery (2015):** Flagged in 2015 as **`OGLE-2015-BLG-0142`** (`RA = 17:56:35.58, Dec = −33:56:22.6`, `t_E = 239.8 ± 1.8 d`, peak `2015-12-16`).
- **December 2026 Gaia DR4 Public Reports:** Already publicly analyzed as an isolated compact-object / black hole candidate across multiple Zenodo releases:
  - Advait Paliwal (2026-12-03, [zenodo.org/records/24771867](https://zenodo.org/records/24771867))
  - Nolan Andrews, Melissa Andrews & Gabriella Andrews (2026-12-08, [zenodo.org/records/24982014](https://zenodo.org/records/24982014))
  - Sean Russell (2026-12-11, [zenodo.org/records/25082084](https://zenodo.org/records/25082084))
  - Arman Ghavami (2026-12-13, [zenodo.org/records/25138229](https://zenodo.org/records/25138229)) — noting that using the published OGLE-IV parallax (`π_E ≈ 0.058`) rather than Gaia DR4's `π_E = 0.162 ± 0.045` yields **`M_L ≈ 5.8 M☉`** (black hole regime) instead of `2.07 ± 0.80 M☉`.

## Key Parameters (Gaia DR4 Only)
- **Coordinates:** `RA = 269.14822°`, `Dec = −33.93964°` (`l = 356.886°, b = −4.564°`), `G = 18.970`, `BP − RP = 1.710`.
- **Photometric Microlens (`gaiadr4.vari_microlensing`):**
  - Einstein crossing time: **`t_E = 236.85 ± 7.49 d`** (`t_max = 2165.42` = Dec 2015, peak `+1.59 mag`).
  - Blending fraction: **`f_s,G = 1.000 ± 0.057`** (consistent with an unblended / dark lens). A single main-sequence star of `2.07 M☉` at `~1.8 kpc` would outshine the `G = 18.97` background source by several magnitudes even with bulge extinction, and is strongly excluded.
  - Microlensing parallax: `π_E,N = −0.154 ± 0.047`, `π_E,E = +0.052 ± 0.029` → **`π_E = 0.162 ± 0.045` (`3.6σ`, `χ²/ν = 0.27`)**.
- **Astrometric Deflection & Lens Mass:**
  - Einstein angular radius: **`θ_E = 2.732 ± 0.725 mas` (`3.8σ`, `χ²/ν = 3.00`)**.
  - Relativistic lens mass: $M_L = \theta_E / (8.144\,\pi_E) = \mathbf{2.07 \pm 0.80\,M_\odot}$ at **$d_L \approx 1.8\text{ kpc}$** (assuming an `~8 kpc` bulge source).
- **Direct Raw-Transit Verification (`EPOCH_ASTROMETRY_4042386316815947648.csv`, reproduced by `scripts/reproduce_analysis.py`):**
  - Baseline 5-parameter fit (`|t − t_max| > 400 d`, `N = 43`): `χ²/ν = 2.36`.
  - In-event (`|t − t_max| ≤ 400 d`, `N = 11`): `χ²/N = 7.73` (`> 3×` jump in reduced `χ²`), with coherent along-scan deflections from `−3.09σ` (`−0.89 mas`) at `−43 d` pre-peak to `+4.68σ` (`+1.72 mas`) at `+125 d` post-peak (plus a `+5.22σ` / `+2.40 mas` transit at `−255 d` on an antiparallel `ψ = +137°` scan). Note that 1D along-scan residuals `ΔAL` depend on each transit's scan position angle `ψ`, which is modeled directly in the official DR4 2D astrometric microlensing solution (`θ_E = 2.732 ± 0.725 mas`).

## Follow-Up
In 2027 (`11.1 yr` post-peak), the lens–source separation is $\Delta\theta \approx \mu_{\text{rel}}\Delta t \approx 47\text{ mas}$—directly resolvable with **Keck/VLT AO, HST, or JWST** to place a deep `K > 23` dark-lens upper limit and rule out any dim binary-star lens.
