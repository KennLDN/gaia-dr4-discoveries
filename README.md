# Gaia DR4 Multi-Messenger Discoveries (January 2027)

[![Archives](https://img.shields.io/badge/Archives-Gaia%20DR4%20%C3%97%20Chandra%20%C3%97%20XMM%20%C3%97%20ZTF%20%C3%97%20NEOWISE-1f6feb)]()
[![Reproducible](https://img.shields.io/badge/Data%20%26%20Code-100%25%20Self--Contained-238636)]()

Curated data, reproducible verification scripts, and diagnostic figures for **six previously unreported multi-messenger astronomical candidates**—plus **one official Gaia DR4 mass-gap black hole orbit shown to be non-unique via global eccentric periodograms**—uncovered by cross-mining **ESA Gaia DR4** raw epoch astrometry, photometry, RVS, and microlensing products against **Chandra CSC 2.1**, **XMM-Newton 5XMM-DR15**, **Palomar ZTF**, **2MASS**, **AllWISE**, and **NEOWISE-R**.

Every discovery below has **zero published papers, ATels, or AstroNotes** as of January 1, 2027 (note: Target #1 triggered a single unfollowed Gaia Science Alert `Gaia21cet` / `AT 2021lfn` during its 2021 eclipse, logged in VSX as an unperiodic `YSO` with no period, orbit, IR, or X-ray follow-up).

![Summary Contact Sheet](figures/contact_sheet.png)

---

## Master Target Summary

Machine-readable catalogs ready for TOPCAT / Aladin / Python: [`targets_summary.csv`](targets_summary.csv) · [`targets_summary.json`](targets_summary.json)

| # | Gaia DR4 `source_id` | X-Ray Counterpart | RA, Dec (ICRS deg) | $G$ | Dist (pc) | Key Discovery & Follow-Up Priority | Dossier |
|---|---|---|---|---|---|---|---|
| **1** | **`2067758820083073280`**<br>*(Gaia21cet / AT 2021lfn)* | `2CXO J203319.2+405751`<br>`5XMM J203319.4+405749` | `308.33041, +40.96420` | 15.03 | 1,750 | **3.4-yr astrometric binary (`39σ` strictly out-of-eclipse) with 3 giant optical eclipses (+3.17 mag / 94% blocked), 4 anti-correlated NEOWISE IR surges (+0.5–1.0 mag brighter!), 75 $L_\odot$ dust disk, and a periastron $10^{32}$ erg/s hard X-ray bright state.** *(Unfollowed 2021 Gaia alert; no prior period/orbit/X-ray/IR study.)* **Next eclipse + X-ray window predicted late 2027–2028.** | [Dossier 01](dossiers/01_2067758820083073280_cygnus_disk_eclipser.md) |
| **2** | **`4042386316815947648`** | — | `269.14822, -33.93964` | 18.97 | ~1,800 ($d_L$) | **Unreported free-floating NS / lower-mass-gap BH (`M_L = 2.07 ± 0.80 M☉`, `f_s = 1.00`, `t_E = 236.9 d`)** with raw Gaia DR4 astrometric excess (`χ²/ν = 2.36 → χ²/N = 7.73`, `−3.1σ` pre-peak to `+4.7σ` post-peak) directly verified. | [Dossier 02](dossiers/02_4042386316815947648_microlens_compact_object.md) |
| **3** | **`5242110217315765248`** | `5XMM J105107.9-610336` | `162.78338, -61.06030` | 12.73 | 1,739 | **11σ matched-filter edge-on astrometric orbit (`Δχ² = +135.9`, `i = 82.3°`, `a₀ ≈ a₁ sin i`)** extracted from raw DR4 astrometry locked to `36.52 d` `SB1` → **`1.06–1.27 M☉` companion** (`fluxratio ≲ 0.1` vs giant: WD/NS or ordinary MS star in active RS CVn giant binary) with XMM `L_X = 2.66 × 10³¹ erg/s`. | [Dossier 03](dossiers/03_5242110217315765248_matched_filter_xray_binary.md) |
| **4** | **`4077423736486539392`** | `5XMM J182856.8-233843` | `277.23686, -23.64553` | 14.70 | 1,643 | **10.9-yr phase-coherent `23.136 d` ellipsoidal binary** (`A₂ = 0.094–0.113`, `Δmin = +0.046` L1 gravity darkening) + **solid XMM detection (`ML = 329`, `L_X = 1.7 × 10³¹ erg/s`, suggestive ~2σ high state)**. High-priority RV target (`M₂ ≳ 2–5 M☉`). | [Dossier 04](dossiers/04_4077423736486539392_ellipsoidal_xray_binary.md) |
| **5** | **`4066485038877544832`** | `5XMM J180918.2-233438`<br>`2CXO J180918.2-233437` | `272.32571, -23.57717` | 16.01 | 1,514 | **Dual Chandra (`0.54″`, `var_flag=T`) + XMM hard variable `8.942 d` ellipsoidal binary** with zero blue dilution (`A₂(BP)=0.107 > A₂(G)=0.093 > A₂(RP)=0.061`, `q = 1.76`). | [Dossier 05](dossiers/05_4066485038877544832_chandra_xmm_ellipsoidal.md) |
| **6** | **`4189125046835748352`** | — | `299.93727, -12.19628` | 15.35 | 2,424 | **Metal-poor halo (`[M/H] = −1.72`) mass-gap candidate ("Mini Gaia-BH3"):** `P = 889 d`, `M₂ = 2.46 M☉`, crushes all alternative periods by `Δχ² > 920`. *(Requires RVs to exclude an inner MS pair.)* | [Dossier 06](dossiers/06_4189125046835748352_halo_mass_gap.md) |
| **7** | **`1435385118365916672`** | — | `268.14134, +60.62189` | 15.14 | 937 | **Non-unique official Gaia DR4 "Mass-Gap BH" (`91 d, 2.64 M☉`):** Global eccentric periodogram shows a broad family of `P ~ 2,000–3,500 d` low-mass M-dwarf solutions (`M₂ ≈ 0.22 M☉`) ties/slightly beats the official fit (`χ² = 58.1` vs `60.6`) via North Ecliptic Pole scan-precession aliasing. | [Dossier 07](dossiers/07_1435385118365916672_debunked_dr4_alias.md) |

---

## Featured Highlight: `Gaia DR4 2067758820083073280` (Five-Facility Periastron Dust-Wall / X-Ray Engine)

![Crown Jewel 2067758820083073280](figures/fig1_crown_jewel_2067758820083073280.png)

- **Three consecutive deep optical eclipses across an 11-year Gaia+ZTF baseline (2014–2025)** (Gaia DR4 2017–18 `+1.07 mag`; ZTF 2020–21 `+2.52 mag`; ZTF 2024–25 **`+3.17 mag` / 94% blocked**, across 3,556 ZTF `g/r` epochs) with zero-intercept reddening `Δ(g−r)/Δr = +0.16` (`N = 206` nightly pairs; free-intercept slope `+0.09` with scattered-light flattening at `Δr > 2.5`—well below diffuse ISM `+0.42`, demonstrating micron-sized dust grain growth).
- **Four consecutive NEOWISE-R mid-IR surges (`411` exposures, 2014–2024):** `W1 (3.4 μm)` and `W2 (4.6 μm)` **brighten by +0.5 to +1.0 mag (up to 2.5× brighter in thermal dust emission!)** across Cycles 0–3—coinciding with the 2014 XMM bright state in Cycle 0 and anti-correlated with the optical eclipses in Cycles 1–3, directly tracing periastron dust-wall puff-up / hot dust heating (`~1000 K`)!
- **39σ strictly out-of-eclipse astrometric orbit** (`N = 73`, `χ²: 1703 → 170`, `P = 1171–1212 d`, `e = 0.30–0.32`, `a₀ = 1.21–1.27 AU`): All eclipses land right at **periastron (`φ = 0.018`) and conjunction (`u = 86.4°`)**.
- **Periastron hard X-ray bright state (`L_X ≈ 1.03 × 10³² erg/s`):** Caught serendipitously by XMM-Newton (`obs 0656580701`, `2014-06-25`, `ML = 44.8`, in the field of Cygnus X-3, with 2–4.5 keV jumping `4.8σ` above three 2004 non-detections at `ML ≲ 1`) right on top of Cycle 0 periastron, backed by a `0.09″` Chandra CSC 2.1 detection (`86%` hard 2–7 keV, `var_inter_hard_flag = T`).
- **Actionable Forecast:** **Cycle 4 eclipse + IR surge + possible X-ray window opens late 2027 – late 2028 (peak ~Jan 2028, MJD ~61771 ± 45).** A single optical/NIR spectrum immediately separates a **Cygnus OB2 intermediate-mass PMS eccentric disk-eclipser (`KH 15D`/`V773 Tau` analog with a direct astrometric orbit)** from a **dusty D-type symbiotic hard-X-ray compact binary**.

---

## Reproducing All Results Locally

All raw Gaia DR4 epoch CSVs, Palomar ZTF light curves, NEOWISE-R exposures, and XMM 5XMM-DR15 detections for the 7 targets are included under `data/` (~2.8 MB total).

```bash
# Reproduce every astrometric orbit, OOE check, GR microlensing sign-flip, matched-filter orbit, and alias test (NumPy only):
python3 scripts/reproduce_analysis.py

# Regenerate Figures 1 and 4 (requires matplotlib + numpy):
python3 scripts/generate_figures.py
```

---

## Repository Structure

```
├── README.md                  # This overview
├── targets_summary.csv        # TOPCAT / Aladin / Python ready master table
├── targets_summary.json       # Full structured parameter dictionary
├── dossiers/                  # Per-target concise technical dossiers (01–07)
├── figures/                   # High-resolution diagnostic PNGs + 3x2 contact sheet
├── data/
│   ├── gaia_dr4/              # Raw ESA Gaia DR4 EPOCH_ASTROMETRY, EPOCH_PHOTOMETRY, EPOCH_PARAMETERS_RVS_SINGLE
│   ├── ztf/                   # Raw NASA/IPAC Palomar ZTF light curves
│   ├── neowise_2067758820083073280.json
│   ├── xray_2067758820083073280.json  # Raw XMM 5XMM-DR15 (all 4 obs + dates) & Chandra CSC 2.1 records
│   └── xmm_5xmm_epochs.json
└── scripts/
    ├── reproduce_analysis.py  # Self-contained NumPy verification script
    └── generate_figures.py    # Publication figure renderer
```

## Contact
Independent archival multi-messenger analysis by **Kenn** (`matt@kenn.pro`). Feel free to open an issue or email directly for any additional raw exports or follow-up coordination.
