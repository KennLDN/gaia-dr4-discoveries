# Gaia DR4 Multi-Archive Analysis: `Gaia21cet` (`2067758820083073280`) & Archival Checks

[![Archives](https://img.shields.io/badge/Archives-Gaia%20DR4%20%C3%97%20Chandra%20%C3%97%20XMM%20%C3%97%20ZTF%20%C3%97%20NEOWISE-1f6feb)]()

Curated raw archival data, verification scripts, and diagnostic figures centered on **`Gaia21cet` (`Gaia DR4 2067758820083073280` = `[WDG2023] 4845` = `Guarcello+13 #33377`)**, plus six archived exploratory Gaia DR4 checks (targets #2–#7) retained transparently with full prior-work attributions.

---

## Lead Result: `Gaia21cet` (`Gaia DR4 2067758820083073280`)

![Gaia21cet Multi-Archive Diagnostic](figures/fig1_gaia21cet_2067758820083073280.png)

### What Is Prior Work vs. What Appears New
- **Prior catalogues & public notes:**
  - **Chandra Cygnus OB2 Legacy Survey & disk catalogues:** `CXOCOB2 J203319.29+405751.4` / `[WDG2023] 4845` (Wright et al. 2023, ApJS 269, 7; 208 net counts, median energy `2.36 keV`, `F_full = 3.7 × 10⁻¹⁴ erg s⁻¹ cm⁻²`), flat-spectrum disk star `#33377` (`α = −0.287`, Guarcello et al. 2013, ApJ 773, 135; Guarcello et al. 2023, ApJS 269, 9, `A_V = 14.5` NICER; Kashyap et al. 2023, ApJS 269, 10, classified `"member"`, though `pFore = 1.00, pMemb = 0.00`).
  - **Optical alerts & variability catalogues:** Gaia Science Alert `Gaia21cet` / `AT 2021lfn` (2021-04-04; VSX `YSO`, no period), ATLAS (`dubious`, `1469 d`, Heinze et al. 2018), ZTF (`ZTFJ203319.29+405751.1`, Chen et al. 2020, pre-Eclipse 2 alias), Frostbyrne (2026, Zenodo `10.5281/zenodo.24943347`), and Naman Dhakad (`github.com/namandhakad712/nihan-dipper-lab`, Dec 2026, independently listing three recurring dips at `P ≈ 1,234–1,281 d`, NEOWISE variations, and SPHEREx `1514 K` dust as a known-YSO benchmark).
  - **Official Gaia DR4 astrometric orbit (`gaiadr4.nss_two_body_orbit`):** `Orbital` solution with **`P = 1211.0 ± 12.2 d`** (`3.32 yr`), **`e = 0.280 ± 0.051`**, **`i = 36.3 ± 4.2°`**, **`a₀ = 0.765 ± 0.030 mas`**, `ω = 75.0 ± 12.1°`, `Ω = 42.1 ± 7.4°`, `Tp = MJD 58090.9 ± 36.7` (assuming the J2017.5 NSS reference epoch), `significance = 25.7`, `gof = 4.26`; `nss_masses`: `m₁ = 1.14 (0.92–1.56) M☉` (isochrone-based, unreliable for a reddened disk star), `m₂ = 0.83–3.26 M☉`, `fluxratio = 0–0.66`; `gaia_source` mean RV `+8.98 ± 4.68 km/s` (47 transits).
- **What appears new here:**
  1. **Connecting the official Gaia DR4 astrometric binary (`P = 1211 ± 12 d`) to the recurring dust eclipses (`P_ecl ≈ 1,257 d`)** — showing that all three deepening optical eclipses (`+1.06 G` in 2017–18, `+2.51 r` in 2020–21, `+2.73 r / ~3.0 g` in 2024–25) recur on the orbital period and fall within **`~0.1` in phase of DR4 periastron** (`−0.071, −0.078, +0.017`), accompanied by three coincident NEOWISE-R mid-IR brightenings (`0.4–1.0 mag`, plus a declining first visit in May 2014; note `W1 < 8 / W2 < 7` approaches NEOWISE saturation).
  2. **Out-of-eclipse astrometric robustness check:** Removing all 18 in-eclipse transits (`N = 73` remaining, where Gaia `G` is flat with `IQR = 0.017 mag`, so direct-light variability-induced motion is negligible) preserves the orbit strongly (`χ²: 1703.0 → 170.4`, `Δχ² = 1532.6` for 7 extra parameters, `F(7, 61) = 78.4`, `P = 1170.5 d`, `e = 0.319`, `a₀ = 0.707 mas`, `i = 38.3°`, `f(M) = 0.174 M☉`; fixing `P = 1257 d` gives `χ² = 206.1`).
  3. **UXor-like reddening & geometric constraint:** Nightly ZTF `g, r` pairs follow ISM-like reddening at shallow depth (`Δ(g−r)/Δr = +0.33` for `Δr < 0.8`), flattening to `+0.20` (`0.8–2.0`) and `+0.08` (`> 2.0`) — classic UXor scattered-light blueing rather than purely grey absorption. Meanwhile, the intermediate orbital inclination **`i = 36.3 ± 4.2°`** disfavours a simple small edge-on companion disk crossing the line of sight, pointing instead to a warped/puffed inner or circumbinary dust structure (either a Cygnus OB2 PMS binary, a post-AGB/post-RGB RVb circumbinary-disc binary, or a dusty D-type symbiotic).
  4. **Actionable Eclipse #4 window:** Dimming could begin as early as **mid-2027**, with deepest phase around **Nov 2027 – Feb 2028** (centroid **`MJD ~61760 ± 75`**) and recovery through **late 2028**.

Full details: [Dossier 01](dossiers/01_2067758820083073280_cygnus_disk_eclipser.md).

---

## Master Target Summary (Lead Result + Archived Exploratory Checks)

Machine-readable tables: [`targets_summary.csv`](targets_summary.csv) · [`targets_summary.json`](targets_summary.json)

| # | Status | Gaia DR4 `source_id` | Cross-IDs | RA, Dec (deg) | $G$ | Summary & Prior-Work Attribution | Dossier |
|---|---|---|---|---|---|---|---|
| **1** | **Lead** | **`2067758820083073280`** | `Gaia21cet` / `AT 2021lfn`<br>`[WDG2023] 4845` / `G13 #33377`<br>`5XMM J203319.4+405749` | `308.33041, +40.96420` | 15.024 (OOE) | **DR4 NSS `1211 ± 12 d` astrometric binary (`i = 36.3°`, OOE `Δχ² = 1533`) linked to 3 deepening UXor-like dust eclipses (`+1.1 → +2.5 → ~3.0 mag`) within `~0.1` of periastron + 3 coincident NEOWISE brightenings.** *Prior work: Wright+23, Guarcello+13/23, Kashyap+23, Gaia21cet, Frostbyrne 2026, Dhakad 2026 (dips/IR).* **Next eclipse: mid-2027–late 2028 (deepest ~Nov 2027–Feb 2028, `MJD ~61760 ± 75`).** | [Dossier 01](dossiers/01_2067758820083073280_cygnus_disk_eclipser.md) |
| **2** | Archived | `4042386316815947648` | `OGLE-2015-BLG-0142` | `269.14822, -33.93964` | 18.97 | **Independent raw-transit check of `OGLE-2015-BLG-0142`** (`t_E = 236.9 d`, `f_s,G = 1.00 ± 0.06`, `θ_E = 2.73 ± 0.73 mas`). *Prior work: OGLE-IV (2015); Dec 2026 Zenodo notes by A. Paliwal, N. Andrews et al., S. Russell, and A. Ghavami (using OGLE `π_E ≈ 0.058` → `M_L ≈ 5.8 M☉`, vs `2.07 ± 0.80 M☉` from Gaia `π_E = 0.162`).* | [Dossier 02](dossiers/02_4042386316815947648_microlens_compact_object.md) |
| **3** | Archived | `5242110217315765248` | VSX `RS` (SpT K)<br>`5XMM J105107.9-610336` | `162.78338, -61.06030` | 12.73 | **Catalogued VSX RS CVn active giant binary** with both official DR4 `SB1` (`P = 36.5155 d`, `K₁ = 37.85 km/s`, `e = 0.056`) and DR4 `Orbital` (`P = 36.576 d`, `a₀ = 0.0785 mas`, `i = 80.8°`, `sig = 7.2`) solutions; no dynamical evidence requiring a compact companion. | [Dossier 03](dossiers/03_5242110217315765248_matched_filter_xray_binary.md) |
| **4** | Archived | `4077423736486539392` | VSX `RS` (SpT G)<br>`5XMM J182856.8-233843` | `277.23686, -23.64553` | 14.70 | **Catalogued VSX RS CVn active binary** (ATLAS `11.55 d`; DR4 `nss_multiplicity` resolved pair). A single sinusoid at `11.568 d` matches the doubled `23.136 d` model (`rms = 0.0289` vs `0.0283`), so no ellipsoidal compact-companion claim is supported. | [Dossier 04](dossiers/04_4077423736486539392_ellipsoidal_xray_binary.md) |
| **5** | Archived | `4066485038877544832` | `OGLE-BLG-ECL-334744`<br>`5XMM/2CXO J180918.2-233438` | `272.32571, -23.57717` | 16.01 | **Catalogued OGLE eclipsing binary** (`P = 4.473183 d`, ATLAS `4.472 d`). A single sinusoid at `4.471 d` matches the doubled `8.942 d` model (`rms = 0.0254` vs `0.0237`); no dynamical evidence for a compact companion. | [Dossier 05](dossiers/05_4066485038877544832_chandra_xmm_ellipsoidal.md) |
| **6** | Archived | `4189125046835748352` | — | `299.93727, -12.19628` | 15.35 | **Independent periodogram check of metal-poor halo (`[M/H] = −1.72`) candidate** (`P = 889 d`, `M₂ ≈ 2.46 M☉`, `Δχ² > 920`). *Prior work: Dec 2026 Zenodo notes by G. Kumar (Dec 10), W. Taubenheim (Dec 11), and A. Zarco (Dec 29).* | [Dossier 06](dossiers/06_4189125046835748352_halo_mass_gap.md) |
| **7** | Archived | `1435385118365916672` | — | `268.14134, +60.62189` | 15.14 | **Independent alias check of official DR4 `91 d` orbit:** `P ≈ 2,000–3,500 d` M-dwarf solutions tie/slightly beat `91 d` (`χ² = 58.1` vs `60.6`). *Prior work: N. Andrews et al. (Zenodo, Dec 8) and GitHub scan-law alias refutation (Dec 29).* | [Dossier 07](dossiers/07_1435385118365916672_debunked_dr4_alias.md) |

![Summary Contact Sheet](figures/contact_sheet.png)

---

## Running the Scripts Locally

Raw Gaia DR4 epoch CSVs, DR4 NSS rows (`nss_rows.csv`, `nss_masses.csv`), Palomar ZTF light curves, NEOWISE-R exposures, and XMM/Chandra records are included under `data/` (~2.9 MB).

```bash
# Run astrometric, eclipse, UXor reddening, NEOWISE, X-ray, and harmonic checks (Python 3 + NumPy):
python3 scripts/reproduce_analysis.py

# Regenerate all 6 diagnostic figures (Fig 1 - Fig 6; requires matplotlib + numpy):
python3 scripts/generate_figures.py
```

---

## Repository Structure

```
├── README.md                  # Overview & prior-work attributions
├── targets_summary.csv        # Machine-readable summary table
├── targets_summary.json       # Structured parameter dictionary
├── dossiers/                  # Per-target dossiers (01 lead; 02-07 archived checks)
├── figures/                   # Diagnostic PNGs (fig1-fig6 + 3x2 contact sheet)
├── data/
│   ├── gaia_dr4/              # Raw Gaia DR4 EPOCH_*, nss_rows.csv, nss_masses.csv
│   ├── ztf/                   # Raw NASA/IPAC Palomar ZTF light curves
│   ├── neowise_2067758820083073280.json
│   ├── xray_2067758820083073280.json  # Raw XMM 5XMM-DR15 (4 obs + dates) & Chandra CSC 2.1 (master + 4 per-obs)
│   └── xmm_5xmm_epochs.json
└── scripts/
    ├── reproduce_analysis.py  # NumPy verification script
    └── generate_figures.py    # Renders all 6 figures (fig1 - fig6)
```

## Contact
Independent archival analysis by **Kenn** (`matt@kenn.pro`).
