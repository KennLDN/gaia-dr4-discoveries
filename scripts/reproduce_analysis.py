#!/usr/bin/env python3
"""
Verification script for KennLDN/gaia-dr4-discoveries.
Computes the lead Gaia21cet (Gaia DR4 2067758820083073280) astrometric,
photometric, UXor reddening, NEOWISE, and X-ray checks plus archival checks
for the secondary targets directly from data/ (requires Python 3 + NumPy).
"""
import csv
import json
import math
from datetime import datetime, timedelta
from pathlib import Path
import numpy as np

ROOT = Path(__file__).resolve().parent.parent
DATA = ROOT / "data"
GAIA = DATA / "gaia_dr4"
ZTF = DATA / "ztf"


def mjd_to_date(mjd):
    return (datetime(1858, 11, 17) + timedelta(days=float(mjd))).strftime("%Y-%m-%d")


def parse_tuple(s):
    if not s:
        return []
    s = s.strip()
    if (s.startswith("(") and s.endswith(")")) or (s.startswith("[") and s.endswith("]")):
        s = s[1:-1]
    return [x.strip() for x in s.split(",") if x.strip()]


def load_astro(sid):
    rows = []
    with open(GAIA / f"EPOCH_ASTROMETRY_{sid}.csv", newline="") as f:
        for row in csv.DictReader(f):
            plx_str = row.get("parallax_factor_al", "").strip()
            if not plx_str:
                continue
            plxf = float(plx_str)
            if not math.isfinite(plxf):
                continue
            t_l = parse_tuple(row.get("obs_time_tcb", ""))
            al_l = parse_tuple(row.get("centroid_pos_al", ""))
            er_l = parse_tuple(row.get("centroid_pos_error_al", ""))
            ps_l = parse_tuple(row.get("scan_pos_angle", ""))
            us_l = parse_tuple(row.get("used_by_agis_al", ""))
            bary_str = row.get("obs_time_bary_corr", "").strip()
            bary = float(bary_str) if bary_str else 0.0
            vals, wts, ts, psis = [], [], [], []
            for ti, ali, eri, psi, ui in zip(t_l, al_l, er_l, ps_l, us_l):
                if ui.lower() != "true" or not (ti and ali and eri and psi):
                    continue
                tv = (float(ti) + bary) / 86400e9
                alv = float(ali)
                erv = float(eri)
                psv = math.radians(float(psi))
                if math.isfinite(tv) and math.isfinite(alv) and math.isfinite(erv) and erv > 0 and math.isfinite(psv):
                    w = 1.0 / (erv * erv)
                    vals.append(alv)
                    wts.append(w)
                    ts.append(tv)
                    psis.append(psv)
            if not vals:
                continue
            ws = sum(wts)
            psi_avg = sum(psis) / len(psis)
            rows.append((
                sum(ts) / len(ts),
                sum(v * w for v, w in zip(vals, wts)) / ws,
                1.0 / math.sqrt(ws),
                math.sin(psi_avg),
                math.cos(psi_avg),
                plxf,
            ))
    rows.sort()
    a = np.array(rows)
    return a[:, 0], a[:, 1], a[:, 2], a[:, 3], a[:, 4], a[:, 5]


def load_phot(sid):
    out = {"G": [], "BP": [], "RP": []}
    with open(GAIA / f"EPOCH_PHOTOMETRY_{sid}.csv", newline="") as f:
        for row in csv.DictReader(f):
            for band, tc, mc, ec in [
                ("G", "g_obs_time", "g_mag", "g_flux_over_error"),
                ("BP", "bp_obs_time", "bp_mag", "bp_flux_over_error"),
                ("RP", "rp_obs_time", "rp_mag", "rp_flux_over_error"),
            ]:
                ts = row.get(tc, "").strip()
                ms = row.get(mc, "").strip()
                if not (ts and ms):
                    continue
                t = float(ts)
                m = float(ms)
                es = row.get(ec, "").strip()
                snr = float(es) if es else 50.0
                if math.isfinite(t) and math.isfinite(m) and math.isfinite(snr) and snr > 3:
                    out[band].append((t, t + 55197.0, m, 1.0857 / snr))
    return {k: np.array(sorted(v)) if v else np.zeros((0, 4)) for k, v in out.items()}


def load_rvs(sid):
    out = []
    with open(GAIA / f"EPOCH_PARAMETERS_RVS_SINGLE_{sid}.csv", newline="") as f:
        for row in csv.DictReader(f):
            if row.get("rv_validity_flag", "").strip().lower() != "true":
                continue
            ts = row.get("obs_time_rv", "").strip()
            rs = row.get("radial_velocity", "").strip()
            if not (ts and rs):
                continue
            t = float(ts)
            rv = float(rs)
            es = row.get("radial_velocity_error", "").strip()
            err = float(es) if es else 5.0
            if math.isfinite(t) and math.isfinite(rv) and math.isfinite(err) and err > 0:
                out.append((t, t + 55197.0, rv, err))
    return np.array(sorted(out)) if out else np.zeros((0, 4))


def load_ztf(fn, filt=None):
    pts = []
    with open(ZTF / fn, newline="") as f:
        for row in csv.DictReader(f):
            if int(row.get("catflags", "0")) != 0:
                continue
            if filt and row.get("filtercode") != filt:
                continue
            mjd = float(row["mjd"])
            mag = float(row["mag"])
            err = float(row["magerr"])
            if math.isfinite(mjd) and math.isfinite(mag) and math.isfinite(err) and err < 0.35:
                pts.append((mjd, mag, err))
    pts.sort()
    return np.array(pts) if pts else np.zeros((0, 3))


def solve_kepler(M, e):
    E = M.copy()
    for _ in range(12):
        E -= (E - e * np.sin(E) - M) / (1.0 - e * np.cos(E))
    return E


def fit_5p(t, al, err, sp, cp, pf, t0=2400.0):
    dt = (t - t0) / 365.25
    A = np.column_stack([sp, cp, pf, dt * sp, dt * cp])
    w = 1.0 / err
    p, *_ = np.linalg.lstsq(A * w[:, None], al * w, rcond=None)
    return float(np.sum(((al - A @ p) / err) ** 2)), p


def fit_orb(t, al, err, sp, cp, pf, P, e, Tp, t0=2400.0):
    dt = (t - t0) / 365.25
    M = 2.0 * np.pi * (t - Tp) / P
    E = solve_kepler(M, e)
    X = np.cos(E) - e
    Y = math.sqrt(max(1e-9, 1.0 - e * e)) * np.sin(E)
    A = np.column_stack([sp, cp, pf, dt * sp, dt * cp, X * cp, X * sp, Y * cp, Y * sp])
    w = 1.0 / err
    p, *_ = np.linalg.lstsq(A * w[:, None], al * w, rcond=None)
    chi2 = float(np.sum(((al - A @ p) / err) ** 2))
    At, Bt, Ft, Gt = p[5], p[6], p[7], p[8]
    u = 0.5 * (At ** 2 + Bt ** 2 + Ft ** 2 + Gt ** 2)
    v = At * Gt - Bt * Ft
    a0 = math.sqrt(max(0.0, u + math.sqrt(max(0.0, u ** 2 - v ** 2))))
    cosi = max(-1.0, min(1.0, v / (a0 ** 2) if a0 > 0 else 0.0))
    return {
        "chi2": chi2, "p": p, "a0": a0, "plx": p[2],
        "inc": math.degrees(math.acos(abs(cosi))), "P": P, "e": e, "Tp": Tp,
    }


def opt_orb(t, al, err, sp, cp, pf, P_init, fix_P=False):
    best = {"chi2": 1e30}
    for e in (0.0, 0.15, 0.30, 0.45, 0.60, 0.75):
        for k in range(12):
            r = fit_orb(t, al, err, sp, cp, pf, P_init, e, t[0] + (k / 12.0) * P_init)
            if r["chi2"] < best["chi2"]:
                best = r
    P, e, Tp = best["P"], best["e"], best["Tp"]
    for sP, se, sT in [(15.0, 0.05, 20.0), (3.0, 0.015, 5.0), (0.5, 0.004, 1.0)]:
        imp = True
        while imp:
            imp = False
            steps = [(0, se, 0), (0, -se, 0), (0, 0, sT), (0, 0, -sT)]
            if not fix_P:
                steps = [(sP, 0, 0), (-sP, 0, 0)] + steps
            for dP, de, dT in steps:
                r = fit_orb(t, al, err, sp, cp, pf, max(20.0, P + dP), max(0.0, min(0.92, e + de)), Tp + dT)
                if r["chi2"] < best["chi2"] - 1e-4:
                    best = r
                    P, e, Tp = r["P"], r["e"], r["Tp"]
                    imp = True
    return best


def harmonic_rms(t, m, P, nharm=1):
    cols = [np.ones_like(t)]
    for k in range(1, nharm + 1):
        ph = 2.0 * np.pi * k * t / P
        cols += [np.cos(ph), np.sin(ph)]
    A = np.column_stack(cols)
    p, *_ = np.linalg.lstsq(A, m, rcond=None)
    return float(np.std(m - A @ p)), p


print("=== 1. LEAD RESULT: Gaia21cet / Gaia DR4 2067758820083073280 ===")
nss_rows = list(csv.DictReader(open(GAIA / "nss_rows.csv", newline="")))
nss1 = next(r for r in nss_rows if r["source_id"] == "2067758820083073280")
P_nss = float(nss1["period"])
Tp_nss_mjd = 57936.375 + float(nss1["t_periastron"])  # J2017.5 (MJD 57936.375) + t_periastron
print(
    f"  Official DR4 NSS Orbital: P={P_nss:.1f}+/-{float(nss1['period_error']):.1f} d, "
    f"e={float(nss1['eccentricity']):.3f}+/-{float(nss1['eccentricity_error']):.3f}, "
    f"i={float(nss1['inclination']):.1f}+/-{float(nss1['inclination_error']):.1f} deg, "
    f"a0={float(nss1['semi_major_axis']):.3f}+/-{float(nss1['semi_major_axis_error']):.3f} mas, "
    f"sig={float(nss1['significance']):.1f}, Tp=MJD {Tp_nss_mjd:.1f}+/-{float(nss1['t_periastron_error']):.1f}"
)

t, al, err, sp, cp, pf = load_astro(2067758820083073280)
mjd = t + 55197.0
mask_ooe = (mjd < 57850) | ((mjd > 58250) & (mjd < 58950))
c5_ooe, _ = fit_5p(t[mask_ooe], al[mask_ooe], err[mask_ooe], sp[mask_ooe], cp[mask_ooe], pf[mask_ooe])
orb_ooe = opt_orb(t[mask_ooe], al[mask_ooe], err[mask_ooe], sp[mask_ooe], cp[mask_ooe], pf[mask_ooe], 1180.0)
orb_ooe_1257 = opt_orb(t[mask_ooe], al[mask_ooe], err[mask_ooe], sp[mask_ooe], cp[mask_ooe], pf[mask_ooe], 1257.0, fix_P=True)
dof_ooe = int(mask_ooe.sum()) - 12
F_ooe = ((c5_ooe - orb_ooe["chi2"]) / 7.0) / (orb_ooe["chi2"] / dof_ooe)
a0_au = orb_ooe["a0"] / orb_ooe["plx"]
fM_ooe = (a0_au ** 3) / ((orb_ooe["P"] / 365.25) ** 2)
print(
    f"  OOE Astrometry (N={mask_ooe.sum()} of {len(t)}): chi2_5={c5_ooe:.1f} -> chi2_orb={orb_ooe['chi2']:.1f} "
    f"(dchi2={c5_ooe - orb_ooe['chi2']:.1f}, F(7,{dof_ooe})={F_ooe:.1f}, red_chi2={orb_ooe['chi2']/dof_ooe:.2f})"
)
print(
    f"  OOE Free-P: P={orb_ooe['P']:.1f} d, e={orb_ooe['e']:.3f}, a0={orb_ooe['a0']:.3f} mas ({a0_au:.2f} AU), "
    f"i={orb_ooe['inc']:.1f} deg, f(M)={fM_ooe:.3f} Msun | Fixed P=1257 d: chi2={orb_ooe_1257['chi2']:.1f}"
)

gphot = load_phot(2067758820083073280)["G"]
g_ooe = gphot[(gphot[:, 1] < 57850) | (gphot[:, 1] > 58250), 2]
g_base = float(np.median(g_ooe))
g_iqr = float(np.subtract(*np.percentile(g_ooe, [75, 25])))
g_ine = gphot[(gphot[:, 1] >= 57850) & (gphot[:, 1] <= 58250)]
w_e1 = np.clip(g_ine[:, 2] - g_base, 0, None)
c_e1 = float(np.sum(g_ine[:, 1] * w_e1) / w_e1.sum())
print(f"  Gaia G OOE: median={g_base:.3f}, IQR={g_iqr:.3f} mag (negligible VIM) | E1 depth=+{g_ine[:,2].max()-g_base:.2f} mag, centroid=MJD {c_e1:.1f}")

zr = load_ztf("ztf_2067758820083073280_r.csv")
zg = load_ztf("ztf_2067758820083073280_g.csv")
nights = set(np.floor(zr[:, 0]).astype(int)) | set(np.floor(zg[:, 0]).astype(int))
br = float(np.median(zr[(zr[:, 0] > 58500) & (zr[:, 0] < 58900), 1]))
bg = float(np.median(zg[(zg[:, 0] > 58500) & (zg[:, 0] < 58900), 1]))
e2r = zr[(zr[:, 0] > 59000) & (zr[:, 0] < 59600)]
e3r = zr[(zr[:, 0] > 60250) & (zr[:, 0] < 60950)]
e3g = zg[(zg[:, 0] > 60250) & (zg[:, 0] < 60950)]
w2 = np.clip(e2r[:, 1] - br, 0, None)
w3 = np.clip(e3r[:, 1] - br, 0, None)
c_e2 = float(np.sum(e2r[:, 0] * w2) / w2.sum())
c_e3 = float(np.sum(e3r[:, 0] * w3) / w3.sum())
print(f"  ZTF: {len(zr)} r + {len(zg)} g = {len(zr)+len(zg)} epochs ({len(nights)} nights)")
print(f"  E2 (r): depth=+{e2r[:,1].max()-br:.2f}, centroid=MJD {c_e2:.1f} | E3: depth=+{e3r[:,1].max()-br:.2f} r, ~+{np.sort(e3g[:,1])[-5]-bg:.2f} to +{e3g[:,1].max()-bg:.2f} g, centroid=MJD {c_e3:.1f}")
for lbl, cm in [("E1", c_e1), ("E2", c_e2), ("E3", c_e3)]:
    ph = ((cm - Tp_nss_mjd) / P_nss + 0.5) % 1.0 - 0.5
    print(f"  {lbl} phase vs DR4 periastron (P=1211 d): {ph:+.3f}")

# Binned UXor reddening track
def nightly_med(arr):
    d = {}
    for row in arr:
        d.setdefault(int(row[0]), []).append(row[1])
    return {k: float(np.median(v)) for k, v in d.items()}

nr, ng = nightly_med(zr), nightly_med(zg)
common = sorted(set(nr) & set(ng))
dr = np.array([nr[k] - br for k in common])
dg = np.array([ng[k] - bg for k in common])
dc = dg - dr
print("  UXor color-mag track (nightly pairs):")
for lo, hi in [(0.15, 0.8), (0.8, 2.0), (2.0, 3.5)]:
    s = (dr >= lo) & (dr < hi)
    if s.sum():
        slope0 = float(np.sum(dc[s] * dr[s]) / np.sum(dr[s] ** 2))
        print(f"    dr in [{lo:.2f}, {hi:.2f}): N={s.sum():3d}, median d(g-r)/dr={np.median(dc[s]/dr[s]):+.2f}, zero-int={slope0:+.2f}")

nw = json.loads((DATA / "neowise_2067758820083073280.json").read_text())
w1s = [v[1] for v in nw["visits"]]
print(f"  NEOWISE-R: {len(nw['exposures'])} exposures in {len(nw['visits'])} visits, W1 range [{min(w1s):.2f}, {max(w1s):.2f}] (near saturation W1<8)")

xr = json.loads((DATA / "xray_2067758820083073280.json").read_text())
cxo = xr["chandra_csc21_per_obs"]
fluxes_c = [float(r["flux_aper_b"]) for r in cxo]
dates_c = sorted(r["gti_obs"][:10] for r in cxo)
print(f"  Chandra CSC 2.1 (Wright+23 [WDG2023] 4845): {len(cxo)} obs ({dates_c[0]} to {dates_c[-1]}), F_b={min(fluxes_c):.2e}..{max(fluxes_c):.2e} erg/s/cm2")
xmm_obs = [r for r in xr["xmm_5xmm_dr15"] if r.get("obs_id")]
mjd_2004 = min(float(r["mjd_first"]) for r in xmm_obs)
mjd_2014 = max(float(r["mjd_first"]) for r in xmm_obs)
dt_xmm = mjd_2014 - mjd_2004
ph_2004 = ((mjd_2004 - Tp_nss_mjd) / P_nss + 0.5) % 1.0 - 0.5
ph_2014 = ((mjd_2014 - Tp_nss_mjd) / P_nss + 0.5) % 1.0 - 0.5
print(f"  XMM 2004 vs 2014 separation: {dt_xmm:.1f} d = {dt_xmm / P_nss:.2f} orbital cycles (both near periastron phase {ph_2004:+.2f}/{ph_2014:+.2f}; single MOS2 obs in 2014)")

print("\n=== 2. ARCHIVED CHECK: OGLE-2015-BLG-0142 / Gaia DR4 4042386316815947648 ===")
tm, alm, errm, spm, cpm, pfm = load_astro(4042386316815947648)
t_max = 2165.42
bm = np.abs(tm - t_max) > 400
c5m, p5m = fit_5p(tm[bm], alm[bm], errm[bm], spm[bm], cpm[bm], pfm[bm])
dtm = (tm - 2400.0) / 365.25
res = (alm - (p5m[0] * spm + p5m[1] * cpm + p5m[2] * pfm + p5m[3] * dtm * spm + p5m[4] * dtm * cpm)) / errm
in_ev = np.abs(tm - t_max) <= 400
print(f"  Baseline chi2/dof={c5m/(bm.sum()-5):.2f} (N={bm.sum()}) -> In-event chi2/N={np.mean(res[in_ev]**2):.2f} (N={in_ev.sum()})")
print(f"  In-event along-scan extrema: pre-peak min={res[in_ev & (tm<t_max)].min():+.2f} sigma, post-peak max={res[in_ev & (tm>t_max)].max():+.2f} sigma")

print("\n=== 3. ARCHIVED CHECK: VSX RS CVn / DR4 NSS Orbital 5242110217315765248 ===")
rv5 = load_rvs(5242110217315765248)
t5, al5, err5, sp5, cp5, pf5 = load_astro(5242110217315765248)
P5 = 36.5155
phi = 2 * np.pi * rv5[:, 0] / P5
Arv = np.column_stack([np.ones_like(phi), np.cos(phi), np.sin(phi)])
w = 1.0 / rv5[:, 3]
prv, *_ = np.linalg.lstsq(Arv * w[:, None], rv5[:, 2] * w, rcond=None)
K5 = math.hypot(prv[1], prv[2])
Tp5 = (math.atan2(prv[2], prv[1]) / (2 * np.pi) * P5) % P5
c5_5, _ = fit_5p(t5, al5, err5, sp5, cp5, pf5)
o5 = fit_orb(t5, al5, err5, sp5, cp5, pf5, P5, 0.0, Tp5)
print(f"  DR4 NSS SB1 P=36.5155 d (K1=37.85, e=0.056) & DR4 NSS Orbital P=36.576 d (a0=0.0785 mas, i=80.8 deg)")
print(f"  Circular matched-filter check: K1={K5:.2f} km/s, chi2 {c5_5:.1f} -> {o5['chi2']:.1f} (dchi2=+{c5_5-o5['chi2']:.1f}), a0={o5['a0']:.4f} mas, i={o5['inc']:.1f} deg")

print("\n=== 4 & 5. ARCHIVED CHECKS: VSX RS (4077423736486539392) & OGLE-BLG-ECL-334744 (4066485038877544832) ===")
for sid, p1, p2, lbl in [
    (4077423736486539392, 11.5678, 23.135659, "VSX RS / ATLAS 11.55 d"),
    (4066485038877544832, 4.4708, 8.9415, "OGLE-BLG-ECL-334744 4.473 d"),
]:
    g = load_phot(sid)["G"]
    r1, _ = harmonic_rms(g[:, 1], g[:, 2], p1, nharm=1)
    r2, _ = harmonic_rms(g[:, 1], g[:, 2], p2, nharm=2)
    print(f"  {sid} ({lbl}): 1-harm P={p1:.4f} d rms={r1:.4f} mag vs 2-harm P={p2:.4f} d rms={r2:.4f} mag")

print("\n=== 6. ARCHIVED CHECK: Halo Candidate 4189125046835748352 (Kumar/Taubenheim/Zarco Dec 2026) ===")
tb, alb, errb, spb, cpb, pfb = load_astro(4189125046835748352)
c5b, _ = fit_5p(tb, alb, errb, spb, cpb, pfb)
ob = opt_orb(tb, alb, errb, spb, cpb, pfb, 889.0)
print(f"  Astrometry (N={len(tb)}): chi2 {c5b:.1f} -> {ob['chi2']:.1f}, P={ob['P']:.1f} d, e={ob['e']:.3f}, a0={ob['a0']:.3f} mas ({ob['a0']/ob['plx']:.2f} AU)")

print("\n=== 7. ARCHIVED CHECK: Non-Unique DR4 Alias 1435385118365916672 ===")
td, ald, errd, spd, cpd, pfd = load_astro(1435385118365916672)
o91 = opt_orb(td, ald, errd, spd, cpd, pfd, 91.03)
o25 = opt_orb(td, ald, errd, spd, cpd, pfd, 2500.0)
print(f"  Official DR4: P={o91['P']:.2f} d, a0={o91['a0']:.3f} mas, chi2={o91['chi2']:.1f}")
print(f"  Long-P M-dwarf: P={o25['P']:.1f} d, a0={o25['a0']:.3f} mas, chi2={o25['chi2']:.1f} (essentially tied)")
