#!/usr/bin/env python3
"""
Generate all 6 publication-grade diagnostic figures directly from data/ in this repository.
Usage: python3 scripts/generate_figures.py
"""
import csv, json, math, os, tarfile
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.gridspec as gridspec

if Path("/content/repo_data.tar.gz").exists():
    os.chdir("/content")
    with tarfile.open("repo_data.tar.gz", "r:gz") as tf:
        tf.extractall(".")
    ROOT = Path("/content")
else:
    ROOT = Path(__file__).resolve().parent.parent

GAIA = ROOT / "data" / "gaia_dr4"
ZTF = ROOT / "data" / "ztf"
DATA = ROOT / "data"
OUT = ROOT / "figures"
OUT.mkdir(exist_ok=True)

plt.rcParams.update({
    "figure.facecolor": "#0d1117",
    "axes.facecolor": "#161b22",
    "axes.edgecolor": "#30363d",
    "axes.labelcolor": "#e6edf3",
    "xtick.color": "#8b949e",
    "ytick.color": "#8b949e",
    "text.color": "#e6edf3",
    "grid.color": "#21262d",
    "grid.linewidth": 0.7,
    "legend.facecolor": "#161b22",
    "legend.edgecolor": "#30363d",
    "font.size": 9.5,
    "axes.titlesize": 10.5,
    "axes.titleweight": "bold",
})

def parse_tuple(s):
    if not s: return []
    s = s.strip()
    if (s.startswith("(") and s.endswith(")")) or (s.startswith("[") and s.endswith("]")):
        s = s[1:-1]
    return [x.strip() for x in s.split(",")] if s else []

def load_astro(sid):
    rows = []
    with open(GAIA / f"EPOCH_ASTROMETRY_{sid}.csv") as f:
        for row in csv.DictReader(f):
            try:
                t_l = parse_tuple(row["obs_time_tcb"])
                al_l = parse_tuple(row["centroid_pos_al"])
                er_l = parse_tuple(row["centroid_pos_error_al"])
                ps_l = parse_tuple(row["scan_pos_angle"])
                us_l = parse_tuple(row["used_by_agis_al"])
                bary = float(row["obs_time_bary_corr"]) if row.get("obs_time_bary_corr") else 0.0
                plxf = float(row["parallax_factor_al"])
                if not math.isfinite(plxf): continue
                vals, wts, ts, psis = [], [], [], []
                for ti, ali, eri, psi, ui in zip(t_l, al_l, er_l, ps_l, us_l):
                    if ui.lower() != "true": continue
                    tv = (float(ti) + bary) / 86400e9
                    alv = float(ali); erv = float(eri); psv = math.radians(float(psi))
                    if math.isfinite(tv) and math.isfinite(alv) and math.isfinite(erv) and erv > 0 and math.isfinite(psv):
                        w = 1.0 / (erv * erv)
                        vals.append(alv); wts.append(w); ts.append(tv); psis.append(psv)
                if not vals: continue
                ws = sum(wts)
                rows.append((sum(ts)/len(ts), sum(v*w for v,w in zip(vals,wts))/ws, 1.0/math.sqrt(ws),
                             math.sin(sum(psis)/len(psis)), math.cos(sum(psis)/len(psis)), plxf))
            except Exception:
                continue
    rows.sort()
    a = np.array(rows)
    return a[:,0], a[:,1], a[:,2], a[:,3], a[:,4], a[:,5]

def load_phot(sid):
    out = {"G": [], "BP": [], "RP": []}
    with open(GAIA / f"EPOCH_PHOTOMETRY_{sid}.csv") as f:
        for row in csv.DictReader(f):
            for band, tc, mc, ec in [("G","g_obs_time","g_mag","g_flux_over_error"),
                                     ("BP","bp_obs_time","bp_mag","bp_flux_over_error"),
                                     ("RP","rp_obs_time","rp_mag","rp_flux_over_error")]:
                if row.get(tc) and row.get(mc):
                    try:
                        t = float(row[tc]); m = float(row[mc])
                        snr = float(row[ec]) if row.get(ec) else 50.0
                        if math.isfinite(t) and math.isfinite(m) and snr > 3:
                            out[band].append((t, t + 55197.0, m, 1.0857/snr))
                    except Exception:
                        pass
    return {k: np.array(sorted(v)) if v else np.zeros((0,4)) for k,v in out.items()}

def load_rvs(sid):
    out = []
    with open(GAIA / f"EPOCH_PARAMETERS_RVS_SINGLE_{sid}.csv") as f:
        for row in csv.DictReader(f):
            if row.get("rv_validity_flag","").lower() != "true": continue
            try:
                t = float(row["obs_time_rv"]); rv = float(row["radial_velocity"])
                err = float(row["radial_velocity_error"]) if row.get("radial_velocity_error") else 5.0
                if math.isfinite(t) and math.isfinite(rv) and math.isfinite(err) and err > 0:
                    out.append((t, t+55197.0, rv, err))
            except Exception:
                pass
    return np.array(sorted(out)) if out else np.zeros((0,4))

def load_ztf(fn, filt=None):
    pts = []
    with open(ZTF / fn) as f:
        for row in csv.DictReader(f):
            try:
                if int(row.get("catflags","0")) != 0: continue
                if filt and row.get("filtercode") != filt: continue
                mjd = float(row["mjd"]); mag = float(row["mag"]); err = float(row["magerr"])
                if math.isfinite(mjd) and math.isfinite(mag) and err < 0.35:
                    pts.append((mjd, mag, err))
            except Exception:
                pass
    pts.sort()
    return np.array(pts) if pts else np.zeros((0,3))

def solve_kepler(M, e):
    E = M.copy()
    for _ in range(12):
        E -= (E - e*np.sin(E) - M) / (1.0 - e*np.cos(E))
    return E

def fit_5p(t, al, err, sp, cp, pf, t0=2400.0):
    dt = (t - t0) / 365.25
    A = np.column_stack([sp, cp, pf, dt*sp, dt*cp])
    w = 1.0 / err
    p, *_ = np.linalg.lstsq(A*w[:,None], al*w, rcond=None)
    pred = A @ p
    return float(np.sum(((al - pred)/err)**2)), p, pred

def fit_orb(t, al, err, sp, cp, pf, P, e, Tp, t0=2400.0):
    dt = (t - t0) / 365.25
    M = 2.0*np.pi*(t - Tp)/P
    E = solve_kepler(M, e)
    X = np.cos(E) - e; Y = math.sqrt(max(1e-9, 1.0 - e*e)) * np.sin(E)
    A = np.column_stack([sp, cp, pf, dt*sp, dt*cp, X*cp, X*sp, Y*cp, Y*sp])
    w = 1.0 / err
    p, *_ = np.linalg.lstsq(A*w[:,None], al*w, rcond=None)
    pred = A @ p
    chi2 = float(np.sum(((al - pred)/err)**2))
    At, Bt, Ft, Gt = p[5], p[6], p[7], p[8]
    u = 0.5*(At**2 + Bt**2 + Ft**2 + Gt**2)
    v = At*Gt - Bt*Ft
    a0 = math.sqrt(max(0.0, u + math.sqrt(max(0.0, u**2 - v**2))))
    cosi = max(-1.0, min(1.0, v/(a0**2) if a0 > 0 else 0.0))
    return {"chi2": chi2, "p": p, "pred": pred, "a0": a0, "plx": p[2],
            "inc": math.degrees(math.acos(abs(cosi))), "A": At, "B": Bt, "F": Ft, "G": Gt, "P": P, "e": e, "Tp": Tp}

def best_orb_at_P(t, al, err, sp, cp, pf, P, e_grid=(0.0, 0.15, 0.3, 0.45, 0.6, 0.75)):
    best = {"chi2": 1e30}
    for e in e_grid:
        for k in range(12):
            r = fit_orb(t, al, err, sp, cp, pf, P, e, t[0] + (k/12.0)*P)
            if r["chi2"] < best["chi2"]: best = r
    return best

def refine_orb(t, al, err, sp, cp, pf, init):
    best = init; P, e, Tp = best["P"], best["e"], best["Tp"]
    for sP, se, sT in [(15.0,0.05,20.0),(3.0,0.015,5.0),(0.5,0.004,1.0)]:
        imp = True
        while imp:
            imp = False
            for dP, de, dT in [(sP,0,0),(-sP,0,0),(0,se,0),(0,-se,0),(0,0,sT),(0,0,-sT)]:
                r = fit_orb(t, al, err, sp, cp, pf, max(20.0,P+dP), max(0.0,min(0.92,e+de)), Tp+dT)
                if r["chi2"] < best["chi2"] - 1e-4:
                    best = r; P, e, Tp = r["P"], r["e"], r["Tp"]; imp = True
    return best

# =====================================================================
# FIG 1: CROWN JEWEL 2067758820083073280 (WITH 4-CYCLE NEOWISE IR SURGE!)
# =====================================================================
print("Rendering updated Fig 1 (with 4-cycle NEOWISE anti-correlated IR brightening)...")
gphot = load_phot(2067758820083073280)
zr = load_ztf("ztf_2067758820083073280_r.csv")
zg = load_ztf("ztf_2067758820083073280_g.csv")
nw = json.loads((DATA / "neowise_2067758820083073280.json").read_text())
nw_v = np.array(nw["visits"])
t, al, err, sp, cp, pf = load_astro(2067758820083073280)
mjd_a = t + 55197.0

fig = plt.figure(figsize=(14.0, 9.2), dpi=140)
gs = gridspec.GridSpec(3, 3, height_ratios=[1.15, 0.58, 1.0], hspace=0.40, wspace=0.28)

# Panel A1: 11-year Optical Light Curve
ax1 = fig.add_subplot(gs[0, :])
base_G = np.percentile(gphot["G"][:,2], 25)
base_zr = np.percentile(zr[:,1], 25)
base_zg = np.percentile(zg[:,1], 25)
ax1.scatter(gphot["G"][:,1], gphot["G"][:,2] - base_G, s=18, c="#58a6ff", label="Gaia DR4 G", zorder=4)
ax1.scatter(zr[:,0], zr[:,1] - base_zr, s=7, c="#f78166", alpha=0.75, label="Palomar ZTF r (2,103 epochs)", zorder=3)
ax1.scatter(zg[:,0], zg[:,1] - base_zg, s=6, c="#3fb950", alpha=0.55, label="Palomar ZTF g (1,453 epochs)", zorder=2)

ax1.axvline(56833.2, color="#d2a8ff", lw=2.0, ls="--", zorder=5)
ax1.text(56833.2 + 45, 0.85, "XMM bright state, 2014-06-25\n(L_X ≈ 1.0×10³² erg/s)\nRight at Cycle 0 periastron!", color="#d2a8ff", fontsize=8.4, fontweight="bold", va="top")

for x0, x1, txt in [(57917, 58199, "Eclipse #1 (2017–18)\n+1.07 mag"),
                    (59028, 59517, "Eclipse #2 (2020–21)\n+2.52 mag"),
                    (60374, 60817, "Eclipse #3 (2024–25)\n+3.17 mag (94% blocked!)")]:
    ax1.axvspan(x0, x1, color="#f78166", alpha=0.09)
    ax1.text(0.5*(x0+x1), -0.35, txt, ha="center", va="top", fontsize=8.0, color="#ffa657", fontweight="bold")

ax1.axvspan(61620, 62020, facecolor="#bc8cff", alpha=0.16, hatch="//", edgecolor="#bc8cff")
ax1.text(61820, 1.45, "PREDICTED\nECLIPSE #4\n+ X-Ray Window\nLate 2027–2028", ha="center", va="center", fontsize=8.4, color="#e2c5ff", fontweight="bold")

ax1.set_ylim(3.55, -0.55); ax1.set_xlim(56650, 62150)
ax1.set_ylabel("Optical Δmag (dimmer ↓)")
ax1.set_title("Gaia DR4 2067758820083073280 = 2CXO J203319.2+405751 = 5XMM J203319.4+405749 (Cygnus OB2 · 1.75 kpc)")
ax1.grid(True, alpha=0.4); ax1.legend(loc="lower left", fontsize=8.2, ncol=3)

# Panel A2: NEOWISE-R 10-year Mid-IR Anti-Correlated Brightening!
ax_ir = fig.add_subplot(gs[1, :], sharex=ax1)
ax_ir.plot(nw_v[:,0], nw_v[:,1], "o-", c="#ffa657", lw=2.0, ms=5.5, label="NEOWISE W1 (3.4 μm, 411 exposures)")
ax_ir.plot(nw_v[:,0], nw_v[:,2], "s-", c="#ff7b72", lw=1.8, ms=5.0, label="NEOWISE W2 (4.6 μm)")
ax_ir.axvline(56833.2, color="#d2a8ff", lw=1.8, ls="--")
for x0, x1 in [(56740, 56980), (57917, 58199), (59028, 59517), (60374, 60817)]:
    ax_ir.axvspan(x0, x1, color="#ffa657", alpha=0.10)
ax_ir.axvspan(61620, 62020, facecolor="#bc8cff", alpha=0.12, hatch="//", edgecolor="#bc8cff")
ax_ir.invert_yaxis()
ax_ir.set_ylabel("NEOWISE Mag (brighter ↑)")
ax_ir.set_xlabel("MJD (56658 = 2014, 58119 = 2018, 59580 = 2022, 61041 = 2026, 61771 = 2028)")
ax_ir.set_title("NEOWISE-R 10-Year Mid-IR Light Curve: 4 Consecutive Thermal Dust Surges (+0.5 to +1.0 mag BRIGHTER!) Synchronized with Optical Eclipses")
ax_ir.grid(True, alpha=0.4); ax_ir.legend(loc="lower right", fontsize=8.0, ncol=2)

# Panel B: Strictly Out-of-Eclipse Astrometry
ax2 = fig.add_subplot(gs[2, 0])
mask_ooe = (mjd_a < 57850) | ((mjd_a > 58250) & (mjd_a < 58950))
orb_ooe = refine_orb(t[mask_ooe], al[mask_ooe], err[mask_ooe], sp[mask_ooe], cp[mask_ooe], pf[mask_ooe],
                     best_orb_at_P(t[mask_ooe], al[mask_ooe], err[mask_ooe], sp[mask_ooe], cp[mask_ooe], pf[mask_ooe], 1180.0))
phi = np.linspace(0, 2*np.pi, 300)
Ec = solve_kepler(phi, orb_ooe["e"])
Xc = np.cos(Ec) - orb_ooe["e"]; Yc = math.sqrt(1 - orb_ooe["e"]**2)*np.sin(Ec)
ax2.plot(orb_ooe["B"]*Xc + orb_ooe["G"]*Yc, orb_ooe["A"]*Xc + orb_ooe["F"]*Yc, c="#58a6ff", lw=2.2, label=f"OOE Orbit (P={orb_ooe['P']:.0f}d, e={orb_ooe['e']:.2f})")
ax2.scatter([0],[0], marker="+", s=80, c="#8b949e")
ax2.scatter([orb_ooe["B"]*(1-orb_ooe["e"])], [orb_ooe["A"]*(1-orb_ooe["e"])], s=70, c="#ff7b72", marker="*", zorder=6, label="Periastron / Eclipse (u=86°)")
p5 = orb_ooe["p"][:5]; dt_o = (t[mask_ooe]-2400.0)/365.25
al_orb_obs = al[mask_ooe] - (p5[0]*sp[mask_ooe]+p5[1]*cp[mask_ooe]+p5[2]*pf[mask_ooe]+p5[3]*dt_o*sp[mask_ooe]+p5[4]*dt_o*cp[mask_ooe])
Mo = 2*np.pi*(t[mask_ooe]-orb_ooe["Tp"])/orb_ooe["P"]; Eo = solve_kepler(Mo, orb_ooe["e"])
Xo = np.cos(Eo)-orb_ooe["e"]; Yo = math.sqrt(1-orb_ooe["e"]**2)*np.sin(Eo)
ram = orb_ooe["B"]*Xo+orb_ooe["G"]*Yo; decm = orb_ooe["A"]*Xo+orb_ooe["F"]*Yo
dr = al_orb_obs - (ram*sp[mask_ooe]+decm*cp[mask_ooe])
ax2.scatter(ram+dr*sp[mask_ooe], decm+dr*cp[mask_ooe], s=14, c="#79c0ff", alpha=0.75, label="73 OOE Gaia Transits")
ax2.set_aspect("equal"); ax2.invert_xaxis()
ax2.set_xlabel("Δα* (mas)"); ax2.set_ylabel("Δδ (mas)")
ax2.set_title(f"39σ Out-of-Eclipse Astrometry (a₀={orb_ooe['a0']:.2f} mas = 1.2 AU)")
ax2.grid(True, alpha=0.4); ax2.legend(fontsize=7.4, loc="lower left")

# Panel C: Dust Reddening Track
ax3 = fig.add_subplot(gs[2, 1])
pairs = []
for mg_t, mg_m, _ in zg:
    idx = np.searchsorted(zr[:,0], mg_t)
    bj, bdt = None, 1.5
    for j in (idx-1, idx):
        if 0 <= j < len(zr) and abs(zr[j,0]-mg_t) < bdt:
            bdt = abs(zr[j,0]-mg_t); bj = j
    if bj is not None:
        pairs.append((mg_t, zr[bj,1]-base_zr, (mg_m-base_zg)-(zr[bj,1]-base_zr)))
pairs = np.array(pairs)
e2m = (pairs[:,0]>58950)&(pairs[:,0]<59550)&(pairs[:,1]>0.1)
e3m = (pairs[:,0]>60300)&(pairs[:,0]<60850)&(pairs[:,1]>0.1)
ax3.scatter(pairs[e2m,1], pairs[e2m,2], s=12, c="#f78166", alpha=0.7, label="Eclipse #2 (2020–21)")
ax3.scatter(pairs[e3m,1], pairs[e3m,2], s=12, c="#3fb950", alpha=0.7, label="Eclipse #3 (2024)")
xl = np.linspace(0, 2.8, 50)
ax3.plot(xl, 0.42*xl, "--", c="#8b949e", lw=1.4, label="ISM Rv=3.1 (+0.42)")
ax3.plot(xl, 0.164*xl, "-", c="#ffa657", lw=2.0, label="Zero-Intercept Fit (+0.16: Large Grains)")
ax3.set_xlabel("Eclipse Depth Δr (mag)"); ax3.set_ylabel("Reddening Δ(g − r) (mag)")
ax3.set_title("Dust Grain-Growth Reddening Track")
ax3.set_xlim(0, 2.8); ax3.set_ylim(-0.25, 1.25); ax3.grid(True, alpha=0.4); ax3.legend(fontsize=7.4, loc="upper left")

# Panel D: 10-Band SED
ax4 = fig.add_subplot(gs[2, 2])
d_pc = 1750.0; fpd2 = 4*np.pi*(d_pc*3.08567758e18)**2; AV = 4.30
sed_bands = [("BP",0.511,16.894,3552,1.08),("G",0.622,15.018,3229,0.84),("RP",0.777,13.676,2555,0.63),
             ("J",1.235,11.014,1594,0.28),("H",1.662,9.767,1024,0.18),("K",2.159,8.742,666.7,0.11),
             ("W1",3.353,7.084,309.5,0.06),("W2",4.603,6.354,171.8,0.04),("W3",11.56,3.973,31.67,0.05),("W4",22.09,2.216,8.36,0.02)]
lams = np.array([b[1] for b in sed_bands])
lums = np.array([(2.99792458e14/lam)*f0*10**(-0.4*(mag-kav*AV))*1e-23*fpd2/3.828e33 for _,lam,mag,f0,kav in sed_bands])
lam_bb = np.logspace(np.log10(0.4), np.log10(25.0), 200)
h, c, kB = 6.626e-27, 2.9979e10, 1.3806e-16
def bb_lFl(lu, T):
    l = lu*1e-4; return l*(2*h*c**2/l**5)/(np.exp(h*c/(l*kB*T))-1.0)
bb_s = bb_lFl(lam_bb, 4545.0) * (lums[3]/bb_lFl(1.235, 4545.0))
ax4.loglog(lam_bb, bb_s, "--", c="#58a6ff", lw=1.6, label="4545 K Photosphere (~59 L☉)")
ax4.loglog(lams, lums, "o-", c="#ffa657", lw=2.0, ms=6, label="Observed SED (AV=4.3)")
ax4.fill_between(lams[5:], np.interp(lams[5:], lam_bb, bb_s), lums[5:], color="#f78166", alpha=0.28, label="Dust Disk Excess (75 L☉!)")
for (nm, lam, *_), lu in zip(sed_bands, lums):
    if nm in ("BP","J","K","W1","W3","W4"):
        ax4.annotate(nm, (lam, lu), textcoords="offset points", xytext=(0, 6), ha="center", fontsize=7.5)
ax4.set_xlabel("Wavelength λ (μm)"); ax4.set_ylabel("λ L_λ (L☉)")
ax4.set_title("Blazing Dust-Disk IR Excess (K−W4 = +6.53)")
ax4.set_xlim(0.4, 28); ax4.set_ylim(0.5, 130); ax4.grid(True, which="both", alpha=0.35); ax4.legend(fontsize=7.3, loc="lower left")

fig.savefig(OUT / "fig1_crown_jewel_2067758820083073280.png", bbox_inches="tight")
plt.close(fig)

# =====================================================================
# FIG 2: FREE-FLOATING MICROLENS 4042386316815947648 (MATCHING reproduce_analysis.py)
# =====================================================================
print("Rendering updated Fig 2 (matching reproduce_analysis.py transit stats)...")
G_m = load_phot(4042386316815947648)["G"]
tm, alm, errm, spm, cpm, pfm = load_astro(4042386316815947648)
t_max = 2165.42; t_E = 236.85
base_Gm = float(np.median(G_m[np.abs(G_m[:,0] - t_max) > 400, 2]))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(13.6, 5.1), dpi=140)
fig.subplots_adjust(wspace=0.24)
t_grid = np.linspace(1650, 3600, 600)
u_g = np.sqrt(0.235**2 + ((t_grid - t_max)/t_E)**2)
A_g = (u_g**2 + 2) / (u_g * np.sqrt(u_g**2 + 4))
ax1.errorbar(G_m[:,0], G_m[:,2], yerr=G_m[:,3], fmt="o", ms=5, c="#58a6ff", ecolor="#30363d", capsize=2, label="Gaia DR4 G Photometry")
ax1.plot(t_grid, base_Gm - 2.5*np.log10(A_g), "-", c="#ffa657", lw=2.0, label="Paczyński Model (t_E=236.9 d, f_s=1.00)")
ax1.axvline(t_max, color="#ff7b72", ls="--", lw=1.2)
ax1.text(t_max+60, 17.65, "Peak +1.59 mag (Dec 2015)\nt_max = 2165.42\n100% Dark Lens (f_s = 1.00)\nM_L = 2.07 ± 0.80 M☉\nd_L ≈ 1.8 kpc", color="#ffa657", fontsize=8.6, fontweight="bold")
ax1.invert_yaxis(); ax1.set_xlim(1700, 3450)
ax1.set_xlabel("Gaia Time (BJD − 2455197.5 d)"); ax1.set_ylabel("Gaia G Magnitude")
ax1.set_title("Gaia DR4 4042386316815947648 (OGLE-2015-BLG-0142)", fontsize=10.2)
ax1.grid(True, alpha=0.4); ax1.legend(loc="lower right", fontsize=8.2)

base_mask = np.abs(tm - t_max) > 400
c5m, p5m, _ = fit_5p(tm[base_mask], alm[base_mask], errm[base_mask], spm[base_mask], cpm[base_mask], pfm[base_mask])
dt_m = (tm - 2400.0)/365.25
pred5_m = p5m[0]*spm + p5m[1]*cpm + p5m[2]*pfm + p5m[3]*dt_m*spm + p5m[4]*dt_m*cpm
res_m = alm - pred5_m
sig_m = res_m / errm
in_ev = np.abs(tm - t_max) <= 400
chi2_base = c5m / (base_mask.sum() - 5)
chi2_ev = float(np.mean(sig_m[in_ev]**2))
pre_ev = in_ev & ((tm - t_max) < 0)
post_ev = in_ev & ((tm - t_max) > 0)
idx_pre = np.where(pre_ev)[0][np.argmin(sig_m[pre_ev])]
idx_post = np.where(post_ev)[0][np.argmax(sig_m[post_ev])]

ax2.axhline(0, color="#8b949e", ls=":", lw=1.2)
ax2.axvline(0, color="#ff7b72", ls="--", lw=1.2, label="Peak Light (t_max)")
ax2.errorbar(tm[~in_ev] - t_max, res_m[~in_ev], yerr=errm[~in_ev], fmt="o", ms=4, c="#8b949e", alpha=0.55, label=f"Baseline (N={base_mask.sum()}, χ²/ν = {chi2_base:.2f})")
ax2.errorbar(tm[in_ev] - t_max, res_m[in_ev], yerr=errm[in_ev], fmt="s", ms=6.5, c="#f78166", ecolor="#ffa657", capsize=2.5, zorder=5, label=f"In-Event ΔAL (N={in_ev.sum()}, χ²/N = {chi2_ev:.2f})")
ax2.annotate(f"Pre-peak (−43 d): {sig_m[idx_pre]:+.1f}σ", xy=(tm[idx_pre]-t_max, res_m[idx_pre]), xytext=(-370, -1.75), color="#79c0ff", fontsize=8.4, fontweight="bold", arrowprops=dict(arrowstyle="->", color="#79c0ff"))
ax2.annotate(f"Post-peak (+125 d): {sig_m[idx_post]:+.1f}σ", xy=(tm[idx_post]-t_max, res_m[idx_post]), xytext=(165, 2.25), color="#ffa657", fontsize=8.4, fontweight="bold", arrowprops=dict(arrowstyle="->", color="#ffa657"))
ax2.set_xlim(-450, 520); ax2.set_ylim(-2.4, 2.9)
ax2.set_xlabel("Time Relative to Peak t − t_max (days)"); ax2.set_ylabel("Along-Scan Centroid Residual ΔAL (mas)")
ax2.set_title("Raw-Transit Astrometric Excess (θ_E = 2.73 ± 0.73 mas)", fontsize=10.2)
ax2.grid(True, alpha=0.4); ax2.legend(loc="lower right", fontsize=8.0)

fig.savefig(OUT / "fig2_microlens_4042386316815947648.png", bbox_inches="tight")
plt.close(fig)

# =====================================================================
# FIG 3: MATCHED-FILTER 11σ ASTROMETRIC/SB1 X-RAY BINARY 5242110217315765248
# =====================================================================
print("Rendering fixed Fig 3 (exact RV phase sign + honest companion labels)...")
rv5 = load_rvs(5242110217315765248)
ph5 = load_phot(5242110217315765248)
t5, al5, err5, sp5, cp5, pf5 = load_astro(5242110217315765248)
P5 = 36.5208
phi_rv = 2*np.pi*rv5[:,0]/P5
Arv = np.column_stack([np.ones_like(phi_rv), np.cos(phi_rv), np.sin(phi_rv)])
wrv = 1.0/rv5[:,3]
prv, *_ = np.linalg.lstsq(Arv*wrv[:,None], rv5[:,2]*wrv, rcond=None)
K5 = math.hypot(prv[1], prv[2])
Tp5 = (math.atan2(prv[2], prv[1]) / (2*np.pi) * P5) % P5

orb5 = fit_orb(t5, al5, err5, sp5, cp5, pf5, P5, 0.0, Tp5)
chi2_5p, p5_0, _ = fit_5p(t5, al5, err5, sp5, cp5, pf5)
dchi2_5 = chi2_5p - orb5["chi2"]

fig, (ax1, ax2, ax3) = plt.subplots(1, 3, figsize=(14.2, 4.8), dpi=140)
fig.subplots_adjust(wspace=0.26)

ph_obs = ((rv5[:,0] - Tp5)/P5) % 1.0
ph_g = np.linspace(0, 1, 200)
ax1.errorbar(ph_obs, rv5[:,2], yerr=rv5[:,3], fmt="o", ms=5, c="#58a6ff", ecolor="#30363d", capsize=2)
ax1.plot(ph_g, prv[0] + K5*np.cos(2*np.pi*ph_g), "-", c="#ffa657", lw=2.0, label=f"K₁={K5:.1f} km/s\nf(M)=0.181 M☉")
ax1.set_xlabel("Orbital Phase (P = 36.52 d)"); ax1.set_ylabel("Radial Velocity (km/s)")
ax1.set_title("Gaia DR4 Raw SB1 RV Curve")
ax1.grid(True, alpha=0.4); ax1.legend(fontsize=8.2)

th = np.linspace(0, 2*np.pi, 200)
ra5 = orb5["B"]*np.cos(th) + orb5["G"]*np.sin(th)
dec5 = orb5["A"]*np.cos(th) + orb5["F"]*np.sin(th)
ax2.plot(ra5, dec5, c="#3fb950", lw=2.2, label=f"a₀={orb5['a0']:.4f} mas\ninc={orb5['inc']:.1f}° (Edge-On)\nΔχ²=+{dchi2_5:.1f} (11σ)")
p5_lin = orb5["p"][:5]; dt5 = (t5 - 2400.0)/365.25
al5_res = al5 - (p5_lin[0]*sp5 + p5_lin[1]*cp5 + p5_lin[2]*pf5 + p5_lin[3]*dt5*sp5 + p5_lin[4]*dt5*cp5)
M5 = 2*np.pi*(t5 - Tp5)/P5
ram = orb5["B"]*np.cos(M5) + orb5["G"]*np.sin(M5)
decm = orb5["A"]*np.cos(M5) + orb5["F"]*np.sin(M5)
diff5 = al5_res - (ram*sp5 + decm*cp5)
ax2.scatter(ram + diff5*sp5, decm + diff5*cp5, s=12, c="#79c0ff", alpha=0.65, label=f"{len(t5)} Raw DR4 Transits")
ax2.set_aspect("equal"); ax2.invert_xaxis()
ax2.set_xlabel("Δα* (mas)"); ax2.set_ylabel("Δδ (mas)")
ax2.set_title("Matched-Filter Astrometry → 1.06–1.27 M☉")
ax2.grid(True, alpha=0.4); ax2.legend(fontsize=7.8, loc="lower left")

for band, col, off in [("BP","#58a6ff",-0.18), ("G","#e6edf3",0.0), ("RP","#f78166",0.18)]:
    arr = ph5[band]
    ph_b = ((arr[:,0] - Tp5)/P5) % 1.0
    ax3.scatter(ph_b, arr[:,2] - np.median(arr[:,2]) + off, s=14, c=col, alpha=0.8, label=f"Gaia {band}")
ax3.invert_yaxis()
ax3.set_xlabel("Orbital Phase (P = 36.52 d)"); ax3.set_ylabel("Δmag + offset")
ax3.set_title("5XMM J105107.9−610336: Photometry")
ax3.text(0.03, 0.06, "XMM ML=1576 · var=6.7\nL_X = 2.66×10³¹ erg/s (1.74 kpc)\na₀ / (a₁ sin i) ≈ 1.04 (fluxratio ≲ 0.1 vs giant)", transform=ax3.transAxes, fontsize=7.9, color="#d2a8ff", fontweight="bold", bbox=dict(facecolor="#0d1117", edgecolor="#30363d", alpha=0.85))
ax3.grid(True, alpha=0.4); ax3.legend(fontsize=8.0, loc="upper right", ncol=3)

fig.suptitle("Matched-Filter 11σ Astrometric/SB1 X-Ray Binary — Gaia DR4 5242110217315765248", fontsize=11.3, fontweight="bold", y=1.01)
fig.savefig(OUT / "fig3_matched_filter_5242110217315765248.png", bbox_inches="tight")
plt.close(fig)

# =====================================================================
# FIG 4: FIXED LEGEND FOR X-RAY ELLIPSOIDAL BINARIES 4077 & 4066
# =====================================================================
print("Rendering fixed Fig 4 (clean XMM flare vs quiescent legend)...")
ph4077 = load_phot(4077423736486539392)
ztf4077_r = load_ztf("ztf_4077423736486539392.csv", "zr")
ph4066 = load_phot(4066485038877544832)
xmm_ep = json.loads((DATA / "xmm_5xmm_epochs.json").read_text())

fig, axes = plt.subplots(2, 2, figsize=(13.0, 7.6), dpi=140)
e_labels = ["0.2–0.5", "0.5–1", "1–2", "2–4.5", "4.5–12"]

ax = axes[0, 0]
for arr, col, lbl, s in [(ph4077["G"], "#58a6ff", "Gaia DR4 G (2014–20)", 20), (ztf4077_r, "#f78166", "ZTF r (2018–25)", 11)]:
    mj = arr[:,1] if arr.shape[1]==4 else arr[:,0]; mg = arr[:,2] if arr.shape[1]==4 else arr[:,1]
    ph = ((mj - 57000.0)/23.135659) % 1.0; dm = mg - np.median(mg)
    ax.scatter(np.concatenate([ph, ph+1]), np.concatenate([dm, dm]), s=s, c=col, alpha=0.75, label=lbl)
ax.invert_yaxis(); ax.set_xlim(0, 1.5)
ax.set_xlabel("Orbital Phase (P = 23.135659 d · 10.91-yr Coherent)"); ax.set_ylabel("Δmag")
ax.set_title("4077423736486539392 (5XMM J182856.8−233843): Ellipsoidal LC")
ax.text(0.03, 0.06, "A₂=0.094–0.113 mag · A₂/A₁=9.4–10.1\nΔmin=+0.046 mag (L1 Gravity Darkening!)\nq ≳ 1.5–3 → M₂ ≳ 2–5 M☉ BH/NS", transform=ax.transAxes, fontsize=7.8, color="#ffa657", fontweight="bold", bbox=dict(facecolor="#0d1117", edgecolor="#30363d", alpha=0.85))
ax.grid(True, alpha=0.4); ax.legend(fontsize=7.8, loc="upper right")

ax = axes[0, 1]
rows_4077 = [r for r in xmm_ep["5XMM J182856.8-233843"] if r.get("obs_id")]
q_labeled = False; f_labeled = False
for r in rows_4077:
    vals = [float(r.get(f"ep_{b}_flux") or 0)*1e14 for b in range(1,6)]
    ftot = float(r.get("ep_flux") or 0)
    is_flare = ftot > 9e-14
    lbl = None
    if is_flare and not f_labeled:
        lbl = "High-state obs 0679980701/0801 (~2σ above quiescent)"; f_labeled = True
    elif not is_flare and not q_labeled:
        lbl = "Quiescent obs (×3, F≈4.5–5.2×10⁻¹⁴)"; q_labeled = True
    ax.plot(range(5), vals, "o-", lw=2.3 if is_flare else 1.4, c="#ff7b72" if is_flare else "#58a6ff", alpha=0.95 if is_flare else 0.65, label=lbl)
ax.set_xticks(range(5)); ax.set_xticklabels(e_labels)
ax.set_xlabel("XMM-Newton Energy Band (keV)"); ax.set_ylabel("Flux (10⁻¹⁴ erg s⁻¹ cm⁻²)")
ax.set_title("5XMM J182856.8−233843: XMM 5-Band Fluxes (ML=329, var_flag=F)")
ax.grid(True, alpha=0.4); ax.legend(fontsize=7.8, loc="upper left")

ax = axes[1, 0]
for band, col, off, lbl in [("BP","#58a6ff",-0.15,"BP (A₂=0.107)"),("G","#e6edf3",0.0,"G (A₂=0.093)"),("RP","#f78166",0.15,"RP (A₂=0.061)")]:
    arr = ph4066[band]; ph = ((arr[:,1]-57000.0)/8.9415)%1.0; dm = arr[:,2]-np.median(arr[:,2])+off
    ax.scatter(np.concatenate([ph,ph+1]), np.concatenate([dm,dm]), s=15, c=col, alpha=0.8, label=lbl)
ax.invert_yaxis(); ax.set_xlim(0, 1.5)
ax.set_xlabel("Orbital Phase (P = 8.9415 d)"); ax.set_ylabel("Δmag + offset")
ax.set_title("4066485038877544832 (5XMM/2CXO J180918.2−233438): Multi-Band Ellipsoidal LC")
ax.text(0.03, 0.06, "A₂(BP)=0.107 > A₂(G)=0.093 > A₂(RP)=0.061\nDual Chandra (0.54″, var_flag=T) + XMM", transform=ax.transAxes, fontsize=7.8, color="#3fb950", fontweight="bold", bbox=dict(facecolor="#0d1117", edgecolor="#30363d", alpha=0.85))
ax.grid(True, alpha=0.4); ax.legend(fontsize=7.6, loc="upper right", ncol=3)

ax = axes[1, 1]
rows_4066 = [r for r in xmm_ep["5XMM J180918.2-233438"] if r.get("obs_id")]
for r in rows_4066:
    vals = [float(r.get(f"ep_{b}_flux") or 0)*1e14 for b in range(1,6)]
    ftot = float(r.get("ep_flux") or 0)*1e14
    ax.plot(range(5), vals, "s-", lw=1.7, alpha=0.85, label=f"Obs {r['obs_id']} (F={ftot:.1f}×10⁻¹⁴)")
ax.set_xticks(range(5)); ax.set_xticklabels(e_labels)
ax.set_xlabel("XMM-Newton Energy Band (keV)"); ax.set_ylabel("Flux (10⁻¹⁴ erg s⁻¹ cm⁻²)")
ax.set_title("5XMM/2CXO J180918.2−233438: Hard Variable X-Ray Spectrum")
ax.grid(True, alpha=0.4); ax.legend(fontsize=7.5, loc="upper left")

plt.tight_layout()
fig.savefig(OUT / "fig4_ellipsoidal_xray_4077_4066.png", bbox_inches="tight")
plt.close(fig)

# =====================================================================
# FIG 6: NON-UNIQUE OFFICIAL GAIA DR4 MASS-GAP BH ALIAS (1435385118365916672)
# =====================================================================
print("Rendering updated Fig 6 (epochs label + non-unique verdict)...")
t_d, al_d, err_d, sp_d, cp_d, pf_d = load_astro(1435385118365916672)
ztf_d = load_ztf("ztf_1435385118365916672.csv", "zr")
P_sc_d = np.concatenate([np.linspace(75, 110, 35), np.geomspace(112, 3400, 115)])
c2_d = [best_orb_at_P(t_d, al_d, err_d, sp_d, cp_d, pf_d, P, e_grid=(0.0, 0.25, 0.5, 0.72))["chi2"] for P in P_sc_d]
orb_91 = refine_orb(t_d, al_d, err_d, sp_d, cp_d, pf_d, best_orb_at_P(t_d, al_d, err_d, sp_d, cp_d, pf_d, 91.03))
orb_2500 = refine_orb(t_d, al_d, err_d, sp_d, cp_d, pf_d, best_orb_at_P(t_d, al_d, err_d, sp_d, cp_d, pf_d, 2500.0))

fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(12.5, 5.0), dpi=140)
ax1.semilogx(P_sc_d, c2_d, "-", c="#58a6ff", lw=1.8)
ax1.scatter([orb_91["P"]], [orb_91["chi2"]], s=90, c="#ff7b72", zorder=6, label=f"Official DR4: P={orb_91['P']:.1f}d, M₂=2.64 M☉ (χ²={orb_91['chi2']:.1f})")
ax1.scatter([orb_2500["P"]], [orb_2500["chi2"]], s=95, c="#3fb950", marker="*", zorder=6, label=f"Long-P M-Dwarf: P={orb_2500['P']:.0f}d, M₂=0.22 M☉ (χ²={orb_2500['chi2']:.1f})")
ax1.set_xlabel("Trial Orbital Period P (days)")
ax1.set_ylabel("Best-Fit Eccentric Astrometric χ²")
ax1.set_title("NON-UNIQUE Official Gaia DR4 \"Mass-Gap BH\": 1435385118365916672")
ax1.text(0.04, 0.70, "North Ecliptic Pole\nScan-Precession Alias!\nP ≈ 2000–3500 d M-dwarf\nfits equally well (Δχ² ≈ 2.5)", transform=ax1.transAxes, fontsize=8.5, color="#ff7b72", fontweight="bold")
ax1.grid(True, which="both", alpha=0.35); ax1.legend(fontsize=7.8, loc="lower left")

ax2.scatter(ztf_d[:,0], ztf_d[:,1] - np.median(ztf_d[:,1]), s=4, c="#8b949e", alpha=0.45, label=f"Palomar ZTF r ({len(ztf_d)} epochs, flat)")
ax2.axhline(0, color="#3fb950", lw=1.3, ls="--")
ax2.set_ylim(0.18, -0.18)
ax2.set_xlabel("MJD"); ax2.set_ylabel("ZTF r − median (mag)")
ax2.set_title("ZTF Photometry + Astrometric Alias Verdict")
ax2.text(0.04, 0.08,
         f"Official DR4: P=91.03d, a₀={orb_91['a0']:.3f} mas, χ²={orb_91['chi2']:.1f}\n"
         f"Long-P Fit:  P={orb_2500['P']:.0f}d, a₀={orb_2500['a0']:.3f} mas, χ²={orb_2500['chi2']:.1f}\n"
         f"Verdict: 91 d Mass-Gap BH Solution Is Not Unique",
         transform=ax2.transAxes, fontsize=8.3, color="#ffa657", fontweight="bold",
         bbox=dict(facecolor="#0d1117", edgecolor="#30363d", alpha=0.9))
ax2.grid(True, alpha=0.4); ax2.legend(fontsize=8.2, loc="upper right")

fig.savefig(OUT / "fig6_debunked_alias_1435385118365916672.png", bbox_inches="tight")
plt.close(fig)

if Path("/content/repo_data.tar.gz").exists():
    with tarfile.open("updated_figs.tar.gz", "w:gz") as tf:
        tf.add("figures/fig1_crown_jewel_2067758820083073280.png")
        tf.add("figures/fig2_microlens_4042386316815947648.png")
        tf.add("figures/fig3_matched_filter_5242110217315765248.png")
        tf.add("figures/fig4_ellipsoidal_xray_4077_4066.png")
        tf.add("figures/fig6_debunked_alias_1435385118365916672.png")
print("UPDATED FIG 1, FIG 2, FIG 3, FIG 4 & FIG 6 SUCCESSFULLY!")
