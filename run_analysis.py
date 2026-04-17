# -*- coding: utf-8 -*-
"""
run_analysis.py - Coseismic sea-level agitation analysis
Main pipeline. Figure 1 excluded (use fig01_map.py separately).
"""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy import stats as sp_stats
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import matplotlib.dates as mdates
import matplotlib.patches as mpatches
import matplotlib.image as mpimg
import warnings
warnings.filterwarnings("ignore")

from utils import (
    vincenty_distance, haversine_km,
    parse_khoa_csv, parse_khoa_met_pdf,
    detide, compute_cad_sliding, resample_cad_10min,
    compute_pooled_threshold,
    detect_onset_cad, sta_lta_onset, compute_psd,
    build_station_metadata, NAME_TO_CSV,
    classify_coast, classify_mechanism,
    COAST_MAP, EAST_PRIMARY, EXPECTED_STATIONS,
    validate_manuscript_consistency,
)

# ════════════════════════════════════════════════════════
# CONFIGURATION
# ════════════════════════════════════════════════════════
BASE    = Path(r"C:\Nature")
RAW_KR  = BASE/"data"/"raw"/"korea"
RAW_MET = BASE/"data"/"raw"/"met"
PROC    = BASE/"data"/"processed"
FIG     = BASE/"output"/"figures"
TBL     = BASE/"output"/"tables"
for d in [PROC, FIG, TBL]: d.mkdir(parents=True, exist_ok=True)

EQ_TIME_KST = pd.Timestamp("2011-03-11 14:46:00")
EQ_LAT, EQ_LON = 38.297, 142.373
VP, VS, V_TSUNAMI = 7.0, 4.0, 0.2
PRE_EQ_HOURS, POST_EQ_HOURS = 24, 6
STA_WIN, LTA_HOURS, STA_LTA_THRESHOLD, N_CONFIRM = 5, 3, 3.0, 3

COAST_COLORS = {"East":"#0072B2","South":"#E69F00","Jeju":"#009E73","West":"#D55E00"}

print("="*70)
print("  COSEISMIC SEA-LEVEL AGITATION ANALYSIS")
print(f"  EQ: {EQ_TIME_KST} KST | STA/LTA (STA={STA_WIN}, LTA={LTA_HOURS}h, thr={STA_LTA_THRESHOLD})")
print("="*70)

# ── STEP 1: METADATA ──
print("\n[1] Building station metadata...")
meta_df = build_station_metadata(EQ_LAT, EQ_LON)
meta_df.to_csv(TBL/"station_metadata.csv", index=False, encoding="utf-8-sig")

csv_name_map = {}
for fp in sorted(RAW_KR.glob("TideGauge_*.csv")):
    parts = fp.stem.split("_")
    if len(parts) >= 2: csv_name_map[parts[1]] = fp

matched_stations = []
for _, row in meta_df.iterrows():
    csv_key = NAME_TO_CSV.get(row["name_en"])
    if csv_key and csv_key in csv_name_map:
        matched_stations.append({"code":row["code"],"name_en":row["name_en"],
            "lat":row["lat"],"lon":row["lon"],"coast":row["coast"],
            "epic_dist":row["epic_dist_km"],"csv_path":str(csv_name_map[csv_key])})

matched_df = pd.DataFrame(matched_stations)
matched_df["epic_dist_vincenty"] = matched_df.apply(
    lambda r: vincenty_distance(r["lat"],r["lon"],EQ_LAT,EQ_LON), axis=1).round(1)
matched_df["p_arrival_min"] = matched_df["epic_dist_vincenty"]/VP/60
matched_df["s_arrival_min"] = matched_df["epic_dist_vincenty"]/VS/60
matched_df["coast"] = matched_df["name_en"].map(COAST_MAP)
unmapped = matched_df[matched_df["coast"].isna()]
for idx in unmapped.index:
    row = matched_df.loc[idx]
    matched_df.loc[idx,"coast"] = classify_coast(row["name_en"],row["lat"],row["lon"])
print(f"  Matched: {len(matched_df)} stations")

# ── STEP 2: PARSE CSV ──
print("\n[2] Parsing tide-gauge data...")
station_data = {}
for _, stn in matched_df.iterrows():
    df = parse_khoa_csv(stn["csv_path"])
    if df is not None and len(df) > 500:
        station_data[stn["name_en"]] = df
        print(f"  {stn['name_en']:<15s}: {len(df):>6d} rows")
print(f"  Parsed: {len(station_data)} stations")

# ── STEP 3: DE-TIDING & CAD ──
print("\n[3] De-tiding and computing CAD...")
detided_data, cad_data, cad_10min_data = {}, {}, {}
for name, df in station_data.items():
    res = detide(df); cad_s = compute_cad_sliding(res)
    cad_r = resample_cad_10min(cad_s, EQ_TIME_KST)
    detided_data[name] = res; cad_data[name] = cad_s; cad_10min_data[name] = cad_r

# ── STEP 4: THRESHOLD ──
print("\n[4] Computing threshold...")
east_names = matched_df[matched_df["coast"]=="East"]["name_en"].tolist()
pooled_threshold, pooled_mean, pooled_std = compute_pooled_threshold(
    cad_data, east_names, EQ_TIME_KST, PRE_EQ_HOURS)
print(f"  Pooled threshold: {pooled_threshold:.2f} cm")

# ── STEP 5: STA/LTA ONSET (East Sea only) ──
print("\n[5] STA/LTA onset detection (East Sea stations only)...")
onset_results = {}
for _, stn in matched_df.iterrows():
    name = stn["name_en"]
    if name not in detided_data: continue
    # Only run onset detection on East Sea stations
    if stn["coast"] != "East":
        print(f"  {name:<15s}: skipped (non-East)")
        continue
    result = sta_lta_onset(detided_data[name], EQ_TIME_KST, stn["p_arrival_min"],
        sta_win=STA_WIN, lta_hours=LTA_HOURS, threshold=STA_LTA_THRESHOLD,
        n_confirm=N_CONFIRM, search_hours=POST_EQ_HOURS)
    if result:
        result["epic_dist"] = stn["epic_dist_vincenty"]
        result["coast"] = stn["coast"]
        onset_results[name] = result
        print(f"  {name:<15s}: first={result['first_onset_min']}min, peak={result['peak_ratio']}")
    else:
        print(f"  {name:<15s}: no onset")

# ── STEP 6: MASTER RESULTS ──
print("\n[6] Building master results...")
master_results = []
for _, stn in matched_df.sort_values("epic_dist_vincenty").iterrows():
    name = stn["name_en"]
    if name not in detided_data: continue
    dist, coast = stn["epic_dist_vincenty"], stn["coast"]
    p_min, s_min = stn["p_arrival_min"], stn["s_arrival_min"]
    res = detided_data[name]
    pre_eq = res.loc[EQ_TIME_KST-pd.Timedelta(hours=3):EQ_TIME_KST-pd.Timedelta(minutes=5)].dropna()
    if len(pre_eq) < 30: continue
    pre_std = pre_eq.std()
    ratios = {}
    for win in [5,10,30,60]:
        post = res.loc[EQ_TIME_KST:EQ_TIME_KST+pd.Timedelta(minutes=win)].dropna()
        post_std = post.std() if len(post) > 3 else np.nan
        ratios[win] = post_std/pre_std if pre_std > 0 else np.nan
    ar30 = ratios[30]
    cad = cad_data.get(name); peak_cad = np.nan
    if cad is not None:
        post_cad = cad.loc[EQ_TIME_KST:EQ_TIME_KST+pd.Timedelta(hours=POST_EQ_HOURS)].dropna()
        if len(post_cad) > 0: peak_cad = post_cad.max()
    onset = onset_results.get(name)
    has_first = onset is not None
    has_conf = onset is not None and pd.notna(onset.get("confirmed_onset_min"))
    sensor = station_data[name]["sensor"].value_counts().idxmax()
    mechanism = classify_mechanism(name, coast, ar30, has_first, has_conf,
        onset["first_onset_min"] if has_first else np.nan, p_min, sensor)
    master_results.append({
        "name_en":name,"coast":coast,"epic_dist_km":dist,"sensor":sensor,
        "p_arrival_min":round(p_min,2),"s_arrival_min":round(s_min,2),
        "first_onset_time":onset["first_onset_time"] if has_first else None,
        "first_onset_min":onset["first_onset_min"] if has_first else np.nan,
        "confirmed_onset_time":onset["confirmed_onset_time"] if has_conf else None,
        "confirmed_onset_min":onset["confirmed_onset_min"] if has_conf else np.nan,
        "delay_after_p_first":onset["delay_after_p_first"] if has_first else np.nan,
        "peak_sta_lta_ratio":onset["peak_ratio"] if has_first else np.nan,
        "ar5":round(ratios[5],2) if pd.notna(ratios[5]) else np.nan,
        "ar10":round(ratios[10],2) if pd.notna(ratios[10]) else np.nan,
        "ar30":round(ar30,2) if pd.notna(ar30) else np.nan,
        "ar60":round(ratios[60],2) if pd.notna(ratios[60]) else np.nan,
        "pre_std_cm":round(pre_std,2),"peak_cad_cm":round(peak_cad,2) if pd.notna(peak_cad) else np.nan,
        "mechanism":mechanism,
    })
master_df = pd.DataFrame(master_results)
print(f"  Total: {len(master_df)} stations")

# ── STEP 6B: VALIDATION ──
print("\n[6b] Validation...")
issues = validate_manuscript_consistency(master_df, detided_data, EQ_TIME_KST)
for level, msg in issues:
    sym = "✗" if level=="ERROR" else "⚠"
    print(f"  {sym} [{level}] {msg}")
if not issues: print("  ✓ All checks passed")

# ── STEP 7: SPECTRAL ──
print("\n[7] Spectral analysis...")
psd_data = {}
for name in ["Ulleungdo","Mukho","Sokcho","Hupo","Wangdolcho"]:
    if name in detided_data:
        psd = compute_psd(detided_data[name], EQ_TIME_KST)
        if "psd_pre" in psd and "psd_post" in psd: psd_data[name] = psd

# ── STEP 8: QUALITY ──
print("\n[8] Station quality...")
quality = {}
for name in station_data.keys():
    res, cad = detided_data.get(name), cad_data.get(name)
    if res is None or cad is None: continue
    rms = np.sqrt(np.nanmean(res.values**2))
    stn_row = matched_df[matched_df["name_en"]==name].iloc[0]
    ps = station_data[name]["sensor"].value_counts().idxmax()
    pre_cad = cad.loc[EQ_TIME_KST-pd.Timedelta(hours=PRE_EQ_HOURS):EQ_TIME_KST].dropna()
    er = (pre_cad > pooled_threshold).mean() if len(pre_cad) > 0 else 0
    if ps=="OTT" and rms<15 and er<0.02 and stn_row["coast"]=="East": tier="Tier1"
    elif ps=="OTT" and rms<30 and er<0.05: tier="Tier2"
    else: tier="Tier3"
    quality[name] = {"sensor":ps,"coast":stn_row["coast"],"rms_cm":round(rms,2),"tier":tier}
pd.DataFrame(quality).T.to_csv(TBL/"station_quality.csv")

# ── STEP 9: EXPORT CSV ──
print("\n[9] Exporting CSVs...")
master_df.to_csv(TBL/"master_results.csv", index=False, encoding="utf-8-sig")
master_df[["name_en","coast","epic_dist_km","p_arrival_min","s_arrival_min",
    "first_onset_min","confirmed_onset_min","delay_after_p_first",
    "pre_std_cm","mechanism"]].to_csv(TBL/"coseismic_response.csv", index=False)
agit_df = master_df[["name_en","coast","epic_dist_km","pre_std_cm","ar5","ar10","ar30","ar60"]].copy()
agit_df.rename(columns={"ar5":"ratio_5min","ar10":"ratio_10min","ar30":"ratio_30min","ar60":"ratio_60min"}, inplace=True)
agit_df.to_csv(TBL/"agitation_ratio.csv", index=False)
master_df[["name_en","coast","epic_dist_km","first_onset_time","first_onset_min",
    "confirmed_onset_time","confirmed_onset_min","delay_after_p_first",
    "peak_sta_lta_ratio","peak_cad_cm"]].to_csv(TBL/"onset_detection_results.csv", index=False)
master_df[["name_en","coast","epic_dist_km","peak_cad_cm"]].rename(
    columns={"peak_cad_cm":"peak_cad"}).to_csv(TBL/"peak_cad_results.csv", index=False)
for name, res in detided_data.items():
    out = pd.DataFrame({"datetime_kst":res.index,"residual_cm":res.values})
    cad = cad_data.get(name)
    if cad is not None: out["cad_cm"] = cad.values
    onset = onset_results.get(name)
    if onset and "sta_lta_series" in onset:
        out["sta_lta_ratio"] = onset["sta_lta_series"].reindex(res.index).values
    out.to_csv(PROC/f"{name}_processed.csv", index=False)
print("  Done.")
# ════════════════════════════════════════════════════════
# STEP 10: FIGURES (Fig 1 excluded)
# ════════════════════════════════════════════════════════
print("\n[10] Generating figures...")

dist_lookup = dict(zip(matched_df["name_en"], matched_df["epic_dist_vincenty"]))
east5 = ["Ulleungdo","Hupo","Mukho","Sokcho","Wangdolcho"]
colors_east = {"Ulleungdo":"#D62728","Hupo":"#2CA02C","Mukho":"#1F77B4",
               "Sokcho":"#FF7F0E","Wangdolcho":"#9467BD"}
t0p = EQ_TIME_KST - pd.Timedelta(minutes=60)
t1p = EQ_TIME_KST + pd.Timedelta(minutes=120)

# ── Fig 2: De-tided East Sea ──
east_plot = [n for n in east5 if n in detided_data]
fig, axes = plt.subplots(len(east_plot),1,figsize=(14,3*len(east_plot)),sharex=True,constrained_layout=True)
if len(east_plot)==1: axes=[axes]
for ax, name in zip(axes, east_plot):
    res = detided_data[name]; seg = res.loc[t0p:t1p].dropna()
    dist = dist_lookup.get(name,1000)
    pre = res.loc[EQ_TIME_KST-pd.Timedelta(hours=3):EQ_TIME_KST-pd.Timedelta(minutes=5)].dropna()
    c = colors_east.get(name,"black")
    ax.plot(seg.index, seg.values, color=c, linewidth=0.8)
    if len(pre)>10: ax.axhspan(pre.mean()-2*pre.std(), pre.mean()+2*pre.std(), color="gray", alpha=0.2)
    ax.axvline(EQ_TIME_KST, color="red", lw=1.5, label="EQ")
    ax.axvline(EQ_TIME_KST+pd.Timedelta(seconds=dist/VP), color="green", lw=1, ls="--", alpha=0.7, label="P")
    ax.axvline(EQ_TIME_KST+pd.Timedelta(seconds=dist/VS), color="purple", lw=1, ls="--", alpha=0.7, label="S")
    onset = onset_results.get(name)
    if onset and onset["first_onset_time"]: ax.axvline(onset["first_onset_time"], color="magenta", lw=1, ls=":", alpha=0.8)
    sensor = station_data[name]["sensor"].value_counts().idxmax()
    ax.set_ylabel("cm"); ax.set_title(f"{name} ({dist:.0f} km, {sensor})", loc="left", fontsize=10)
    ax.grid(True, alpha=0.3)
    if name==east_plot[0]: ax.legend(fontsize=6, loc="upper right", ncol=4)
axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
axes[-1].set_xlabel("Time (KST)")
fig.savefig(FIG/"fig02_detided_east_zoom.png", dpi=300, bbox_inches="tight"); plt.close(fig)
print("  fig02")

# ── Fig 3: Agitation ratio 30-min ──
fig3, ax3 = plt.subplots(figsize=(89/25.4,70/25.4), dpi=600)
for coast, color in COAST_COLORS.items():
    sub = master_df[master_df["coast"]==coast].dropna(subset=["epic_dist_km","ar30"])
    ax3.scatter(sub["epic_dist_km"], sub["ar30"], c=color, s=30, edgecolors="black", linewidths=0.3, label=coast+" Sea", zorder=5)
    for _, row in sub.iterrows():
        if row["name_en"] in ["Ulleungdo","Sokcho","Hupo"]:
            ax3.annotate(row["name_en"],(row["epic_dist_km"],row["ar30"]),xytext=(5,5),textcoords="offset points",fontsize=5)
ax3.axhline(y=1.0, color="gray", ls="--", lw=0.5)
ax3.set_xlabel("Epicentral distance (km)", fontsize=6); ax3.set_ylabel("Agitation ratio", fontsize=6)
ax3.tick_params(labelsize=5); ax3.legend(fontsize=5); ax3.spines["top"].set_visible(False); ax3.spines["right"].set_visible(False)
fig3.tight_layout(); fig3.savefig(FIG/"fig03_agitation_30min.png", dpi=600, bbox_inches="tight")
fig3.savefig(FIG/"fig03_agitation_30min.pdf", bbox_inches="tight"); plt.close(fig3)
print("  fig03")

# ── Fig 4: CAD by coast ──
for coast in ["East","South","Jeju","West"]:
    names = matched_df[matched_df["coast"]==coast].sort_values("epic_dist_vincenty")["name_en"].tolist()
    valid = [n for n in names if n in cad_data]
    if not valid: continue
    fig, ax = plt.subplots(figsize=(14,5), constrained_layout=True)
    t0, t1 = EQ_TIME_KST-pd.Timedelta(hours=1), EQ_TIME_KST+pd.Timedelta(hours=3)
    for name in valid:
        cad = cad_data[name].loc[t0:t1].dropna(); dist = dist_lookup.get(name,0)
        ax.plot(cad.index, cad.values, lw=0.8, label=f"{name} ({dist:.0f}km)")
    ax.axvline(EQ_TIME_KST, color="red", lw=1.5)
    ax.axhline(pooled_threshold, color="black", lw=1, ls="--", label=f"3σ: {pooled_threshold:.1f}cm")
    ax.set_ylabel("CAD (cm)"); ax.xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
    ax.set_title(f"CAD — {coast}"); ax.legend(fontsize=7, ncol=2); ax.grid(True, alpha=0.3)
    fig.savefig(FIG/f"fig04_cad_{coast.lower()}.png", dpi=200, bbox_inches="tight"); plt.close(fig)
print("  fig04 (4 files)")

# ── ED Fig 2: Combined CAD 4-panel ──
panels = {"a":FIG/"fig04_cad_east.png","b":FIG/"fig04_cad_south.png",
          "c":FIG/"fig04_cad_jeju.png","d":FIG/"fig04_cad_west.png"}
fig, axes = plt.subplots(4,1,figsize=(180/25.4,280/25.4))
fig.subplots_adjust(hspace=0.04, left=0.02, right=0.98, top=0.97, bottom=0.01)
for ax,(label,fpath) in zip(axes.flat, panels.items()):
    if fpath.exists(): ax.imshow(mpimg.imread(str(fpath))); ax.axis("off")
    else: ax.axis("off")
    ax.text(0.0,1.01,label,transform=ax.transAxes,fontsize=10,fontweight="bold",va="bottom")
fig.savefig(FIG/"ExtData_Fig2_CAD_by_coast.png", dpi=300, bbox_inches="tight", facecolor="white"); plt.close(fig)
print("  ED_Fig2")

# ── Fig 5: Peak CAD vs distance ──
fig, ax = plt.subplots(figsize=(10,6), constrained_layout=True)
for _, row in master_df.iterrows():
    c = COAST_COLORS.get(row["coast"],"gray")
    ax.scatter(row["epic_dist_km"], row["peak_cad_cm"], c=c, s=60, edgecolors="k", lw=0.3)
    ax.annotate(row["name_en"],(row["epic_dist_km"],row["peak_cad_cm"]),fontsize=7,xytext=(4,4),textcoords="offset points")
ax.axhline(pooled_threshold, color="black", lw=1, ls="--")
ax.set_xlabel("Epicentral distance (km)"); ax.set_ylabel("Peak CAD (cm)")
ax.legend(handles=[mpatches.Patch(facecolor=c,label=k) for k,c in COAST_COLORS.items()], loc="upper right")
ax.grid(True, alpha=0.3); fig.savefig(FIG/"fig05_peak_cad_vs_distance.png", dpi=200, bbox_inches="tight"); plt.close(fig)
print("  fig05")

# ── Fig 6: PSD ──
psd_names = [n for n in east5 if n in psd_data]
if psd_names:
    fig, axes = plt.subplots(len(psd_names),1,figsize=(12,3*len(psd_names)),sharex=True,constrained_layout=True)
    if len(psd_names)==1: axes=[axes]
    for ax, name in zip(axes, psd_names):
        r = psd_data[name]; period = np.where(r["f_pre"]>0, 1/r["f_pre"], np.inf)
        ax.semilogy(period, r["psd_pre"], "b--", lw=0.8, alpha=0.7, label="Pre-EQ")
        ax.semilogy(period, r["psd_post"], "r-", lw=0.8, alpha=0.7, label="Post-EQ")
        ax.set_ylabel("PSD"); ax.set_title(name, loc="left"); ax.legend(fontsize=7); ax.set_xlim(0,60); ax.grid(True, alpha=0.3)
    axes[-1].set_xlabel("Period (min)")
    fig.savefig(FIG/"fig06_psd_comparison.png", dpi=200, bbox_inches="tight"); plt.close(fig)
    print("  fig06")

# ── Fig 7: Raw all stations ──
sorted_all = matched_df.sort_values(["coast","epic_dist_vincenty"])
plot_names = [n for n in sorted_all["name_en"] if n in station_data]
n_stn = len(plot_names)
fig, axes = plt.subplots(n_stn,1,figsize=(16,1.8*n_stn),sharex=True,constrained_layout=True)
if n_stn==1: axes=[axes]
for ax, name in zip(axes, plot_names):
    ts = station_data[name].set_index("datetime_kst")["level_cm"]
    seg = ts.loc[EQ_TIME_KST-pd.Timedelta(hours=6):EQ_TIME_KST+pd.Timedelta(hours=12)]
    ax.plot(seg.index, seg.values, lw=0.4, color="black"); ax.axvline(EQ_TIME_KST, color="red", lw=0.8)
    stn_row = matched_df[matched_df["name_en"]==name].iloc[0]
    ax.set_title(f"{name} ({stn_row['coast']}, {stn_row['epic_dist_vincenty']:.0f}km)", loc="left", fontsize=7)
    ax.tick_params(labelsize=6)
axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M"))
fig.savefig(FIG/"fig07_raw_all_stations.png", dpi=200, bbox_inches="tight"); plt.close(fig)
print("  fig07")

# ── ED Fig 5: Agitation 3-panel ──
fig5, axes5 = plt.subplots(1,3,figsize=(183/25.4,65/25.4),dpi=600,sharey=True)
for i,(ax,win) in enumerate(zip(axes5,[5,10,30])):
    col = f"ar{win}"
    for coast, color in COAST_COLORS.items():
        sub = master_df[master_df["coast"]==coast].dropna(subset=["epic_dist_km",col])
        label = coast+" Sea" if i==2 else None
        ax.scatter(sub["epic_dist_km"], sub[col], c=color, s=20, edgecolors="black", linewidths=0.3, label=label, zorder=5)
    ax.axhline(y=1.0, color="gray", ls="--", lw=0.5)
    ax.set_xlabel("Distance (km)", fontsize=5); ax.set_title(f"{win}-min", fontsize=6, fontweight="bold")
    ax.tick_params(labelsize=4.5); ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    ax.text(-0.05,1.08,chr(97+i),transform=ax.transAxes,fontsize=8,fontweight="bold")
axes5[0].set_ylabel("Agitation ratio", fontsize=5); axes5[2].legend(fontsize=4.5)
fig5.tight_layout(); fig5.savefig(FIG/"ed_fig05_agitation_3panel.png", dpi=600, bbox_inches="tight")
fig5.savefig(FIG/"ed_fig05_agitation_3panel.pdf", bbox_inches="tight"); plt.close(fig5)
print("  ed_fig05")

# ── ED Fig 6: Meteorological ──
met_stations = ["\uc6b8\ub989\ub3c4","\ubb35\ud638","\uc6b8\uc0b0"]
met_en = {"\uc6b8\ub989\ub3c4":"Ulleungdo","\ubb35\ud638":"Mukho","\uc6b8\uc0b0":"Ulsan"}
met_vars = {"\uae30\uc555":"Pressure (hPa)","\ud48d\uc18d":"Wind speed (m/s)"}
met_colors = {"\uc6b8\ub989\ub3c4":"#0072B2","\ubb35\ud638":"#009E73","\uc6b8\uc0b0":"#E69F00"}
met_data = {}
for stn in met_stations:
    met_data[stn] = {}
    for var_kr in met_vars:
        fname = f"{stn}_{var_kr}_2011_03_\uc6d4\uac04\ubcf4\uace0\uc11c.pdf"
        fpath = RAW_MET/fname
        if fpath.exists():
            df = parse_khoa_met_pdf(fpath)
            if df is not None: met_data[stn][var_kr] = df
has_met = any(met_data[s] for s in met_stations)
if has_met:
    fig, axes = plt.subplots(2,3,figsize=(183/25.4,100/25.4),dpi=600)
    t_s, t_e = pd.Timestamp("2011-03-10 00:00"), pd.Timestamp("2011-03-12 23:59")
    labels = [["a","b","c"],["d","e","f"]]
    row_vars = ["\uae30\uc555","\ud48d\uc18d"]
    row_ylabels = ["Sea-level pressure (hPa)","Wind speed (m/s)"]
    for row,(var_kr,ylabel) in enumerate(zip(row_vars, row_ylabels)):
        for col, stn in enumerate(met_stations):
            ax = axes[row,col]
            if var_kr in met_data[stn]:
                df = met_data[stn][var_kr]; sub = df[(df["datetime"]>=t_s)&(df["datetime"]<=t_e)]
                if len(sub)>0: ax.plot(sub["datetime"], sub["value"], color=met_colors[stn], lw=0.8)
            ax.axvline(x=EQ_TIME_KST, color="red", lw=0.8)
            if row==0: ax.set_title(met_en[stn], fontsize=7, fontweight="bold")
            if col==0: ax.set_ylabel(ylabel, fontsize=5)
            ax.tick_params(labelsize=4.5)
            ax.text(-0.08,1.08,labels[row][col],transform=ax.transAxes,fontsize=8,fontweight="bold")
            ax.spines["top"].set_visible(False); ax.spines["right"].set_visible(False)
    fig.tight_layout(h_pad=1.5, w_pad=0.8)
    fig.savefig(FIG/"ed_fig06_meteorological.png", dpi=600, bbox_inches="tight")
    fig.savefig(FIG/"ed_fig06_meteorological.pdf", bbox_inches="tight"); plt.close(fig)
    print("  ed_fig06")

# ── ED Fig 7: Propagation velocity ──
regression_stations = {"Ulleungdo","Hupo","Sokcho"}
reg_df = master_df[(master_df["name_en"].isin(regression_stations))&(master_df["first_onset_min"].notna())&(master_df["first_onset_min"]>0)]
if len(reg_df) >= 2:
    fig7, ax7 = plt.subplots(figsize=(89/25.4,80/25.4), dpi=600)
    for coast, color in COAST_COLORS.items():
        sub = master_df[(master_df["coast"]==coast)&(master_df["first_onset_min"].notna())]
        if len(sub)>0:
            ax7.scatter(sub["first_onset_min"], sub["epic_dist_km"], c=color, s=30, edgecolors="black", lw=0.3, label=coast+" Sea", zorder=5)
            for _, row in sub.iterrows():
                ax7.annotate(row["name_en"],(row["first_onset_min"],row["epic_dist_km"]),xytext=(4,3),textcoords="offset points",fontsize=4.5)
    dist_range = np.linspace(900,1600,100)
    ax7.plot(dist_range/(VP*60), dist_range, "--", color="green", lw=1, alpha=0.7, label="P (7 km/s)")
    ax7.plot(dist_range/(VS*60), dist_range, "--", color="purple", lw=1, alpha=0.7, label="S (4 km/s)")
    ax7.plot(dist_range/(V_TSUNAMI*60), dist_range, "--", color="gray", lw=1, alpha=0.5, label="Tsunami")
    if len(reg_df) >= 2:
        slope,intercept,r,p_val,se = sp_stats.linregress(reg_df["first_onset_min"], reg_df["epic_dist_km"])
        v_ms = slope*1000/60; fit_t = np.linspace(0, reg_df["first_onset_min"].max()*1.5, 50)
        ax7.plot(fit_t, slope*fit_t+intercept, "-", color=COAST_COLORS["East"], lw=1.2)
        ax7.text(0.05,0.95,f"v={v_ms:.0f} m/s\nR²={r**2:.3f}\nn={len(reg_df)}",
            transform=ax7.transAxes,fontsize=5,va="top",bbox=dict(boxstyle="round",facecolor="white",alpha=0.9))
        print(f"  Propagation: {v_ms:.0f} m/s (R²={r**2:.3f})")
    ax7.set_xlabel("Onset (min)", fontsize=6); ax7.set_ylabel("Distance (km)", fontsize=6)
    ax7.tick_params(labelsize=5); ax7.legend(fontsize=4.5, loc="lower right")
    ax7.spines["top"].set_visible(False); ax7.spines["right"].set_visible(False)
    fig7.tight_layout(); fig7.savefig(FIG/"ed_fig07_propagation.png", dpi=600, bbox_inches="tight")
    fig7.savefig(FIG/"ed_fig07_propagation.pdf", bbox_inches="tight"); plt.close(fig7)
    print("  ed_fig07")

# ── First-difference envelope ──
fig, axes = plt.subplots(len(east_plot),1,figsize=(14,3*len(east_plot)),sharex=True,constrained_layout=True)
if len(east_plot)==1: axes=[axes]
for ax, name in zip(axes, east_plot):
    if name not in detided_data: continue
    dh = detided_data[name].diff().abs()
    envelope = dh.rolling(5, center=True, min_periods=1).max()
    sub = envelope.loc[t0p:t1p]; c = colors_east.get(name,"k")
    ax.plot(sub.index, sub.values, color=c, lw=1.5)
    ax.fill_between(sub.index, 0, sub.values, color=c, alpha=0.15)
    ax.axvline(EQ_TIME_KST, color="red", lw=1.5)
    dist = dist_lookup.get(name,1000)
    ax.axvline(EQ_TIME_KST+pd.Timedelta(seconds=dist/VP), color="green", lw=1, ls=":")
    ax.axvline(EQ_TIME_KST+pd.Timedelta(seconds=dist/VS), color="purple", lw=1, ls=":")
    onset = onset_results.get(name)
    if onset and onset["first_onset_time"]: ax.axvline(onset["first_onset_time"], color="magenta", lw=1, ls=":")
    ax.set_ylabel("|cm/min|"); ax.set_title(f"{name} ({dist:.0f} km)", loc="left", fontsize=10); ax.grid(True, alpha=0.2)
axes[-1].xaxis.set_major_formatter(mdates.DateFormatter("%H:%M")); axes[-1].set_xlabel("Time (KST)")
fig.savefig(FIG/"fig_first_diff_envelope.png", dpi=300, bbox_inches="tight"); plt.close(fig)
print("  first_diff_envelope")
# ════════════════════════════════════════════════════════
# STEP 11: ED TABLE 2
# ════════════════════════════════════════════════════════
print("\n[11] ED Table 2...")
try:
    from docx import Document
    from docx.shared import Pt, Cm, RGBColor
    from docx.enum.table import WD_TABLE_ALIGNMENT
    from docx.enum.text import WD_ALIGN_PARAGRAPH
    from docx.oxml.ns import qn

    def set_cell(cell, text, bold=False, size=5.5, align="center"):
        cell.text = ""; p = cell.paragraphs[0]
        p.alignment = WD_ALIGN_PARAGRAPH.CENTER if align=="center" else WD_ALIGN_PARAGRAPH.LEFT
        run = p.add_run(str(text)); run.font.name="Arial"; run.font.size=Pt(size)
        run.font.bold=bold; run.font.color.rgb=RGBColor(0,0,0)
        pPr = p._element.get_or_add_pPr()
        spacing = pPr.makeelement(qn("w:spacing"),{qn("w:before"):"0",qn("w:after"):"0",qn("w:line"):"200"})
        pPr.append(spacing)

    def shade_cell(cell, color):
        tc = cell._element; tcPr = tc.get_or_add_tcPr()
        shading = tcPr.makeelement(qn("w:shd"),{qn("w:val"):"clear",qn("w:color"):"auto",qn("w:fill"):color})
        tcPr.append(shading)

    def set_cell_bottom_border(cell, sz="6", color="000000"):
        tc = cell._element; tcPr = tc.get_or_add_tcPr()
        borders = tcPr.makeelement(qn("w:tcBorders"),{})
        bottom = borders.makeelement(qn("w:bottom"),{qn("w:val"):"single",qn("w:sz"):sz,qn("w:color"):color,qn("w:space"):"0"})
        borders.append(bottom); tcPr.append(borders)

    def set_nature_borders(table):
        tbl = table._tbl; tblPr = tbl.tblPr if tbl.tblPr is not None else tbl.makeelement(qn("w:tblPr"),{})
        borders = tblPr.makeelement(qn("w:tblBorders"),{})
        for edge in ["top","bottom"]:
            el = borders.makeelement(qn(f"w:{edge}"),{qn("w:val"):"single",qn("w:sz"):"8",qn("w:color"):"000000",qn("w:space"):"0"})
            borders.append(el)
        for edge in ["left","right","insideV"]:
            el = borders.makeelement(qn(f"w:{edge}"),{qn("w:val"):"none",qn("w:sz"):"0",qn("w:color"):"auto",qn("w:space"):"0"})
            borders.append(el)
        el = borders.makeelement(qn("w:insideH"),{qn("w:val"):"single",qn("w:sz"):"2",qn("w:color"):"D0D0D0",qn("w:space"):"0"})
        borders.append(el); tblPr.append(borders)

    coast_order = {"East":0,"South":1,"Jeju":2,"West":3}
    tbl_df = master_df.copy(); tbl_df["_sort"] = tbl_df["coast"].map(coast_order)
    tbl_df = tbl_df.sort_values(["_sort","epic_dist_km"]).reset_index(drop=True)
    em = "\u2014"
    display = pd.DataFrame()
    display["Station"] = tbl_df["name_en"]; display["Coast"] = tbl_df["coast"]
    display["D (km)"] = tbl_df["epic_dist_km"].round(1)
    display["tP (min)"] = tbl_df["p_arrival_min"]; display["tS (min)"] = tbl_df["s_arrival_min"]
    display["Onset\u2081 (KST)"] = tbl_df["first_onset_time"].apply(lambda x: str(x)[:19] if pd.notna(x) else em)
    display["t\u2081 (min)"] = tbl_df["first_onset_min"].apply(lambda x: f"{x:.1f}" if pd.notna(x) else em)
    display["\u0394tP (min)"] = tbl_df["delay_after_p_first"].apply(lambda x: f"{x:.1f}" if pd.notna(x) else em)
    display["AR\u2083\u2080"] = tbl_df["ar30"].apply(lambda x: f"{x:.2f}" if pd.notna(x) else em)
    display["CADpk (cm)"] = tbl_df["peak_cad_cm"].apply(lambda x: f"{x:.2f}" if pd.notna(x) else em)
    display["\u03c3pre (cm)"] = tbl_df["pre_std_cm"].apply(lambda x: f"{x:.2f}" if pd.notna(x) else em)
    display["Mechanism"] = tbl_df["mechanism"]

    doc = Document(); section = doc.sections[0]
    section.page_width=Cm(21); section.page_height=Cm(29.7)
    section.left_margin=Cm(1.5); section.right_margin=Cm(1.5)
    section.top_margin=Cm(2); section.bottom_margin=Cm(2)
    p_title = doc.add_paragraph()
    run = p_title.add_run("Extended Data Table 2 | Coseismic response summary.")
    run.font.name="Arial"; run.font.size=Pt(8); run.font.bold=True
    p_cap = doc.add_paragraph()
    run = p_cap.add_run(
        f"Station name, coast, epicentral distance (D), P-wave arrival time (tP), "
        f"S-wave arrival time (tS), STA/LTA first-onset time (Onset\u2081, t\u2081), "
        f"delay after P-wave (\u0394tP), 30-min agitation ratio (AR\u2083\u2080), "
        f"peak CAD (CADpk), pre-earthquake \u03c3 (\u03c3pre) and mechanism for all "
        f"{len(display)} stations. STA/LTA: STA={STA_WIN}min, frozen LTA={LTA_HOURS}h, "
        f"threshold={STA_LTA_THRESHOLD}. Em dashes ({em}) = no exceedance.")
    run.font.name="Arial"; run.font.size=Pt(7)

    ncols, nrows = len(display.columns), len(display)
    table = doc.add_table(rows=nrows+1, cols=ncols)
    table.alignment = WD_TABLE_ALIGNMENT.CENTER; table.autofit = True
    COAST_BG = {"East":"EFF5FB","South":"FFF7EF","Jeju":"F0FAF0","West":"FFF5F0"}
    for j, col_name in enumerate(display.columns):
        set_cell(table.rows[0].cells[j], col_name, bold=True, size=5.5)
        shade_cell(table.rows[0].cells[j], "F0F0F0")
        set_cell_bottom_border(table.rows[0].cells[j])
    for i in range(nrows):
        coast_val = display.iloc[i,1]; bg = COAST_BG.get(coast_val,"FFFFFF")
        for j in range(ncols):
            align = "left" if j in (0,ncols-1) else "center"
            set_cell(table.rows[i+1].cells[j], display.iloc[i,j], size=5.5, align=align)
            shade_cell(table.rows[i+1].cells[j], bg)
        if i < nrows-1 and display.iloc[i,1] != display.iloc[i+1,1]:
            for j in range(ncols): set_cell_bottom_border(table.rows[i+1].cells[j], sz="4", color="888888")
    set_nature_borders(table)
    p_foot = doc.add_paragraph()
    run = p_foot.add_run(
        f"D, epicentral distance; tP, P-wave travel time; tS, S-wave travel time; "
        f"Onset\u2081, first STA/LTA exceedance; t\u2081, onset after EQ; "
        f"\u0394tP, delay vs P-wave; AR\u2083\u2080, 30-min agitation ratio; "
        f"CADpk, peak CAD; \u03c3pre, pre-EQ std. "
        f"STA/LTA: STA={STA_WIN}min, frozen LTA={LTA_HOURS}h, threshold={STA_LTA_THRESHOLD}.")
    run.font.name="Arial"; run.font.size=Pt(6); run.font.color.rgb=RGBColor(100,100,100)
    doc.save(str(TBL/"ED_Table2_coseismic_summary.docx"))
    display.to_csv(TBL/"ED_Table2_coseismic_summary.csv", index=False, encoding="utf-8-sig")
    print("  ED_Table2 saved")
except ImportError:
    print("  python-docx not installed — skipping")

# ════════════════════════════════════════════════════════
# DONE
# ════════════════════════════════════════════════════════
print("\n"+"="*70)
print("  PIPELINE COMPLETE")
print(f"  Figures: {FIG}")
print(f"  Tables:  {TBL}")
print(f"  Threshold: {pooled_threshold:.2f} cm")
print(f"  STA/LTA: STA={STA_WIN}, LTA={LTA_HOURS}h, thr={STA_LTA_THRESHOLD}")
print(f"  Stations: {len(master_df)}")
n_first = master_df["first_onset_min"].notna().sum()
n_conf = master_df["confirmed_onset_min"].notna().sum()
print(f"  Onsets: {n_first} first, {n_conf} confirmed")
if issues:
    print(f"  ⚠ {sum(1 for l,_ in issues if l=='ERROR')} errors, "
          f"{sum(1 for l,_ in issues if l=='WARNING')} warnings")
else:
    print("  ✓ All checks passed")
print("="*70)
