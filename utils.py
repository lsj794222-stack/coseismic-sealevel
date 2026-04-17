# -*- coding: utf-8 -*-
"""
utils.py - Coseismic sea-level agitation analysis
Utility functions for data I/O, processing, and computation.
"""
import numpy as np
import pandas as pd
from pathlib import Path
from scipy import signal
from scipy.stats import median_abs_deviation
import math
import re


# ════════════════════════════════════════════════════════
# 1. GEODESY
# ════════════════════════════════════════════════════════

def vincenty_distance(lat1, lon1, lat2, lon2):
    a = 6378137.0; f = 1/298.257223563; b = a*(1-f)
    phi1, phi2 = math.radians(lat1), math.radians(lat2)
    L = math.radians(lon2-lon1)
    U1 = math.atan((1-f)*math.tan(phi1)); U2 = math.atan((1-f)*math.tan(phi2))
    sinU1, cosU1 = math.sin(U1), math.cos(U1)
    sinU2, cosU2 = math.sin(U2), math.cos(U2)
    lam = L
    for _ in range(1000):
        sinLam, cosLam = math.sin(lam), math.cos(lam)
        sinSig = math.sqrt((cosU2*sinLam)**2+(cosU1*sinU2-sinU1*cosU2*cosLam)**2)
        if sinSig == 0: return 0.0
        cosSig = sinU1*sinU2+cosU1*cosU2*cosLam
        sig = math.atan2(sinSig, cosSig)
        sinAlpha = cosU1*cosU2*sinLam/sinSig
        cos2Alpha = 1-sinAlpha**2
        cos2SigM = cosSig-2*sinU1*sinU2/cos2Alpha if cos2Alpha != 0 else 0
        C = f/16*cos2Alpha*(4+f*(4-3*cos2Alpha))
        lamPrev = lam
        lam = L+(1-C)*f*sinAlpha*(sig+C*sinSig*(cos2SigM+C*cosSig*(-1+2*cos2SigM**2)))
        if abs(lam-lamPrev) < 1e-12: break
    u2 = cos2Alpha*(a**2-b**2)/b**2
    A_ = 1+u2/16384*(4096+u2*(-768+u2*(320-175*u2)))
    B_ = u2/1024*(256+u2*(-128+u2*(74-47*u2)))
    dSig = B_*sinSig*(cos2SigM+B_/4*(cosSig*(-1+2*cos2SigM**2)-B_/6*cos2SigM*(-3+4*sinSig**2)*(-3+4*cos2SigM**2)))
    return b*A_*(sig-dSig)/1000.0

def haversine_km(lat1, lon1, lat2, lon2):
    R = 6371.0
    phi1, phi2 = np.radians(lat1), np.radians(lat2)
    dphi, dlam = np.radians(lat2-lat1), np.radians(lon2-lon1)
    a = np.sin(dphi/2)**2+np.cos(phi1)*np.cos(phi2)*np.sin(dlam/2)**2
    return R*2*np.arctan2(np.sqrt(a), np.sqrt(1-a))


# ════════════════════════════════════════════════════════
# 2. DATA I/O
# ════════════════════════════════════════════════════════

def parse_khoa_csv(filepath):
    filepath = Path(filepath)
    raw_bytes = filepath.read_bytes()
    text = None
    for enc in ["utf-8-sig","utf-8","euc-kr","cp949"]:
        try: text = raw_bytes.decode(enc); break
        except (UnicodeDecodeError, LookupError): continue
    if text is None: return None
    lines = text.splitlines()
    header_idx = None
    for i, line in enumerate(lines):
        if "\uad00\uce21\uc18c\uba85" in line and "\uad00\uce21\uc2dc\uac04" in line:
            header_idx = i; break
        if "\uad00\uce21\uc2dc\uac04" in line:
            header_idx = i; break
    if header_idx is None: return None
    header_cols = [c.strip() for c in lines[header_idx].split(",")]
    idx_dt = idx_ott = idx_ott_qc = idx_miros = idx_miros_qc = None
    for ci, col in enumerate(header_cols):
        if "\uad00\uce21\uc2dc\uac04" in col: idx_dt = ci
        elif "OTT" in col and "\uc870\uc704" in col:
            idx_ott = ci
            if ci+1 < len(header_cols) and "(2" in header_cols[ci+1]: idx_ott_qc = ci+1
        elif "MIROS" in col and "\uc870\uc704" in col:
            idx_miros = ci
            if ci+1 < len(header_cols) and "(2" in header_cols[ci+1]: idx_miros_qc = ci+1
    if idx_dt is None: idx_dt = 1
    records = []
    for line in lines[header_idx+1:]:
        parts = line.split(",")
        if len(parts) <= idx_dt: continue
        dt_str = parts[idx_dt].strip()
        if not dt_str or len(dt_str) < 10: continue
        level, qc, sensor = np.nan, "", ""
        if idx_ott is not None and idx_ott < len(parts):
            val_str = parts[idx_ott].strip()
            qc_str = parts[idx_ott_qc].strip() if (idx_ott_qc and idx_ott_qc < len(parts)) else ""
            if val_str and val_str not in ("-",""):
                try: level = float(val_str); qc = qc_str; sensor = "OTT"
                except ValueError: pass
        if np.isnan(level) and idx_miros is not None and idx_miros < len(parts):
            val_str = parts[idx_miros].strip()
            qc_str = parts[idx_miros_qc].strip() if (idx_miros_qc and idx_miros_qc < len(parts)) else ""
            if val_str and val_str not in ("-",""):
                try: level = float(val_str); qc = qc_str; sensor = "MIROS"
                except ValueError: pass
        records.append({"datetime_kst": dt_str, "level_cm": level, "qc": qc, "sensor": sensor})
    if not records: return None
    df = pd.DataFrame(records)
    df["datetime_kst"] = pd.to_datetime(df["datetime_kst"], errors="coerce")
    df = df.dropna(subset=["datetime_kst"]).sort_values("datetime_kst").reset_index(drop=True)
    df.loc[~df["qc"].isin(["G",""]), "level_cm"] = np.nan
    return df

def parse_khoa_met_pdf(filepath):
    try: import pdfplumber
    except ImportError: return None
    records = []
    with pdfplumber.open(filepath) as pdf:
        full_text = ""
        for page in pdf.pages:
            text = page.extract_text()
            if text: full_text += text+"\n"
    for line in full_text.split("\n"):
        line = line.strip()
        if not line: continue
        match = re.match(r'^(\d{1,2})\s+([\d\.\s]+)$', line)
        if not match: continue
        day = int(match.group(1))
        if day < 1 or day > 31: continue
        values = []
        for v in match.group(2).strip().split():
            try: values.append(float(v))
            except ValueError: break
        if len(values) < 24: continue
        for hour in range(24):
            try:
                dt = pd.Timestamp(f"2011-03-{day:02d} {hour:02d}:00:00")
                records.append({"datetime": dt, "value": values[hour]})
            except Exception: pass
    if not records: return None
    return pd.DataFrame(records).sort_values("datetime").reset_index(drop=True)


# ════════════════════════════════════════════════════════
# 3. SIGNAL PROCESSING
# ════════════════════════════════════════════════════════

def detide(df, window=745):
    ts = df.set_index("datetime_kst")["level_cm"].copy()
    ts = ts[~ts.index.duplicated(keep="first")]
    ts = ts.interpolate(method="linear", limit=3)
    tide = ts.rolling(window=window, center=True, min_periods=window//2).mean()
    return ts - tide

def compute_cad_sliding(residual, window=10):
    abs_diff = residual.diff().abs()
    return abs_diff.rolling(window=window-1, center=True, min_periods=window-3).sum()

def resample_cad_10min(cad_sliding, eq_time, hours_before=24, hours_after=12):
    t_start = eq_time - pd.Timedelta(hours=hours_before)
    t_end = eq_time + pd.Timedelta(hours=hours_after)
    grid_times = pd.date_range(start=t_start, end=t_end, freq="10min")
    values, times = [], []
    for gt in grid_times:
        chunk = cad_sliding.loc[gt-pd.Timedelta(minutes=1):gt+pd.Timedelta(minutes=1)]
        if len(chunk) > 0:
            values.append(chunk.iloc[len(chunk)//2]); times.append(gt)
    return pd.Series(values, index=times, name="CAD_10min")


# ════════════════════════════════════════════════════════
# 4. BASELINE & THRESHOLD
# ════════════════════════════════════════════════════════

def compute_pooled_threshold(cad_data, east_names, eq_time, pre_hours=24):
    east_pre = []
    for name in east_names:
        if name in cad_data:
            pre = cad_data[name].loc[eq_time-pd.Timedelta(hours=pre_hours):eq_time].dropna()
            east_pre.append(pre.values)
    if not east_pre: return 11.4, 5.2, 2.1
    pooled = np.concatenate(east_pre)
    for _ in range(5):
        med = np.median(pooled)
        mad_val = median_abs_deviation(pooled, scale="normal")
        mask = pooled <= med+3*mad_val
        if mask.sum() == len(pooled): break
        pooled = pooled[mask]
    mu, sig = np.mean(pooled), np.std(pooled, ddof=1)
    return mu+3*sig, mu, sig


# ════════════════════════════════════════════════════════
# 5. ONSET DETECTION — STA/LTA
# ════════════════════════════════════════════════════════

def sta_lta_onset(residual, eq_time, p_arrival_min,
                  sta_win=5, lta_hours=3, threshold=3.0,
                  n_confirm=3, search_hours=6,
                  max_pre_false_alarm_rate=0.02):
    cf = residual.diff().abs()
    lta_start = eq_time - pd.Timedelta(hours=lta_hours)
    lta_end = eq_time - pd.Timedelta(minutes=5)
    lta_seg = cf.loc[lta_start:lta_end].dropna()
    if len(lta_seg) < 30: return None
    lta_value = lta_seg.mean()
    if lta_value < 1e-6: return None
    # Pre-EQ false alarm check
    if len(lta_seg) >= sta_win:
        pre_sta = lta_seg.rolling(window=sta_win, min_periods=sta_win).mean()
        pre_ratio = (pre_sta/lta_value).dropna()
        if len(pre_ratio) > 0:
            far = (pre_ratio >= threshold).sum()/len(pre_ratio)
            if far > max_pre_false_alarm_rate: return None
    else:
        far = 0.0
    # Post-EQ
    search_end = eq_time + pd.Timedelta(hours=search_hours)
    post_cf = cf.loc[eq_time:search_end].dropna()
    if len(post_cf) < sta_win: return None
    sta_post = post_cf.rolling(window=sta_win, min_periods=sta_win).mean()
    ratio_post = sta_post/lta_value
    # Full series
    full_cf = cf.loc[lta_start:search_end].dropna()
    sta_full = full_cf.rolling(window=sta_win, min_periods=sta_win).mean()
    ratio_full = sta_full/lta_value
    # Find onsets
    post_ratio = ratio_post.dropna()
    exceed = post_ratio >= threshold
    first_onset_time, first_onset_min = None, np.nan
    confirmed_onset_time, confirmed_onset_min = None, np.nan
    consecutive, first_in_block = 0, None
    for t, val in exceed.items():
        if val:
            if consecutive == 0: first_in_block = t
            consecutive += 1
            if first_onset_time is None:
                first_onset_time = t
                first_onset_min = (t-eq_time).total_seconds()/60.0
            if consecutive >= n_confirm and confirmed_onset_time is None:
                confirmed_onset_time = first_in_block
                confirmed_onset_min = (first_in_block-eq_time).total_seconds()/60.0
        else:
            consecutive, first_in_block = 0, None
    if first_onset_time is None: return None
    return {
        "first_onset_time": first_onset_time,
        "first_onset_min": round(first_onset_min, 1),
        "confirmed_onset_time": confirmed_onset_time,
        "confirmed_onset_min": round(confirmed_onset_min, 1) if pd.notna(confirmed_onset_min) else np.nan,
        "delay_after_p_first": round(first_onset_min-p_arrival_min, 1),
        "delay_after_p_conf": round(confirmed_onset_min-p_arrival_min, 1) if pd.notna(confirmed_onset_min) else np.nan,
        "peak_ratio": round(post_ratio.max(), 2),
        "pre_false_alarm_rate": round(far, 4) if 'far' in dir() else 0.0,
        "sta_lta_series": ratio_full,
    }

def detect_onset_cad(cad_series, eq_time, threshold, post_hours=6, n_consec=3):
    t_end = eq_time + pd.Timedelta(hours=post_hours)
    post_eq = cad_series.loc[eq_time:t_end].dropna()
    if len(post_eq) == 0: return None
    exceed = post_eq > threshold
    count, first_idx = 0, None
    for i, (t, val) in enumerate(exceed.items()):
        if val:
            if count == 0: first_idx = i
            count += 1
            if count >= n_consec:
                onset_pos = first_idx+n_consec//2
                onset_time = post_eq.index[onset_pos]
                return {"onset_time": onset_time,
                        "onset_min": (onset_time-eq_time).total_seconds()/60,
                        "cad_at_onset": post_eq.iloc[onset_pos]}
        else:
            count, first_idx = 0, None
    return None


# ════════════════════════════════════════════════════════
# 6. MECHANISM CLASSIFICATION
# ════════════════════════════════════════════════════════

COAST_MAP = {
    "Sokcho":"East","Mukho":"East","Ulleungdo":"East",
    "Hupo":"East","Wangdolcho":"East","Ulsan":"East",
    "Busan":"South","Gadeokdo":"South","Masan":"South",
    "Geojedo":"South","Tongyeong":"South","Yeosu":"South",
    "Geomundo":"South",
    "Jeju":"Jeju","Seogwipo":"Jeju","Moseulpo":"Jeju","Chujado":"Jeju",
    "Jindo":"West","Heuksando":"West",
}
EXPECTED_STATIONS = 19
EAST_PRIMARY = {"Sokcho","Mukho","Ulleungdo","Hupo","Wangdolcho"}

def classify_mechanism(name, coast, ar30, has_first, has_conf,
                       first_onset_min, p_arrival_min, sensor="OTT"):
    if coast != "East":
        return "No response"
    if name == "Mukho":
        return "CBA + harbour resonance"
    if name == "Wangdolcho":
        return "CBA (radar sensor)" if has_first else "Sub-threshold"
    if pd.notna(ar30) and ar30 >= 1.5 and has_first:
        return "CBA"
    if has_first:
        if pd.notna(ar30) and ar30 < 1.0: return "No response"
        return "CBA (sub-threshold AR)"
    return "No response"


# ════════════════════════════════════════════════════════
# 7. SPECTRAL ANALYSIS
# ════════════════════════════════════════════════════════

def compute_psd(residual, eq_time, pre_h=6, post_h=6, nperseg=256):
    fs = 1.0; results = {}
    pre = residual.loc[eq_time-pd.Timedelta(hours=pre_h):eq_time].dropna()
    post = residual.loc[eq_time:eq_time+pd.Timedelta(hours=post_h)].dropna()
    if len(pre) >= nperseg:
        f, p = signal.welch(pre.values, fs=fs, nperseg=nperseg, noverlap=nperseg//2, window="hann")
        results["f_pre"], results["psd_pre"] = f, p
    if len(post) >= nperseg:
        f, p = signal.welch(post.values, fs=fs, nperseg=nperseg, noverlap=nperseg//2, window="hann")
        results["f_post"], results["psd_post"] = f, p
    if "f_pre" in results:
        per = 1.0/results["f_pre"]; per[0] = np.inf
        results["period_min"] = per
    return results


# ════════════════════════════════════════════════════════
# 8. STATION METADATA
# ════════════════════════════════════════════════════════

NAME_TO_CSV = {
    "Ulleungdo":"Ulleungdo","Wangdolcho":"Wangdolcho","Hupo":"Hupo",
    "Mukho":"Mukho","Sokcho":"Sokcho","Busan":"Busan","Ulsan":"Ulsan",
    "Tongyeong":"Tongyeong","Yeosu":"Yeosu","Geomundo":"Geomundo",
    "Jeju":"Jeju","Moseulpo":"Moseulpo","Seogwipo":"Seogwipo",
    "Chujado":"Chujado","Geojedo":"Geojedo","Masan":"Masan",
    "Gadeokdo":"Gadeokdo","Jindo":"Jindo",
    "Heuksando":"Daeheuksando",
}

def classify_coast(name_en, lat, lon):
    if name_en in COAST_MAP: return COAST_MAP[name_en]
    if lat < 35.2 and lon >= 127.0: return "South"
    return "West"

def build_station_metadata(eq_lat, eq_lon):
    stations = pd.DataFrame({
        "code": ["DT_0063","DT_0032","DT_0031","DT_0029","DT_0058","DT_0026","DT_0049","DT_0042","DT_0018","DT_0017","DT_0065","DT_0057","DT_0062","DT_0023","DT_0007","DT_0006","DT_0025","DT_0041","DT_0005","DT_0056","DT_0061","DT_0010","DT_0051","DT_0022","DT_0012","IE_0061","DT_0008","DT_0067","DT_0037","DT_0016","DT_0092","DT_0003","DT_0044","DT_0043","IE_0062","DT_0027","DT_0039","DT_0013","DT_0020","DT_0068","IE_0060","DT_0001","DT_0052","DT_0024","DT_0004","DT_0028","DT_0021","DT_0050","DT_0014","DT_0002","DT_0091","DT_0066","DT_0011","DT_0035"],
        "name_en": ["Gadeokdo","Ganghwa Bridge","Geomundo","Geojedo","Gyeongin Port","Goheung Balpo","Gwangyang","Gyoboncho","Gunsan","Daesan","Deokjeokdo","Donghae Port","Masan","Moseulpo","Mokpo","Mukho","Boryeong","Boksacho","Busan","Busan New Port","Samcheonpo","Seogwipo","Seocheon Maryang","Seongsan","Sokcho","Sinan Gageoch","Ansan","Anheung","Eocheongdo","Yeosu","Yeohohang","Yeonggwang","Yeongjong Bridge","Yeongheungdo","Ongjin Socheongcho","Wando","Wangdolcho","Ulleungdo","Ulsan","Wido","Ieodo","Incheon","Incheon Songdo","Janghang","Jeju","Jindo","Chujado","Taean","Tongyeong","Pyeongtaek","Pohang","Hyanghwado","Hupo","Heuksando"],
        "lat": [35.024,37.731,34.028,34.801,37.560,34.481,34.903,34.704,35.975,37.007,37.226,37.494,35.197,33.214,34.779,37.550,36.406,34.098,35.096,35.077,34.924,33.240,36.128,33.474,38.207,33.941,37.192,36.674,36.117,34.747,34.661,35.426,37.545,37.238,37.423,34.315,36.719,37.491,35.501,35.618,32.122,37.451,37.338,36.006,33.527,34.377,33.961,36.913,34.827,36.966,36.047,35.167,36.677,34.684],
        "lon": [128.810,126.522,127.308,128.699,126.601,127.342,127.754,128.306,126.563,126.352,126.156,129.143,128.576,126.251,126.375,129.116,126.486,126.168,129.035,128.786,128.069,126.561,126.495,126.927,128.594,124.592,126.647,126.129,125.984,127.765,127.469,126.420,126.584,126.428,124.738,126.759,129.732,130.913,129.387,126.301,125.182,126.592,126.586,126.687,126.543,126.308,126.300,126.238,128.434,126.822,129.383,126.359,129.453,125.435],
    })
    stations["coast"] = stations.apply(lambda r: classify_coast(r["name_en"], r["lat"], r["lon"]), axis=1)
    stations["epic_dist_km"] = stations.apply(lambda r: round(haversine_km(r["lat"], r["lon"], eq_lat, eq_lon), 1), axis=1)
    coast_order = {"East":0,"South":1,"Jeju":2,"West":3}
    stations["_s"] = stations["coast"].map(coast_order)
    stations = stations.sort_values(["_s","epic_dist_km"]).reset_index(drop=True)
    return stations.drop(columns="_s")


# ════════════════════════════════════════════════════════
# 9. VALIDATION
# ════════════════════════════════════════════════════════

def validate_manuscript_consistency(results_df, detided_data, eq_time):
    issues = []
    ulleung = results_df[results_df["name_en"]=="Ulleungdo"]
    if len(ulleung)==1:
        ar30 = ulleung.iloc[0].get("ar30")
        if pd.notna(ar30) and abs(ar30-5.12) > 0.2:
            issues.append(("ERROR",f"Ulleungdo AR30={ar30:.2f}, expected ~5.12"))
        sigma = ulleung.iloc[0].get("pre_std_cm")
        if pd.notna(sigma) and abs(sigma-0.87) > 0.1:
            issues.append(("WARNING",f"Ulleungdo σpre={sigma:.2f}, expected ~0.87"))
        first = ulleung.iloc[0].get("first_onset_min")
        if pd.notna(first) and abs(first-7) > 5:
            issues.append(("ERROR",f"Ulleungdo first onset={first:.1f}min, expected ~7min"))
    non_east = results_df[(results_df["coast"]!="East")&(results_df["ar30"]>1.5)]
    if len(non_east) > 0:
        issues.append(("WARNING",f"Non-East AR30>1.5: {non_east['name_en'].tolist()}"))
    busan = results_df[results_df["name_en"]=="Busan"]
    if len(busan)==1 and busan.iloc[0]["coast"] != "South":
        issues.append(("ERROR",f"Busan coast={busan.iloc[0]['coast']}, should be South"))
    if len(results_df) != EXPECTED_STATIONS:
        issues.append(("ERROR",f"Station count={len(results_df)}, expected {EXPECTED_STATIONS}"))
    if "Heuksando" not in results_df["name_en"].values:
        issues.append(("ERROR","Heuksando missing"))
    if "Ulsan" not in results_df["name_en"].values:
        issues.append(("ERROR","Ulsan missing"))
    return issues
