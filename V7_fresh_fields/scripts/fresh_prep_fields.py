"""Fresh-field preparation (V7 fresh-field confirmation). Loader copied unchanged from
V6_step3_blind\scripts\step3_prep_fields.py; only the field list and output folder differ."""
import json, math, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

G3 = Path(r"D:\Gaia_Hsm\G3_36")
OUT = Path(r"F:\PaperSubmissions2026\GaiaBlur\V7_fresh_fields")
CACHE = OUT / "fields_cache"
HR23 = Path(r"D:\Gaia_Hsm\G3_Code\BlurDiag-Now\out_fullsky3\hunt_reffert_2023_clusters.csv")
STEP3_MANIFEST = Path(r"F:\PaperSubmissions2026\GaiaBlur\V6_step3_blind\field_manifest.csv")

FIELDS = [
    {"id": "NEW_PLANE_1",   "split": "fresh_held_out", "regime": "crowded_plane",  "l": 310.0, "b": 0.0,   "desc": "Crux/Centaurus crowded plane"},
    {"id": "NEW_PLANE_2",   "split": "fresh_held_out", "regime": "crowded_plane",  "l": 350.0, "b": 0.0,   "desc": "Scorpius crowded plane"},
    {"id": "NEW_EXTINCT_1", "split": "fresh_held_out", "regime": "patchy_extinct", "l": 174.0, "b": -14.0, "desc": "Taurus molecular cloud patchy extinction"},
    {"id": "NEW_EXTINCT_2", "split": "fresh_held_out", "regime": "patchy_extinct", "l": 353.0, "b": 17.0,  "desc": "rho Ophiuchi patchy extinction"},
    {"id": "NEW_LOWDENS_1", "split": "fresh_held_out", "regime": "lower_density",  "l": 180.0, "b": 30.0,  "desc": "Anticentre intermediate-latitude lower density"},
    {"id": "NEW_LOWDENS_2", "split": "fresh_held_out", "regime": "lower_density",  "l": 270.0, "b": -30.0, "desc": "Carina/Vela side intermediate-latitude lower density"},
]

HALF_CUT_DEG = 2.5
HALF_CORE_DEG = 1.0
GMAX = 19.0
COLS = ["ra", "dec", "pmra", "pmdec", "parallax", "phot_g_mean_mag"]

def load_field_cutout(ra0, dec0, half_deg):
    cosd = max(math.cos(math.radians(dec0)), 0.1)
    dra = half_deg / cosd + 0.25
    ddec = half_deg + 0.25
    y0 = max(0, int(math.floor((dec0 - ddec + 90.0) * 6)))
    y1 = min(1079, int(math.floor((dec0 + ddec + 90.0) * 6)))
    x0 = int(math.floor((ra0 - dra) * 6))
    x1 = int(math.floor((ra0 + dra) * 6))
    chunks = []
    n_files = 0
    for py in range(y0, y1 + 1):
        Y = py // 6
        sy = py % 6
        for px in range(x0, x1 + 1):
            pxm = px % 2160
            X = pxm // 6
            sx = pxm % 6
            f = G3 / f"X{X:03d}" / f"Y{Y:03d}" / f"{sx}_{sy}.csv"
            if not f.exists():
                continue
            n_files += 1
            try:
                d = pd.read_csv(f, usecols=COLS, dtype="float32", engine="c")
            except Exception:
                continue
            if len(d) == 0:
                continue
            ok = (d["phot_g_mean_mag"] < GMAX) & np.isfinite(d["pmra"]) & np.isfinite(d["pmdec"]) & np.isfinite(d["parallax"]) & (d["parallax"] >= 0.10)
            if ok.any():
                chunks.append(d.loc[ok])
    if not chunks:
        return None, n_files
    df = pd.concat(chunks, ignore_index=True)
    r0, d0 = math.radians(ra0), math.radians(dec0)
    ra = np.radians(df["ra"].to_numpy(dtype=np.float64))
    de = np.radians(df["dec"].to_numpy(dtype=np.float64))
    cosc = np.sin(d0) * np.sin(de) + np.cos(d0) * np.cos(de) * np.cos(ra - r0)
    x = np.degrees(np.cos(de) * np.sin(ra - r0) / cosc)
    y = np.degrees((np.cos(d0) * np.sin(de) - np.sin(d0) * np.cos(de) * np.cos(ra - r0)) / cosc)
    in_cut = (np.abs(x) <= half_deg) & (np.abs(y) <= half_deg)
    df = df.loc[in_cut].reset_index(drop=True)
    df["x"] = x[in_cut].astype(np.float32)
    df["y"] = y[in_cut].astype(np.float32)
    return df, n_files

def main():
    t0 = time.time()
    hr = pd.read_csv(HR23)
    hr_c = SkyCoord(ra=hr["RA_ICRS"].values * u.deg, dec=hr["DE_ICRS"].values * u.deg)
    old = pd.read_csv(STEP3_MANIFEST)
    manifest = []
    centres = {}
    for fld in FIELDS:
        c = SkyCoord(l=fld["l"] * u.deg, b=fld["b"] * u.deg, frame="galactic").icrs
        ra0, dec0 = float(c.ra.deg), float(c.dec.deg)
        fld["ra0"] = round(ra0, 5)
        fld["dec0"] = round(dec0, 5)
        centres[fld["id"]] = c
        cache_f = CACHE / f"{fld['id']}.npz"
        t1 = time.time()
        if cache_f.exists():
            z = np.load(cache_f)
            n_cut = len(z["ra"])
            in_core = (np.abs(z["x"]) <= HALF_CORE_DEG) & (np.abs(z["y"]) <= HALF_CORE_DEG)
            n_core = int(in_core.sum())
            plx = z["parallax"][in_core]; pmra = z["pmra"][in_core]; pmdec = z["pmdec"][in_core]
        else:
            df, n_files = load_field_cutout(ra0, dec0, HALF_CUT_DEG)
            if df is None:
                print(f"{fld['id']}: NO DATA", flush=True); continue
            np.savez(cache_f, ra=df["ra"].to_numpy(np.float64), dec=df["dec"].to_numpy(np.float64),
                     x=df["x"].to_numpy(np.float32), y=df["y"].to_numpy(np.float32),
                     pmra=df["pmra"].to_numpy(np.float32), pmdec=df["pmdec"].to_numpy(np.float32),
                     parallax=df["parallax"].to_numpy(np.float32), g=df["phot_g_mean_mag"].to_numpy(np.float32))
            n_cut = len(df)
            in_core = (np.abs(df["x"].to_numpy()) <= HALF_CORE_DEG) & (np.abs(df["y"].to_numpy()) <= HALF_CORE_DEG)
            n_core = int(in_core.sum())
            plx = df["parallax"].to_numpy()[in_core]
            pmra = df["pmra"].to_numpy()[in_core]; pmdec = df["pmdec"].to_numpy()[in_core]
        seps = c.separation(hr_c).deg
        known_in = int((seps <= 1.5).sum())
        known_core = int((seps <= 1.0).sum())
        n_far = int(((plx >= 0.10) & (plx < 0.33)).sum())
        n_mid = int(((plx >= 0.33) & (plx < 1.00)).sum())
        n_near = int((plx >= 1.00).sum())
        # overlap checks
        old_c = SkyCoord(l=old["l"].values * u.deg, b=old["b"].values * u.deg, frame="galactic")
        so = c.separation(old_c).deg
        j = int(np.argmin(so))
        others = [centres[k] if k in centres else None for k in []]
        rec = {**fld, "core_area_deg2": 4.0, "cutout_area_deg2": 25.0,
               "n_stars_cutout_g19_plx01": n_cut, "n_stars_core_g19_plx01": n_core,
               "n_core_far": n_far, "n_core_mid": n_mid, "n_core_near": n_near,
               "core_med_pmra": round(float(np.median(pmra)), 3), "core_med_pmdec": round(float(np.median(pmdec)), 3),
               "core_iqr_pmra": round(float(np.subtract(*np.percentile(pmra, [75, 25]))), 3),
               "core_iqr_pmdec": round(float(np.subtract(*np.percentile(pmdec, [75, 25]))), 3),
               "known_hr23_within_1p5deg": known_in, "known_hr23_within_1p0deg_centre": known_core,
               "nearest_step3_field": str(old["id"].iloc[j]), "sep_nearest_step3_deg": round(float(so[j]), 2),
               "overlaps_step3_cutout": bool(so[j] < 7.1),
               "load_s": round(time.time() - t1, 1)}
        manifest.append(rec)
        print(f"{fld['id']:15s} ({fld['regime']:14s}): cutout={n_cut:8,} core={n_core:7,} (far={n_far:6,}, mid={n_mid:6,}, near={n_near:5,}) | HR23<=1.5deg={known_in:2d} | nearest step3 {rec['nearest_step3_field']} {rec['sep_nearest_step3_deg']} deg | {rec['load_s']:.1f}s", flush=True)
    ids = [r["id"] for r in manifest]
    for r in manifest:
        best = (999.0, "")
        for k in ids:
            if k == r["id"]: continue
            s = float(centres[r["id"]].separation(centres[k]).deg)
            if s < best[0]: best = (s, k)
        r["nearest_new_field"] = best[1]; r["sep_nearest_new_deg"] = round(best[0], 2)
        r["overlaps_new_cutout"] = bool(best[0] < 7.1)
    pd.DataFrame(manifest).to_csv(OUT / "fresh_field_manifest.csv", index=False)
    json.dump(manifest, open(OUT / "fresh_field_manifest.json", "w"), indent=2)
    print(f"Prepared {len(manifest)} fields in {time.time()-t0:.1f}s.", flush=True)

if __name__ == "__main__":
    main()

