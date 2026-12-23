import json, math, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u

G3 = Path(r"D:\Gaia_Hsm\G3_36")
OUT = Path(r"F:\PaperSubmissions2026\GaiaBlur\V6_step3_blind")
CACHE = OUT / "fields_cache"
HR23 = Path(r"D:\Gaia_Hsm\G3_Code\BlurDiag-Now\out_fullsky3\hunt_reffert_2023_clusters.csv")

# Predeclared 9 independent fields: 3 Pilot/Calibration + 6 Held-Out Test
# Each field has a 2.0 x 2.0 deg search core inside a 5.0 x 5.0 deg cutout (half-width 2.5 deg)
FIELDS = [
    # Pilot / Calibration (3)
    {"id": "CAL_PLANE",     "split": "pilot_cal", "regime": "crowded_plane",   "l": 30.0,  "b": 0.0,   "desc": "Inner Galactic plane (Aquila/Scutum)"},
    {"id": "CAL_EXTINCT",   "split": "pilot_cal", "regime": "patchy_extinct",  "l": 80.0,  "b": 1.0,   "desc": "Cygnus X patchy extinction"},
    {"id": "CAL_LOWDENS",   "split": "pilot_cal", "regime": "lower_density",   "l": 150.0, "b": 20.0,  "desc": "Intermediate-latitude lower density"},
    # Held-Out Test (6)
    {"id": "TEST_PLANE_1",  "split": "held_out",  "regime": "crowded_plane",   "l": 290.0, "b": 0.0,   "desc": "Carina tangent crowded plane"},
    {"id": "TEST_PLANE_2",  "split": "held_out",  "regime": "crowded_plane",   "l": 330.0, "b": 0.0,   "desc": "Norma/Centaurus crowded plane"},
    {"id": "TEST_EXTINCT_1","split": "held_out",  "regime": "patchy_extinct",  "l": 110.0, "b": 2.0,   "desc": "Cepheus/Cassiopeia patchy extinction"},
    {"id": "TEST_EXTINCT_2","split": "held_out",  "regime": "patchy_extinct",  "l": 207.0, "b": -16.0, "desc": "Orion B molecular cloud patchy extinction"},
    {"id": "TEST_LOWDENS_1","split": "held_out",  "regime": "lower_density",   "l": 240.0, "b": -20.0, "desc": "Puppis/Canis Major lower density"},
    {"id": "TEST_LOWDENS_2","split": "held_out",  "regime": "lower_density",   "l": 60.0,  "b": 25.0,  "desc": "Hercules lower density"},
]

HALF_CUT_DEG = 2.5   # 5x5 deg cutout so 2x2 deg core has 1.5 deg border for GaiaBlur background
HALF_CORE_DEG = 1.0  # 2x2 deg search core (4.0 sq deg)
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
    # Tangent-plane projection (x, y) in degrees centered at (ra0, dec0)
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

    manifest = []
    for fld in FIELDS:
        c = SkyCoord(l=fld["l"] * u.deg, b=fld["b"] * u.deg, frame="galactic").icrs
        ra0, dec0 = float(c.ra.deg), float(c.dec.deg)
        fld["ra0"] = round(ra0, 5)
        fld["dec0"] = round(dec0, 5)
        cache_f = CACHE / f"{fld['id']}.npz"
        t1 = time.time()
        if cache_f.exists():
            z = np.load(cache_f)
            n_cut = len(z["ra"])
            in_core = (np.abs(z["x"]) <= HALF_CORE_DEG) & (np.abs(z["y"]) <= HALF_CORE_DEG)
            n_core = int(in_core.sum())
            plx = z["parallax"][in_core]
            pmra = z["pmra"][in_core]; pmdec = z["pmdec"][in_core]
            n_files = -1
        else:
            df, n_files = load_field_cutout(ra0, dec0, HALF_CUT_DEG)
            np.savez(
                cache_f,
                ra=df["ra"].to_numpy(np.float64),
                dec=df["dec"].to_numpy(np.float64),
                x=df["x"].to_numpy(np.float32),
                y=df["y"].to_numpy(np.float32),
                pmra=df["pmra"].to_numpy(np.float32),
                pmdec=df["pmdec"].to_numpy(np.float32),
                parallax=df["parallax"].to_numpy(np.float32),
                g=df["phot_g_mean_mag"].to_numpy(np.float32),
            )
            n_cut = len(df)
            in_core = (np.abs(df["x"].to_numpy()) <= HALF_CORE_DEG) & (np.abs(df["y"].to_numpy()) <= HALF_CORE_DEG)
            n_core = int(in_core.sum())
            plx = df["parallax"].to_numpy()[in_core]
            pmra = df["pmra"].to_numpy()[in_core]; pmdec = df["pmdec"].to_numpy()[in_core]

        # Known HR23 clusters inside 1.5 deg of field center
        seps = c.separation(hr_c).deg
        known_in = int((seps <= 1.5).sum())
        n_far = int(((plx >= 0.10) & (plx < 0.33)).sum())
        n_mid = int(((plx >= 0.33) & (plx < 1.00)).sum())
        n_near = int((plx >= 1.00).sum())
        rec = {
            **fld,
            "core_area_deg2": 4.0,
            "cutout_area_deg2": 25.0,
            "n_stars_cutout_g19_plx01": n_cut,
            "n_stars_core_g19_plx01": n_core,
            "n_core_far": n_far, "n_core_mid": n_mid, "n_core_near": n_near,
            "core_med_pmra": round(float(np.median(pmra)), 3),
            "core_med_pmdec": round(float(np.median(pmdec)), 3),
            "core_iqr_pmra": round(float(np.subtract(*np.percentile(pmra, [75, 25]))), 3),
            "core_iqr_pmdec": round(float(np.subtract(*np.percentile(pmdec, [75, 25]))), 3),
            "known_hr23_within_1p5deg": known_in,
            "load_s": round(time.time() - t1, 1),
        }
        manifest.append(rec)
        print(f"{fld['id']:15s} ({fld['regime']:14s}): core={n_core:7,} stars (far={n_far:6,}, mid={n_mid:6,}, near={n_near:5,}) | HR23={known_in:2d} | {rec['load_s']:.1f}s", flush=True)

    pd.DataFrame(manifest).to_csv(OUT / "field_manifest.csv", index=False)
    json.dump(manifest, open(OUT / "field_manifest.json", "w"), indent=2)
    print(f"Prepared all 9 fields in {time.time()-t0:.1f}s.", flush=True)

if __name__ == "__main__":
    main()
