import numpy as np, pandas as pd
D = r"F:\PaperSubmissions2026\GaiaBlur\V6_step1_audit"
cnt = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out\counts_full.npy")
dec_rows = -90 + (np.arange(1080) + 0.5) / 6
zc = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5\z_counts.npz")
pm = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5\pm_zmax.npz")
bands = [(-90,-89),(-89,-88),(-88,-87),(-87,-86),(-86,-85),(-85,-80),(-80,-60),(-60,60),(60,80),(80,85),(85,86),(86,87),(87,88),(88,89),(89,90)]
rows = []
maps = {f"counts_{k}": zc[k] for k in zc.files}
for k in pm.files:
    if k.startswith("z_"): maps["pm_" + k[2:]] = pm[k]
    if k.startswith("e_"): maps["pmexc_" + k[2:]] = pm[k]
for name, z in maps.items():
    for lo, hi in bands:
        m = (dec_rows >= lo) & (dec_rows < hi)
        zz = z[m].astype(np.float64); v = zz[np.isfinite(zz) & (zz > -1e30)]
        if name.startswith("pm") and not name.startswith("pmexc"): v = v[v > -1e30]
        rows.append({"map": name, "dec_band": f"{lo}..{hi}", "patches": int(zz.size), "with_stars": int((cnt[m] > 0).sum()),
                     "finite": int(len(v)), "median": float(np.median(v)) if len(v) else None,
                     "p90": float(np.percentile(v, 90)) if len(v) else None, "max": float(v.max()) if len(v) else None})
R = pd.DataFrame(rows); R.to_csv(D + r"\saved_maps_by_declination.csv", index=False)
for name in sorted(maps):
    g = R[R["map"] == name]
    print(name, " | ".join(f"{b}:{f}/{w}" + (f" med {md:.2f}" if md is not None else "") for b, f, w, md in zip(g.dec_band, g.finite, g.with_stars, g["median"])))

