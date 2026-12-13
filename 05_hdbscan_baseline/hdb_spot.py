"""Write the stars and HDBSCAN labels of a few fields, for checking detections by eye.
Usage: python hdb_spot.py hdb_fields.csv spot_ids.txt hdb_spot_stars.csv
Uses exactly the loading and clustering of hdb_baseline.py. Read-only on the Gaia data."""
import math, sys, zlib
import numpy as np, pandas as pd
import hdb_baseline as hb

F = pd.read_csv(sys.argv[1]); ids = open(sys.argv[2]).read().split()
rows = []
for f in F[F.field.isin(ids)].to_dict("records"):
    d = hb.load_stars(f["ra"], f["dec"], f["R"], f["plx_lo"], f["plx_hi"])
    if d is None or len(d) < hb.MCS:
        continue
    if len(d) > hb.CAP:
        d = d.sample(hb.CAP, random_state=zlib.crc32(f["field"].encode()) % (2 ** 31))
    ra0, de0 = math.radians(f["ra"]), math.radians(f["dec"])
    ra, de = np.radians(d.ra.values), np.radians(d.dec.values)
    cosc = np.sin(de0) * np.sin(de) + np.cos(de0) * np.cos(de) * np.cos(ra - ra0)
    x = np.degrees(np.cos(de) * np.sin(ra - ra0) / cosc)
    y = np.degrees((np.cos(de0) * np.sin(de) - np.sin(de0) * np.cos(de) * np.cos(ra - ra0)) / cosc)
    Xr = np.c_[x, y, d.pmra.values, d.pmdec.values, d.parallax.values]
    sd = Xr.std(axis=0); sd[sd == 0] = 1
    lab = hb.cluster_labels((Xr - Xr.mean(axis=0)) / sd)
    out = pd.DataFrame({"field": f["field"], "x": x.round(4), "y": y.round(4), "pmra": d.pmra.values.round(3),
                        "pmdec": d.pmdec.values.round(3), "parallax": d.parallax.values.round(4),
                        "g": d.phot_g_mean_mag.values.round(3), "label": lab})
    rows.append(out)
    print(f["field"], len(out), "groups", len(set(lab) - {-1}), flush=True)
pd.concat(rows).to_csv(sys.argv[3], index=False)
print("DONE")
