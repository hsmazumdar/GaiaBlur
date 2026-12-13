"""HDBSCAN baseline for the GaiaBlur paper: score the same 7,032 Hunt & Reffert clusters and their
21,096 control positions that pm_blur_run.py scored, so both methods can be compared at the same
control false-positive rates.

For each field (row of hdb_fields.csv):
  - stars from the G3_36 patch grid within R deg of the centre, G < 19, parallax inside the
    cluster's slice (far 0.10-0.33, mid 0.33-1, near > 1 mas), as in pm_blur_run.py;
  - HDBSCAN (leaf selection, as Hunt & Reffert) on standardised (x, y, pmra, pmdec, parallax), x, y = tangent-plane
    offsets in degrees; min_cluster_size = 10, min_samples = 10;
  - score = members of the largest group whose centroid lies within `rad` of the centre and whose
    mean proper motion lies within `tol` of the catalogued cluster proper motion (controls use their
    paired cluster's values, as in pm_blur_run.py); 0 if no group qualifies.
Fields with more than CAP stars are randomly subsampled to CAP (fixed seed per field; flagged).

Usage:
  python hdb_baseline.py fields.csv out.csv [--workers 6] [--test 50] [--only-ids ids.txt]
Resumes: fields already present in out.csv are skipped. Read-only on the Gaia data.
"""
import argparse, csv, math, os, sys, time, zlib
from pathlib import Path

G3 = Path(r"D:\Gaia_Hsm\G3_36")
GMAX = 19.0
CAP = 60000
MCS, MS = 10, 10
COLS = ["ra", "dec", "pmra", "pmdec", "parallax", "phot_g_mean_mag"]
OUT_COLS = ["field", "kind", "cl_idx", "score", "n_stars", "subsampled", "n_groups", "best_size", "best_sep",
            "best_pmra", "best_pmdec", "best_plx", "seconds"]


def sep_deg(ra1, de1, ra2, de2):
    import numpy as np
    r1, d1, r2, d2 = map(np.radians, (ra1, de1, ra2, de2))
    s = np.sin((d2 - d1) / 2) ** 2 + np.cos(d1) * np.cos(d2) * np.sin((r2 - r1) / 2) ** 2
    return np.degrees(2 * np.arcsin(np.sqrt(np.clip(s, 0, 1))))


def load_stars(ra0, de0, R, plo, phi):
    import numpy as np, pandas as pd
    out = []
    cosd = max(math.cos(math.radians(de0)), 0.02)
    pad = R + 0.13
    y0, y1 = int(math.floor(max(de0 - pad, -90) * 6)), int(math.floor(min(de0 + pad, 89.999) * 6))
    dra = min(pad / cosd, 180.0)
    x0, x1 = int(math.floor((ra0 - dra) * 6)), int(math.floor((ra0 + dra) * 6))
    for py in range(y0, y1 + 1):
        pdec = (py + 0.5) / 6
        for px in range(x0, x1 + 1):
            pra = ((px + 0.5) / 6) % 360
            if sep_deg(ra0, de0, pra, pdec) > pad:
                continue
            X = int(math.floor(pra)) % 360; Y = int(math.floor(pdec + 90))
            sx = (px % 2160) - X * 6; sy = (py + 540) - Y * 6
            f = G3 / f"X{X:03d}" / f"Y{Y:03d}" / f"{sx}_{sy}.csv"
            if not f.exists():
                continue
            try:
                d = pd.read_csv(f, usecols=COLS)
            except Exception:
                continue
            d = d[(d.phot_g_mean_mag < GMAX) & (d.parallax > plo) & (d.parallax < phi)].dropna(subset=["pmra", "pmdec"])
            if len(d):
                out.append(d)
    if not out:
        return None
    d = pd.concat(out, ignore_index=True)
    d = d[sep_deg(ra0, de0, d.ra.values, d.dec.values) <= R]
    return d


def cluster_labels(Z):
    """HDBSCAN with Hunt & Reffert's settings: min_cluster_size = min_samples = 10, leaf selection.
    Uses the fast `hdbscan` package when installed, otherwise scikit-learn's HDBSCAN."""
    try:
        import hdbscan
        return hdbscan.HDBSCAN(min_cluster_size=MCS, min_samples=MS, cluster_selection_method="leaf",
                               core_dist_n_jobs=1).fit_predict(Z)
    except ImportError:
        from sklearn.cluster import HDBSCAN
        return HDBSCAN(min_cluster_size=MCS, min_samples=MS, cluster_selection_method="leaf").fit_predict(Z)


def backend():
    try:
        import hdbscan
        return "hdbscan " + getattr(hdbscan, "__version__", "?")
    except ImportError:
        import sklearn
        return "sklearn " + sklearn.__version__


def score_field(f):
    import numpy as np, warnings
    warnings.filterwarnings('ignore')
    t0 = time.time()
    rec = {"field": f["field"], "kind": f["kind"], "cl_idx": f["cl_idx"], "score": 0, "n_stars": 0, "subsampled": 0,
           "n_groups": 0, "best_size": 0, "best_sep": "", "best_pmra": "", "best_pmdec": "", "best_plx": ""}
    d = load_stars(f["ra"], f["dec"], f["R"], f["plx_lo"], f["plx_hi"])
    if d is None or len(d) < MCS:
        rec["n_stars"] = 0 if d is None else len(d); rec["seconds"] = round(time.time() - t0, 2); return rec
    if len(d) > CAP:
        d = d.sample(CAP, random_state=zlib.crc32(f["field"].encode()) % (2 ** 31)); rec["subsampled"] = 1
    rec["n_stars"] = len(d)
    ra0, de0 = math.radians(f["ra"]), math.radians(f["dec"])
    ra, de = np.radians(d.ra.values), np.radians(d.dec.values)
    cosc = np.sin(de0) * np.sin(de) + np.cos(de0) * np.cos(de) * np.cos(ra - ra0)
    x = np.degrees(np.cos(de) * np.sin(ra - ra0) / cosc)
    y = np.degrees((np.cos(de0) * np.sin(de) - np.sin(de0) * np.cos(de) * np.cos(ra - ra0)) / cosc)
    Xr = np.c_[x, y, d.pmra.values, d.pmdec.values, d.parallax.values]
    sd = Xr.std(axis=0); sd[sd == 0] = 1
    Z = (Xr - Xr.mean(axis=0)) / sd
    lab = cluster_labels(Z)
    groups = [g for g in np.unique(lab) if g >= 0]
    rec["n_groups"] = len(groups)
    best = None
    for g in groups:
        m = lab == g
        cx, cy = x[m].mean(), y[m].mean()
        s = math.hypot(cx, cy)
        pa, pd_ = float(np.median(Xr[m, 2])), float(np.median(Xr[m, 3]))
        if s <= f["rad"] and abs(pa - f["pmra"]) <= f["tol"] and abs(pd_ - f["pmdec"]) <= f["tol"]:
            n = int(m.sum())
            if best is None or n > best[0]:
                best = (n, s, pa, pd_, float(np.median(Xr[m, 4])))
    if best:
        rec.update(score=best[0], best_size=best[0], best_sep=round(best[1], 4), best_pmra=round(best[2], 3),
                   best_pmdec=round(best[3], 3), best_plx=round(best[4], 4))
    rec["seconds"] = round(time.time() - t0, 2)
    return rec


def main():
    import pandas as pd
    ap = argparse.ArgumentParser()
    ap.add_argument("fields"); ap.add_argument("out")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--test", type=int, default=0, help="score this many fields (half clusters, half controls)")
    ap.add_argument("--only-ids", default="", help="text file with one field id per line")
    a = ap.parse_args()
    F = pd.read_csv(a.fields)
    if a.test:
        k = a.test // 2
        F = pd.concat([F[F.kind == "cluster"].sample(k, random_state=1), F[F.kind == "control"].sample(a.test - k, random_state=1)])
    if a.only_ids:
        ids = set(Path(a.only_ids).read_text().split())
        F = F[F.field.isin(ids)]
    out = Path(a.out)
    done = set()
    if out.exists():
        try:
            done = set(pd.read_csv(out, usecols=["field"]).field)
        except Exception:
            done = set()
    todo = [r for r in F.to_dict("records") if r["field"] not in done]
    log = open(out.with_suffix(".log"), "a", buffering=1)

    def L(s):
        print(s, flush=True); log.write(time.strftime("%Y-%m-%d %H:%M:%S ") + s + "\n")

    L(f"start: {len(todo)} fields to score ({len(done)} already done), workers={a.workers}, backend {backend()}, leaf selection")
    new = not out.exists() or out.stat().st_size == 0
    fh = open(out, "a", newline="", buffering=1)
    w = csv.DictWriter(fh, fieldnames=OUT_COLS, extrasaction="ignore")
    if new:
        w.writeheader()
    t0 = time.time(); n = 0
    from concurrent.futures import ProcessPoolExecutor, as_completed
    with ProcessPoolExecutor(a.workers) as ex:
        futs = {ex.submit(score_field, r): r["field"] for r in todo}
        for fu in as_completed(futs):
            try:
                rec = fu.result()
            except Exception as e:
                L(f"field {futs[fu]} failed: {e!r}"); continue
            w.writerow(rec); n += 1
            if n % 500 == 0 or n == len(todo):
                fh.flush(); os.fsync(fh.fileno())
                el = time.time() - t0
                L(f"{n}/{len(todo)} fields, {el / 60:.1f} min, ETA {el / n * (len(todo) - n) / 60:.0f} min")
    fh.close()
    L("DONE")


if __name__ == "__main__":
    main()
