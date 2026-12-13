"""
BlurDiag-Now / blur_diag_run.py
================================
Overnight diagnostic run on the G3_36 Gaia DR3 patch grid (10'x10' patches).

Stages (each resumable; outputs under  <code-folder>\\out):
  0  env       check / pip-install packages
  1  fetch     SFD dust map (dustmaps) + Hunt & Reffert 2023 cluster catalogue (VizieR)
  2  recount   count stars in every patch file of G3_36  -> counts_grid.npy
                (-1 = patch file missing, 0 = file with no rows)
  3  dust      star-count deficit vs SFD E(B-V) at several smoothing scales,
                within (l,b) cells, with shuffled control; zero/missing patches vs dust
  4  clusters  multi-scale difference-of-Gaussian detection map; recovery of
                catalogued clusters vs matched random control positions; blind peaks
  5  pm        proper-motion coherence of stars inside each aperture vs an annulus,
                for catalogued clusters, controls and unmatched peaks (time-limited)
  6  report    summary.md

Read-only on G3_36.  Run:
    python blur_diag_run.py                     (all stages, stop pm stage at 07:30)
    python blur_diag_run.py --stop-at 09:00
    python blur_diag_run.py --use-checkpoint    (skip recount, use April checkpoint)
Re-running continues where it stopped.
"""
import argparse
import datetime as dt
import json
import math
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path

HERE = Path(__file__).resolve().parent
NROW, NCOL = 1080, 2160          # dec rows (from -90), RA cols (from 0); 6 per degree
STEP = 1.0 / 6.0

LOG_FH = None


def log(*a):
    s = dt.datetime.now().strftime("%H:%M:%S ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    if LOG_FH:
        LOG_FH.write(s + "\n")
        LOG_FH.flush()


# --------------------------------------------------------------------------- 0 env
# dustmaps/astroquery dropped: dustmaps pulls healpy, which fails to build on Windows.
# The SFD grid (sfd_ebv_grid.npy) is supplied pre-computed; clusters are fetched by plain HTTP.
NEEDED = {"numpy": "numpy", "scipy": "scipy", "pandas": "pandas", "matplotlib": "matplotlib",
          "astropy": "astropy"}


def stage_env():
    missing = []
    for mod, pkg in NEEDED.items():
        try:
            __import__(mod)
        except Exception:
            missing.append(pkg)
    if missing:
        log("installing:", missing, "with", sys.executable)
        for pkg in missing:                      # one at a time so one failure cannot block the rest
            for extra in (["--user", "--only-binary=:all:"], ["--only-binary=:all:"]):
                r = subprocess.run([sys.executable, "-m", "pip", "install"] + extra + [pkg],
                                   capture_output=True, text=True)
                log(f"pip {pkg} {' '.join(extra)} exit {r.returncode}: " + (r.stdout[-600:] + r.stderr[-600:]).strip())
                if r.returncode == 0:
                    break
        import importlib
        import site
        try:
            site.addsitedir(site.getusersitepackages())
        except Exception:
            pass
        importlib.invalidate_caches()
    for mod in NEEDED:
        try:
            __import__(mod)
        except Exception as e:
            log(f"WARNING package {mod} unavailable: {e}")


# --------------------------------------------------------------------------- grid helpers
def grid_centres():
    import numpy as np
    dec = -90.0 + (np.arange(NROW) + 0.5) * STEP
    ra = (np.arange(NCOL) + 0.5) * STEP
    return ra, dec


def smooth_mean(values, valid, sigma_deg):
    """Gaussian-weighted mean over valid cells, kernel width in degrees on the sky
    (RA width scaled by 1/cos dec, RA wraps). sigma_deg<=0 returns values as is."""
    import numpy as np
    from scipy.ndimage import gaussian_filter1d
    v = np.where(valid, values, 0.0).astype(np.float64)
    w = valid.astype(np.float64)
    if sigma_deg <= 0:
        out = np.where(valid, values, np.nan).astype(np.float64)
        return out
    _, dec = grid_centres()
    s_pix = sigma_deg * 6.0
    vr = np.empty_like(v)
    wr = np.empty_like(w)
    for r in range(NROW):
        c = max(math.cos(math.radians(dec[r])), 0.02)
        s = s_pix / c
        if s > NCOL / 3:
            vr[r] = v[r].mean()
            wr[r] = w[r].mean()
        else:
            vr[r] = gaussian_filter1d(v[r], s, mode="wrap", truncate=3.0)
            wr[r] = gaussian_filter1d(w[r], s, mode="wrap", truncate=3.0)
    vs = gaussian_filter1d(vr, s_pix, axis=0, mode="nearest", truncate=3.0)
    ws = gaussian_filter1d(wr, s_pix, axis=0, mode="nearest", truncate=3.0)
    out = np.full_like(vs, np.nan)
    ok = ws > 0.05
    out[ok] = vs[ok] / ws[ok]
    return out


def galactic_grid(out):
    import numpy as np
    f = out / "galactic_lb.npz"
    if f.exists():
        z = np.load(f)
        return z["l"], z["b"]
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    ra, dec = grid_centres()
    RA, DE = np.meshgrid(ra, dec)
    c = SkyCoord(ra=RA.ravel() * u.deg, dec=DE.ravel() * u.deg, frame="icrs").galactic
    l = c.l.deg.reshape(NROW, NCOL).astype(np.float32)
    b = c.b.deg.reshape(NROW, NCOL).astype(np.float32)
    np.savez(f, l=l, b=b)
    return l, b


# --------------------------------------------------------------------------- 1 fetch
def stage_fetch(out):
    import numpy as np
    # dust
    ebv_f = out / "sfd_ebv_grid.npy"
    if not ebv_f.exists():
        try:
            from dustmaps.config import config
            config["data_dir"] = str(out / "dustmaps_data")
            import dustmaps.sfd
            sfd_dir = out / "dustmaps_data" / "sfd"
            if not (sfd_dir.exists() and any(sfd_dir.glob("*.fits"))):
                log("downloading SFD dust map (~130 MB) ...")
                dustmaps.sfd.fetch()
            from astropy.coordinates import SkyCoord
            import astropy.units as u
            l, b = galactic_grid(out)
            q = dustmaps.sfd.SFDQuery()
            c = SkyCoord(l=l.ravel() * u.deg, b=b.ravel() * u.deg, frame="galactic")
            ebv = np.asarray(q(c), dtype=np.float32).reshape(NROW, NCOL)
            np.save(ebv_f, ebv)
            log(f"SFD grid saved; E(B-V) median {np.median(ebv):.3f}, max {ebv.max():.2f}")
        except Exception as e:
            log("ERROR SFD fetch/query failed:", repr(e))
    # clusters
    cl_f = out / "hunt_reffert_2023_clusters.csv"
    if not cl_f.exists():
        import io
        import urllib.request
        import pandas as pd
        q = "viz-bin/asu-tsv?-source=J/A%2BA/673/A114/clusters&-out.all&-out.max=unlimited"
        for host in ("https://vizier.cds.unistra.fr/", "https://vizier.cfa.harvard.edu/", "http://vizier.cds.unistra.fr/"):
            try:
                log("downloading Hunt & Reffert 2023 clusters from", host)
                with urllib.request.urlopen(host + q, timeout=900) as resp:
                    txt = resp.read().decode("utf-8", "replace")
                lines = [ln for ln in txt.splitlines() if ln.strip() and not ln.startswith("#")]
                # VizieR TSV: names line, units line, dashes line, then data
                body = "\n".join([lines[0]] + lines[3:])
                d = pd.read_csv(io.StringIO(body), sep="\t", low_memory=False)
                d.columns = [c.strip() for c in d.columns]
                for c in d.columns:
                    if d[c].dtype == object:
                        conv = pd.to_numeric(d[c].astype(str).str.strip(), errors="coerce")
                        if conv.notna().mean() > 0.9:
                            d[c] = conv
                if len(d) < 1000:
                    raise RuntimeError(f"only {len(d)} rows")
                d.to_csv(cl_f, index=False)
                log(f"clusters saved: {len(d)} rows; columns: {list(d.columns)[:45]}")
                break
            except Exception as e:
                log("cluster fetch failed at", host, repr(e))


# --------------------------------------------------------------------------- 2 recount
def count_rows(path):
    n = 0
    last = b"\n"
    size = 0
    with open(path, "rb") as f:
        while True:
            blk = f.read(1 << 20)
            if not blk:
                break
            size += len(blk)
            n += blk.count(b"\n")
            last = blk[-1:]
    if size == 0:
        return 0
    if last != b"\n":
        n += 1
    return max(n - 1, 0)          # minus header


CK = {"grid": None, "mtime": 0.0, "reused": 0, "read": 0}


def load_checkpoint_grid(g3):
    """Exact per-patch counts from the April bin-stats checkpoint (-2 = not in checkpoint)."""
    import numpy as np
    import pandas as pd
    f = g3 / ".g3_36_bin_stats_checkpoint.csv"
    if not f.exists():
        return
    d = pd.read_csv(f).apply(pd.to_numeric, errors="coerce").dropna().astype(np.int64)
    d = d.drop_duplicates(["x", "y", "ix", "iy"], keep="last")
    grid = np.full((NROW, NCOL), -2, dtype=np.int32)
    grid[d["y"].values * 6 + d["iy"].values, d["x"].values * 6 + d["ix"].values] = d["count"].values
    CK["grid"] = grid
    CK["mtime"] = f.stat().st_mtime
    log(f"checkpoint loaded ({len(d):,} patches, written {dt.datetime.fromtimestamp(CK['mtime'])}); "
        "files unchanged since then reuse its count")


def recount_x(g3, xi):
    import numpy as np
    block = np.full((NROW, 6), -1, dtype=np.int32)       # rows x (6 RA sub-cols)
    xdir = g3 / f"X{xi:03d}"
    if not xdir.is_dir():
        return xi, block
    ck = CK["grid"]
    for yi in range(180):
        ydir = xdir / f"Y{yi:03d}"
        if not ydir.is_dir():
            continue
        try:
            ents = {e.name: e for e in os.scandir(ydir)}
        except OSError:
            continue
        for sx in range(6):
            for sy in range(6):
                r = yi * 6 + sy
                fn = f"{sx}_{sy}.csv"
                if fn in ents:
                    try:
                        st = ents[fn].stat()
                        prev = ck[r, xi * 6 + sx] if ck is not None else -2
                        if prev >= 0 and st.st_mtime <= CK["mtime"]:
                            block[r, sx] = prev
                            CK["reused"] += 1
                        else:
                            block[r, sx] = count_rows(ydir / fn)
                            CK["read"] += 1
                    except OSError:
                        block[r, sx] = -1
                elif f"{sx}_{sy}.npy" in ents:
                    block[r, sx] = 0                      # empty-patch marker
    return xi, block


def stage_recount(out, g3, workers):
    import numpy as np
    final = out / "counts_grid.npy"
    if final.exists():
        log("recount: already done")
        return
    part = out / "counts_grid_partial.npy"
    done_f = out / "counts_grid_done.json"
    grid = np.load(part) if part.exists() else np.full((NROW, NCOL), -1, dtype=np.int32)
    done = set(json.load(open(done_f))) if done_f.exists() else set()
    todo = [x for x in range(360) if x not in done]
    log(f"recount: {len(done)} of 360 RA columns done; {len(todo)} to go ({workers} threads)")
    if todo:
        load_checkpoint_grid(g3)
    t0 = time.time()
    with ThreadPoolExecutor(workers) as ex:
        for k, (xi, block) in enumerate(ex.map(lambda x: recount_x(g3, x), todo)):
            grid[:, xi * 6:(xi + 1) * 6] = block
            done.add(xi)
            if k % 5 == 4 or len(done) == 360:
                np.save(part, grid)
                json.dump(sorted(done), open(done_f, "w"))
                el = time.time() - t0
                eta = el / (k + 1) * (len(todo) - k - 1)
                log(f"recount X{xi:03d}: {len(done)}/360, stars so far {int(grid[grid > 0].sum()):,}, "
                    f"files reused {CK['reused']:,} / re-read {CK['read']:,}, ETA {eta/60:.0f} min")
    np.save(final, grid)
    log(f"recount done: files {int((grid >= 0).sum()):,}, missing {int((grid < 0).sum()):,}, "
        f"zero-row {int((grid == 0).sum()):,}, stars {int(grid[grid > 0].sum()):,}")


def counts_from_checkpoint(out, g3):
    import numpy as np
    import pandas as pd
    final = out / "counts_grid.npy"
    if final.exists():
        return
    d = pd.read_csv(g3 / ".g3_36_bin_stats_checkpoint.csv")
    d = d.apply(pd.to_numeric, errors="coerce").dropna().astype(np.int64)
    d = d.drop_duplicates(["x", "y", "ix", "iy"], keep="last")
    grid = np.full((NROW, NCOL), -1, dtype=np.int32)
    grid[d["y"].values * 6 + d["iy"].values, d["x"].values * 6 + d["ix"].values] = d["count"].values
    np.save(final, grid)
    log(f"counts from checkpoint: stars {int(grid[grid > 0].sum()):,}")


# --------------------------------------------------------------------------- 3 dust
DUST_SCALES = [0.0, 0.5, 1.5]          # Gaussian sigma in degrees (0 = raw 10' patch)


def spearman(a, b):
    from scipy.stats import spearmanr
    if len(a) < 10:
        return float("nan")
    return float(spearmanr(a, b).correlation)


def cell_detrend(df):
    """Residuals of n and e after removing a linear (l, b) plane within each cell,
    so smooth latitude/longitude gradients cannot induce a correlation."""
    import numpy as np
    rn = np.empty(len(df)); re_ = np.empty(len(df))
    order = np.argsort(df["cell"].values, kind="stable")
    cells = df["cell"].values[order]
    L = df["l"].values[order]; B = df["b"].values[order]
    N = df["n"].values[order]; E = df["e"].values[order]
    starts = np.flatnonzero(np.r_[True, cells[1:] != cells[:-1]])
    ends = np.r_[starts[1:], len(cells)]
    outn = np.empty(len(df)); oute = np.empty(len(df))
    for s0, e0 in zip(starts, ends):
        ll = L[s0:e0] - L[s0:e0].mean(); bb = B[s0:e0] - B[s0:e0].mean()
        A = np.vstack([np.ones(e0 - s0), ll, bb]).T
        cn = np.linalg.lstsq(A, N[s0:e0], rcond=None)[0]
        ce = np.linalg.lstsq(A, E[s0:e0], rcond=None)[0]
        outn[s0:e0] = N[s0:e0] - A @ cn
        oute[s0:e0] = E[s0:e0] - A @ ce
    rn[order] = outn; re_[order] = oute
    return rn, re_


def stage_dust(out):
    import numpy as np
    import pandas as pd
    res_f = out / "dust_results.json"
    if res_f.exists():
        log("dust: already done")
        return
    ebv_f = out / "sfd_ebv_grid.npy"
    if not ebv_f.exists():
        log("dust: SKIPPED (no SFD grid)")
        return
    counts = np.load(out / "counts_grid.npy")
    ebv = np.load(ebv_f).astype(np.float64)
    l, b = galactic_grid(out)
    _, dec = grid_centres()
    area = (STEP * STEP) * np.cos(np.radians(dec))[:, None] * np.ones((1, NCOL))
    has = counts > 0
    dens = np.where(has, counts / area, np.nan)
    rng = np.random.default_rng(20261206)

    lbin = np.floor(l / 5.0).astype(np.int32)
    bbin = np.floor((b + 90.0) / 2.0).astype(np.int32)
    cell = (lbin * 100 + bbin).ravel()
    absb = np.abs(b).ravel()
    bands = [(0, 5), (5, 10), (10, 20), (20, 40), (40, 90)]
    results = {"scales_deg": DUST_SCALES, "per_scale": []}
    rows_binned = []

    for s in DUST_SCALES:
        ld = np.log10(smooth_mean(dens, has, s)) if s > 0 else np.log10(dens)
        es = smooth_mean(ebv, np.ones_like(has), s) if s > 0 else ebv
        np.save(out / f"logdens_s{s:.1f}.npy", ld.astype(np.float32))
        ok = (has & np.isfinite(ld) & np.isfinite(es)).ravel()
        df = pd.DataFrame({"cell": cell[ok], "n": ld.ravel()[ok], "e": es.ravel()[ok], "ab": absb[ok],
                           "l": l.ravel()[ok], "b": b.ravel()[ok]})
        g = df.groupby("cell")
        df["cnt"] = g["n"].transform("size")
        df = df[df["cnt"] >= 30].copy()
        df["rn"], df["re"] = cell_detrend(df)
        # shuffled control: permute dust residual within cell
        perm = df.groupby("cell")["re"].transform(lambda x: rng.permutation(x.values))
        sub = df.sample(min(len(df), 2_000_000), random_state=1)
        entry = {
            "scale_deg": s,
            "n_patches": int(len(df)),
            "rho_raw_allsky": spearman(sub["n"].values, sub["e"].values),
            "rho_within_cell": spearman(sub["rn"].values, sub["re"].values),
            "rho_within_cell_shuffled": spearman(sub["rn"].values, perm.loc[sub.index].values),
            "bands": [],
        }
        A = np.vstack([df["re"].values, np.ones(len(df))]).T
        slope = float(np.linalg.lstsq(A, df["rn"].values, rcond=None)[0][0])
        entry["slope_dlogN_dEBV"] = slope
        for lo, hi in bands:
            m = (sub["ab"] >= lo) & (sub["ab"] < hi)
            mm = (df["ab"] >= lo) & (df["ab"] < hi)
            sl = float("nan")
            if mm.sum() > 100:
                A2 = np.vstack([df.loc[mm, "re"].values, np.ones(int(mm.sum()))]).T
                sl = float(np.linalg.lstsq(A2, df.loc[mm, "rn"].values, rcond=None)[0][0])
            entry["bands"].append({"absb": [lo, hi], "n": int(mm.sum()),
                                   "rho": spearman(sub.loc[m, "rn"].values, sub.loc[m, "re"].values),
                                   "slope": sl})
        # binned curve
        edges = np.quantile(df["re"], np.linspace(0.01, 0.99, 31))
        idx = np.digitize(df["re"], edges)
        for k in range(1, len(edges)):
            mk = idx == k
            if mk.sum() > 50:
                rows_binned.append({"scale_deg": s, "re_mid": float(df.loc[mk, "re"].median()),
                                    "rn_median": float(df.loc[mk, "rn"].median()),
                                    "rn_q16": float(df.loc[mk, "rn"].quantile(0.16)),
                                    "rn_q84": float(df.loc[mk, "rn"].quantile(0.84)),
                                    "n": int(mk.sum())})
        results["per_scale"].append(entry)
        log(f"dust s={s}: rho_within_cell={entry['rho_within_cell']:.3f} "
            f"(shuffled {entry['rho_within_cell_shuffled']:.3f}), slope dlogN/dE={slope:.3f}, n={len(df):,}")
    pd.DataFrame(rows_binned).to_csv(out / "dust_binned.csv", index=False)

    # zero / missing patches vs dust
    flat_e = ebv.ravel()
    df = pd.DataFrame({"cell": cell, "e": flat_e, "c": counts.ravel(), "ab": absb})
    med_valid = df[df["c"] > 0].groupby("cell")["e"].median()
    q90_valid = df[df["c"] > 0].groupby("cell")["e"].quantile(0.9)
    zm = []
    for name, sel in [("zero_row", df["c"] == 0), ("missing_file", df["c"] < 0), ("has_stars", df["c"] > 0)]:
        d2 = df[sel]
        d2 = d2[d2["cell"].isin(med_valid.index)]
        de = d2["e"].values - med_valid.loc[d2["cell"]].values
        above = (d2["e"].values > q90_valid.loc[d2["cell"]].values).mean() if len(d2) else float("nan")
        item = {"class": name, "n": int(len(d2)), "median_dEBV_vs_cell": float(np.median(de)) if len(d2) else None,
                "frac_above_cell_q90": float(above), "by_absb": []}
        for lo, hi in bands:
            m = (d2["ab"] >= lo) & (d2["ab"] < hi)
            if m.sum():
                item["by_absb"].append({"absb": [lo, hi], "n": int(m.sum()),
                                        "median_dEBV": float(np.median(de[m.values])),
                                        "frac_above_q90": float((d2.loc[m, "e"].values >
                                                                 q90_valid.loc[d2.loc[m, "cell"]].values).mean())})
        zm.append(item)
        log(f"dust {name}: n={item['n']:,}, median dE(B-V) vs cell={item['median_dEBV_vs_cell']}, "
            f"frac above cell q90={above:.3f}")
    results["zero_missing_vs_dust"] = zm
    json.dump(results, open(res_f, "w"), indent=2)
    try:
        dust_figures(out, counts, ebv)
    except Exception as e:
        log("dust figures failed:", repr(e))


def dust_figures(out, counts, ebv):
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 2, figsize=(14, 7.5))
    ext = [0, 360, -90, 90]
    for ax, s in zip(axs.ravel()[:3], DUST_SCALES):
        ld = np.load(out / f"logdens_s{s:.1f}.npy")
        im = ax.imshow(ld, origin="lower", extent=ext, cmap="magma", aspect="auto",
                       vmin=np.nanpercentile(ld, 1), vmax=np.nanpercentile(ld, 99.5))
        ax.set_title(f"log10 star density (deg$^{{-2}}$), smoothing sigma {s} deg")
        ax.set_xlabel("RA (deg)"); ax.set_ylabel("Dec (deg)")
        fig.colorbar(im, ax=ax)
    ax = axs.ravel()[3]
    im = ax.imshow(np.log10(np.clip(ebv, 0.005, None)), origin="lower", extent=ext, cmap="viridis",
                   aspect="auto", vmin=-2, vmax=0.5)
    ax.set_title("log10 SFD E(B-V)"); ax.set_xlabel("RA (deg)"); ax.set_ylabel("Dec (deg)")
    fig.colorbar(im, ax=ax)
    fig.tight_layout(); fig.savefig(out / "fig_dust_maps.png", dpi=110); plt.close(fig)

    b = pd.read_csv(out / "dust_binned.csv")
    fig, ax = plt.subplots(figsize=(6.5, 4.5))
    for s, g in b.groupby("scale_deg"):
        ax.plot(g["re_mid"], g["rn_median"], marker="o", ms=3, label=f"sigma {s} deg")
        ax.fill_between(g["re_mid"], g["rn_q16"], g["rn_q84"], alpha=0.15)
    ax.axhline(0, color="k", lw=0.5); ax.axvline(0, color="k", lw=0.5)
    ax.set_xlabel("E(B-V) minus cell median (mag)")
    ax.set_ylabel("log10 density minus cell median")
    ax.set_title("Star-count deficit vs dust within 5x2 deg (l,b) cells")
    ax.legend(); fig.tight_layout(); fig.savefig(out / "fig_dust_deficit.png", dpi=130); plt.close(fig)


# --------------------------------------------------------------------------- 4 clusters
DET_SCALES = [0.0, 1.0 / 6.0, 1.0 / 3.0, 2.0 / 3.0]   # sigma (deg) of the small kernel; 0 = single patch
BG_FACTOR = 5.0


def find_col(df, names):
    low = {c.lower(): c for c in df.columns}
    for n in names:
        if n.lower() in low:
            return low[n.lower()]
    return None


def load_clusters(out):
    import pandas as pd
    import numpy as np
    f = out / "hunt_reffert_2023_clusters.csv"
    if not f.exists():
        return None
    d = pd.read_csv(f)
    m = {"ra": find_col(d, ["RA_ICRS", "RAJ2000", "ra"]), "dec": find_col(d, ["DE_ICRS", "DEJ2000", "dec"]),
         "r50": find_col(d, ["r50", "R50"]), "pmra": find_col(d, ["pmRA", "pmra"]),
         "pmdec": find_col(d, ["pmDE", "pmdec"]), "plx": find_col(d, ["Plx", "plx", "parallax"]),
         "dist": find_col(d, ["dist50", "Dist50", "dist"]), "n": find_col(d, ["N", "Nstars", "nstars"]),
         "type": find_col(d, ["Type", "kind"]), "name": find_col(d, ["Name", "name"])}
    log("cluster column map:", m)
    c = pd.DataFrame({k: (d[v] if v else np.nan) for k, v in m.items()})
    c["r50"] = c["r50"].fillna(0.1).clip(lower=0.01)
    c = c.dropna(subset=["ra", "dec"]).reset_index(drop=True)
    return c


def detection_maps(out, counts):
    import numpy as np
    has = counts > 0
    cnt = np.where(counts >= 0, counts, 0).astype(np.float64)
    valid = counts >= 0
    maps = {}
    for s in DET_SCALES:
        f = out / f"z_s{s:.3f}.npy"
        if f.exists():
            maps[s] = np.load(f)
            continue
        small = cnt.copy() if s == 0 else smooth_mean(cnt, valid, s)
        bg = smooth_mean(cnt, valid, max(BG_FACTOR * s, 0.5))
        diff = small - bg
        noise = np.sqrt(smooth_mean(np.nan_to_num(diff) ** 2, valid & np.isfinite(diff), max(BG_FACTOR * s, 0.5) * 2))
        z = diff / np.maximum(noise, 1e-6)
        z[~has] = np.nan
        np.save(f, z.astype(np.float32))
        maps[s] = z.astype(np.float32)
        log(f"detection map sigma={s:.3f} deg done; z>5 cells: {int(np.nansum(z > 5)):,}")
    return maps


def radec_to_rc(ra, dec):
    import numpy as np
    r = np.clip(np.floor((np.asarray(dec) + 90.0) * 6).astype(int), 0, NROW - 1)
    c = np.floor((np.asarray(ra) % 360.0) * 6).astype(int) % NCOL
    return r, c


def pick_scale(r50_deg):
    import numpy as np
    arr = np.array([max(s, 1 / 12) for s in DET_SCALES])
    return DET_SCALES[int(np.argmin(np.abs(np.log(arr) - np.log(max(r50_deg, 1 / 12)))))]


def measure(maps, counts, ra, dec, s, rad_deg):
    import numpy as np
    z = maps[s]
    r, c = radec_to_rc(ra, dec)
    dr = max(1, int(round(rad_deg * 6)))
    cosd = max(math.cos(math.radians(dec)), 0.05)
    dc = min(max(1, int(round(rad_deg * 6 / cosd))), 60)
    rows = np.arange(max(0, r - dr), min(NROW, r + dr + 1))
    cols = np.arange(c - dc, c + dc + 1) % NCOL
    win = z[np.ix_(rows, cols)]
    cw = counts[np.ix_(rows, cols)]
    frac_data = float((cw > 0).mean())
    val = float(np.nanmax(win)) if np.isfinite(win).any() else float("nan")
    return val, frac_data


def stage_clusters(out):
    import numpy as np
    import pandas as pd
    res_f = out / "cluster_results.json"
    if res_f.exists():
        log("clusters: already done")
        return
    counts = np.load(out / "counts_grid.npy")
    maps = detection_maps(out, counts)
    cl = load_clusters(out)
    results = {"det_scales_deg": DET_SCALES}
    rng = np.random.default_rng(7)
    l, b = galactic_grid(out)
    if cl is not None:
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        gc = SkyCoord(ra=cl["ra"].values * u.deg, dec=cl["dec"].values * u.deg).galactic
        cl["l"] = gc.l.deg
        cl["b"] = gc.b.deg
        recs = []
        for i, row in cl.iterrows():
            s = pick_scale(row["r50"])
            rad = min(max(row["r50"], 1 / 6), 1.0)
            zc, fd = measure(maps, counts, row["ra"], row["dec"], s, rad)
            zall = max([measure(maps, counts, row["ra"], row["dec"], ss, rad)[0] for ss in DET_SCALES])
            # 3 control positions: same b, l shifted 2-10 deg either side
            ctrl = []
            for _ in range(3):
                dl = rng.uniform(2, 10) * rng.choice([-1, 1])
                cc = SkyCoord(l=(row["l"] + dl) * u.deg, b=row["b"] * u.deg, frame="galactic").icrs
                ctrl.append(measure(maps, counts, cc.ra.deg, cc.dec.deg, s, rad)[0])
            recs.append({"idx": i, "z": zc, "z_maxscale": zall, "frac_data": fd, "scale": s,
                         "z_ctrl1": ctrl[0], "z_ctrl2": ctrl[1], "z_ctrl3": ctrl[2]})
        rec = pd.DataFrame(recs).set_index("idx")
        cl = cl.join(rec)
        cl.to_csv(out / "cluster_recovery.csv", index=False)
        ok = cl[cl["frac_data"] >= 0.8]
        zc = ok["z"].values
        zctl = ok[["z_ctrl1", "z_ctrl2", "z_ctrl3"]].values.ravel()
        zctl = zctl[np.isfinite(zctl)]
        zc_f = zc[np.isfinite(zc)]
        from scipy.stats import mannwhitneyu
        auc = float(mannwhitneyu(zc_f, zctl).statistic / (len(zc_f) * len(zctl))) if len(zctl) and len(zc_f) else None
        thr_rows = []
        for t in [2, 3, 4, 5, 8]:
            thr_rows.append({"z_thr": t, "TPR": float((zc_f > t).mean()), "FPR_controls": float((zctl > t).mean())})
        results["recovery"] = {"n_catalogue": int(len(cl)), "n_with_data": int(len(ok)), "AUC_vs_controls": auc,
                               "thresholds": thr_rows}
        # breakdowns at z>3
        bd = {}
        okk = ok[np.isfinite(ok["z"])].copy()
        okk["det"] = okk["z"] > 3
        if okk["dist"].notna().any():
            okk["dist_bin"] = pd.cut(okk["dist"], [0, 500, 1000, 2000, 4000, 8000, 1e6])
            bd["by_distance_pc"] = {str(k): [float(v.mean()), int(len(v))] for k, v in okk.groupby("dist_bin", observed=True)["det"]}
        if okk["n"].notna().any():
            okk["n_bin"] = pd.cut(okk["n"], [0, 20, 50, 100, 300, 1000, 1e9])
            bd["by_members"] = {str(k): [float(v.mean()), int(len(v))] for k, v in okk.groupby("n_bin", observed=True)["det"]}
        okk["b_bin"] = pd.cut(okk["b"].abs(), [0, 5, 10, 20, 40, 90])
        bd["by_absb"] = {str(k): [float(v.mean()), int(len(v))] for k, v in okk.groupby("b_bin", observed=True)["det"]}
        okk["r_bin"] = pd.cut(okk["r50"], [0, 0.05, 0.1, 0.2, 0.5, 10])
        bd["by_r50_deg"] = {str(k): [float(v.mean()), int(len(v))] for k, v in okk.groupby("r_bin", observed=True)["det"]}
        if okk["type"].notna().any():
            bd["by_type"] = {str(k): [float(v.mean()), int(len(v))] for k, v in okk.groupby("type")["det"]}
        results["recovery"]["detect_frac_z3"] = bd
        log(f"cluster recovery: AUC={auc}, thresholds={thr_rows}")

    # blind peaks
    from scipy.ndimage import maximum_filter
    peaks = []
    for s in DET_SCALES:
        z = np.nan_to_num(maps[s], nan=-99)
        size = max(3, int(2 * max(s, 1 / 6) * 6) + 1)
        mx = maximum_filter(z, size=(size, size), mode=("nearest", "wrap"))
        # require full data in a 5x5 neighbourhood to avoid edges of missing areas
        hasd = (counts > 0).astype(np.uint8)
        from scipy.ndimage import minimum_filter
        full = minimum_filter(hasd, size=5, mode=("nearest", "wrap")) > 0
        sel = (z == mx) & (z > 5) & full
        rr, cc = np.nonzero(sel)
        for r, c in zip(rr, cc):
            peaks.append({"scale": s, "row": int(r), "col": int(c), "z": float(z[r, c]),
                          "ra": (c + 0.5) * STEP, "dec": -90 + (r + 0.5) * STEP})
    pk = pd.DataFrame(peaks)
    if len(pk):
        pk = pk.sort_values("z", ascending=False)
        # merge across scales within 15'
        keep = []
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        cpk = SkyCoord(ra=pk["ra"].values * u.deg, dec=pk["dec"].values * u.deg)
        taken = np.zeros(len(pk), bool)
        idx_s, idx_o, _, _ = cpk.search_around_sky(cpk, 0.25 * u.deg)
        nbr = {}
        for a, bb in zip(idx_s, idx_o):
            nbr.setdefault(a, []).append(bb)
        for i in range(len(pk)):
            if taken[i]:
                continue
            keep.append(i)
            taken[nbr.get(i, [])] = True
        pk = pk.iloc[keep].reset_index(drop=True)
        cpk = SkyCoord(ra=pk["ra"].values * u.deg, dec=pk["dec"].values * u.deg)
        g = cpk.galactic
        pk["l"] = g.l.deg; pk["b"] = g.b.deg
        # Magellanic Clouds flag
        lmc = SkyCoord(ra=80.89 * u.deg, dec=-69.76 * u.deg); smc = SkyCoord(ra=13.19 * u.deg, dec=-72.83 * u.deg)
        pk["in_MC"] = (cpk.separation(lmc).deg < 10) | (cpk.separation(smc).deg < 6)
        if cl is not None:
            ccl = SkyCoord(ra=cl["ra"].values * u.deg, dec=cl["dec"].values * u.deg)
            j, sep, _ = cpk.match_to_catalog_sky(ccl)
            lim = np.maximum(2 * cl["r50"].values[j], 0.25)
            pk["match_idx"] = j
            pk["match_sep_deg"] = sep.deg
            pk["matched"] = sep.deg < lim
            pk["match_name"] = np.where(pk["matched"], cl["name"].astype(str).values[j], "")
        else:
            pk["matched"] = False
        pk.to_csv(out / "blind_peaks.csv", index=False)
        results["blind_peaks"] = {"n_peaks_z5": int(len(pk)), "n_matched_HR23": int(pk["matched"].sum()),
                                  "n_in_MagellanicClouds": int(pk["in_MC"].sum()),
                                  "n_unmatched_outside_MC": int((~pk["matched"] & ~pk["in_MC"]).sum())}
        log("blind peaks:", results["blind_peaks"])
    json.dump(results, open(res_f, "w"), indent=2, default=str)
    try:
        cluster_figures(out, counts, maps)
    except Exception as e:
        log("cluster figures failed:", repr(e))


def cluster_figures(out, counts, maps):
    import numpy as np
    import pandas as pd
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig, axs = plt.subplots(2, 2, figsize=(14, 7.5))
    for ax, s in zip(axs.ravel(), DET_SCALES):
        im = ax.imshow(np.clip(maps[s], -5, 10), origin="lower", extent=[0, 360, -90, 90], cmap="RdBu_r",
                       aspect="auto", vmin=-6, vmax=6)
        ax.set_title(f"DoG significance, small sigma {s*60:.0f}' / background x{BG_FACTOR:.0f}")
        fig.colorbar(im, ax=ax)
    fig.tight_layout(); fig.savefig(out / "fig_detection_maps.png", dpi=110); plt.close(fig)
    f = out / "cluster_recovery.csv"
    if f.exists():
        c = pd.read_csv(f)
        c = c[c["frac_data"] >= 0.8]
        ctl = c[["z_ctrl1", "z_ctrl2", "z_ctrl3"]].values.ravel()
        fig, ax = plt.subplots(figsize=(6.5, 4.5))
        bins = np.linspace(-5, 30, 71)
        ax.hist(np.clip(c["z"].dropna(), -5, 30), bins, density=True, histtype="step", lw=1.5, label="catalogued clusters (HR23)")
        ax.hist(np.clip(ctl[np.isfinite(ctl)], -5, 30), bins, density=True, histtype="step", lw=1.5, label="control positions (same b)")
        ax.set_xlabel("peak DoG significance z at matched scale"); ax.set_ylabel("density"); ax.set_yscale("log")
        ax.legend(); fig.tight_layout(); fig.savefig(out / "fig_cluster_recovery.png", dpi=130); plt.close(fig)


# --------------------------------------------------------------------------- 5 pm coherence
class PatchCache:
    def __init__(self, g3, maxn=4000):
        self.g3, self.maxn, self.d = g3, maxn, {}

    def get(self, r, c):
        import pandas as pd
        key = (r, c)
        if key in self.d:
            return self.d[key]
        xi, sx = divmod(c, 6)
        yi, sy = divmod(r, 6)
        p = self.g3 / f"X{xi:03d}" / f"Y{yi:03d}" / f"{sx}_{sy}.csv"
        df = None
        if p.exists():
            try:
                df = pd.read_csv(p, usecols=lambda n: n in ("ra", "dec", "pmra", "pmdec", "parallax"))
                for k in ("pmra", "pmdec", "parallax"):
                    if k not in df:
                        df[k] = float("nan")
            except Exception:
                df = None
        if len(self.d) >= self.maxn:
            for k in list(self.d)[: self.maxn // 4]:
                del self.d[k]
        self.d[key] = df
        return df


def pm_score(cache, ra, dec, r_ap):
    import numpy as np
    import pandas as pd
    r_in, r_out = 2 * r_ap, min(4 * r_ap, r_ap + 0.5)
    r0, c0 = radec_to_rc(ra, dec)
    dr = int(math.ceil(r_out * 6)) + 1
    cosd = max(math.cos(math.radians(dec)), 0.05)
    dc = min(int(math.ceil(r_out * 6 / cosd)) + 1, 200)
    parts = []
    for r in range(max(0, r0 - dr), min(NROW, r0 + dr + 1)):
        for c in range(c0 - dc, c0 + dc + 1):
            df = cache.get(r, c % NCOL)
            if df is not None and len(df):
                parts.append(df)
    if not parts:
        return None
    d = pd.concat(parts, ignore_index=True)
    d = d[np.isfinite(d["pmra"]) & np.isfinite(d["pmdec"])]
    if len(d) < 20:
        return None
    ra1, de1, ra0, de0 = map(np.radians, (d["ra"].values, d["dec"].values, ra, dec))
    sep = np.degrees(np.arccos(np.clip(np.sin(de1) * np.sin(de0) + np.cos(de1) * np.cos(de0) * np.cos(ra1 - ra0), -1, 1)))
    ap = sep < r_ap
    an = (sep >= r_in) & (sep < r_out)
    if ap.sum() < 10 or an.sum() < 30:
        return None
    ratio = (r_ap ** 2) / (r_out ** 2 - r_in ** 2)
    edges = np.arange(-30, 30.01, 0.5)
    H_ap, _, _ = np.histogram2d(d.loc[ap, "pmra"], d.loc[ap, "pmdec"], [edges, edges])
    H_an, _, _ = np.histogram2d(d.loc[an, "pmra"], d.loc[an, "pmdec"], [edges, edges])
    from scipy.ndimage import uniform_filter
    S_ap = uniform_filter(H_ap, 3, mode="constant") * 9
    S_an = uniform_filter(H_an, 3, mode="constant") * 9 * ratio
    sig = (S_ap - S_an) / np.sqrt(S_an + 1.0)
    i, j = np.unravel_index(np.argmax(sig), sig.shape)
    pm_ra = (edges[i] + edges[i + 1]) / 2
    pm_de = (edges[j] + edges[j + 1]) / 2
    inpk = ap.values if hasattr(ap, "values") else ap
    sel = inpk & (np.abs(d["pmra"].values - pm_ra) < 0.75) & (np.abs(d["pmdec"].values - pm_de) < 0.75)
    plx = float(np.nanmedian(d.loc[sel, "parallax"])) if sel.sum() else float("nan")
    return {"n_ap": int(ap.sum()), "n_ann": int(an.sum()),
            "excess_total": float(ap.sum() - an.sum() * ratio),
            "pm_peak_sig": float(sig[i, j]), "pm_peak_excess": float(S_ap[i, j] - S_an[i, j]),
            "pm_peak_ra": float(pm_ra), "pm_peak_dec": float(pm_de), "plx_peak_median": plx}


def stage_pm(out, g3, stop_at):
    import numpy as np
    import pandas as pd
    res_f = out / "pm_results.csv"
    done = pd.read_csv(res_f) if res_f.exists() else pd.DataFrame()
    done_keys = set(done["key"]) if len(done) else set()
    rng = np.random.default_rng(11)
    jobs = []
    cr = out / "cluster_recovery.csv"
    if cr.exists():
        c = pd.read_csv(cr)
        c = c[(c["frac_data"] >= 0.8) & (c["r50"] < 0.3)]
        cal = c.sample(min(800, len(c)), random_state=3)
        for i, r in cal.iterrows():
            jobs.append(("known", f"K{i}", r["ra"], r["dec"], max(r["r50"], 1 / 12), r.get("pmra"), r.get("pmdec"), r.get("z")))
        # controls: shifted positions of the same clusters (l + 3..8 deg)
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        for i, r in cal.head(500).iterrows():
            dl = rng.uniform(3, 8) * rng.choice([-1, 1])
            cc = SkyCoord(l=(r["l"] + dl) * u.deg, b=r["b"] * u.deg, frame="galactic").icrs
            jobs.append(("control", f"C{i}", cc.ra.deg, cc.dec.deg, max(r["r50"], 1 / 12), np.nan, np.nan, np.nan))
    bp = out / "blind_peaks.csv"
    if bp.exists():
        p = pd.read_csv(bp)
        p = p[(~p["matched"].astype(bool)) & (~p["in_MC"].astype(bool))].head(3000)
        for i, r in p.iterrows():
            jobs.append(("candidate", f"P{i}", r["ra"], r["dec"], max(r["scale"], 1 / 12) * 1.5, np.nan, np.nan, r["z"]))
    # interleave so an early stop still gives all three classes
    order = {"known": [], "control": [], "candidate": []}
    for j in jobs:
        order[j[0]].append(j)
    inter = []
    while any(order.values()):
        for k in ("known", "control", "candidate"):
            if order[k]:
                inter.append(order[k].pop(0))
    inter = [j for j in inter if j[1] not in done_keys]
    log(f"pm stage: {len(inter)} apertures to do ({len(done_keys)} already done); stop at {stop_at}")
    cache = PatchCache(g3)
    buf = []
    t0 = time.time()
    for k, (cls, key, ra, dec, rap, cpmra, cpmdec, z) in enumerate(inter):
        if dt.datetime.now() >= stop_at:
            log("pm stage: stop time reached")
            break
        try:
            s = pm_score(cache, float(ra), float(dec), min(float(rap), 0.5))
        except Exception as e:
            s = None
            log("pm error", key, repr(e))
        rec = {"key": key, "class": cls, "ra": ra, "dec": dec, "r_ap": rap, "z": z, "cat_pmra": cpmra, "cat_pmdec": cpmdec}
        if s:
            rec.update(s)
        buf.append(rec)
        if len(buf) >= 25:
            pd.concat([done, pd.DataFrame(buf)], ignore_index=True).to_csv(res_f, index=False)
            done = pd.read_csv(res_f); buf = []
            el = time.time() - t0
            log(f"pm {k+1}/{len(inter)} ({el/(k+1):.1f} s each)")
    if buf:
        pd.concat([done, pd.DataFrame(buf)], ignore_index=True).to_csv(res_f, index=False)


def summarise_pm(out):
    import numpy as np
    import pandas as pd
    f = out / "pm_results.csv"
    if not f.exists():
        return None
    d = pd.read_csv(f)
    d = d[d["pm_peak_sig"].notna()]
    res = {}
    for cls, g in d.groupby("class"):
        res[cls] = {"n": int(len(g)), "median_pm_peak_sig": float(g["pm_peak_sig"].median()),
                    "frac_sig_gt5": float((g["pm_peak_sig"] > 5).mean())}
    k = d[(d["class"] == "known") & d["cat_pmra"].notna()]
    if len(k):
        dpm = np.hypot(k["pm_peak_ra"] - k["cat_pmra"], k["pm_peak_dec"] - k["cat_pmdec"])
        res["known_pm_match_frac_lt1masyr"] = float((dpm < 1.0).mean())
        res["known_pm_match_frac_lt1masyr_sig_gt5"] = float((dpm[k["pm_peak_sig"] > 5] < 1.0).mean()) if (k["pm_peak_sig"] > 5).any() else None
    ctl = d[d["class"] == "control"]["pm_peak_sig"]
    if len(ctl):
        thr = float(np.quantile(ctl, 0.99))
        res["control_q99_sig"] = thr
        cand = d[d["class"] == "candidate"]
        res["candidates_above_control_q99"] = int((cand["pm_peak_sig"] > thr).sum())
        cand[cand["pm_peak_sig"] > thr].sort_values("pm_peak_sig", ascending=False).to_csv(out / "candidates_pm_confirmed.csv", index=False)
    json.dump(res, open(out / "pm_summary.json", "w"), indent=2)
    return res


# --------------------------------------------------------------------------- 6 report
def stage_report(out, started):
    lines = [f"# BlurDiag overnight run — {dt.datetime.now():%Y-%m-%d %H:%M}", f"started {started:%Y-%m-%d %H:%M}", ""]
    for name in ["dust_results.json", "cluster_results.json", "pm_summary.json"]:
        f = out / name
        if f.exists():
            lines += [f"## {name}", "```json", open(f).read()[:20000], "```", ""]
    open(out / "summary.md", "w").write("\n".join(lines))
    log("summary.md written")


# --------------------------------------------------------------------------- main
def main():
    global LOG_FH
    ap = argparse.ArgumentParser()
    ap.add_argument("--g3", default=r"D:\Gaia_Hsm\G3_36")
    ap.add_argument("--out", default=str(HERE / "out"))
    ap.add_argument("--stop-at", default="07:30", help="local HH:MM to stop the pm stage (next occurrence)")
    ap.add_argument("--workers", type=int, default=8)
    ap.add_argument("--use-checkpoint", action="store_true")
    ap.add_argument("--stages", default="env,fetch,recount,dust,clusters,pm,report")
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    g3 = Path(a.g3)
    LOG_FH = open(out / "run.log", "a", encoding="utf-8")
    started = dt.datetime.now()
    hh, mm = map(int, a.stop_at.split(":"))
    stop = started.replace(hour=hh, minute=mm, second=0, microsecond=0)
    if stop <= started:
        stop += dt.timedelta(days=1)
    stages = a.stages.split(",")
    log(f"=== BlurDiag start; g3={g3}; out={out}; stages={stages}; pm stop {stop}")
    for st in stages:
        t = time.time()
        try:
            if st == "env":
                stage_env()
            elif st == "fetch":
                stage_fetch(out)
            elif st == "recount":
                if a.use_checkpoint:
                    counts_from_checkpoint(out, g3)
                else:
                    stage_recount(out, g3, a.workers)
            elif st == "dust":
                stage_dust(out)
            elif st == "clusters":
                stage_clusters(out)
            elif st == "pm":
                stage_pm(out, g3, stop)
                summarise_pm(out)
            elif st == "report":
                stage_report(out, started)
        except Exception as e:
            import traceback
            log(f"STAGE {st} FAILED: {e!r}\n{traceback.format_exc()}")
        log(f"stage {st} finished in {(time.time()-t)/60:.1f} min")
    log("=== BlurDiag end")


if __name__ == "__main__":
    main()
