"""
PMBlur-Now / pm_blur_run.py
===========================
Proper-motion-sliced blurred star counts on the G3_36 Gaia DR3 grid (10'x10' patches),
to recover sparse star clusters that plain star counts miss (BlurDiag result: counts alone
find 65% of rich clusters but only 2-8% of sparse ones).

Idea: a sparse cluster is invisible in total counts but stands out once only stars with the
cluster's proper motion and parallax are counted.  We count stars per patch in a grid of
proper-motion bins, separately in three parallax slices, and run the same multi-scale
blur / difference-of-Gaussians detection on every proper-motion bin.

Stages (resumable; everything under  <this folder>\\out):
  pass1   read every patch once (G3_36, read-only):
            - total star count per patch               -> counts_full.npy
            - counts in 4 G-magnitude bins              -> mag_counts.npy (for the dust-distance test)
            - for G < 19: counts in 32x32 proper-motion bins, 3 parallax slices -> cube\\Xnnn.npy
          Runs while G3_FillSouth-Now is still downloading: cells finished by the download
          later are re-read automatically.  Waits for the download to finish (or to stall
          for 3 h) before going on.
  pass2   detection: for every slice and pm bin, pm-smoothed (3x3 bins) count map, blurred at
          two scales; z = Poisson significance of (small - background(5x)); per-pixel maximum
          over pm bins kept with the winning pm.  Same z for total counts (counts-only baseline).
  eval    Hunt & Reffert (2023) clusters: detection with pm-slicing vs counts-only, both with the
          same z and the same control positions (same b, l shifted 2-10 deg, cluster's pm);
          blind pm peaks matched against the catalogue.
  report  REPORT.md + figures.

Run:   python pm_blur_run.py            (or double-click run_pmblur.bat)
       python pm_blur_run.py --no-wait  (do not wait for the download)
"""
import argparse
import datetime as dt
import json
import math
import os
import sys
import time
from pathlib import Path

HERE = Path(__file__).resolve().parent
NROW, NCOL = 1080, 2160          # dec rows from -90, RA cols from 0; 6 per degree
STEP = 1.0 / 6.0
GMAX_PM = 19.0                   # stars used for the pm cube (better astrometry)
MAG_EDGES = [-99, 17.0, 18.5, 19.5, 99]
NB = 32                          # pm bins per axis
# name, parallax range (mas), pm half-range (mas/yr), detection scales (sigma, deg)
SLICES = [("far", 0.10, 0.33, 8.0, [1 / 6, 1 / 3]),
          ("mid", 0.33, 1.00, 12.0, [1 / 6, 1 / 3]),
          ("near", 1.00, 1e9, 24.0, [1 / 3, 2 / 3])]
BG_FACTOR = 5.0
MIN_EXCESS = 6.0                 # stars above background inside the kernel for a valid z

LOG_FH = None


def log(*a):
    s = dt.datetime.now().strftime("%m-%d %H:%M:%S ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    if LOG_FH:
        LOG_FH.write(s + "\n"); LOG_FH.flush()


def bw(si):
    return 2 * SLICES[si][3] / NB


def bin_centre(si, k):
    h = SLICES[si][3]
    return -h + (k + 0.5) * bw(si)


# =========================================================================== pass 1
def read_patch(p):
    import numpy as np
    import pandas as pd
    try:
        d = pd.read_csv(p, usecols=["pmra", "pmdec", "parallax", "phot_g_mean_mag"],
                        dtype="float32", engine="c")
    except FileNotFoundError:
        return None
    except Exception:
        try:
            d = pd.read_csv(p, dtype="float32", engine="c", on_bad_lines="skip")
            d = d.reindex(columns=["pmra", "pmdec", "parallax", "phot_g_mean_mag"])
        except Exception:
            return None
    return d


def column_worker(args):
    """Process RA column X (all Y, or only the cells in ys). Writes cube\\Xnnn.npy (+ small arrays)."""
    import numpy as np
    g3, outdir, X, ys = args
    g3 = Path(g3); outdir = Path(outdir)
    f_cube = outdir / "cube" / f"X{X:03d}.npy"
    f_aux = outdir / "cube" / f"X{X:03d}_aux.npz"
    if ys is None or not f_cube.exists():
        cube = np.zeros((len(SLICES), NB * NB, NROW, 6), np.uint16)
        cnt = np.full((NROW, 6), -1, np.int32)
        mag = np.zeros((len(MAG_EDGES) - 1, NROW, 6), np.int32)
        ylist = range(180)
    else:
        cube = np.load(f_cube)
        with np.load(f_aux) as a:            # close the file: Windows cannot replace an open file
            cnt = a["cnt"].copy(); mag = a["mag"].copy()
        ylist = sorted(ys)
    nstars = 0
    for Y in ylist:
        d0 = g3 / f"X{X:03d}" / f"Y{Y:03d}"
        for sx in range(6):
            for sy in range(6):
                r = Y * 6 + sy
                cube[:, :, r, sx] = 0; mag[:, r, sx] = 0; cnt[r, sx] = -1
                if not d0.exists():
                    continue
                d = read_patch(d0 / f"{sx}_{sy}.csv")
                if d is None:
                    continue
                cnt[r, sx] = len(d)
                nstars += len(d)
                if not len(d):
                    continue
                g = d["phot_g_mean_mag"].to_numpy()
                mag[:, r, sx] = np.histogram(np.nan_to_num(g, nan=99.0), MAG_EDGES)[0]
                ok = (g < GMAX_PM)
                pmra = d["pmra"].to_numpy(); pmde = d["pmdec"].to_numpy(); plx = d["parallax"].to_numpy()
                ok &= np.isfinite(pmra) & np.isfinite(pmde) & np.isfinite(plx)
                for si, (_, p0, p1, h, _) in enumerate(SLICES):
                    s = ok & (plx >= p0) & (plx < p1)
                    if not s.any():
                        continue
                    i = np.floor((pmra[s] + h) / (2 * h) * NB).astype(np.int64)
                    j = np.floor((pmde[s] + h) / (2 * h) * NB).astype(np.int64)
                    k = (i >= 0) & (i < NB) & (j >= 0) & (j < NB)
                    if k.any():
                        hb = np.bincount(i[k] * NB + j[k], minlength=NB * NB)
                        cube[si, :, r, sx] = np.minimum(hb, 65535).astype(np.uint16)
    tmp = f_cube.with_name(f_cube.stem + "_tmp.npy")
    np.save(tmp, cube); safe_replace(tmp, f_cube)
    tmpa = f_aux.with_name(f_aux.stem + "_tmp.npz")
    np.savez(tmpa, cnt=cnt, mag=mag); safe_replace(tmpa, f_aux)
    return X, nstars, (0 if ys is None else len(ylist))


def safe_replace(src, dst, tries=30):
    """os.replace with retries: on Windows an antivirus scan or indexer can hold a file briefly."""
    for k in range(tries):
        try:
            os.replace(src, dst)
            return
        except PermissionError:
            if k == tries - 1:
                raise
            time.sleep(2 + k)


def fill_status(fill_dir):
    """Return (cells_by_X: dict X->set(Y) of fill cells, done: set, finished: bool, log_age_h)."""
    import csv
    fill_dir = Path(fill_dir)
    cells = {}
    fc = fill_dir / "fill_cells.csv"
    if fc.exists():
        with open(fc) as f:
            for r in csv.DictReader(f):
                cells.setdefault(int(r["X"]), set()).add(int(r["Y"]))
    done = set()
    df = fill_dir / "state" / "done_cells.txt"
    if df.exists():
        for ln in open(df):
            if ln.strip():
                x, y = ln.split(","); done.add((int(x), int(y)))
    redo = fill_dir / "state" / "redo_cells.txt"      # not yet applied by the downloader
    if redo.exists():
        for ln in open(redo):
            if ln.strip() and not ln.startswith("#"):
                x, y = ln.split(","); done.discard((int(x), int(y)))
    lg = fill_dir / "fill_south.log"
    finished, age = False, 0.0
    if lg.exists():
        age = (time.time() - lg.stat().st_mtime) / 3600
        with open(lg, "rb") as f:
            f.seek(max(0, lg.stat().st_size - 4000))
            tail = f.read().decode("utf-8", "ignore")
        finished = "=== finished: 0 cells left" in tail
    total = sum(len(v) for v in cells.values())
    if total and len({(x, y) for x, ys in cells.items() for y in ys} - done) == 0:
        finished = True
    return cells, done, finished, age


def stage_pass1(out, g3, fill_dir, workers, wait, reopen=False, stall_h=3.0):
    from concurrent.futures import ProcessPoolExecutor
    import numpy as np
    (out / "cube").mkdir(parents=True, exist_ok=True)
    st_f = out / "pass1_state.json"
    st = json.load(open(st_f)) if st_f.exists() else {"cols": {}}
    # st["cols"][X] = list of fill cells (Y) that were already complete when X was read

    def save():
        json.dump(st, open(st_f, "w"))

    if reopen and st.get("final"):
        # a new download round (another fill folder): re-read only the cells it finishes
        st["final"] = False
        for k in st["cols"]:
            st["cols"][k] = []
        st["reopened_for"] = str(fill_dir)
        save()
        log(f"pass1: reopened for the download in {fill_dir}")
    if st.get("final"):
        log("pass1: already final")
        return
    while True:
        cells, done, finished, age = fill_status(fill_dir)
        jobs = []
        for X in range(360):
            fcells = cells.get(X, set())
            complete_now = {y for y in fcells if (X, y) in done}
            key = str(X)
            if key not in st["cols"] or not (out / "cube" / f"X{X:03d}.npy").exists():
                jobs.append((str(g3), str(out), X, None, sorted(complete_now)))
            else:
                new = complete_now - set(st["cols"][key])
                if new:
                    jobs.append((str(g3), str(out), X, sorted(new), sorted(complete_now)))
        if jobs:
            nfull = sum(1 for j in jobs if j[3] is None)
            log(f"pass1: {len(jobs)} column jobs ({nfull} full reads, {len(jobs) - nfull} cell updates); "
                f"download finished={finished}")
            t0 = time.time(); k = 0; tot = 0
            with ProcessPoolExecutor(workers) as ex:
                futs = {ex.submit(column_worker, j[:4]): j for j in jobs}
                from concurrent.futures import as_completed
                for fu in as_completed(futs):
                    j = futs[fu]
                    X, n, nup = fu.result()
                    st["cols"][str(X)] = j[4]
                    k += 1; tot += n
                    if k % 10 == 0 or k == len(jobs):
                        save()
                        el = time.time() - t0
                        log(f"  pass1 {k}/{len(jobs)} cols, {tot:,} stars read, "
                            f"{el / 60:.1f} min, ETA {el / k * (len(jobs) - k) / 60:.0f} min")
            save()
            continue                      # re-check: the download may have finished more cells meanwhile
        if finished or not wait:
            break
        if age > stall_h:
            log(f"pass1: download log not updated for {age:.1f} h - assuming it stopped; continuing with current data")
            st["download_incomplete"] = True
            break
        log("pass1: waiting for the download (checking every 20 min)")
        time.sleep(1200)
    # assemble small full-sky arrays
    cnt = np.full((NROW, NCOL), -1, np.int32)
    mag = np.zeros((len(MAG_EDGES) - 1, NROW, NCOL), np.int32)
    for X in range(360):
        f = out / "cube" / f"X{X:03d}_aux.npz"
        if f.exists():
            with np.load(f) as a:
                cnt[:, X * 6:(X + 1) * 6] = a["cnt"]; mag[:, :, X * 6:(X + 1) * 6] = a["mag"]
    np.save(out / "counts_full.npy", cnt)
    np.save(out / "mag_counts.npy", mag)
    st["final"] = True
    st["stars_total"] = int(cnt[cnt > 0].sum())
    st["patches_with_stars"] = int((cnt > 0).sum())
    save()
    log(f"pass1 final: {st['stars_total']:,} stars in {st['patches_with_stars']:,} patches")


# =========================================================================== pass 2
class Smoother:
    """Gaussian-weighted mean of per-patch values over valid patches; kernel sigma in degrees on
    the sky (RA width scaled by 1/cos dec, RA wraps).  Weights smoothed once per scale."""

    def __init__(self, valid, s_deg):
        import numpy as np
        from scipy.ndimage import gaussian_filter1d
        self.s_pix = s_deg * 6.0
        dec = -90.0 + (np.arange(NROW) + 0.5) * STEP
        self.sr = np.array([self.s_pix / max(math.cos(math.radians(x)), 0.02) for x in dec])
        self.flat = self.sr > NCOL / 3
        w = valid.astype(np.float32)
        self.ws = self._smooth(w)
        self.ok = self.ws > 0.05
        # effective number of patches in the kernel (1 / sum of squared normalised weights)
        sx = np.minimum(self.sr, NCOL / (2 * math.sqrt(math.pi)))
        self.neff = (4 * math.pi * sx * self.s_pix)[:, None] * np.maximum(self.ws, 1e-3)

    def _smooth(self, v):
        import numpy as np
        from scipy.ndimage import gaussian_filter1d
        vr = np.empty_like(v)
        for r in range(NROW):
            if self.flat[r]:
                vr[r] = v[r].mean()
            else:
                vr[r] = gaussian_filter1d(v[r], self.sr[r], mode="wrap", truncate=3.0)
        return gaussian_filter1d(vr, self.s_pix, axis=0, mode="nearest", truncate=3.0)

    def mean(self, v):
        import numpy as np
        out = self._smooth(v)
        with np.errstate(invalid="ignore", divide="ignore"):
            out = np.where(self.ok, out / self.ws, np.nan)
        return out.astype(np.float32)


NOISE = {"mode": "poisson", "gid": None, "ng": 0}


def normz(z, valid):
    """Empirical noise: within each sky group (1 deg in b x 30 deg in l), subtract the 3-sigma-clipped
    mean of z and divide by its clipped standard deviation."""
    import numpy as np
    g = NOISE["gid"]; ng = NOISE["ng"]
    ok = valid & np.isfinite(z)
    gg = g[ok]; zz = z[ok].astype(np.float64)
    keep = np.ones(len(zz), bool)
    for _ in range(3):
        n = np.bincount(gg[keep], minlength=ng).astype(np.float64)
        s1 = np.bincount(gg[keep], zz[keep], minlength=ng)
        s2 = np.bincount(gg[keep], zz[keep] ** 2, minlength=ng)
        with np.errstate(invalid="ignore", divide="ignore"):
            mu = s1 / n; sd = np.sqrt(np.maximum(s2 / n - mu ** 2, 0))
        small = n < 50
        if small.any():
            mu[small] = np.median(zz); sd[small] = np.std(zz)
        sd = np.maximum(sd, 1.0)      # never below Poisson: empirical noise may only widen the scatter
        keep = np.abs(zz - mu[gg]) < 3 * sd[gg]
    out = np.full(z.shape, np.nan, np.float32)
    out[ok] = ((zz - mu[gg]) / sd[gg]).astype(np.float32)
    return out


def zmap(S, sm_small, sm_bg, valid):
    """Significance of small-scale mean over background mean (per-patch counts S): Poisson z, or
    (NOISE mode 'empirical') Poisson z re-normalised by its own scatter in each sky group."""
    import numpy as np
    v = np.where(valid, S, 0).astype(np.float32)
    a = sm_small.mean(v)
    b = sm_bg.mean(v)
    n = sm_small.neff
    lam = np.maximum(b, 0.5 / n)
    exc = (a - b) * n
    z = (a - b) / np.sqrt(lam / n)
    if NOISE["mode"] == "empirical":
        z = normz(z, valid)
    z[(exc < MIN_EXCESS) | ~valid] = np.nan
    return z.astype(np.float32), exc.astype(np.float32)


def setup_noise(out, mode):
    """Groups for the empirical noise (saved in out\\groups.npy so workers can load them)."""
    import numpy as np
    NOISE["mode"] = mode
    if mode != "empirical":
        return
    f = out / "groups.npy"
    if not f.exists():
        from astropy.coordinates import SkyCoord
        import astropy.units as u
        ra = (np.arange(NCOL) + 0.5) * STEP; dec = -90 + (np.arange(NROW) + 0.5) * STEP
        RA, DE = np.meshgrid(ra, dec)
        c = SkyCoord(ra=RA.ravel() * u.deg, dec=DE.ravel() * u.deg).galactic
        bi = np.clip(np.floor(c.b.deg + 90).astype(int), 0, 179)
        li = (np.floor(c.l.deg / 30).astype(int)) % 12
        np.save(f, (bi * 12 + li).reshape(NROW, NCOL).astype(np.int32))
    NOISE["gid"] = np.load(f); NOISE["ng"] = 180 * 12


def p2_worker(args):
    """One pm row (32 bins) of one slice; writes p2\\s{si}_i{i}.npz with per-scale max z, bin, excess."""
    import numpy as np
    out, si, i, src, mode = args
    out = Path(out); src = Path(src)
    f_res = out / "p2" / f"s{si}_i{i:02d}.npz"
    if f_res.exists():
        return si, i, "cached"
    setup_noise(out, mode)
    cnt = np.load(src / "counts_full.npy")
    valid = cnt > 0
    lo, hi = max(0, i - 1), min(NB - 1, i + 1)
    b0, b1 = lo * NB, (hi + 1) * NB
    big = np.zeros((b1 - b0, NROW, NCOL), np.float32)
    for X in range(360):
        f = src / "cube" / f"X{X:03d}.npy"
        if f.exists():
            a = np.load(f, mmap_mode="r")
            big[:, :, X * 6:(X + 1) * 6] = a[si, b0:b1]
    scales = SLICES[si][4]
    sms = [(Smoother(valid, s), Smoother(valid, BG_FACTOR * s)) for s in scales]
    zmax = [np.full((NROW, NCOL), -np.inf, np.float32) for _ in scales]
    arg = [np.full((NROW, NCOL), -1, np.int16) for _ in scales]
    exm = [np.zeros((NROW, NCOL), np.float16) for _ in scales]
    nused = 0
    for j in range(NB):
        S = np.zeros((NROW, NCOL), np.float32)
        for ii in range(lo, hi + 1):
            for jj in range(max(0, j - 1), min(NB - 1, j + 1) + 1):
                S += big[(ii - lo) * NB + jj]
        if S.sum() < 300:
            continue
        nused += 1
        for k, (a_, b_) in enumerate(sms):
            z, exc = zmap(S, a_, b_, valid)
            z = np.nan_to_num(z, nan=-np.inf)
            better = z > zmax[k]
            zmax[k][better] = z[better]
            arg[k][better] = i * NB + j
            exm[k][better] = exc[better].astype(np.float16)
    tmp = f_res.with_name(f_res.stem + "_tmp.npz")
    np.savez(tmp, **{f"z{k}": zmax[k] for k in range(len(scales))},
             **{f"a{k}": arg[k] for k in range(len(scales))},
             **{f"e{k}": exm[k] for k in range(len(scales))})
    safe_replace(tmp, f_res)
    return si, i, f"{nused} bins"


def counts_z(out, src):
    import numpy as np
    f = out / "z_counts.npz"
    if f.exists():
        return
    cnt = np.load(src / "counts_full.npy")
    valid = cnt > 0
    res = {}
    for s in sorted({s for sl in SLICES for s in sl[4]}):
        z, exc = zmap(np.where(valid, cnt, 0).astype(np.float32), Smoother(valid, s), Smoother(valid, BG_FACTOR * s), valid)
        res[f"s{s:.3f}"] = z
        log(f"counts-only z map sigma {s * 60:.0f}': z>5 patches {int(np.nansum(z > 5)):,}")
    np.savez(f, **res)


def stage_pass2(out, workers, src, mode):
    from concurrent.futures import ProcessPoolExecutor, as_completed
    import numpy as np
    (out / "p2").mkdir(exist_ok=True)
    setup_noise(out, mode)
    counts_z(out, src)
    final = out / "pm_zmax.npz"
    if final.exists():
        log("pass2: already done")
        return
    jobs = [(str(out), si, i, str(src), mode) for si in range(len(SLICES)) for i in range(NB)]
    t0 = time.time(); k = 0
    with ProcessPoolExecutor(workers) as ex:
        futs = [ex.submit(p2_worker, j) for j in jobs]
        for fu in as_completed(futs):
            si, i, msg = fu.result(); k += 1
            el = time.time() - t0
            log(f"  pass2 slice {SLICES[si][0]} pm-row {i}: {msg} | {k}/{len(jobs)} ETA {el / k * (len(jobs) - k) / 60:.0f} min")
    res = {}
    for si, sl in enumerate(SLICES):
        for k_, s in enumerate(sl[4]):
            zm = np.full((NROW, NCOL), -np.inf, np.float32); am = np.full((NROW, NCOL), -1, np.int16)
            em = np.zeros((NROW, NCOL), np.float16)
            for i in range(NB):
                with np.load(out / "p2" / f"s{si}_i{i:02d}.npz") as a:
                    z = a[f"z{k_}"]; better = z > zm
                    zm[better] = z[better]; am[better] = a[f"a{k_}"][better]; em[better] = a[f"e{k_}"][better]
            res[f"z_{sl[0]}_{k_}"] = zm; res[f"a_{sl[0]}_{k_}"] = am; res[f"e_{sl[0]}_{k_}"] = em
    np.savez(final, **res)
    log("pass2: combined maps written (pm_zmax.npz)")


# =========================================================================== eval
def ang_patch_list(ra, dec, rad):
    import numpy as np
    r0 = int(np.clip(np.floor((dec + 90) * 6), 0, NROW - 1)); c0 = int(np.floor((ra % 360) * 6)) % NCOL
    dr = int(math.ceil(rad * 6)) + 1
    cosd = max(math.cos(math.radians(dec)), 0.05)
    dc = min(int(math.ceil(rad * 6 / cosd)) + 1, NCOL // 2)
    rr, cc = np.meshgrid(np.arange(max(0, r0 - dr), min(NROW, r0 + dr + 1)), np.arange(c0 - dc, c0 + dc + 1), indexing="ij")
    rr = rr.ravel(); cc = cc.ravel() % NCOL
    pra = np.radians((cc + 0.5) * STEP); pde = np.radians(-90 + (rr + 0.5) * STEP)
    r1, d1 = math.radians(ra), math.radians(dec)
    sep = np.degrees(np.arccos(np.clip(np.sin(pde) * math.sin(d1) + np.cos(pde) * math.cos(d1) * np.cos(pra - r1), -1, 1)))
    k = sep <= rad
    return rr[k], cc[k]


def slice_of(plx):
    import numpy as np
    if not np.isfinite(plx) or plx < SLICES[1][1]:
        return 0
    return 1 if plx < SLICES[2][1] else 2


def stage_eval(out, blurdiag_out, src):
    import numpy as np
    import pandas as pd
    res_f = out / "eval_results.json"
    if res_f.exists():
        log("eval: already done")
        return
    sys.path.insert(0, str(Path(blurdiag_out).parent))
    import blur_diag_run as bd
    cl = bd.load_clusters(Path(blurdiag_out))
    cnt = np.load(src / "counts_full.npy")
    valid = cnt > 0
    pm = np.load(out / "pm_zmax.npz")
    zc = np.load(out / "z_counts.npz")
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    cl = cl.dropna(subset=["pmra", "pmdec"]).reset_index(drop=True)
    g = SkyCoord(ra=cl["ra"].values * u.deg, dec=cl["dec"].values * u.deg).galactic
    cl["l"] = g.l.deg; cl["b"] = g.b.deg
    rng = np.random.default_rng(17)

    def measure(ra, dec, si, rad, pmra, pmde):
        rr, cc = ang_patch_list(ra, dec, rad)
        if len(rr) == 0:
            return np.nan, np.nan, 0.0
        fd = float(valid[rr, cc].mean())
        sl = SLICES[si]
        tol = max(1.5 * bw(si), 0.5)
        k_ = int(np.argmin([abs(math.log(max(rad / 1.5, 1 / 12)) - math.log(s)) for s in sl[4]]))
        z = pm[f"z_{sl[0]}_{k_}"][rr, cc]; a = pm[f"a_{sl[0]}_{k_}"][rr, cc].astype(int)
        h = sl[3]
        pi_ = -h + (a // NB + 0.5) * bw(si); pj_ = -h + (a % NB + 0.5) * bw(si)
        okpm = (a >= 0) & (np.abs(pi_ - pmra) <= tol) & (np.abs(pj_ - pmde) <= tol) & np.isfinite(z)
        zpm = float(z[okpm].max()) if okpm.any() else -np.inf
        s = sl[4][k_]
        zz = zc[f"s{s:.3f}"][rr, cc]
        zcnt = float(np.nanmax(zz)) if np.isfinite(zz).any() else -np.inf
        return zpm, zcnt, fd

    recs = []
    for idx, r in cl.iterrows():
        si = slice_of(r["plx"])
        h = SLICES[si][3]
        if abs(r["pmra"]) > h or abs(r["pmdec"]) > h:
            continue
        rad = min(max(float(r["r50"]), 1 / 6), 0.6)
        zp, zcn, fd = measure(r["ra"], r["dec"], si, rad, r["pmra"], r["pmdec"])
        ctl = []
        for _ in range(3):
            dl = rng.uniform(2, 10) * rng.choice([-1, 1])
            c = SkyCoord(l=(r["l"] + dl) * u.deg, b=r["b"] * u.deg, frame="galactic").icrs
            ctl.append(measure(c.ra.deg, c.dec.deg, si, rad, r["pmra"], r["pmdec"]))
        recs.append({"idx": idx, "name": r["name"], "ra": r["ra"], "dec": r["dec"], "l": r["l"], "b": r["b"],
                     "n": r["n"], "dist": r["dist"], "plx": r["plx"], "r50": r["r50"], "slice": SLICES[si][0],
                     "z_pm": zp, "z_counts": zcn, "frac_data": fd,
                     **{f"zc_pm{k}": ctl[k][0] for k in range(3)}, **{f"zc_cnt{k}": ctl[k][1] for k in range(3)},
                     **{f"fdc{k}": ctl[k][2] for k in range(3)}})
        if len(recs) % 1000 == 0:
            log(f"  eval {len(recs)} clusters measured")
    d = pd.DataFrame(recs)
    d.to_csv(out / "cluster_eval.csv", index=False)
    ok = d[d["frac_data"] >= 0.8].copy()
    cpm = np.concatenate([ok[f"zc_pm{k}"].values[ok[f"fdc{k}"].values >= 0.8] for k in range(3)])
    ccn = np.concatenate([ok[f"zc_cnt{k}"].values[ok[f"fdc{k}"].values >= 0.8] for k in range(3)])
    cpm = np.where(np.isfinite(cpm), cpm, -1e9); ccn = np.where(np.isfinite(ccn), ccn, -1e9)
    zp = np.where(np.isfinite(ok["z_pm"]), ok["z_pm"], -1e9); zn = np.where(np.isfinite(ok["z_counts"]), ok["z_counts"], -1e9)

    def auc(a, b):
        from scipy.stats import mannwhitneyu
        return float(mannwhitneyu(a, b).statistic / (len(a) * len(b)))

    results = {"n_clusters_evaluated": int(len(ok)), "n_controls": int(len(cpm)),
               "AUC_pm": auc(zp, cpm), "AUC_counts": auc(zn, ccn), "at_fpr": {}}
    for fpr in [0.01, 0.05]:
        tp = float(np.quantile(cpm, 1 - fpr)); tn = float(np.quantile(ccn, 1 - fpr))
        ok[f"det_pm_{fpr}"] = zp > tp; ok[f"det_cnt_{fpr}"] = zn > tn
        rowd = {"thr_pm": tp, "thr_counts": tn, "TPR_pm": float((zp > tp).mean()), "TPR_counts": float((zn > tn).mean()),
                "TPR_either": float(((zp > tp) | (zn > tn)).mean())}
        for col, edges in [("n", [0, 50, 100, 300, 1000, 1e9]), ("dist", [0, 500, 1000, 2000, 4000, 1e6])]:
            okk = ok[ok[col].notna()]
            bins = pd.cut(okk[col], edges)
            rowd[f"by_{col}"] = {str(k): [float(v[f"det_pm_{fpr}"].mean()), float(v[f"det_cnt_{fpr}"].mean()), int(len(v))]
                                 for k, v in okk.groupby(bins, observed=True)}
        rowd["by_slice"] = {k: [float(v[f"det_pm_{fpr}"].mean()), float(v[f"det_cnt_{fpr}"].mean()), int(len(v))]
                            for k, v in ok.groupby("slice")}
        results["at_fpr"][str(fpr)] = rowd
    log("eval:", json.dumps({k: results[k] for k in ["AUC_pm", "AUC_counts"]}),
        "TPR@1%:", results["at_fpr"]["0.01"]["TPR_pm"], "vs", results["at_fpr"]["0.01"]["TPR_counts"])

    # ---------------- blind pm peaks
    from scipy.ndimage import maximum_filter, minimum_filter
    thr_blind = max(8.0, float(np.quantile(cpm, 0.999)))
    full = minimum_filter(valid.astype(np.uint8), size=5, mode=("nearest", "wrap")) > 0
    peaks = []
    for si, sl in enumerate(SLICES):
        for k_, s in enumerate(sl[4]):
            z = np.nan_to_num(pm[f"z_{sl[0]}_{k_}"], nan=-99, neginf=-99, posinf=-99)
            a = pm[f"a_{sl[0]}_{k_}"].astype(int); e = pm[f"e_{sl[0]}_{k_}"].astype(np.float32)
            size = max(3, int(2 * s * 6) + 1)
            mx = maximum_filter(z, size=size, mode=("nearest", "wrap"))
            sel = (z == mx) & (z > thr_blind) & full & (e >= 10)
            for r, c in zip(*np.nonzero(sel)):
                peaks.append({"slice": sl[0], "scale_deg": s, "z": float(z[r, c]), "excess": float(e[r, c]),
                              "ra": (c + 0.5) * STEP, "dec": -90 + (r + 0.5) * STEP,
                              "pmra": bin_centre(si, a[r, c] // NB), "pmdec": bin_centre(si, a[r, c] % NB),
                              "tol": max(1.5 * bw(si), 0.5)})
    pk = pd.DataFrame(peaks)
    if len(pk):
        pk = pk.sort_values("z", ascending=False).reset_index(drop=True)
        cp = SkyCoord(ra=pk["ra"].values * u.deg, dec=pk["dec"].values * u.deg)
        i1, i2, _, _ = cp.search_around_sky(cp, 0.25 * u.deg)
        taken = np.zeros(len(pk), bool); keep = []
        nbr = {}
        for x, y in zip(i1, i2):
            nbr.setdefault(x, []).append(y)
        for i in range(len(pk)):
            if taken[i]:
                continue
            keep.append(i)
            for y in nbr.get(i, []):
                if abs(pk.at[y, "pmra"] - pk.at[i, "pmra"]) <= pk.at[i, "tol"] and abs(pk.at[y, "pmdec"] - pk.at[i, "pmdec"]) <= pk.at[i, "tol"]:
                    taken[y] = True
        pk = pk.iloc[keep].reset_index(drop=True)
        cp = SkyCoord(ra=pk["ra"].values * u.deg, dec=pk["dec"].values * u.deg)
        gg = cp.galactic; pk["l"] = gg.l.deg; pk["b"] = gg.b.deg
        lmc = SkyCoord(ra=80.89 * u.deg, dec=-69.76 * u.deg); smc = SkyCoord(ra=13.19 * u.deg, dec=-72.83 * u.deg)
        pk["in_MC"] = (cp.separation(lmc).deg < 10) | (cp.separation(smc).deg < 6)
        call = bd.load_clusters(Path(blurdiag_out))
        cc = SkyCoord(ra=call["ra"].values * u.deg, dec=call["dec"].values * u.deg)
        ii, jj, sep, _ = cp.search_around_sky(cc, 1.5 * u.deg)    # ii: cluster idx, jj: peak idx
        pk["matched"] = False; pk["match_name"] = ""
        for ci, pj, sp in zip(ii, jj, sep.deg):
            c = call.iloc[ci]
            if sp < max(2 * c["r50"], 0.25) and np.isfinite(c["pmra"]) and \
                    abs(c["pmra"] - pk.at[pj, "pmra"]) <= pk.at[pj, "tol"] and abs(c["pmdec"] - pk.at[pj, "pmdec"]) <= pk.at[pj, "tol"]:
                pk.at[pj, "matched"] = True; pk.at[pj, "match_name"] = str(c["name"])
        # flag peaks on the edge between re-downloaded (G3_FillSouth) and original cells
        try:
            import csv as _csv
            fc = Path(r"D:\Gaia_Hsm\G3_Code\G3_FillSouth-Now\fill_cells.csv")
            F = np.zeros((360, 180), bool)
            for rr in _csv.DictReader(open(fc)):
                F[int(rr["X"]), int(rr["Y"])] = True
            Bd = np.zeros_like(F)
            for dx in (-1, 0, 1):
                for dy in (-1, 0, 1):
                    Bd |= np.roll(np.roll(F, dx, 0), dy, 1) != F
            xi = pk["ra"].astype(int).values % 360; yi = np.minimum((pk["dec"] + 90).astype(int).values, 179)
            pk["fill_boundary"] = Bd[xi, yi]
        except Exception as ex:
            log(f"fill-boundary flag skipped: {ex!r}"); pk["fill_boundary"] = False
        pk.to_csv(out / "pm_blind_peaks.csv", index=False)
        pk[~pk["matched"] & ~pk["in_MC"]].to_csv(out / "pm_unmatched_peaks.csv", index=False)
        pk[~pk["matched"] & ~pk["in_MC"] & ~pk["fill_boundary"]].to_csv(out / "pm_unmatched_clean.csv", index=False)
        results["blind"] = {"threshold_z": thr_blind, "n_peaks": int(len(pk)), "n_matched": int(pk["matched"].sum()),
                            "n_unmatched_outside_MC": int((~pk["matched"] & ~pk["in_MC"]).sum()),
                            "n_unmatched_clean": int((~pk["matched"] & ~pk["in_MC"] & ~pk["fill_boundary"]).sum()),
                            "by_slice": {k: [int(len(v)), int(v["matched"].sum())] for k, v in pk.groupby("slice")}}
        log("blind peaks:", json.dumps(results["blind"]))
    json.dump(results, open(res_f, "w"), indent=1)


# =========================================================================== report
def stage_report(out, src, mode="poisson"):
    import numpy as np
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    r = json.load(open(out / "eval_results.json"))
    st = json.load(open(src / "pass1_state.json"))
    a = r["at_fpr"]["0.01"]
    # figure: detection by richness, pm vs counts
    bn = a["by_n"]
    labs = list(bn.keys()); x = np.arange(len(labs))
    fig, ax = plt.subplots(1, 2, figsize=(11, 4))
    ax[0].bar(x - 0.2, [bn[k][1] for k in labs], 0.4, label="counts only", color="#9aa5b1")
    ax[0].bar(x + 0.2, [bn[k][0] for k in labs], 0.4, label="pm-sliced", color="#1f6fb4")
    ax[0].set_xticks(x); ax[0].set_xticklabels([f"{k}\nn={bn[k][2]}" for k in labs], fontsize=8)
    ax[0].set_xlabel("catalogued members N"); ax[0].set_ylabel("detected (control FPR 1%)")
    ax[0].legend(frameon=False); ax[0].set_title("a  Cluster recovery by richness")
    bd_ = a["by_dist"]; labs2 = list(bd_.keys()); x2 = np.arange(len(labs2))
    ax[1].bar(x2 - 0.2, [bd_[k][1] for k in labs2], 0.4, color="#9aa5b1")
    ax[1].bar(x2 + 0.2, [bd_[k][0] for k in labs2], 0.4, color="#1f6fb4")
    ax[1].set_xticks(x2); ax[1].set_xticklabels([f"{k}\nn={bd_[k][2]}" for k in labs2], fontsize=8)
    ax[1].set_xlabel("distance (pc)"); ax[1].set_title("b  Cluster recovery by distance")
    for a_ in ax:
        a_.spines[["top", "right"]].set_visible(False)
    fig.tight_layout(); fig.savefig(out / "fig_pm_recovery.png", dpi=200); plt.close(fig)
    # sky map of the mid slice
    pm = np.load(out / "pm_zmax.npz")
    fig, axs = plt.subplots(3, 1, figsize=(10, 12))
    for k, sl in enumerate(SLICES):
        z = np.clip(np.nan_to_num(pm[f"z_{sl[0]}_0"], neginf=0), 0, 15)
        axs[k].imshow(z, origin="lower", extent=[0, 360, -90, 90], cmap="magma", aspect="auto")
        axs[k].set_title(f"max pm-sliced z, parallax {sl[1]}-{sl[2] if sl[2] < 1e8 else 'inf'} mas, sigma {sl[4][0] * 60:.0f}'")
        axs[k].set_xlabel("RA (deg)"); axs[k].set_ylabel("Dec (deg)")
    fig.tight_layout(); fig.savefig(out / "fig_pm_skymaps.png", dpi=130); plt.close(fig)
    L = ["# PMBlur results" + (" (empirical noise per sky group, floored at Poisson)" if mode == "empirical" else ""), "",
         f"Stars read: {st.get('stars_total', 0):,} in {st.get('patches_with_stars', 0):,} patches."
         + (" Download had NOT finished when pass 1 ended." if st.get("download_incomplete") else ""), "",
         "## Cluster recovery: pm-sliced vs counts-only (same z, same controls)",
         f"- clusters evaluated: {r['n_clusters_evaluated']:,}; control positions: {r['n_controls']:,}",
         f"- AUC vs controls: pm-sliced {r['AUC_pm']:.3f}, counts-only {r['AUC_counts']:.3f}", ""]
    for fpr, v in r["at_fpr"].items():
        L.append(f"- control false-positive rate {float(fpr) * 100:.0f}%: detected pm-sliced {v['TPR_pm'] * 100:.1f}%, "
                 f"counts-only {v['TPR_counts'] * 100:.1f}%, either {v['TPR_either'] * 100:.1f}%")
    L += ["", "| members N | pm-sliced | counts-only | n |", "|---|---|---|---|"]
    for k, v in a["by_n"].items():
        L.append(f"| {k} | {v[0] * 100:.0f}% | {v[1] * 100:.0f}% | {v[2]} |")
    L += ["", "| distance pc | pm-sliced | counts-only | n |", "|---|---|---|---|"]
    for k, v in a["by_dist"].items():
        L.append(f"| {k} | {v[0] * 100:.0f}% | {v[1] * 100:.0f}% | {v[2]} |")
    L += ["", "| parallax slice | pm-sliced | counts-only | n |", "|---|---|---|---|"]
    for k, v in a["by_slice"].items():
        L.append(f"| {k} | {v[0] * 100:.0f}% | {v[1] * 100:.0f}% | {v[2]} |")
    if "blind" in r:
        b = r["blind"]
        L += ["", "## Blind pm peaks", f"- threshold z > {b['threshold_z']:.1f}; {b['n_peaks']} peaks, "
              f"{b['n_matched']} match a catalogued cluster (position and pm); "
              f"{b['n_unmatched_outside_MC']} unmatched outside the Magellanic Clouds -> pm_unmatched_peaks.csv; "
              f"{b.get('n_unmatched_clean', '?')} of them away from download-fill boundaries -> pm_unmatched_clean.csv"]
    L += ["", "![recovery](fig_pm_recovery.png)", "", "![sky](fig_pm_skymaps.png)", ""]
    open(out / "REPORT.md", "w", encoding="utf-8").write("\n".join(L))
    log("report written")


# =========================================================================== main
def main():
    global LOG_FH
    ap = argparse.ArgumentParser()
    ap.add_argument("--g3", default=r"D:\Gaia_Hsm\G3_36")
    ap.add_argument("--out", default=str(HERE / "out"))
    ap.add_argument("--fill-dir", default=r"D:\Gaia_Hsm\G3_Code\G3_FillSouth-Now")
    ap.add_argument("--blurdiag-out", default=r"D:\Gaia_Hsm\G3_Code\BlurDiag-Now\out")
    ap.add_argument("--workers", type=int, default=4)
    ap.add_argument("--workers2", type=int, default=3)
    ap.add_argument("--no-wait", action="store_true")
    ap.add_argument("--reopen", action="store_true", help="re-open a finished pass1 for a new download round (--fill-dir)")
    ap.add_argument("--stall-hours", type=float, default=3.0)
    ap.add_argument("--stages", default="pass1,pass2,eval,report")
    ap.add_argument("--src", default=None, help="folder holding cube\\, counts_full.npy, pass1_state.json (default: --out)")
    ap.add_argument("--noise", default="poisson", choices=["poisson", "empirical"])
    a = ap.parse_args()
    out = Path(a.out); out.mkdir(parents=True, exist_ok=True)
    src = Path(a.src) if a.src else out
    LOG_FH = open(out / "pm_blur.log", "a", encoding="utf-8")
    log(f"=== PMBlur start; g3={a.g3}; out={out}; src={src}; noise={a.noise}; stages={a.stages}")
    stages = a.stages.split(",")
    try:
        if "pass1" in stages:
            stage_pass1(out, Path(a.g3), Path(a.fill_dir), a.workers, not a.no_wait, a.reopen, a.stall_hours)
        if "pass2" in stages:
            stage_pass2(out, a.workers2, src, a.noise)
        if "eval" in stages:
            stage_eval(out, Path(a.blurdiag_out), src)
        if "report" in stages:
            stage_report(out, src, a.noise)
        log("=== PMBlur finished")
    except Exception:
        import traceback
        log("ERROR:\n" + traceback.format_exc())
        raise


if __name__ == "__main__":
    import numpy as np
    main()
