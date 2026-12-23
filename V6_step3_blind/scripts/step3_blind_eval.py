import json, math, time, tracemalloc, warnings, zlib
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, maximum_filter
from sklearn.cluster import HDBSCAN

warnings.filterwarnings("ignore")

OUT = Path(r"F:\PaperSubmissions2026\GaiaBlur\V6_step3_blind")
CACHE = OUT / "fields_cache"
HR23 = Path(r"D:\Gaia_Hsm\G3_Code\BlurDiag-Now\out_fullsky3\hunt_reffert_2023_clusters.csv")

# GaiaBlur slice definitions (exact v5)
SLICES = [
    ("far",  0.10, 0.33, 8.0,  [1/6, 1/3]),
    ("mid",  0.33, 1.00, 12.0, [1/6, 1/3]),
    ("near", 1.00, 1e9,  24.0, [1/3, 2/3]),
]
NB = 32
STEP = 1.0 / 6.0  # 10 arcmin
HALF_CUT = 2.5    # 5x5 deg cutout -> 30x30 patches
HALF_CORE = 1.0   # 2x2 deg core -> 4.0 sq deg
CORE_AREA = 4.0
NPIX = int(round(2 * HALF_CUT / STEP))  # 30

# Frozen tuned configurations from pilot_tuning_results.json (never modified on test)
FROZEN_GB  = {"name": "gb_exc4_bg3", "min_exc": 4.0, "bg_factor": 3.0, "z_floor": 2.0}
V5_GB      = {"name": "gb_exc6_bg5", "min_exc": 6.0, "bg_factor": 5.0, "z_floor": 2.0}
FROZEN_HDB = {"name": "hdb_m8_rob_cst", "mcs": 8, "ms": 8, "scale_mode": "robust", "score_mode": "pm_cst", "cap": 35000}

WORKLOADS = [0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.5, 10.0, 15.0]

def bw(si):
    return 2.0 * SLICES[si][3] / NB

def slice_of_plx(plx):
    if plx < 0.33: return 0
    if plx < 1.00: return 1
    return 2

def det_seed(tag):
    return (zlib.crc32(tag.encode("utf-8")) & 0x7FFFFFFF)

def gaia_astrom_sigma(g):
    f = np.sqrt(1.0 + 10.0 ** (0.4 * (g - 15.0)))
    return 0.015 * f, 0.016 * f

def load_hr23_in_field(hr_df, ra0, dec0, half_deg=1.5):
    r0, d0 = math.radians(ra0), math.radians(dec0)
    ra = np.radians(hr_df["RA_ICRS"].to_numpy(dtype=np.float64))
    de = np.radians(hr_df["DE_ICRS"].to_numpy(dtype=np.float64))
    cosc = np.sin(d0) * np.sin(de) + np.cos(d0) * np.cos(de) * np.cos(ra - r0)
    ok = cosc > 0.5
    x = np.full(len(hr_df), 999.0)
    y = np.full(len(hr_df), 999.0)
    x[ok] = np.degrees(np.cos(de[ok]) * np.sin(ra[ok] - r0) / cosc[ok])
    y[ok] = np.degrees((np.cos(d0) * np.sin(de[ok]) - np.sin(d0) * np.cos(de[ok]) * np.cos(ra[ok] - r0)) / cosc[ok])
    m = ok & (np.abs(x) <= half_deg) & (np.abs(y) <= half_deg)
    sub = hr_df.loc[m].copy()
    sub["x"] = x[m]
    sub["y"] = y[m]
    rows = []
    for _, r in sub.iterrows():
        plx = float(r["Plx"]) if np.isfinite(r["Plx"]) else 0.5
        si = slice_of_plx(max(plx, 0.10))
        r50 = float(r["r50"]) if np.isfinite(r["r50"]) else 0.15
        rows.append({
            "name": str(r["Name"]).strip(),
            "x": float(r["x"]), "y": float(r["y"]),
            "in_core": (abs(float(r["x"])) <= HALF_CORE) and (abs(float(r["y"])) <= HALF_CORE),
            "pmra": float(r["pmRA"]) if np.isfinite(r["pmRA"]) else 0.0,
            "pmdec": float(r["pmDE"]) if np.isfinite(r["pmDE"]) else 0.0,
            "parallax": plx, "slice_idx": si, "r50": r50,
            "n_hr": int(r["N"]) if np.isfinite(r["N"]) else 0,
        })
    return rows

def generate_field_injections(field_id, regime, split, stars, n_realizations=6):
    rng = np.random.default_rng(det_seed(f"inj_{field_id}_v6"))
    in_core = (np.abs(stars["x"]) <= HALF_CORE) & (np.abs(stars["y"]) <= HALF_CORE)
    slice_stats = {}
    for si, (sn, p0, p1, h, _) in enumerate(SLICES):
        m = in_core & (stars["parallax"] >= p0) & (stars["parallax"] < p1)
        if m.sum() >= 20:
            pa, pd_ = stars["pmra"][m], stars["pmdec"][m]
            med_a, med_d = float(np.median(pa)), float(np.median(pd_))
            sig_a = max(float(np.subtract(*np.percentile(pa, [75, 25])) / 1.349), 0.5)
            sig_d = max(float(np.subtract(*np.percentile(pd_, [75, 25])) / 1.349), 0.5)
        else:
            med_a, med_d, sig_a, sig_d = 0.0, 0.0, 2.0, 2.0
        slice_stats[si] = (med_a, med_d, sig_a, sig_d)

    n_total = n_realizations * 4
    n_list = [15, 25, 50, 100]
    r50_list = [0.08, 0.15, 0.30]
    contrast_list = [("low", 0.5), ("med", 1.5), ("high", 3.0)]

    n_int = int(round(0.75 * n_total))
    specs = []
    for idx in range(n_total):
        n_obs = n_list[idx % 4]
        r50 = r50_list[(idx + idx // 4) % 3]
        cname, cmult = contrast_list[(idx // 4 + idx) % 3]
        if idx < n_int:
            si = idx % 3
            btype = "interior"
            plx0 = [0.22, 0.60, 1.80][si]
        else:
            bi = (idx - n_int) % 3
            if bi == 0:
                si = 0; btype = "plx_boundary_033"; plx0 = 0.33
            elif bi == 1:
                si = 1; btype = "plx_boundary_100"; plx0 = 1.00
            else:
                si = (idx - n_int) % 2; btype = "pm_boundary"; plx0 = [0.22, 0.60][si]
        specs.append((n_obs, r50, cname, cmult, si, btype, plx0))

    realizations = []
    for r_idx in range(n_realizations):
        grp_specs = specs[r_idx*4:(r_idx+1)*4]
        centers = []
        groups = []
        syn_x, syn_y, syn_pmra, syn_pmdec, syn_plx, syn_g = [], [], [], [], [], []
        for g_local, (n_obs, r50, cname, cmult, si, btype, plx0) in enumerate(grp_specs):
            for _ in range(200):
                cx = float(rng.uniform(-0.75, 0.75))
                cy = float(rng.uniform(-0.75, 0.75))
                if all(math.hypot(cx - ox, cy - oy) >= 0.55 for ox, oy in centers):
                    break
            centers.append((cx, cy))
            med_a, med_d, sig_a, sig_d = slice_stats[si]
            h = SLICES[si][3]
            ang = float(rng.uniform(0, 2 * math.pi))
            pmra0 = med_a + cmult * sig_a * math.cos(ang)
            pmdec0 = med_d + cmult * sig_d * math.sin(ang)
            pmra0 = float(np.clip(pmra0, -h + 0.6, h - 0.6))
            pmdec0 = float(np.clip(pmdec0, -h + 0.6, h - 0.6))
            if btype == "pm_boundary":
                k_edge = int(round((pmra0 + h) / bw(si)))
                k_edge = max(2, min(NB - 2, k_edge))
                pmra0 = -h + k_edge * bw(si)

            gx_l, gy_l, gpa_l, gpd_l, gplx_l, gg_l = [], [], [], [], [], []
            while len(gx_l) < n_obs:
                batch = max(n_obs * 2, 40)
                u_g = rng.uniform(0, 1, batch)
                g_m = 12.5 + (18.9 - 12.5) * (u_g ** 0.45)
                s_plx, s_pm = gaia_astrom_sigma(g_m)
                u_r = rng.uniform(0.01, 0.99, batch)
                r_deg = np.minimum(r50 / np.sqrt(u_r ** (-2.0 / 3.0) - 1.0), 3.0 * r50)
                phi = rng.uniform(0, 2 * math.pi, batch)
                sx = cx + r_deg * np.cos(phi)
                sy = cy + r_deg * np.sin(phi)
                pm_int = max(0.08 * plx0, 0.05)
                plx_int = max(0.02 * plx0, 0.01)
                spa = pmra0 + rng.normal(0, np.hypot(pm_int, s_pm))
                spd = pmdec0 + rng.normal(0, np.hypot(pm_int, s_pm))
                splx = plx0 + rng.normal(0, np.hypot(plx_int, s_plx))
                ok = (g_m < 19.0) & (splx >= 0.10) & (np.abs(sx) <= HALF_CUT) & (np.abs(sy) <= HALF_CUT)
                for ii in np.where(ok)[0]:
                    if len(gx_l) >= n_obs:
                        break
                    gx_l.append(sx[ii]); gy_l.append(sy[ii])
                    gpa_l.append(spa[ii]); gpd_l.append(spd[ii])
                    gplx_l.append(splx[ii]); gg_l.append(g_m[ii])

            p0, p1 = SLICES[si][1], SLICES[si][2]
            bg_mask = (stars["parallax"] >= p0) & (stars["parallax"] < p1) & (np.hypot(stars["x"] - cx, stars["y"] - cy) <= 0.25)
            local_bg_stars = int(bg_mask.sum())

            inj_id = f"{field_id}_R{r_idx}_G{g_local}"
            groups.append({
                "inj_id": inj_id, "field_id": field_id, "regime": regime, "split": split,
                "realization": r_idx, "n_obs": n_obs, "r50": r50, "contrast": cname,
                "contrast_sigma": cmult, "slice_idx": si, "slice_name": SLICES[si][0],
                "boundary_type": btype, "x": round(cx, 4), "y": round(cy, 4),
                "pmra": round(pmra0, 4), "pmdec": round(pmdec0, 4), "parallax": round(plx0, 4),
                "local_bg_slice_r025": local_bg_stars,
                "med_g": round(float(np.median(gg_l)), 3),
            })
            syn_x.extend(gx_l); syn_y.extend(gy_l); syn_pmra.extend(gpa_l)
            syn_pmdec.extend(gpd_l); syn_plx.extend(gplx_l); syn_g.extend(gg_l)

        syn = {
            "x": np.array(syn_x, dtype=np.float32),
            "y": np.array(syn_y, dtype=np.float32),
            "pmra": np.array(syn_pmra, dtype=np.float32),
            "pmdec": np.array(syn_pmdec, dtype=np.float32),
            "parallax": np.array(syn_plx, dtype=np.float32),
            "g": np.array(syn_g, dtype=np.float32),
        }
        realizations.append((r_idx, groups, syn))
    return realizations

def merge_candidates(cands):
    if not cands:
        return []
    cands = sorted(cands, key=lambda d: d["score"], reverse=True)
    kept = []
    for c in cands:
        dup = False
        for k in kept:
            if math.hypot(c["x"] - k["x"], c["y"] - k["y"]) <= 0.25:
                tol = max(c["tol_pm"], k["tol_pm"])
                if abs(c["pmra"] - k["pmra"]) <= tol and abs(c["pmdec"] - k["pmdec"]) <= tol:
                    dup = True
                    break
        if not dup:
            kept.append(c)
    return kept

def run_gaiablur_local(stars, min_exc=6.0, bg_factor=5.0, z_floor=2.5):
    """Blind local-field GaiaBlur on 5x5 deg tangent-plane grid (valid zeros, equal-area patches)."""
    tracemalloc.start()
    t0 = time.time()
    x = stars["x"]; y = stars["y"]
    pmra = stars["pmra"]; pmdec = stars["pmdec"]; plx = stars["parallax"]

    ix = np.floor((x + HALF_CUT) / STEP).astype(np.int32)
    iy = np.floor((y + HALF_CUT) / STEP).astype(np.int32)
    in_grid = (ix >= 0) & (ix < NPIX) & (iy >= 0) & (iy < NPIX)
    ix = ix[in_grid]; iy = iy[in_grid]
    pmra = pmra[in_grid]; pmdec = pmdec[in_grid]; plx = plx[in_grid]

    # Core pixel bounds (|x| <= 1.0, |y| <= 1.0)
    c0 = int(round((HALF_CUT - HALF_CORE) / STEP))  # 9
    c1 = int(round((HALF_CUT + HALF_CORE) / STEP))  # 21

    raw_cands = []
    for si, (sn, p0, p1, h, scales) in enumerate(SLICES):
        m = (plx >= p0) & (plx < p1)
        if not m.any():
            continue
        ia = np.floor((pmra[m] + h) / (2 * h) * NB).astype(np.int32)
        ib = np.floor((pmdec[m] + h) / (2 * h) * NB).astype(np.int32)
        ok = (ia >= 0) & (ia < NB) & (ib >= 0) & (ib < NB)
        if not ok.any():
            continue
        cube = np.zeros((NB, NB, NPIX, NPIX), dtype=np.float32)
        np.add.at(cube, (ia[ok], ib[ok], iy[m][ok], ix[m][ok]), 1.0)

        # 3x3 PM bin smoothing (vectorized via uniform sum along axes 0 and 1)
        # Pad with 0 and sum 3x3
        pad = np.pad(cube, ((1,1),(1,1),(0,0),(0,0)), mode="constant")
        sm_pm = (pad[:-2,:-2] + pad[:-2,1:-1] + pad[:-2,2:] +
                 pad[1:-1,:-2] + pad[1:-1,1:-1] + pad[1:-1,2:] +
                 pad[2:,:-2] + pad[2:,1:-1] + pad[2:,2:])
        del pad, cube

        # Active PM bins (total >= 15 stars in 5x5 deg cutout)
        totals = sm_pm.sum(axis=(2, 3))
        active_i, active_j = np.where(totals >= 15.0)
        if len(active_i) == 0:
            continue

        tol_pm = max(1.5 * bw(si), 1.0)
        for s_deg in scales:
            s_pix = s_deg / STEP
            bg_pix = bg_factor * s_pix
            neff = 4.0 * math.pi * (s_pix ** 2)

            zmax = np.full((NPIX, NPIX), -np.inf, dtype=np.float32)
            arg_i = np.full((NPIX, NPIX), -1, dtype=np.int16)
            arg_j = np.full((NPIX, NPIX), -1, dtype=np.int16)
            exm = np.zeros((NPIX, NPIX), dtype=np.float32)

            for bi, bj in zip(active_i, active_j):
                S = sm_pm[bi, bj]
                a = gaussian_filter(S, sigma=s_pix, mode="nearest", truncate=3.0)
                b = gaussian_filter(S, sigma=bg_pix, mode="nearest", truncate=3.0)
                lam = np.maximum(b, 0.5 / neff)
                exc = (a - b) * neff
                z = (a - b) / np.sqrt(lam / neff)
                # Empirical 3-sigma-clipped normalization on the cutout, floored at sd >= 1.0
                zz = z.ravel().astype(np.float64)
                keep = np.ones(len(zz), bool)
                for _ in range(3):
                    sub = zz[keep]
                    if len(sub) < 50: break
                    mu = float(sub.mean()); sd = max(float(sub.std()), 1.0)
                    keep = np.abs(zz - mu) < 3.0 * sd
                z = ((z - mu) / sd).astype(np.float32)
                z = np.where(exc >= min_exc, z, -np.inf)
                better = z > zmax
                zmax[better] = z[better]
                arg_i[better] = bi; arg_j[better] = bj
                exm[better] = exc[better]

            size = max(3, int(2 * s_pix) + 1)
            mx = maximum_filter(zmax, size=size, mode="nearest")
            sel = (zmax == mx) & (zmax > z_floor) & (exm >= min_exc)
            # Restrict to 2x2 deg core
            ys, xs = np.where(sel)
            for ry, rx in zip(ys, xs):
                if not (c0 <= rx < c1 and c0 <= ry < c1):
                    continue
                px_x = -HALF_CUT + (rx + 0.5) * STEP
                px_y = -HALF_CUT + (ry + 0.5) * STEP
                if abs(px_x) > HALF_CORE or abs(px_y) > HALF_CORE:
                    continue
                bi, bj = int(arg_i[ry, rx]), int(arg_j[ry, rx])
                pma = -h + (bi + 0.5) * bw(si)
                pmd = -h + (bj + 0.5) * bw(si)
                raw_cands.append({
                    "method": "gaiablur", "slice_idx": si, "slice_name": sn,
                    "scale_deg": round(s_deg, 4),
                    "x": float(px_x), "y": float(px_y),
                    "pmra": float(pma), "pmdec": float(pmd),
                    "parallax": float(0.5 * (p0 + min(p1, 3.0))),
                    "score": float(zmax[ry, rx]), "excess": float(exm[ry, rx]),
                    "tol_pm": float(tol_pm),
                })

    merged = merge_candidates(raw_cands)
    dt = time.time() - t0
    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return merged, dt, peak_bytes / (1024 * 1024), len(raw_cands)


def run_hdbscan_local(stars, mcs=8, ms=8, scale_mode="robust", score_mode="pm_cst", cap=35000):
    tracemalloc.start()
    t0 = time.time()
    x = stars["x"]; y = stars["y"]
    pmra = stars["pmra"]; pmdec = stars["pmdec"]; plx = stars["parallax"]

    tile_centers = [(-0.5, -0.5), (-0.5, 0.5), (0.5, -0.5), (0.5, 0.5)]
    tile_hw = 0.8

    raw_cands = []
    n_subsampled = 0
    subsampled_slices = []
    rng = np.random.default_rng(101)

    for si, (sn, p0, p1, h, _) in enumerate(SLICES):
        msl = (plx >= p0) & (plx < p1) & (np.abs(pmra) <= h) & (np.abs(pmdec) <= h)
        if msl.sum() < mcs:
            continue
        tol_pm = max(1.5 * bw(si), 1.0)
        for tx, ty in tile_centers:
            mt = msl & (np.abs(x - tx) <= tile_hw) & (np.abs(y - ty) <= tile_hw)
            idx = np.where(mt)[0]
            if len(idx) < mcs:
                continue
            if len(idx) > cap:
                idx = rng.choice(idx, size=cap, replace=False)
                n_subsampled += 1
                subsampled_slices.append(sn)
            Xr = np.column_stack([x[idx], y[idx], pmra[idx], pmdec[idx], plx[idx]]).astype(np.float64)
            if scale_mode == "robust":
                med = np.median(Xr, axis=0)
                iqr = np.subtract(*np.percentile(Xr, [75, 25], axis=0)) / 1.349
                iqr[iqr < 1e-6] = 1.0
                Z = (Xr - med) / iqr
            else:
                sd = Xr.std(axis=0); sd[sd < 1e-6] = 1.0
                Z = (Xr - Xr.mean(axis=0)) / sd

            hdb = HDBSCAN(min_cluster_size=mcs, min_samples=ms, cluster_selection_method="leaf", n_jobs=4)
            lab = hdb.fit_predict(Z)
            probs = hdb.probabilities_
            for g in np.unique(lab):
                if g < 0: continue
                mg = lab == g
                cx = float(np.median(Xr[mg, 0])); cy = float(np.median(Xr[mg, 1]))
                if abs(cx) > HALF_CORE or abs(cy) > HALF_CORE:
                    continue
                c_pa = float(np.median(Xr[mg, 2])); c_pd = float(np.median(Xr[mg, 3]))
                c_plx = float(np.median(Xr[mg, 4]))
                n_mem = int(mg.sum())
                if score_mode == "prob_sum":
                    sc = float(probs[mg].sum())
                elif score_mode == "pm_cst":
                    r_cl = max(float(np.percentile(np.hypot(Xr[mg, 0] - cx, Xr[mg, 1] - cy), 75)), 0.05)
                    sp_a = max(float(np.std(Xr[mg, 2])) * 2.0, 0.3)
                    sp_d = max(float(np.std(Xr[mg, 3])) * 2.0, 0.3)
                    in_pm = (np.abs(Xr[:, 2] - c_pa) <= sp_a) & (np.abs(Xr[:, 3] - c_pd) <= sp_d)
                    r_all = np.hypot(Xr[:, 0] - cx, Xr[:, 1] - cy)
                    n_in = int((in_pm & (r_all <= r_cl)).sum())
                    n_bg = int((in_pm & (r_all > r_cl) & (r_all <= 3.0 * r_cl)).sum())
                    exp_bg = max(n_bg / 8.0, 0.5)
                    sc = float((n_in - exp_bg) / math.sqrt(exp_bg))
                else:
                    sc = float(n_mem)
                raw_cands.append({
                    "method": "hdbscan", "slice_idx": si, "slice_name": sn,
                    "x": round(cx, 4), "y": round(cy, 4),
                    "pmra": round(c_pa, 4), "pmdec": round(c_pd, 4),
                    "parallax": round(c_plx, 4), "score": round(sc, 4),
                    "n_members": n_mem, "tol_pm": round(float(tol_pm), 4),
                })

    merged = merge_candidates(raw_cands)
    dt = time.time() - t0
    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return merged, dt, peak_bytes / (1024 * 1024), len(raw_cands), n_subsampled, sorted(set(subsampled_slices))

def match_candidates_1to1(cands, groups, hr_list):
    cand_hr = []
    for c in cands:
        hr_hit = ""
        for h in hr_list:
            pos_tol = min(max(2.0 * h["r50"], 0.25), 0.50)
            pm_tol = max(1.5 * bw(h["slice_idx"]), 1.0)
            plx_tol = 0.25 * max(h["parallax"], 0.20)
            if math.hypot(c["x"] - h["x"], c["y"] - h["y"]) <= pos_tol:
                if abs(c["pmra"] - h["pmra"]) <= pm_tol and abs(c["pmdec"] - h["pmdec"]) <= pm_tol:
                    if (c["slice_idx"] == h["slice_idx"]) or (abs(c["parallax"] - h["parallax"]) <= plx_tol):
                        hr_hit = h["name"]
                        break
        cand_hr.append(hr_hit)

    grp_all_matches = {i: [] for i in range(len(groups))}
    for rank, c in enumerate(cands):
        for gi, g in enumerate(groups):
            pos_tol = min(max(2.0 * g["r50"], 0.25), 0.50)
            pm_tol = max(1.5 * bw(g["slice_idx"]), 1.0)
            plx_tol = 0.25 * max(g["parallax"], 0.20)
            sep = math.hypot(c["x"] - g["x"], c["y"] - g["y"])
            if sep > pos_tol: continue
            if abs(c["pmra"] - g["pmra"]) > pm_tol or abs(c["pmdec"] - g["pmdec"]) > pm_tol: continue
            plx_ok = (c["slice_idx"] == g["slice_idx"]) or (abs(c["parallax"] - g["parallax"]) <= plx_tol)
            if not plx_ok: continue
            grp_all_matches[gi].append((rank, c["score"], sep))

    assigned_grp = {}
    cand_inj = [""] * len(cands)
    for rank, c in enumerate(cands):
        best_gi = None; best_sep = 999.0
        for gi, g in enumerate(groups):
            if gi in assigned_grp: continue
            for r0, sc0, sep0 in grp_all_matches[gi]:
                if r0 == rank and sep0 < best_sep:
                    best_gi = gi; best_sep = sep0
        if best_gi is not None:
            assigned_grp[best_gi] = (rank, c["score"], best_sep)
            cand_inj[rank] = groups[best_gi]["inj_id"]

    grp_res = []
    for gi, g in enumerate(groups):
        n_total_hits = len(grp_all_matches[gi])
        if gi in assigned_grp:
            rk, sc, sep = assigned_grp[gi]
            grp_res.append({
                "inj_id": g["inj_id"], "matched": True, "best_rank": int(rk),
                "best_score": float(sc), "best_sep": round(float(sep), 4),
                "n_dup": max(0, n_total_hits - 1),
            })
        else:
            grp_res.append({
                "inj_id": g["inj_id"], "matched": False, "best_rank": 999999,
                "best_score": -999.0, "best_sep": np.nan, "n_dup": 0,
            })
    return grp_res, cand_inj, cand_hr

def compute_workload_curve(runs, workloads=WORKLOADS, area_deg2=CORE_AREA):
    n_real = len(runs)
    total_area = n_real * area_deg2
    all_scores = np.sort(np.concatenate([[c["score"] for c in r[2]] for r in runs if r[2]]))[::-1]
    all_matches = [m for r in runs for m in r[3]]
    n_inj = len(all_matches)
    curve = {}
    for w in workloads:
        k_budget = int(round(w * total_area))
        if k_budget <= 0 or len(all_scores) == 0:
            thr = np.inf; actual_w = 0.0; dets = np.zeros(n_inj, dtype=bool)
        elif k_budget >= len(all_scores):
            thr = -np.inf; actual_w = len(all_scores) / total_area
            dets = np.array([m["matched"] for m in all_matches], dtype=bool)
        else:
            thr = float(all_scores[k_budget - 1])
            actual_w = float((all_scores >= thr).sum()) / total_area
            dets = np.array([m["matched"] and (m["best_score"] >= thr) for m in all_matches], dtype=bool)
        k_rec = int(dets.sum())
        curve[str(w)] = {
            "w": w, "k": k_rec, "n": n_inj, "recall_pct": round(100.0 * k_rec / n_inj, 2),
            "actual_w": round(actual_w, 3),
            "thr": None if not np.isfinite(thr) else round(thr, 4),
            "dets": dets,
        }
    return curve

def paired_bootstrap_ci(dets_a, dets_b, groups_field, n_boot=2000, seed=42):
    rng = np.random.default_rng(seed)
    a = np.asarray(dets_a, dtype=np.float64)
    b = np.asarray(dets_b, dtype=np.float64)
    diff = a - b
    n = len(diff)
    idx = rng.integers(0, n, size=(n_boot, n))
    boot_inj = diff[idx].mean(axis=1) * 100.0
    uniq_f = sorted(set(groups_field))
    f_arr = np.array(groups_field)
    f_diffs = np.array([diff[f_arr == f].mean() * 100.0 for f in uniq_f])
    f_idx = rng.integers(0, len(uniq_f), size=(n_boot, len(uniq_f)))
    boot_fld = f_diffs[f_idx].mean(axis=1)
    return {
        "diff_pp": round(float(diff.mean() * 100.0), 2),
        "inj_ci95": [round(float(np.percentile(boot_inj, 2.5)), 2), round(float(np.percentile(boot_inj, 97.5)), 2)],
        "field_ci95": [round(float(np.percentile(boot_fld, 2.5)), 2), round(float(np.percentile(boot_fld, 97.5)), 2)],
        "gb_only": int(((a == 1) & (b == 0)).sum()),
        "hdb_only": int(((a == 0) & (b == 1)).sum()),
        "both": int(((a == 1) & (b == 1)).sum()),
        "neither": int(((a == 0) & (b == 0)).sum()),
    }

def main():
    t0 = time.time()
    manifest = pd.read_csv(OUT / "field_manifest.csv")
    hr_df = pd.read_csv(HR23)
    print(f"=== STEP 3 FULL BLIND EVALUATION (STARTED {time.strftime('%Y-%m-%d %H:%M:%S')}) ===", flush=True)
    print(f"Frozen GaiaBlur: {FROZEN_GB}", flush=True)
    print(f"v5 Ref GaiaBlur: {V5_GB}", flush=True)
    print(f"Frozen HDBSCAN : {FROZEN_HDB}", flush=True)

    print("\n--- PART A: Original (uninjected) fields (9 fields) ---", flush=True)
    orig_rows = []
    cand_rows = []
    hr_by_field = {}
    stars_cache = {}
    for _, row in manifest.iterrows():
        fid = row["id"]; split = row["split"]; regime = row["regime"]
        z = np.load(CACHE / f"{fid}.npz")
        stars = {k: z[k] for k in z.files}
        stars_cache[fid] = stars
        hr_list = load_hr23_in_field(hr_df, float(row["ra0"]), float(row["dec0"]), half_deg=1.5)
        hr_by_field[fid] = hr_list
        n_hr_core = sum(1 for h in hr_list if h["in_core"])

        gb_c, gb_dt, gb_mem, gb_raw = run_gaiablur_local(stars, FROZEN_GB["min_exc"], FROZEN_GB["bg_factor"], FROZEN_GB["z_floor"])
        _, _, gb_hr = match_candidates_1to1(gb_c, [], hr_list)
        gb_hr_hits = sum(1 for h in gb_hr if h != "")
        gb_hr_uniq = len(set(h for h in gb_hr if h != ""))

        hdb_c, hdb_dt, hdb_mem, hdb_raw, hdb_sub, hdb_sub_sl = run_hdbscan_local(
            stars, FROZEN_HDB["mcs"], FROZEN_HDB["ms"], FROZEN_HDB["scale_mode"], FROZEN_HDB["score_mode"], FROZEN_HDB["cap"]
        )
        _, _, hdb_hr = match_candidates_1to1(hdb_c, [], hr_list)
        hdb_hr_hits = sum(1 for h in hdb_hr if h != "")
        hdb_hr_uniq = len(set(h for h in hdb_hr if h != ""))

        orig_rows.append({
            "field_id": fid, "split": split, "regime": regime,
            "n_core_stars": int(row["n_stars_core_g19_plx01"]),
            "hr23_in_core": n_hr_core, "hr23_within_1p5deg": len(hr_list),
            "gb_raw": gb_raw, "gb_merged": len(gb_c), "gb_w_deg2": round(len(gb_c) / CORE_AREA, 3),
            "gb_hr23_cands": gb_hr_hits, "gb_hr23_uniq": gb_hr_uniq, "gb_unmatched_cands": len(gb_c) - gb_hr_hits,
            "gb_dt_s": round(gb_dt, 2), "gb_peak_mb": round(gb_mem, 1),
            "hdb_raw": hdb_raw, "hdb_merged": len(hdb_c), "hdb_w_deg2": round(len(hdb_c) / CORE_AREA, 3),
            "hdb_hr23_cands": hdb_hr_hits, "hdb_hr23_uniq": hdb_hr_uniq, "hdb_unmatched_cands": len(hdb_c) - hdb_hr_hits,
            "hdb_dt_s": round(hdb_dt, 2), "hdb_peak_mb": round(hdb_mem, 1), "hdb_subsampled_tiles": hdb_sub,
        })
        for rk, c in enumerate(gb_c):
            cand_rows.append({"run_type": "original", "field_id": fid, "split": split, "regime": regime, "realization": -1,
                              "method": "gaiablur_tuned", "rank": rk, "score": c["score"], "slice": c["slice_name"],
                              "x": c["x"], "y": c["y"], "pmra": c["pmra"], "pmdec": c["pmdec"], "parallax": c["parallax"],
                              "matched_inj": "", "matched_hr23": gb_hr[rk]})
        for rk, c in enumerate(hdb_c):
            cand_rows.append({"run_type": "original", "field_id": fid, "split": split, "regime": regime, "realization": -1,
                              "method": "hdbscan_tuned", "rank": rk, "score": c["score"], "slice": c["slice_name"],
                              "x": c["x"], "y": c["y"], "pmra": c["pmra"], "pmdec": c["pmdec"], "parallax": c["parallax"],
                              "matched_inj": "", "matched_hr23": hdb_hr[rk]})
        print(f"  {fid:15s} ({regime:14s}) | HR23_core={n_hr_core:2d} | GB: {len(gb_c):3d} cands ({gb_hr_hits:2d} HR23, {gb_dt:4.1f}s) | HDB: {len(hdb_c):3d} cands ({hdb_hr_hits:2d} HR23, {hdb_dt:5.1f}s, sub={hdb_sub})", flush=True)

    pd.DataFrame(orig_rows).to_csv(OUT / "original_fields_summary.csv", index=False)

    print("\n--- PART B: Held-Out Test Fields (6 fields x 6 realizations x 4 groups = 144 injections) ---", flush=True)
    test_manifest = manifest[manifest["split"] == "held_out"]
    inj_manifest_rows = []
    per_inj_rows = []
    gb_runs, gbv5_runs, hdb_runs = [], [], []
    perf_rows = []

    for _, row in test_manifest.iterrows():
        fid = row["id"]; regime = row["regime"]; split = row["split"]
        stars = stars_cache[fid]
        hr_list = hr_by_field[fid]
        reals = generate_field_injections(fid, regime, split, stars, n_realizations=6)
        for r_idx, groups, syn in reals:
            inj_manifest_rows.extend(groups)
            comb = {k: np.concatenate([stars[k], syn[k]]) for k in syn.keys()}

            gb_c, gb_dt, gb_mem, gb_raw = run_gaiablur_local(comb, FROZEN_GB["min_exc"], FROZEN_GB["bg_factor"], FROZEN_GB["z_floor"])
            gb_m, gb_ci, gb_ch = match_candidates_1to1(gb_c, groups, hr_list)
            gb_runs.append((fid, r_idx, gb_c, gb_m))

            gb5_c, gb5_dt, gb5_mem, gb5_raw = run_gaiablur_local(comb, V5_GB["min_exc"], V5_GB["bg_factor"], V5_GB["z_floor"])
            gb5_m, _, _ = match_candidates_1to1(gb5_c, groups, hr_list)
            gbv5_runs.append((fid, r_idx, gb5_c, gb5_m))

            hdb_c, hdb_dt, hdb_mem, hdb_raw, hdb_sub, hdb_sub_sl = run_hdbscan_local(
                comb, FROZEN_HDB["mcs"], FROZEN_HDB["ms"], FROZEN_HDB["scale_mode"], FROZEN_HDB["score_mode"], FROZEN_HDB["cap"]
            )
            hdb_m, hdb_ci, hdb_ch = match_candidates_1to1(hdb_c, groups, hr_list)
            hdb_runs.append((fid, r_idx, hdb_c, hdb_m))

            perf_rows.append({
                "field_id": fid, "regime": regime, "realization": r_idx,
                "gb_dt_s": round(gb_dt, 3), "gb_peak_mb": round(gb_mem, 2), "gb_raw": gb_raw, "gb_merged": len(gb_c),
                "gb5_dt_s": round(gb5_dt, 3), "gb5_peak_mb": round(gb5_mem, 2), "gb5_merged": len(gb5_c),
                "hdb_dt_s": round(hdb_dt, 3), "hdb_peak_mb": round(hdb_mem, 2), "hdb_raw": hdb_raw, "hdb_merged": len(hdb_c),
                "hdb_subsampled_tiles": hdb_sub, "hdb_subsampled_slices": ",".join(hdb_sub_sl),
            })

            for g, mg, m5, mh in zip(groups, gb_m, gb5_m, hdb_m):
                rec = dict(g)
                rec.update({
                    "gb_matched": mg["matched"], "gb_rank": mg["best_rank"], "gb_score": mg["best_score"], "gb_sep": mg["best_sep"], "gb_dup": mg["n_dup"],
                    "gb5_matched": m5["matched"], "gb5_rank": m5["best_rank"], "gb5_score": m5["best_score"], "gb5_sep": m5["best_sep"], "gb5_dup": m5["n_dup"],
                    "hdb_matched": mh["matched"], "hdb_rank": mh["best_rank"], "hdb_score": mh["best_score"], "hdb_sep": mh["best_sep"], "hdb_dup": mh["n_dup"],
                    "hdb_subsampled_tiles": hdb_sub,
                })
                per_inj_rows.append(rec)

            for rk, c in enumerate(gb_c):
                cand_rows.append({"run_type": "injected", "field_id": fid, "split": split, "regime": regime, "realization": r_idx,
                                  "method": "gaiablur_tuned", "rank": rk, "score": c["score"], "slice": c["slice_name"],
                                  "x": c["x"], "y": c["y"], "pmra": c["pmra"], "pmdec": c["pmdec"], "parallax": c["parallax"],
                                  "matched_inj": gb_ci[rk], "matched_hr23": gb_ch[rk]})
            for rk, c in enumerate(hdb_c):
                cand_rows.append({"run_type": "injected", "field_id": fid, "split": split, "regime": regime, "realization": r_idx,
                                  "method": "hdbscan_tuned", "rank": rk, "score": c["score"], "slice": c["slice_name"],
                                  "x": c["x"], "y": c["y"], "pmra": c["pmra"], "pmdec": c["pmdec"], "parallax": c["parallax"],
                                  "matched_inj": hdb_ci[rk], "matched_hr23": hdb_ch[rk]})

            print(f"  {fid:15s} R{r_idx} | GB: {sum(m['matched'] for m in gb_m)}/4 ({len(gb_c):3d} cands, {gb_dt:4.1f}s) | HDB: {sum(m['matched'] for m in hdb_m)}/4 ({len(hdb_c):3d} cands, {hdb_dt:5.1f}s, sub={hdb_sub})", flush=True)

    inj_df = pd.DataFrame(per_inj_rows)
    perf_df = pd.DataFrame(perf_rows)
    pd.DataFrame(inj_manifest_rows).to_csv(OUT / "injection_manifest.csv", index=False)
    inj_df.to_csv(OUT / "per_injection_results.csv", index=False)
    pd.DataFrame(cand_rows).to_csv(OUT / "per_candidate_results.csv", index=False)
    perf_df.to_csv(OUT / "runtime_memory_summary.csv", index=False)

    gb_curve = compute_workload_curve(gb_runs)
    gb5_curve = compute_workload_curve(gbv5_runs)
    hdb_curve = compute_workload_curve(hdb_runs)

    fields_arr = inj_df["field_id"].tolist()
    curve_summary = []
    for w in WORKLOADS:
        ws = str(w)
        g = gb_curve[ws]; g5 = gb5_curve[ws]; h = hdb_curve[ws]
        ci = paired_bootstrap_ci(g["dets"], h["dets"], fields_arr, n_boot=2000, seed=42 + int(w*100))
        curve_summary.append({
            "w": w,
            "gb_k": g["k"], "gb_n": g["n"], "gb_recall_pct": g["recall_pct"], "gb_actual_w": g["actual_w"], "gb_thr": g["thr"],
            "gb5_k": g5["k"], "gb5_recall_pct": g5["recall_pct"], "gb5_actual_w": g5["actual_w"],
            "hdb_k": h["k"], "hdb_n": h["n"], "hdb_recall_pct": h["recall_pct"], "hdb_actual_w": h["actual_w"], "hdb_thr": h["thr"],
            "diff_gb_minus_hdb_pp": ci["diff_pp"],
            "inj_ci95_lo": ci["inj_ci95"][0], "inj_ci95_hi": ci["inj_ci95"][1],
            "field_ci95_lo": ci["field_ci95"][0], "field_ci95_hi": ci["field_ci95"][1],
            "gb_only": ci["gb_only"], "hdb_only": ci["hdb_only"], "both": ci["both"], "neither": ci["neither"],
        })
    pd.DataFrame(curve_summary).to_csv(OUT / "heldout_recall_workload_curve.csv", index=False)

    for w in [0.5, 1.0, 2.0, 5.0, 10.0]:
        ws = str(w)
        tag = ws.replace(".", "p")
        inj_df[f"gb_det_w{tag}"] = gb_curve[ws]["dets"].astype(int)
        inj_df[f"gb5_det_w{tag}"] = gb5_curve[ws]["dets"].astype(int)
        inj_df[f"hdb_det_w{tag}"] = hdb_curve[ws]["dets"].astype(int)
    inj_df.to_csv(OUT / "per_injection_results.csv", index=False)

    breakdowns = {}
    for col in ["n_obs", "r50", "contrast", "regime", "boundary_type", "slice_name", "field_id"]:
        rows_b = []
        for val, grp in inj_df.groupby(col, sort=True):
            entry = {"group": str(val), "n": int(len(grp))}
            for w in [1.0, 2.0, 5.0, 10.0]:
                tag = str(w).replace(".", "p")
                gk = int(grp[f"gb_det_w{tag}"].sum())
                hk = int(grp[f"hdb_det_w{tag}"].sum())
                entry[f"gb_k_w{tag}"] = gk
                entry[f"gb_pct_w{tag}"] = round(100.0 * gk / len(grp), 2)
                entry[f"hdb_k_w{tag}"] = hk
                entry[f"hdb_pct_w{tag}"] = round(100.0 * hk / len(grp), 2)
                entry[f"diff_w{tag}"] = round(100.0 * (gk - hk) / len(grp), 2)
            rows_b.append(entry)
        breakdowns[col] = rows_b

    per_field_local_w = []
    for fid in sorted(test_manifest["id"].tolist()):
        f_gb = [r for r in gb_runs if r[0] == fid]
        f_hdb = [r for r in hdb_runs if r[0] == fid]
        gc = compute_workload_curve(f_gb, workloads=[1.0, 2.0, 5.0, 10.0])
        hc = compute_workload_curve(f_hdb, workloads=[1.0, 2.0, 5.0, 10.0])
        row_pf = {"field_id": fid, "regime": test_manifest[test_manifest["id"] == fid]["regime"].iloc[0], "n": 24}
        for w in [1.0, 2.0, 5.0, 10.0]:
            ws = str(w); tag = ws.replace(".", "p")
            row_pf[f"gb_k_w{tag}"] = gc[ws]["k"]
            row_pf[f"gb_pct_w{tag}"] = gc[ws]["recall_pct"]
            row_pf[f"hdb_k_w{tag}"] = hc[ws]["k"]
            row_pf[f"hdb_pct_w{tag}"] = hc[ws]["recall_pct"]
            row_pf[f"diff_w{tag}"] = round(gc[ws]["recall_pct"] - hc[ws]["recall_pct"], 2)
        per_field_local_w.append(row_pf)

    gb_only_w2 = inj_df[(inj_df["gb_det_w2p0"] == 1) & (inj_df["hdb_det_w2p0"] == 0)].to_dict(orient="records")
    hdb_only_w2 = inj_df[(inj_df["gb_det_w2p0"] == 0) & (inj_df["hdb_det_w2p0"] == 1)].to_dict(orient="records")
    gb_only_w5 = inj_df[(inj_df["gb_det_w5p0"] == 1) & (inj_df["hdb_det_w5p0"] == 0)].to_dict(orient="records")
    hdb_only_w5 = inj_df[(inj_df["gb_det_w5p0"] == 0) & (inj_df["hdb_det_w5p0"] == 1)].to_dict(orient="records")

    rt_summary = {}
    for reg, grp in perf_df.groupby("regime"):
        rt_summary[reg] = {
            "runs": int(len(grp)),
            "gb_mean_s": round(float(grp["gb_dt_s"].mean()), 2),
            "gb_max_s": round(float(grp["gb_dt_s"].max()), 2),
            "gb_peak_mb": round(float(grp["gb_peak_mb"].max()), 1),
            "hdb_mean_s": round(float(grp["hdb_dt_s"].mean()), 2),
            "hdb_max_s": round(float(grp["hdb_dt_s"].max()), 2),
            "hdb_peak_mb": round(float(grp["hdb_peak_mb"].max()), 1),
            "hdb_subsampled_tiles_total": int(grp["hdb_subsampled_tiles"].sum()),
        }
    rt_summary["overall"] = {
        "runs": int(len(perf_df)),
        "gb_mean_s": round(float(perf_df["gb_dt_s"].mean()), 2),
        "gb_max_s": round(float(perf_df["gb_dt_s"].max()), 2),
        "gb_peak_mb": round(float(perf_df["gb_peak_mb"].max()), 1),
        "hdb_mean_s": round(float(perf_df["hdb_dt_s"].mean()), 2),
        "hdb_max_s": round(float(perf_df["hdb_dt_s"].max()), 2),
        "hdb_peak_mb": round(float(perf_df["hdb_peak_mb"].max()), 1),
        "speedup_gb_over_hdb": round(float(perf_df["hdb_dt_s"].mean() / perf_df["gb_dt_s"].mean()), 2),
        "hdb_subsampled_tiles_total": int(perf_df["hdb_subsampled_tiles"].sum()),
    }

    dup_summary = {
        "gb_total_dups_on_matched": int(inj_df.loc[inj_df["gb_matched"], "gb_dup"].sum()),
        "gb_mean_dups_per_matched": round(float(inj_df.loc[inj_df["gb_matched"], "gb_dup"].mean()), 3) if inj_df["gb_matched"].any() else 0.0,
        "hdb_total_dups_on_matched": int(inj_df.loc[inj_df["hdb_matched"], "hdb_dup"].sum()),
        "hdb_mean_dups_per_matched": round(float(inj_df.loc[inj_df["hdb_matched"], "hdb_dup"].mean()), 3) if inj_df["hdb_matched"].any() else 0.0,
    }

    res_json = {
        "frozen_gb": FROZEN_GB, "v5_gb": V5_GB, "frozen_hdb": FROZEN_HDB,
        "n_heldout_fields": 6, "n_realizations_per_field": 6, "n_heldout_injections": len(inj_df),
        "original_fields": orig_rows,
        "curve_summary": curve_summary,
        "per_field_local_workload": per_field_local_w,
        "breakdowns": breakdowns,
        "runtime_memory": rt_summary,
        "duplicates": dup_summary,
        "gb_only_w2_count": len(gb_only_w2), "hdb_only_w2_count": len(hdb_only_w2),
        "gb_only_w5_count": len(gb_only_w5), "hdb_only_w5_count": len(hdb_only_w5),
        "gb_only_w2_sample": gb_only_w2[:15], "hdb_only_w2_sample": hdb_only_w2[:15],
        "gb_only_w5_sample": gb_only_w5[:15], "hdb_only_w5_sample": hdb_only_w5[:15],
        "elapsed_s": round(time.time() - t0, 1),
    }
    json.dump(res_json, open(OUT / "step3_heldout_results.json", "w"), indent=2)
    print("\n=== HELD-OUT SUMMARY (144 injections, 6 independent fields) ===", flush=True)
    for r in curve_summary:
        if r["w"] in (0.5, 1.0, 2.0, 5.0, 10.0):
            print(f"  W={r['w']:4.1f}/deg2 | GB={r['gb_recall_pct']:5.1f}% ({r['gb_k']:3d}/144) | GBv5={r['gb5_recall_pct']:5.1f}% | HDB={r['hdb_recall_pct']:5.1f}% ({r['hdb_k']:3d}/144) | diff={r['diff_gb_minus_hdb_pp']:+6.2f} pp (inj CI [{r['inj_ci95_lo']:+.1f},{r['inj_ci95_hi']:+.1f}], fld CI [{r['field_ci95_lo']:+.1f},{r['field_ci95_hi']:+.1f}])", flush=True)
    print(f"\nFinished in {time.time()-t0:.1f}s.", flush=True)

if __name__ == "__main__":
    main()
