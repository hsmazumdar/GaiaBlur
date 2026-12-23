import json, math, time, tracemalloc, warnings
from pathlib import Path
import numpy as np
import pandas as pd
from scipy.ndimage import gaussian_filter, maximum_filter
from sklearn.cluster import HDBSCAN
from astropy.coordinates import SkyCoord
import astropy.units as u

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
NPIX = int(round(2 * HALF_CUT / STEP))  # 30

def bw(si):
    return 2.0 * SLICES[si][3] / NB

def slice_of_plx(plx):
    if plx < 0.33: return 0
    if plx < 1.00: return 1
    return 2

def gaia_astrom_sigma(g):
    # Realistic Gaia DR3 magnitude-dependent astrometric error (Lindegren+ 2021)
    f = np.sqrt(1.0 + 10.0 ** (0.4 * (g - 15.0)))
    return 0.015 * f, 0.016 * f  # sigma_plx (mas), sigma_pm (mas/yr)

def generate_field_injections(field_id, stars, seed):
    """Create 4 realizations x 4 groups = 16 synthetic co-moving groups per field."""
    rng = np.random.default_rng(seed)
    in_core = (np.abs(stars["x"]) <= HALF_CORE) & (np.abs(stars["y"]) <= HALF_CORE)
    # Local field PM stats per slice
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

    # 16 stratified configs: 4 N_obs x (varied r50, pm_contrast, slice, boundary_type)
    # 4 realizations of 4 groups each
    n_list = [15, 25, 50, 100]
    r50_list = [0.08, 0.15, 0.30]
    contrast_list = [("low", 0.5), ("med", 1.5), ("high", 3.0)]
    # 12 interior (4 far, 4 mid, 4 near) + 4 bin-boundary (2 plx edge, 2 pm edge)
    specs = []
    for idx in range(16):
        n_obs = n_list[idx % 4]
        r50 = r50_list[(idx + idx // 4) % 3]
        cname, cmult = contrast_list[(idx // 4 + idx) % 3]
        if idx < 12:
            si = idx % 3
            btype = "interior"
            plx0 = [0.22, 0.60, 1.80][si]
        elif idx == 12:
            si = 0; btype = "plx_boundary_033"; plx0 = 0.33
        elif idx == 13:
            si = 1; btype = "plx_boundary_100"; plx0 = 1.00
        elif idx == 14:
            si = 1; btype = "pm_boundary"; plx0 = 0.60
        else:
            si = 0; btype = "pm_boundary"; plx0 = 0.22
        specs.append((n_obs, r50, cname, cmult, si, btype, plx0))

    realizations = []
    for r_idx in range(4):
        grp_specs = specs[r_idx*4:(r_idx+1)*4]
        centers = []
        groups = []
        syn_x, syn_y, syn_pmra, syn_pmdec, syn_plx, syn_g = [], [], [], [], [], []
        for g_local, (n_obs, r50, cname, cmult, si, btype, plx0) in enumerate(grp_specs):
            # Place center inside [-0.75, 0.75] with min sep 0.55 deg from other groups in this realization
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
            # Keep safely inside slice PM box
            pmra0 = float(np.clip(pmra0, -h + 0.6, h - 0.6))
            pmdec0 = float(np.clip(pmdec0, -h + 0.6, h - 0.6))
            if btype == "pm_boundary":
                # Snap pmra0 directly onto nearest GaiaBlur PM bin edge!
                k_edge = int(round((pmra0 + h) / bw(si)))
                k_edge = max(2, min(NB - 2, k_edge))
                pmra0 = -h + k_edge * bw(si)

            # Generate stars until we have exact n_obs passing cuts (G < 19, plx >= 0.10)
            gx_l, gy_l, gpa_l, gpd_l, gplx_l, gg_l = [], [], [], [], [], []
            while len(gx_l) < n_obs:
                batch = max(n_obs * 2, 40)
                # Power-law luminosity function on [12.5, 18.9]
                u_g = rng.uniform(0, 1, batch)
                g_m = 12.5 + (18.9 - 12.5) * (u_g ** 0.45)
                s_plx, s_pm = gaia_astrom_sigma(g_m)
                # Projected Plummer profile: r = r50 / sqrt(u^(-2/3) - 1), clipped at 3*r50
                u_r = rng.uniform(0.01, 0.99, batch)
                r_deg = np.minimum(r50 / np.sqrt(u_r ** (-2.0 / 3.0) - 1.0), 3.0 * r50)
                phi = rng.uniform(0, 2 * math.pi, batch)
                sx = cx + r_deg * np.cos(phi)
                sy = cy + r_deg * np.sin(phi)
                sig_int_pm = 0.15 * plx0
                sig_int_plx = 0.02 * plx0
                spa = pmra0 + rng.normal(0, np.sqrt(sig_int_pm**2 + s_pm**2))
                spd = pmdec0 + rng.normal(0, np.sqrt(sig_int_pm**2 + s_pm**2))
                splx = plx0 + rng.normal(0, np.sqrt(sig_int_plx**2 + s_plx**2))
                ok = (g_m < 19.0) & (splx >= 0.10) & (np.abs(sx) <= HALF_CORE) & (np.abs(sy) <= HALF_CORE)
                for k in np.where(ok)[0]:
                    if len(gx_l) >= n_obs: break
                    gx_l.append(sx[k]); gy_l.append(sy[k])
                    gpa_l.append(spa[k]); gpd_l.append(spd[k])
                    gplx_l.append(splx[k]); gg_l.append(g_m[k])

            syn_x.extend(gx_l); syn_y.extend(gy_l)
            syn_pmra.extend(gpa_l); syn_pmdec.extend(gpd_l)
            syn_plx.extend(gplx_l); syn_g.extend(gg_l)

            groups.append({
                "inj_id": f"{field_id}_R{r_idx}_G{g_local}",
                "field_id": field_id,
                "realization": r_idx,
                "n_obs": n_obs,
                "r50": r50,
                "pm_contrast": cname,
                "pm_contrast_sigma": cmult,
                "slice_idx": si,
                "slice_name": SLICES[si][0],
                "boundary_type": btype,
                "x": round(cx, 5), "y": round(cy, 5),
                "pmra": round(pmra0, 4), "pmdec": round(pmdec0, 4),
                "parallax": round(plx0, 4),
            })

        inj_stars = {
            "x": np.array(syn_x, np.float32), "y": np.array(syn_y, np.float32),
            "pmra": np.array(syn_pmra, np.float32), "pmdec": np.array(syn_pmdec, np.float32),
            "parallax": np.array(syn_plx, np.float32), "g": np.array(syn_g, np.float32),
        }
        realizations.append((r_idx, groups, inj_stars))
    return realizations

def merge_candidates(cands):
    """Deduplicate ranked candidates using the same rule for both methods."""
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
    return merged, dt, peak_bytes / (1024 * 1024)

def run_hdbscan_local(stars, mcs=10, ms=10, scale_mode="robust", score_mode="prob_sum", cap=35000):
    """Blind HDBSCAN-based Gaia baseline on 2.6x2.6 deg buffered region (2x2 overlapping tiles)."""
    tracemalloc.start()
    t0 = time.time()
    x = stars["x"]; y = stars["y"]
    pmra = stars["pmra"]; pmdec = stars["pmdec"]; plx = stars["parallax"]

    # 2x2 overlapping tiles of half-width 0.8 deg (1.6x1.6 deg each, overlap 0.6 deg) covering [-1.3, +1.3]
    tile_centers = [(-0.5, -0.5), (-0.5, 0.5), (0.5, -0.5), (0.5, 0.5)]
    tile_hw = 0.8

    raw_cands = []
    n_subsampled = 0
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
                elif score_mode == "n_members":
                    sc = float(n_mem)
                elif score_mode == "pm_cst":
                    # Blind local overdensity score: members in cluster vs background in same PM box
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
                    "x": cx, "y": cy, "pmra": c_pa, "pmdec": c_pd, "parallax": c_plx,
                    "score": sc, "n_members": n_mem, "tol_pm": float(tol_pm),
                })

    merged = merge_candidates(raw_cands)
    dt = time.time() - t0
    _, peak_bytes = tracemalloc.get_traced_memory()
    tracemalloc.stop()
    return merged, dt, peak_bytes / (1024 * 1024), n_subsampled

def match_candidates_to_injections(cands, groups):
    """1-to-1 blind matching with predeclared tolerances. Returns per-group match rank & duplicates."""
    # cands must already be sorted by score descending
    res = []
    for g in groups:
        pos_tol = min(max(2.0 * g["r50"], 0.25), 0.50)
        pm_tol = max(1.5 * bw(g["slice_idx"]), 1.0)
        plx_tol = 0.25 * max(g["parallax"], 0.20)
        matches = []
        for rank, c in enumerate(cands):
            sep = math.hypot(c["x"] - g["x"], c["y"] - g["y"])
            if sep > pos_tol: continue
            if abs(c["pmra"] - g["pmra"]) > pm_tol or abs(c["pmdec"] - g["pmdec"]) > pm_tol: continue
            plx_ok = (c["slice_idx"] == g["slice_idx"]) or (abs(c["parallax"] - g["parallax"]) <= plx_tol)
            if not plx_ok: continue
            matches.append((rank, c["score"], sep))
        if matches:
            res.append({"inj_id": g["inj_id"], "matched": True, "best_rank": matches[0][0],
                        "best_score": matches[0][1], "best_sep": round(matches[0][2], 4),
                        "n_dup": len(matches) - 1})
        else:
            res.append({"inj_id": g["inj_id"], "matched": False, "best_rank": 999999,
                        "best_score": -999.0, "best_sep": np.nan, "n_dup": 0})
    return res

def recall_at_workloads(all_realization_cands_and_matches, workloads=(0.5, 1.0, 2.0, 5.0, 10.0), area_deg2=4.0):
    """Compute injection recall at matched candidate workload (candidates/deg2) by global score threshold."""
    # Gather all candidate scores across all realizations to find the score threshold giving workload W
    n_real = len(all_realization_cands_and_matches)
    total_area = n_real * area_deg2
    all_scores = np.sort(np.concatenate([[c["score"] for c in cands] for cands, _ in all_realization_cands_and_matches]))[::-1]
    all_matches = [m for _, ms in all_realization_cands_and_matches for m in ms]
    n_inj = len(all_matches)
    out = {}
    for w in workloads:
        k_budget = int(round(w * total_area))
        if k_budget <= 0 or len(all_scores) == 0:
            rec = 0.0; k_rec = 0; thr = np.inf; actual_w = 0.0
        elif k_budget >= len(all_scores):
            thr = -np.inf
            k_rec = sum(1 for m in all_matches if m["matched"])
            rec = k_rec / n_inj
            actual_w = len(all_scores) / total_area
        else:
            thr = float(all_scores[k_budget - 1])
            k_rec = sum(1 for m in all_matches if m["matched"] and m["best_score"] >= thr)
            rec = k_rec / n_inj
            actual_w = float((all_scores >= thr).sum()) / total_area
        out[w] = {"recall_pct": round(100.0 * rec, 2), "k": k_rec, "n": n_inj, "actual_w": round(actual_w, 2), "thr": round(thr, 3)}
    return out

def main():
    t0 = time.time()
    cal_ids = ["CAL_PLANE", "CAL_EXTINCT", "CAL_LOWDENS"]
    print("=== STEP 3 PILOT & CALIBRATION ON 3 PREDECLARED FIELDS ===", flush=True)

    # Load cached fields and build pilot injections
    field_data = {}
    for fid in cal_ids:
        z = np.load(CACHE / f"{fid}.npz")
        stars = {k: z[k] for k in z.files}
        reals = generate_field_injections(fid, stars, seed=abs(hash(fid)) % 100000 + 2026)
        field_data[fid] = (stars, reals)
        print(f"Loaded {fid}: {len(stars['x']):,} cutout stars, 4 realizations x 4 groups = 16 injections", flush=True)

    # 1. Tune GaiaBlur configs on Pilot (48 injections)
    gb_configs = [
        {"name": "gb_exc6_bg5", "min_exc": 6.0, "bg_factor": 5.0},
        {"name": "gb_exc4_bg5", "min_exc": 4.0, "bg_factor": 5.0},
        {"name": "gb_exc4_bg3", "min_exc": 4.0, "bg_factor": 3.0},
    ]
    print("\n--- Tuning GaiaBlur on Pilot (3 fields, 48 injections) ---", flush=True)
    gb_tune = {}
    for cfg in gb_configs:
        runs = []
        dts = []; mems = []
        for fid in cal_ids:
            stars, reals = field_data[fid]
            for r_idx, groups, syn in reals:
                comb = {k: np.concatenate([stars[k], syn[k]]) for k in syn.keys()}
                cands, dt, mem = run_gaiablur_local(comb, min_exc=cfg["min_exc"], bg_factor=cfg["bg_factor"], z_floor=2.0)
                ms = match_candidates_to_injections(cands, groups)
                runs.append((cands, ms))
                dts.append(dt); mems.append(mem)
        rec = recall_at_workloads(runs)
        gb_tune[cfg["name"]] = {"config": cfg, "recall": rec, "mean_s": round(float(np.mean(dts)), 2), "peak_mb": round(float(np.max(mems)), 1)}
        print(f"  {cfg['name']:14s}: W=1:{rec[1.0]['recall_pct']:5.1f}%  W=2:{rec[2.0]['recall_pct']:5.1f}%  W=5:{rec[5.0]['recall_pct']:5.1f}%  W=10:{rec[10.0]['recall_pct']:5.1f}% | {np.mean(dts):.2f}s/run, {np.max(mems):.1f}MB", flush=True)

    # 2. Tune HDBSCAN configs on Pilot (48 injections)
    hdb_configs = [
        {"name": "hdb_m10_rob_prob", "mcs": 10, "ms": 10, "scale_mode": "robust", "score_mode": "prob_sum"},
        {"name": "hdb_m10_rob_cst",  "mcs": 10, "ms": 10, "scale_mode": "robust", "score_mode": "pm_cst"},
        {"name": "hdb_m8_rob_cst",   "mcs": 8,  "ms": 8,  "scale_mode": "robust", "score_mode": "pm_cst"},
        {"name": "hdb_m10_std_cst",  "mcs": 10, "ms": 10, "scale_mode": "std",    "score_mode": "pm_cst"},
    ]
    print("\n--- Tuning HDBSCAN on Pilot (3 fields, 48 injections) ---", flush=True)
    hdb_tune = {}
    for cfg in hdb_configs:
        runs = []
        dts = []; mems = []; subs = 0
        for fid in cal_ids:
            stars, reals = field_data[fid]
            for r_idx, groups, syn in reals:
                comb = {k: np.concatenate([stars[k], syn[k]]) for k in syn.keys()}
                cands, dt, mem, ns = run_hdbscan_local(comb, mcs=cfg["mcs"], ms=cfg["ms"],
                                                       scale_mode=cfg["scale_mode"], score_mode=cfg["score_mode"])
                ms = match_candidates_to_injections(cands, groups)
                runs.append((cands, ms))
                dts.append(dt); mems.append(mem); subs += ns
        rec = recall_at_workloads(runs)
        hdb_tune[cfg["name"]] = {"config": cfg, "recall": rec, "mean_s": round(float(np.mean(dts)), 2),
                                 "peak_mb": round(float(np.max(mems)), 1), "subsampled_tiles": subs}
        print(f"  {cfg['name']:16s}: W=1:{rec[1.0]['recall_pct']:5.1f}%  W=2:{rec[2.0]['recall_pct']:5.1f}%  W=5:{rec[5.0]['recall_pct']:5.1f}%  W=10:{rec[10.0]['recall_pct']:5.1f}% | {np.mean(dts):.2f}s/run, {np.max(mems):.1f}MB, sub={subs}", flush=True)

    json.dump({"gaiablur_tune": gb_tune, "hdbscan_tune": hdb_tune, "elapsed_s": round(time.time()-t0, 1)},
              open(OUT / "pilot_tuning_results.json", "w"), indent=2)
    print(f"\nPilot tuning finished in {time.time()-t0:.1f}s.", flush=True)

if __name__ == "__main__":
    main()
