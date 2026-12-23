import json, math, sys, time
from pathlib import Path
import numpy as np
import pandas as pd
from astropy.coordinates import SkyCoord
import astropy.units as u
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

sys.path.insert(0, r"D:\Gaia_Hsm\G3_Code\PMBlur-Now")
sys.path.insert(0, r"D:\Gaia_Hsm\G3_Code\BlurDiag-Now")
import pm_blur_run as pm
import blur_diag_run as bd

OUT = Path(r"F:\PaperSubmissions2026\GaiaBlur\V6_step2_ablation")
SRC = Path(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out")
OUT_V5 = Path(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5")
STEP1 = Path(r"F:\PaperSubmissions2026\GaiaBlur\V6_step1_audit")
BLURDIAG_OUT = Path(r"D:\Gaia_Hsm\G3_Code\BlurDiag-Now\out_fullsky3")

def signed_great_circle_dist_deg(l_deg, b_deg):
    # Great circle l = 0 / 180 (Galactic Y = cos(b)*sin(l))
    y = np.cos(np.radians(b_deg)) * np.sin(np.radians(l_deg))
    return np.degrees(np.arcsin(np.clip(y, -1.0, 1.0)))

def clean_val(x):
    return np.where(np.isfinite(x), x, -1e9)

def sky_block_id(l_deg, b_deg, block_deg=15.0):
    li = np.floor((l_deg % 360.0) / block_deg).astype(int)
    bi = np.floor((b_deg + 90.0) / block_deg).astype(int)
    return li * 100 + bi

def empirical_cdf_on_cal(cal_ctrl_vals, query_vals):
    # Fraction of cal_ctrl_vals <= query_vals (tie-safe via searchsorted right)
    s = np.sort(cal_ctrl_vals)
    return np.searchsorted(s, query_vals, side="right") / float(len(s))

def run_split_eval(df_all, cal_mask, test_mask, label, n_boot=2000, seed=42):
    cal = df_all[cal_mask].copy().reset_index(drop=True)
    tst = df_all[test_mask].copy().reset_index(drop=True)

    # Verify minimum pairwise spherical separation between ALL Cal points (clusters+controls) and ALL Test points
    def all_coords(sub):
        ras = [sub["ra"].values] + [sub[f"ctl_ra{k}"].values for k in range(3)]
        decs = [sub["dec"].values] + [sub[f"ctl_dec{k}"].values for k in range(3)]
        return np.concatenate(ras), np.concatenate(decs)

    ra_c, dec_c = all_coords(cal)
    ra_t, dec_t = all_coords(tst)
    # Unit vectors
    def to_xyz(ra, dec):
        r, d = np.radians(ra), np.radians(dec)
        return np.c_[np.cos(d)*np.cos(r), np.cos(d)*np.sin(r), np.sin(d)]
    vc = to_xyz(ra_c, dec_c)
    vt = to_xyz(ra_t, dec_t)
    # Chunked max dot product -> min angular separation
    max_dot = -1.0
    for i in range(0, len(vc), 2000):
        dots = vc[i:i+2000] @ vt.T
        m = float(dots.max())
        if m > max_dot:
            max_dot = m
    min_sep_deg = float(np.degrees(np.arccos(np.clip(max_dot, -1.0, 1.0))))

    variants = ["A", "B", "C", "A_allG", "A_dens", "B_dens"]
    # Extract control arrays (all 3 controls per cluster)
    def get_ctrl(sub, var):
        arrs = [clean_val(sub[f"zc_{var}{k}"].values) for k in range(3)]
        return np.concatenate(arrs)
    def get_cl(sub, var):
        return clean_val(sub[f"z_{var}"].values)

    cal_ctrl = {v: get_ctrl(cal, v) for v in variants}
    tst_ctrl = {v: get_ctrl(tst, v) for v in variants}
    tst_cl   = {v: get_cl(tst, v) for v in variants}

    # Calibrated unions: score = max_{m in S} F_m^{cal}(z_m)
    unions = {
        "U_AB": ["A", "B"],
        "U_BC": ["B", "C"],
        "U_AC": ["A", "C"],
        "U_ABC": ["A", "B", "C"],
    }
    for uname, members in unions.items():
        cal_u_ctrl = np.max(np.vstack([empirical_cdf_on_cal(cal_ctrl[m], cal_ctrl[m]) for m in members]), axis=0)
        tst_u_ctrl = np.max(np.vstack([empirical_cdf_on_cal(cal_ctrl[m], tst_ctrl[m]) for m in members]), axis=0)
        tst_u_cl   = np.max(np.vstack([empirical_cdf_on_cal(cal_ctrl[m], tst_cl[m]) for m in members]), axis=0)
        cal_ctrl[uname] = cal_u_ctrl
        tst_ctrl[uname] = tst_u_ctrl
        tst_cl[uname]   = tst_u_cl

    all_methods = variants + list(unions.keys())

    # Sky blocks in test set for paired bootstrap
    blocks = sky_block_id(tst["l"].values, tst["b"].values, block_deg=15.0)
    uniq_blocks = np.unique(blocks)
    block_idx_cl = [np.where(blocks == b)[0] for b in uniq_blocks]
    # Controls for test cluster i are at indices i, i+N, i+2N in tst_ctrl
    N_tst = len(tst)
    block_idx_ctrl = [np.concatenate([ix, ix + N_tst, ix + 2 * N_tst]) for ix in block_idx_cl]

    rng = np.random.default_rng(seed)
    boot_draws = rng.integers(0, len(uniq_blocks), size=(n_boot, len(uniq_blocks)))

    out = {
        "split": label,
        "n_cal_clusters": int(len(cal)),
        "n_cal_controls": int(3 * len(cal)),
        "n_test_clusters": int(len(tst)),
        "n_test_controls": int(3 * len(tst)),
        "n_test_sky_blocks_15deg": int(len(uniq_blocks)),
        "min_pairwise_sep_cal_test_deg": round(min_sep_deg, 4),
        "fpr": {}
    }

    for fpr in [0.01, 0.05]:
        f_key = str(fpr)
        res_f = {"methods": {}, "gains_pp": {}, "subsets": {}}
        det_cl = {}
        det_ctrl = {}
        for m in all_methods:
            thr = float(np.quantile(cal_ctrl[m], 1.0 - fpr))
            d_cl = (tst_cl[m] > thr).astype(np.int8)
            d_ct = (tst_ctrl[m] > thr).astype(np.int8)
            det_cl[m] = d_cl
            det_ctrl[m] = d_ct

            # Per-block sums for fast exact block bootstrap
            b_cl_sum = np.array([d_cl[ix].sum() for ix in block_idx_cl], dtype=np.float64)
            b_cl_n   = np.array([len(ix) for ix in block_idx_cl], dtype=np.float64)
            b_ct_sum = np.array([d_ct[ix].sum() for ix in block_idx_ctrl], dtype=np.float64)
            b_ct_n   = np.array([len(ix) for ix in block_idx_ctrl], dtype=np.float64)

            boot_rec = b_cl_sum[boot_draws].sum(axis=1) / b_cl_n[boot_draws].sum(axis=1)
            boot_fpr = b_ct_sum[boot_draws].sum(axis=1) / b_ct_n[boot_draws].sum(axis=1)

            res_f["methods"][m] = {
                "cal_threshold": round(thr, 6),
                "test_recall_k": int(d_cl.sum()),
                "test_recall_n": int(len(d_cl)),
                "test_recall_pct": round(100.0 * float(d_cl.mean()), 3),
                "test_recall_ci95_pct": [round(100.0 * float(np.quantile(boot_rec, 0.025)), 3),
                                         round(100.0 * float(np.quantile(boot_rec, 0.975)), 3)],
                "test_ctrl_exc_k": int(d_ct.sum()),
                "test_ctrl_exc_n": int(len(d_ct)),
                "test_ctrl_exc_pct": round(100.0 * float(d_ct.mean()), 3),
                "test_ctrl_exc_ci95_pct": [round(100.0 * float(np.quantile(boot_fpr, 0.025)), 3),
                                           round(100.0 * float(np.quantile(boot_fpr, 0.975)), 3)],
            }

        # Paired gains in percentage points with paired sky-block bootstrap 95% CIs
        pairs = [("A", "B"), ("B", "C"), ("A", "C"), ("A_allG", "A"), ("C", "U_BC"), ("C", "U_AC"), ("C", "U_ABC"), ("A", "A_dens"), ("B", "B_dens")]
        for m1, m2 in pairs:
            diff_cl = (det_cl[m2] - det_cl[m1]).astype(np.float64)
            b_diff = np.array([diff_cl[ix].sum() for ix in block_idx_cl], dtype=np.float64)
            b_n    = np.array([len(ix) for ix in block_idx_cl], dtype=np.float64)
            boot_g = 100.0 * (b_diff[boot_draws].sum(axis=1) / b_n[boot_draws].sum(axis=1))
            point_g = 100.0 * float(diff_cl.mean())
            res_f["gains_pp"][f"{m1}_to_{m2}"] = {
                "gain_pp": round(point_g, 3),
                "ci95_pp": [round(float(np.quantile(boot_g, 0.025)), 3),
                            round(float(np.quantile(boot_g, 0.975)), 3)],
                "m2_only_k": int(((det_cl[m2] == 1) & (det_cl[m1] == 0)).sum()),
                "m1_only_k": int(((det_cl[m1] == 1) & (det_cl[m2] == 0)).sum()),
                "both_k": int(((det_cl[m1] == 1) & (det_cl[m2] == 1)).sum()),
            }

        # Subsets on Test: HR2024 Type o (likely bound OC), slices, richness N
        def subset_summary(mask_sub):
            n_s = int(mask_sub.sum())
            if n_s == 0:
                return {"n": 0}
            d = {"n": n_s}
            for m in ["A", "B", "C", "U_ABC"]:
                k = int(det_cl[m][mask_sub].sum())
                d[m] = {"k": k, "pct": round(100.0 * k / n_s, 2)}
            d["A_to_B_pp"] = round(d["B"]["pct"] - d["A"]["pct"], 2)
            d["B_to_C_pp"] = round(d["C"]["pct"] - d["B"]["pct"], 2)
            return d

        res_f["subsets"]["HR2024_bound_OC"] = subset_summary((tst["type2024"] == "o").values)
        res_f["subsets"]["HR2024_HQ_OC"]    = subset_summary(tst["hq_oc_2024"].values.astype(bool))
        for sl_name in ["far", "mid", "near"]:
            res_f["subsets"][f"slice_{sl_name}"] = subset_summary((tst["slice"] == sl_name).values)
        for lo, hi, lbl in [(0, 50, "N<=50"), (50, 100, "N_51_100"), (100, 300, "N_101_300"), (300, 1000, "N_301_1000"), (1000, 1e9, "N>1000")]:
            res_f["subsets"][lbl] = subset_summary(((tst["n"] > lo) & (tst["n"] <= hi)).values)

        out["fpr"][f_key] = res_f
    return out

def main():
    t0 = time.time()
    print("Loading maps and catalogues...", flush=True)
    cl = bd.load_clusters(BLURDIAG_OUT)
    cl = cl.dropna(subset=["pmra", "pmdec"]).reset_index(drop=True)
    g = SkyCoord(ra=cl["ra"].values * u.deg, dec=cl["dec"].values * u.deg).galactic
    cl["l"] = g.l.deg; cl["b"] = g.b.deg

    cnt_full = np.load(SRC / "counts_full.npy")
    valid = cnt_full > 0
    def load_npz_dict(path):
        with np.load(path) as f:
            return {k: f[k] for k in f.files}
    zA = load_npz_dict(OUT / "z_A_matched.npz")
    zB = load_npz_dict(OUT / "z_B_slices.npz")
    zC = load_npz_dict(OUT_V5 / "pm_zmax.npz")
    zA_allG = load_npz_dict(OUT_V5 / "z_counts.npz")
    zA_dens = load_npz_dict(OUT / "z_A_matched_density.npz")
    zB_dens = load_npz_dict(OUT / "z_B_slices_density.npz")

    # Join HR2024 types from Step 1 audit
    st1 = pd.read_csv(STEP1 / "cluster_eval_with_types.csv")
    t24_col = "Type24"
    type2024_map = dict(zip(st1["idx"], st1[t24_col]))
    # Check column names for HQ OC in st1
    hq_col = [c for c in st1.columns if "hq" in c.lower() or "high" in c.lower()]
    print("Step 1 columns:", list(st1.columns), flush=True)

    rng = np.random.default_rng(17)

    def measure_all(ra, dec, si, rad, pmra, pmde):
        rr, cc = pm.ang_patch_list(ra, dec, rad)
        if len(rr) == 0:
            return {k: np.nan for k in ["A","B","C","A_allG","A_dens","B_dens"]}, 0.0
        fd = float(valid[rr, cc].mean())
        sl = pm.SLICES[si]
        tol = max(1.5 * pm.bw(si), 0.5)
        k_ = int(np.argmin([abs(math.log(max(rad / 1.5, 1 / 12)) - math.log(s)) for s in sl[4]]))
        s = sl[4][k_]
        skey = f"s{s:.3f}"
        bkey = f"z_{sl[0]}_{k_}"

        def mmax(arr):
            v = arr[rr, cc]
            return float(np.nanmax(v)) if np.isfinite(v).any() else -np.inf

        # C: pm-sliced with exact v5 pm-match tolerance
        z = zC[bkey][rr, cc]; a = zC[f"a_{sl[0]}_{k_}"][rr, cc].astype(int)
        h = sl[3]
        pi_ = -h + (a // pm.NB + 0.5) * pm.bw(si); pj_ = -h + (a % pm.NB + 0.5) * pm.bw(si)
        okpm = (a >= 0) & (np.abs(pi_ - pmra) <= tol) & (np.abs(pj_ - pmde) <= tol) & np.isfinite(z)
        zc_val = float(z[okpm].max()) if okpm.any() else -np.inf

        vals = {
            "A": mmax(zA[skey]),
            "B": mmax(zB[bkey]),
            "C": zc_val,
            "A_allG": mmax(zA_allG[skey]),
            "A_dens": mmax(zA_dens[skey]),
            "B_dens": mmax(zB_dens[bkey]),
        }
        return vals, fd

    recs = []
    for idx, r in cl.iterrows():
        si = pm.slice_of(r["plx"])
        h = pm.SLICES[si][3]
        if abs(r["pmra"]) > h or abs(r["pmdec"]) > h:
            continue
        rad = min(max(float(r["r50"]), 1 / 6), 0.6)
        vals, fd = measure_all(r["ra"], r["dec"], si, rad, r["pmra"], r["pmdec"])
        ctl_vals = []
        ctl_coords = []
        for _ in range(3):
            dl = rng.uniform(2, 10) * rng.choice([-1, 1])
            c = SkyCoord(l=(r["l"] + dl) * u.deg, b=r["b"] * u.deg, frame="galactic").icrs
            v_c, fd_c = measure_all(c.ra.deg, c.dec.deg, si, rad, r["pmra"], r["pmdec"])
            ctl_vals.append((v_c, fd_c))
            ctl_coords.append((float(c.ra.deg), float(c.dec.deg), float((r["l"] + dl) % 360.0), float(r["b"])))

        rec = {
            "idx": int(idx), "name": r["name"], "ra": float(r["ra"]), "dec": float(r["dec"]),
            "l": float(r["l"]), "b": float(r["b"]), "n": float(r["n"]), "dist": float(r["dist"]),
            "plx": float(r["plx"]), "r50": float(r["r50"]), "slice": pm.SLICES[si][0],
            "frac_data": fd, "type2024": type2024_map.get(int(idx), ""),
        }
        for k, v in vals.items():
            rec[f"z_{k}"] = v
        for ck in range(3):
            v_c, fd_c = ctl_vals[ck]
            rec[f"fdc{ck}"] = fd_c
            rec[f"ctl_ra{ck}"], rec[f"ctl_dec{ck}"], rec[f"ctl_l{ck}"], rec[f"ctl_b{ck}"] = ctl_coords[ck]
            for k, v in v_c.items():
                rec[f"zc_{k}{ck}"] = v
        recs.append(rec)
        if len(recs) % 2000 == 0:
            print(f"  Scored {len(recs)} clusters ({time.time()-t0:.1f}s)...", flush=True)

    df = pd.DataFrame(recs)
    # Add HQ OC flag from HR2024 TSV
    hr24 = pd.read_csv(STEP1 / "hunt_reffert_2024_clusters.tsv", sep="\t", comment="#")
    # Match via st1's ID or Name
    if "hq_oc" in st1.columns:
        hq_map = dict(zip(st1["idx"], st1["hq_oc"]))
    elif "is_hq_oc" in st1.columns:
        hq_map = dict(zip(st1["idx"], st1["is_hq_oc"]))
    else:
        # Compute directly if columns exist in st1
        if "CMDCl50_24" in st1.columns and "CST24" in st1.columns:
            hq_map = dict(zip(st1["idx"], (st1[t24_col] == "o") & (st1["CMDCl50_24"] > 0.5) & (st1["CST24"] > 5.0)))
        else:
            hq_map = {int(i): False for i in df["idx"]}
    df["hq_oc_2024"] = df["idx"].map(hq_map).fillna(False).astype(bool)

    # Verify exact match with out_v5\cluster_eval.csv
    v5_eval = pd.read_csv(OUT_V5 / "cluster_eval.csv")
    diff_c = np.max(np.abs(clean_val(df["z_C"].values) - clean_val(v5_eval["z_pm"].values)))
    diff_a = np.max(np.abs(clean_val(df["z_A_allG"].values) - clean_val(v5_eval["z_counts"].values)))
    print(f"Verification vs v5 cluster_eval.csv: max |diff z_C|={diff_c:.2e}, max |diff z_A_allG|={diff_a:.2e}", flush=True)

    # Apply Step 1 polar exclusion: |dec| <= 85 deg for cluster and all 3 controls
    polar_excl = (df["dec"].abs() > 85.0) | (df["ctl_dec0"].abs() > 85.0) | (df["ctl_dec1"].abs() > 85.0) | (df["ctl_dec2"].abs() > 85.0)
    n_polar = int(polar_excl.sum())
    df_clean = df[~polar_excl & (df["frac_data"] >= 0.8)].copy().reset_index(drop=True)
    print(f"Evaluated clusters: {len(df)}, polar-excluded (|dec|>85): {n_polar}, kept: {len(df_clean)}", flush=True)

    # Compute signed angular distance to separating great circle l=0/180 for cluster + all 3 controls
    thetas = np.column_stack([
        signed_great_circle_dist_deg(df_clean["l"].values, df_clean["b"].values),
        signed_great_circle_dist_deg(df_clean["ctl_l0"].values, df_clean["ctl_b0"].values),
        signed_great_circle_dist_deg(df_clean["ctl_l1"].values, df_clean["ctl_b1"].values),
        signed_great_circle_dist_deg(df_clean["ctl_l2"].values, df_clean["ctl_b2"].values),
    ])
    G_GUARD = 10.6  # > 10.0 deg (3*sigma_bg at 40') + 0.6 deg max aperture -> min sep >= 21.2 deg
    in_pos = np.all(thetas > G_GUARD, axis=1)
    in_neg = np.all(thetas < -G_GUARD, axis=1)
    in_guard = ~(in_pos | in_neg)
    df_clean["region"] = np.where(in_pos, "cal_east", np.where(in_neg, "test_west", "guard"))
    print(f"Region split (guard half-width={G_GUARD} deg): cal_east={int(in_pos.sum())}, test_west={int(in_neg.sum())}, guard={int(in_guard.sum())}", flush=True)

    df_clean.to_csv(OUT / "ablation_scores.csv", index=False)

    # Primary split: Cal = east (l in ~11..169), Test = west (l in ~191..349)
    res_primary = run_split_eval(df_clean, in_pos, in_neg, "primary_calEast_testWest", n_boot=2000, seed=42)
    # Reverse cross-check: Cal = west, Test = east
    res_reverse = run_split_eval(df_clean, in_neg, in_pos, "reverse_calWest_testEast", n_boot=2000, seed=43)

    summary = {
        "n_total_evaluated": int(len(df)),
        "n_polar_excluded_abs_dec_gt_85": n_polar,
        "n_after_polar_filter": int(len(df_clean)),
        "guard_half_width_deg": G_GUARD,
        "n_guard_excluded": int(in_guard.sum()),
        "verify_max_diff_v5_zC": float(diff_c),
        "verify_max_diff_v5_zA_allG": float(diff_a),
        "primary": res_primary,
        "reverse": res_reverse,
    }
    json.dump(summary, open(OUT / "step2_ablation_results.json", "w"), indent=2)

    # Print key numbers
    for name, res in [("PRIMARY (Cal East -> Test West)", res_primary), ("REVERSE (Cal West -> Test East)", res_reverse)]:
        print(f"\n=== {name} ===", flush=True)
        print(f"Cal: {res['n_cal_clusters']} cl ({res['n_cal_controls']} ctrl) | Test: {res['n_test_clusters']} cl ({res['n_test_controls']} ctrl) | Min sep: {res['min_pairwise_sep_cal_test_deg']:.2f} deg | Blocks: {res['n_test_sky_blocks_15deg']}", flush=True)
        for fk in ["0.01", "0.05"]:
            print(f"  -- Target FPR {float(fk)*100:.0f}% --", flush=True)
            for m in ["A_allG", "A", "B", "C", "U_BC", "U_AC", "U_ABC", "A_dens", "B_dens"]:
                r = res["fpr"][fk]["methods"][m]
                print(f"    {m:7s}: recall={r['test_recall_pct']:6.2f}% ({r['test_recall_k']}/{r['test_recall_n']}) 95%CI={r['test_recall_ci95_pct']} | ctrl_exc={r['test_ctrl_exc_pct']:5.2f}% ({r['test_ctrl_exc_k']}/{r['test_ctrl_exc_n']})", flush=True)
            for gkey in ["A_to_B", "B_to_C", "A_to_C", "C_to_U_ABC", "A_to_A_dens", "B_to_B_dens"]:
                g = res["fpr"][fk]["gains_pp"][gkey]
                print(f"    Gain {gkey:11s}: {g['gain_pp']:+6.2f} pp  95%CI={g['ci95_pp']} (only2={g['m2_only_k']}, only1={g['m1_only_k']}, both={g['both_k']})", flush=True)

    # Plot primary comparison figure for Step 2
    fig, axes = plt.subplots(1, 2, figsize=(11.5, 4.6))
    for ax_i, fk in enumerate(["0.01", "0.05"]):
        ax = axes[ax_i]
        ms = ["A_allG", "A", "B", "C", "U_ABC"]
        lbls = ["A (v5 all-G)", "A (counts,\nmatched G<19)", "B (+ parallax\nslices)", "C (+ proper\nmotion bins)", "Calibrated\nUnion A∪B∪C"]
        vals = [res_primary["fpr"][fk]["methods"][m]["test_recall_pct"] for m in ms]
        cis = [res_primary["fpr"][fk]["methods"][m]["test_recall_ci95_pct"] for m in ms]
        yerr_lo = [v - c[0] for v, c in zip(vals, cis)]
        yerr_hi = [c[1] - v for v, c in zip(vals, cis)]
        colors = ["#b0b8c1", "#7b8a99", "#4f94cd", "#1f6fb4", "#2e8b57"]
        x = np.arange(len(ms))
        bars = ax.bar(x, vals, yerr=[yerr_lo, yerr_hi], capsize=4, color=colors, edgecolor="#222", linewidth=0.6)
        for xi, v, m in zip(x, vals, ms):
            exc = res_primary["fpr"][fk]["methods"][m]["test_ctrl_exc_pct"]
            ax.text(xi, v + yerr_hi[xi] + 1.0, f"{v:.1f}%\n(ctrl {exc:.2f}%)", ha="center", va="bottom", fontsize=8)
        ax.set_xticks(x); ax.set_xticklabels(lbls, fontsize=8.5)
        ax.set_ylabel("Held-out Test Recall (%)")
        ax.set_title(f"Target Calibration Control FPR = {int(float(fk)*100)}% (n={res_primary['n_test_clusters']:,})")
        ax.set_ylim(0, max(vals) + 12)
        ax.spines[["top", "right"]].set_visible(False)
    fig.suptitle("Step 2: Three-Way Ablation on Spatially Separated Held-Out Hemisphere (Min Sep ≥ 21.2°)", fontsize=11)
    fig.tight_layout()
    fig.savefig(OUT / "fig_step2_ablation.png", dpi=200)
    plt.close(fig)
    print(f"\nDone Step 2 evaluation in {time.time()-t0:.1f}s.", flush=True)

if __name__ == "__main__":
    main()



