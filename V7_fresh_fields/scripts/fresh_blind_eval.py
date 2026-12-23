r"""Fresh-field blind injection evaluation (V7 fresh-field confirmation).
Imports the step 3 functions unchanged from V6_step3_blind\scripts\step3_blind_eval.py (read only).
Runs the frozen settings on the 6 new fields: original (uninjected) fields and 6 realizations x 4 injected groups.
Writes only into V7_fresh_fields. Does not write bytecode into the step 3 folder."""
import sys
sys.dont_write_bytecode = True
import json, math, time
from pathlib import Path
import numpy as np
import pandas as pd

sys.path.insert(0, r"F:\PaperSubmissions2026\GaiaBlur\V6_step3_blind\scripts")
import step3_blind_eval as s3

OUT = Path(r"F:\PaperSubmissions2026\GaiaBlur\V7_fresh_fields")
CACHE = OUT / "fields_cache"
HR23 = s3.HR23
CORE_AREA = s3.CORE_AREA
FROZEN_GB = s3.FROZEN_GB
FROZEN_HDB = s3.FROZEN_HDB

def main():
    t0 = time.time()
    manifest = pd.read_csv(OUT / "fresh_field_manifest.csv")
    hr_df = pd.read_csv(HR23)
    print(f"=== FRESH-FIELD BLIND EVALUATION (STARTED {time.strftime('%Y-%m-%d %H:%M:%S')}) ===", flush=True)
    print(f"Frozen GaiaBlur: {FROZEN_GB}", flush=True)
    print(f"Frozen HDBSCAN : {FROZEN_HDB}", flush=True)
    orig_rows, cand_rows, perf_rows, inj_manifest_rows, per_inj_rows = [], [], [], [], []

    print("\n--- PART A: original (uninjected) new fields ---", flush=True)
    for _, row in manifest.iterrows():
        fid = row["id"]; split = row["split"]; regime = row["regime"]
        z = np.load(CACHE / f"{fid}.npz")
        stars = {k: z[k] for k in z.files}
        hr_list = s3.load_hr23_in_field(hr_df, float(row["ra0"]), float(row["dec0"]), half_deg=1.5)
        n_hr_core = sum(1 for h in hr_list if h["in_core"])
        gb_c, gb_dt, gb_mem, gb_raw = s3.run_gaiablur_local(stars, FROZEN_GB["min_exc"], FROZEN_GB["bg_factor"], FROZEN_GB["z_floor"])
        _, _, gb_hr = s3.match_candidates_1to1(gb_c, [], hr_list)
        hdb_c, hdb_dt, hdb_mem, hdb_raw, hdb_sub, hdb_sub_sl = s3.run_hdbscan_local(
            stars, FROZEN_HDB["mcs"], FROZEN_HDB["ms"], FROZEN_HDB["scale_mode"], FROZEN_HDB["score_mode"], FROZEN_HDB["cap"])
        _, _, hdb_hr = s3.match_candidates_1to1(hdb_c, [], hr_list)
        gb_hr_hits = sum(1 for h in gb_hr if h != ""); hdb_hr_hits = sum(1 for h in hdb_hr if h != "")
        orig_rows.append({"field_id": fid, "split": split, "regime": regime, "n_core_stars": int(row["n_stars_core_g19_plx01"]),
            "hr23_in_core": n_hr_core, "hr23_within_1p5deg": len(hr_list),
            "gb_raw": gb_raw, "gb_merged": len(gb_c), "gb_w_deg2": round(len(gb_c) / CORE_AREA, 3),
            "gb_hr23_cands": gb_hr_hits, "gb_hr23_uniq": len(set(h for h in gb_hr if h != "")),
            "gb_dt_s": round(gb_dt, 2), "gb_peak_mb": round(gb_mem, 1),
            "hdb_raw": hdb_raw, "hdb_merged": len(hdb_c), "hdb_w_deg2": round(len(hdb_c) / CORE_AREA, 3),
            "hdb_hr23_cands": hdb_hr_hits, "hdb_hr23_uniq": len(set(h for h in hdb_hr if h != "")),
            "hdb_dt_s": round(hdb_dt, 2), "hdb_peak_mb": round(hdb_mem, 1), "hdb_subsampled_tiles": hdb_sub})
        for meth, cc, hh in [("gaiablur_tuned", gb_c, gb_hr), ("hdbscan_tuned", hdb_c, hdb_hr)]:
            for rk, c in enumerate(cc):
                cand_rows.append({"run_type": "original", "field_id": fid, "split": split, "regime": regime, "realization": -1,
                                  "method": meth, "rank": rk, "score": c["score"], "slice": c["slice_name"],
                                  "x": c["x"], "y": c["y"], "pmra": c["pmra"], "pmdec": c["pmdec"], "parallax": c["parallax"],
                                  "matched_inj": "", "matched_hr23": hh[rk]})
        print(f"  {fid:15s} ({regime:14s}) | HR23_core={n_hr_core:2d} | GB: {len(gb_c):3d} cands ({gb_hr_hits:2d} HR23, {gb_dt:4.1f}s) | HDB: {len(hdb_c):3d} cands ({hdb_hr_hits:2d} HR23, {hdb_dt:5.1f}s, sub={hdb_sub})", flush=True)
        pd.DataFrame(orig_rows).to_csv(OUT / "fresh_original_fields_summary.csv", index=False)
        pd.DataFrame(cand_rows).to_csv(OUT / "fresh_per_candidate_results.csv", index=False)

        print(f"--- PART B: injected runs for {fid} ---", flush=True)
        reals = s3.generate_field_injections(fid, regime, split, stars, n_realizations=6)
        for r_idx, groups, syn in reals:
            inj_manifest_rows.extend(groups)
            comb = {k: np.concatenate([stars[k], syn[k]]) for k in syn.keys()}
            gb_c, gb_dt, gb_mem, gb_raw = s3.run_gaiablur_local(comb, FROZEN_GB["min_exc"], FROZEN_GB["bg_factor"], FROZEN_GB["z_floor"])
            gb_m, gb_ci, gb_ch = s3.match_candidates_1to1(gb_c, groups, hr_list)
            hdb_c, hdb_dt, hdb_mem, hdb_raw, hdb_sub, hdb_sub_sl = s3.run_hdbscan_local(
                comb, FROZEN_HDB["mcs"], FROZEN_HDB["ms"], FROZEN_HDB["scale_mode"], FROZEN_HDB["score_mode"], FROZEN_HDB["cap"])
            hdb_m, hdb_ci, hdb_ch = s3.match_candidates_1to1(hdb_c, groups, hr_list)
            perf_rows.append({"field_id": fid, "regime": regime, "realization": r_idx,
                "gb_dt_s": round(gb_dt, 3), "gb_peak_mb": round(gb_mem, 2), "gb_raw": gb_raw, "gb_merged": len(gb_c),
                "hdb_dt_s": round(hdb_dt, 3), "hdb_peak_mb": round(hdb_mem, 2), "hdb_raw": hdb_raw, "hdb_merged": len(hdb_c),
                "hdb_subsampled_tiles": hdb_sub, "hdb_subsampled_slices": ",".join(hdb_sub_sl)})
            for g, mg, mh in zip(groups, gb_m, hdb_m):
                rec = dict(g)
                rec.update({"gb_matched": mg["matched"], "gb_rank": mg["best_rank"], "gb_score": mg["best_score"], "gb_sep": mg["best_sep"], "gb_dup": mg["n_dup"],
                            "hdb_matched": mh["matched"], "hdb_rank": mh["best_rank"], "hdb_score": mh["best_score"], "hdb_sep": mh["best_sep"], "hdb_dup": mh["n_dup"],
                            "hdb_subsampled_tiles": hdb_sub})
                per_inj_rows.append(rec)
            for meth, cc, ci, ch in [("gaiablur_tuned", gb_c, gb_ci, gb_ch), ("hdbscan_tuned", hdb_c, hdb_ci, hdb_ch)]:
                for rk, c in enumerate(cc):
                    cand_rows.append({"run_type": "injected", "field_id": fid, "split": split, "regime": regime, "realization": r_idx,
                                      "method": meth, "rank": rk, "score": c["score"], "slice": c["slice_name"],
                                      "x": c["x"], "y": c["y"], "pmra": c["pmra"], "pmdec": c["pmdec"], "parallax": c["parallax"],
                                      "matched_inj": ci[rk], "matched_hr23": ch[rk]})
            print(f"  {fid:15s} R{r_idx} | GB: {sum(m['matched'] for m in gb_m)}/4 ({len(gb_c):3d} cands, {gb_dt:4.1f}s) | HDB: {sum(m['matched'] for m in hdb_m)}/4 ({len(hdb_c):3d} cands, {hdb_dt:5.1f}s, sub={hdb_sub})", flush=True)
            pd.DataFrame(inj_manifest_rows).to_csv(OUT / "fresh_injection_manifest.csv", index=False)
            pd.DataFrame(per_inj_rows).to_csv(OUT / "fresh_per_injection_results.csv", index=False)
            pd.DataFrame(cand_rows).to_csv(OUT / "fresh_per_candidate_results.csv", index=False)
            pd.DataFrame(perf_rows).to_csv(OUT / "fresh_runtime_memory_summary.csv", index=False)
        del stars
    print(f"\nFinished in {time.time()-t0:.1f}s.", flush=True)

if __name__ == "__main__":
    main()

