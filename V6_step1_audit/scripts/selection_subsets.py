"""V6 step 1: selection breakdown by catalogue type, open-cluster subset, HR2024 likely-bound subset.
Inputs are read-only. Writes only new files in V6_step1_audit."""
import json, numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
D = r"F:\PaperSubmissions2026\GaiaBlur\V6_step1_audit"
sel = pd.read_csv(D + r"\catalogue_selection.csv")
ev = pd.read_csv(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5\cluster_eval.csv")
hr24 = pd.read_csv(D + r"\hunt_reffert_2024_clusters.tsv", sep="\t", comment="#", skiprows=[1, 2], dtype=str, keep_default_na=False)
hr24.columns = [c.strip() for c in hr24.columns]
for c in hr24.columns: hr24[c] = hr24[c].str.strip()
hr24 = hr24[hr24.recno.str.isdigit()].copy()
for c in ["ID", "CST", "CMDCl50", "probJ", "RA_ICRS", "DE_ICRS"]:
    hr24[c] = pd.to_numeric(hr24[c], errors="coerce")
out = {}
sel["kept"] = sel["kept"].astype(str).str.lower().eq("true")
sel["out_pm"] = sel["out_pm"].astype(str).str.lower().eq("true")
tn = {"o": "open cluster", "m": "moving group", "g": "globular cluster"}
rows = []
for t, g in sel.groupby("Type"):
    rows.append({"Type": t, "label": tn.get(t, t), "catalogue": len(g), "excluded_pm_outside_slice": int((~g.kept).sum()),
                 "kept": int(g.kept.sum())})
rows.append({"Type": "all", "label": "all", "catalogue": len(sel), "excluded_pm_outside_slice": int((~sel.kept).sum()), "kept": int(sel.kept.sum())})
br = pd.DataFrame(rows)
br2 = sel.groupby(["Type", "slice"]).agg(catalogue=("kept", "size"), excluded=("out_pm", "sum"), kept=("kept", "sum")).reset_index()
br.to_csv(D + r"\selection_by_type.csv", index=False); br2.to_csv(D + r"\selection_by_type_slice.csv", index=False)
out["selection_by_type"] = br.to_dict("records"); out["selection_by_type_slice"] = br2.to_dict("records")
out["pm_null_in_catalogue"] = int(sel[["pmRA", "pmDE"]].isna().any(axis=1).sum())
out["parallax_below_0.10_assigned_far"] = int((sel.Plx < 0.10).sum())
# join eval to selection by idx = recno-1 (verified identical sequence)
sel["idx"] = sel.recno.astype(int) - 1
m = ev.merge(sel[["idx", "ID", "Type", "CST", "CMDCl50"]], on="idx", how="left", validate="1:1")
out["join_missing_type"] = int(m.Type.isna().sum())
# HR2024 by ID (internal cluster ID of Paper II)
h = hr24[["ID", "Name", "Type", "CST", "CMDCl50", "probJ", "Note"]].rename(columns={"Name": "Name24", "Type": "Type24", "CST": "CST24", "CMDCl50": "CMDCl50_24"})
m["ID"] = pd.to_numeric(m["ID"], errors="coerce")
m = m.merge(h, on="ID", how="left", validate="m:1")
out["hr24_rows"] = int(len(hr24)); out["hr24_type_counts"] = hr24.Type.value_counts().to_dict()
out["eval_matched_to_hr24_by_ID"] = int(m.Type24.notna().sum())
nm = m[m.Type24.notna()]
out["eval_ID_match_name_agrees"] = int((nm.name.str.strip() == nm.Name24.str.strip()).sum())
ct = pd.crosstab(m.Type, m.Type24.fillna("unmatched"), margins=True)
ct.to_csv(D + r"\crosstab_type2023_vs_type2024_evaluated.csv")
out["crosstab_2023_vs_2024_evaluated"] = ct.to_dict()

ok = m[m.frac_data >= 0.8].copy()
cpm = np.concatenate([ok[f"zc_pm{k}"].values[ok[f"fdc{k}"].values >= 0.8] for k in range(3)])
ccn = np.concatenate([ok[f"zc_cnt{k}"].values[ok[f"fdc{k}"].values >= 0.8] for k in range(3)])
cpm = np.where(np.isfinite(cpm), cpm, -1e9); ccn = np.where(np.isfinite(ccn), ccn, -1e9)
# v5 global thresholds (all controls), as in the paper
thr = {f: (float(np.quantile(cpm, 1 - f)), float(np.quantile(ccn, 1 - f))) for f in (0.01, 0.05)}
out["global_thresholds"] = {str(k): v for k, v in thr.items()}

def wilson(k, n, z=1.96):
    if n == 0: return (np.nan, np.nan)
    p = k / n; den = 1 + z*z/n; c = (p + z*z/(2*n)) / den; hh = z*np.sqrt(p*(1-p)/n + z*z/(4*n*n)) / den
    return c - hh, c + hh

subsets = {
 "all_evaluated": np.ones(len(ok), bool),
 "type_o_2023_open": (ok.Type == "o").values,
 "type_m_2023_moving_group": (ok.Type == "m").values,
 "type_g_2023_globular": (ok.Type == "g").values,
 "type_o_2024_bound_OC": (ok.Type24 == "o").values,
 "type_o_2024_bound_OC_highquality": ((ok.Type24 == "o") & (ok.CMDCl50_24 > 0.5) & (ok.CST24 > 5)).values,
 "type_m_2024_moving_group": (ok.Type24 == "m").values,
 "type_g_2024_globular": (ok.Type24 == "g").values,
 "2023_o_but_2024_not_o": ((ok.Type == "o") & (ok.Type24 != "o")).values,
}
res = []
for name, msk in subsets.items():
    s = ok[msk]
    zp = np.where(np.isfinite(s.z_pm), s.z_pm, -1e9); zn = np.where(np.isfinite(s.z_counts), s.z_counts, -1e9)
    row = {"subset": name, "n": int(len(s))}
    for f in (0.01, 0.05):
        tp, tc = thr[f]
        dp = zp > tp; dc = zn > tc
        row[f"det_pm_{int(f*100)}pct"] = int(dp.sum()); row[f"det_cnt_{int(f*100)}pct"] = int(dc.sum())
        row[f"TPR_pm_{int(f*100)}pct"] = float(dp.mean()) if len(s) else np.nan
        row[f"TPR_cnt_{int(f*100)}pct"] = float(dc.mean()) if len(s) else np.nan
        lo, hi = wilson(dp.sum(), len(s)); row[f"pm_{int(f*100)}pct_wilson"] = [round(lo, 4), round(hi, 4)]
        lo, hi = wilson(dc.sum(), len(s)); row[f"cnt_{int(f*100)}pct_wilson"] = [round(lo, 4), round(hi, 4)]
    # AUC against all v5 controls (global), and against the subset's own controls
    if len(s):
        row["AUC_pm_vs_all_controls"] = float(mannwhitneyu(zp, cpm).statistic / (len(zp) * len(cpm)))
        row["AUC_cnt_vs_all_controls"] = float(mannwhitneyu(zn, ccn).statistic / (len(zn) * len(ccn)))
        sp = np.concatenate([s[f"zc_pm{k}"].values[s[f"fdc{k}"].values >= 0.8] for k in range(3)])
        sc = np.concatenate([s[f"zc_cnt{k}"].values[s[f"fdc{k}"].values >= 0.8] for k in range(3)])
        sp = np.where(np.isfinite(sp), sp, -1e9); sc = np.where(np.isfinite(sc), sc, -1e9)
        row["n_own_controls"] = int(len(sp))
        row["AUC_pm_vs_own_controls"] = float(mannwhitneyu(zp, sp).statistic / (len(zp) * len(sp)))
        row["AUC_cnt_vs_own_controls"] = float(mannwhitneyu(zn, sc).statistic / (len(zn) * len(sc)))
        # thresholds recalibrated on the subset's own controls
        for f in (0.01, 0.05):
            t1 = float(np.quantile(sp, 1 - f)); t2 = float(np.quantile(sc, 1 - f))
            row[f"own_thr_pm_{int(f*100)}"] = t1; row[f"own_thr_cnt_{int(f*100)}"] = t2
            row[f"ownthr_TPR_pm_{int(f*100)}pct"] = float((zp > t1).mean()); row[f"ownthr_TPR_cnt_{int(f*100)}pct"] = float((zn > t2).mean())
    res.append(row)
R = pd.DataFrame(res)
R.to_csv(D + r"\subset_recovery.csv", index=False)
out["subsets"] = res
ok[["idx", "name", "Type", "Type24", "CMDCl50_24", "CST24", "probJ", "slice", "n", "dist", "z_pm", "z_counts"]].to_csv(D + r"\cluster_eval_with_types.csv", index=False)
json.dump(out, open(D + r"\selection_and_subsets.json", "w"), indent=1, default=str)
print(br.to_string()); print(br2.to_string()); print(ct.to_string())
print(json.dumps({k: v for k, v in out.items() if k not in ("selection_by_type", "selection_by_type_slice", "subsets")}, default=str))
cols = ["subset", "n", "det_pm_1pct", "TPR_pm_1pct", "det_cnt_1pct", "TPR_cnt_1pct", "det_pm_5pct", "TPR_pm_5pct", "det_cnt_5pct", "TPR_cnt_5pct",
        "AUC_pm_vs_all_controls", "AUC_cnt_vs_all_controls", "AUC_pm_vs_own_controls", "AUC_cnt_vs_own_controls", "ownthr_TPR_pm_1pct", "ownthr_TPR_cnt_1pct", "ownthr_TPR_pm_5pct", "ownthr_TPR_cnt_5pct"]
print(R[cols].round(4).to_string())
