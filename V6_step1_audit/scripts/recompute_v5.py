"""Step 1: recompute v5 recovery, thresholds, AUC and Tables 3/4 from cluster_eval.csv (read-only input)."""
import json, sys
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu
src = sys.argv[1]; outdir = sys.argv[2]
d = pd.read_csv(src)
ok = d[d["frac_data"] >= 0.8].copy()
cpm = np.concatenate([ok[f"zc_pm{k}"].values[ok[f"fdc{k}"].values >= 0.8] for k in range(3)])
ccn = np.concatenate([ok[f"zc_cnt{k}"].values[ok[f"fdc{k}"].values >= 0.8] for k in range(3)])
cpm = np.where(np.isfinite(cpm), cpm, -1e9); ccn = np.where(np.isfinite(ccn), ccn, -1e9)
zp = np.where(np.isfinite(ok["z_pm"]), ok["z_pm"], -1e9); zn = np.where(np.isfinite(ok["z_counts"]), ok["z_counts"], -1e9)
auc = lambda a, b: float(mannwhitneyu(a, b).statistic / (len(a) * len(b)))
res = {"n_clusters_in_csv": int(len(d)), "n_clusters_evaluated": int(len(ok)), "n_controls": int(len(cpm)),
       "controls_excluded_frac_data_lt_0.8": int(sum((ok[f"fdc{k}"].values < 0.8).sum() for k in range(3))),
       "clusters_excluded_frac_data_lt_0.8": int((d["frac_data"] < 0.8).sum()),
       "frac_data_min": float(d.frac_data.min()),
       "AUC_pm": auc(zp, cpm), "AUC_counts": auc(zn, ccn),
       "clusters_zpm_neginf": int(np.isneginf(ok.z_pm).sum()), "clusters_zcnt_neginf": int(np.isneginf(ok.z_counts).sum()),
       "controls_pm_neginf": int((cpm == -1e9).sum()), "controls_cnt_neginf": int((ccn == -1e9).sum()),
       "at_fpr": {}}
for fpr in [0.01, 0.05]:
    tp = float(np.quantile(cpm, 1 - fpr)); tn = float(np.quantile(ccn, 1 - fpr))
    ok[f"det_pm_{fpr}"] = zp > tp; ok[f"det_cnt_{fpr}"] = zn > tn
    rowd = {"thr_pm": tp, "thr_counts": tn,
            "n_det_pm": int((zp > tp).sum()), "n_det_cnt": int((zn > tn).sum()),
            "TPR_pm": float((zp > tp).mean()), "TPR_counts": float((zn > tn).mean()),
            "TPR_either": float(((zp > tp) | (zn > tn)).mean()),
            "ctrl_exceed_pm": float((cpm > tp).mean()), "ctrl_exceed_cnt": float((ccn > tn).mean()),
            "ctrl_equal_thr_pm": int((cpm == tp).sum()), "ctrl_equal_thr_cnt": int((ccn == tn).sum())}
    for col, edges in [("n", [0, 50, 100, 300, 1000, 1e9]), ("dist", [0, 500, 1000, 2000, 4000, 1e6])]:
        okk = ok[ok[col].notna()]
        rowd[f"by_{col}"] = {str(k): [float(v[f"det_pm_{fpr}"].mean()), float(v[f"det_cnt_{fpr}"].mean()), int(len(v)),
                                     int(v[f"det_pm_{fpr}"].sum()), int(v[f"det_cnt_{fpr}"].sum())]
                             for k, v in okk.groupby(pd.cut(okk[col], edges), observed=True)}
    rowd["by_slice"] = {k: [float(v[f"det_pm_{fpr}"].mean()), float(v[f"det_cnt_{fpr}"].mean()), int(len(v))]
                        for k, v in ok.groupby("slice")}
    res["at_fpr"][str(fpr)] = rowd
    ok[["idx", "name", f"det_pm_{fpr}", f"det_cnt_{fpr}"]].to_csv(f"{outdir}/detections_fpr{int(fpr*100)}.csv", index=False) if fpr == 0.01 else None
json.dump(res, open(f"{outdir}/recomputed_eval_results.json", "w"), indent=1)
print(json.dumps({k: v for k, v in res.items() if k != "at_fpr"}, indent=0))
for f, r in res["at_fpr"].items():
    print(f, {k: v for k, v in r.items()})
