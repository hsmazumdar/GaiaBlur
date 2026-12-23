import math
import numpy as np, pandas as pd
from scipy import stats
pf = pd.read_csv("summary_per_field.csv")
rows = []
for rule in ["excl_known", "count_known"]:
    for w in ["0.5", "1.0", "2.0", "3.0", "5.0", "full"]:
        s = pf[(pf.rule == rule) & (pf.w.astype(str) == w)]
        fd = s.diff_pp.to_numpy(float); n = len(fd)
        rng = np.random.default_rng(20261223)
        b = fd[rng.integers(0, n, size=(10000, n))].mean(1)
        se = fd.std(ddof=1) / math.sqrt(n); tc = stats.t.ppf(0.975, n - 1)
        rows.append({"rule": rule, "w": w, "n_fields": n, "n_inj": int(s.n_inj.sum()), "gb_k": int(s.gb_k.sum()), "hdb_k": int(s.hdb_k.sum()),
                     "pooled_diff_pp": round(100 * (s.gb_k.sum() - s.hdb_k.sum()) / s.n_inj.sum(), 2),
                     "mean_field_diff_pp": round(fd.mean(), 2),
                     "field_boot_lo": round(np.percentile(b, 2.5), 2), "field_boot_hi": round(np.percentile(b, 97.5), 2),
                     "field_t_lo": round(fd.mean() - tc * se, 2), "field_t_hi": round(fd.mean() + tc * se, 2),
                     "fields_gb_ahead": int((fd > 0).sum()), "fields_tied": int((fd == 0).sum()), "fields_gb_behind": int((fd < 0).sum())})
df = pd.DataFrame(rows); df.to_csv("summary_combined_12_fields.csv", index=False)
pd.set_option("display.width", 250); print(df.to_string())
# sign test on fresh fields at W=1 primary
from scipy.stats import binomtest
s = pf[(pf.field_set == "fresh") & (pf.rule == "excl_known") & (pf.w.astype(str) == "1.0")]
print("fresh W1 excl sign test p (two-sided):", binomtest(int((s.diff_pp > 0).sum()), len(s), 0.5).pvalue)
# known-cluster composition of candidate lists
for fs, path in [("fresh", "fresh_per_candidate_results.csv"), ("step3", r"..\V6_step3_blind\per_candidate_results.csv")]:
    c = pd.read_csv(path); c["matched_hr23"] = c.matched_hr23.fillna("").astype(str); c["matched_inj"] = c.matched_inj.fillna("").astype(str)
    if fs == "step3":
        man = pd.read_csv(r"..\V6_step3_blind\field_manifest.csv"); c = c[c.field_id.isin(man[man.split == "held_out"].id)]
    ci = c[c.run_type == "injected"]
    for m, g in ci.groupby("method"):
        both = ((g.matched_hr23 != "") & (g.matched_inj != "")).sum()
        print(fs, m, "cands", len(g), "known", int((g.matched_hr23 != "").sum()), "assigned_inj", int((g.matched_inj != "").sum()), "known_and_assigned_inj", int(both), "per_deg2", round(len(g) / (36 * 4), 2))

