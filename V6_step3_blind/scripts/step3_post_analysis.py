
"""Step 3 post-analysis (written 23 Dec 2026). Reads the blind-eval outputs and recomputes
matched-workload recall under several workload-matching rules. Writes only new files (suffix _post)."""
import json, math
from pathlib import Path
import numpy as np, pandas as pd

OUT = Path(r"F:\PaperSubmissions2026\GaiaBlur\V6_step3_blind")
AREA = 4.0
WS = [0.25, 0.5, 1.0, 1.5, 2.0, 3.0, 4.0, 5.0, 7.5, 10.0, 15.0, 20.0, 25.0]
KEYW = [1.0, 2.0, 5.0, 10.0]

cand = pd.read_csv(OUT / "per_candidate_results.csv")
inj = pd.read_csv(OUT / "per_injection_results.csv")
perf = pd.read_csv(OUT / "runtime_memory_summary.csv")
orig = pd.read_csv(OUT / "original_fields_summary.csv")

inj_c = cand[cand.run_type == "injected"].copy()
inj_c["matched_inj"] = inj_c["matched_inj"].fillna("").astype(str)
inj_c["matched_hr23"] = inj_c["matched_hr23"].fillna("").astype(str)

METHODS = {"gb": "gaiablur_tuned", "gb5": "gaiablur_v5", "hdb": "hdbscan_tuned"}
present = sorted(inj_c.method.unique())
print("methods present:", present)
# detect v5 method name if saved
for m in present:
    if "v5" in m: METHODS["gb5"] = m
if METHODS["gb5"] not in present:
    METHODS.pop("gb5")

def run_key(df):
    return list(zip(df.field_id, df.realization))

inj = inj.sort_values(["field_id", "realization"]).reset_index(drop=True)
# ensure inj order matches candidate run order? use inj_id mapping instead

def evaluate(method, w, rule):
    """Return dict inj_id -> detected, plus workload info."""
    c = inj_c[inj_c.method == METHODS[method]]
    runs = {(f, r): g.sort_values("score", ascending=False, kind="mergesort") for (f, r), g in c.groupby(["field_id", "realization"])}
    det = {}
    n_sel = 0; n_sel_hr = 0; n_sel_inj = 0
    sel_rows = []
    if rule == "global":
        allsc = np.sort(c.score.to_numpy())[::-1]
        kb = int(round(w * len(runs) * AREA))
        if kb >= len(allsc): thr = -np.inf
        else: thr = allsc[kb - 1]
        for key, g in runs.items():
            sel = g[g.score >= thr]
            sel_rows.append(sel)
    elif rule == "per_run":
        k = int(round(w * AREA))
        for key, g in runs.items():
            sel = g.iloc[:k]
            sel_rows.append(sel)
    elif rule == "per_field":
        for f, gg in c.groupby("field_id"):
            nr = gg.realization.nunique()
            kb = int(round(w * nr * AREA))
            allsc = np.sort(gg.score.to_numpy())[::-1]
            thr = -np.inf if kb >= len(allsc) else allsc[kb - 1]
            for key, g in runs.items():
                if key[0] != f: continue
                sel_rows.append(g[g.score >= thr])
    elif rule == "per_run_excl_known":
        # workload counted only over candidates not associated with a known HR23 system
        k = int(round(w * AREA))
        for key, g in runs.items():
            gk = g[g.matched_hr23 == ""]
            sel_rows.append(gk.iloc[:k])
    S = pd.concat(sel_rows) if sel_rows else c.iloc[:0]
    n_sel = len(S); n_sel_hr = int((S.matched_hr23 != "").sum()); n_sel_inj = int((S.matched_inj != "").sum())
    hits = set(S.matched_inj[S.matched_inj != ""])
    area = len(runs) * AREA
    return hits, {"n_selected": n_sel, "actual_w": n_sel / area, "sel_known_hr23": n_sel_hr, "sel_injected": n_sel_inj,
                  "sel_other": n_sel - n_sel_hr - n_sel_inj}

def paired_ci(a, b, fields, n_boot=4000, seed=7):
    rng = np.random.default_rng(seed)
    a = np.asarray(a, float); b = np.asarray(b, float); d = a - b
    idx = rng.integers(0, len(d), size=(n_boot, len(d)))
    bi = d[idx].mean(1) * 100
    fa = np.array(fields); uf = sorted(set(fields))
    # field-clustered: resample fields, keep all injections of a field
    fd = {f: d[fa == f] for f in uf}
    bf = []
    for _ in range(n_boot):
        pick = rng.choice(len(uf), len(uf), replace=True)
        bf.append(np.concatenate([fd[uf[p]] for p in pick]).mean() * 100)
    bf = np.array(bf)
    # realization-clustered (field x realization)
    return (round(float(d.mean() * 100), 2),
            [round(float(np.percentile(bi, 2.5)), 2), round(float(np.percentile(bi, 97.5)), 2)],
            [round(float(np.percentile(bf, 2.5)), 2), round(float(np.percentile(bf, 97.5)), 2)])

def realization_ci(a, b, keys, n_boot=4000, seed=11):
    rng = np.random.default_rng(seed)
    d = np.asarray(a, float) - np.asarray(b, float)
    keys = np.array(keys); uk = sorted(set(keys))
    kd = {k: d[keys == k] for k in uk}
    out = []
    for _ in range(n_boot):
        pick = rng.integers(0, len(uk), len(uk))
        out.append(np.concatenate([kd[uk[p]] for p in pick]).mean() * 100)
    return [round(float(np.percentile(out, 2.5)), 2), round(float(np.percentile(out, 97.5)), 2)]

ids = inj.inj_id.tolist()
fields = inj.field_id.tolist()
rkeys = [f"{f}_R{r}" for f, r in zip(inj.field_id, inj.realization)]
rules = ["global", "per_field", "per_run", "per_run_excl_known"]
meths = [m for m in ["gb", "gb5", "hdb"] if m in METHODS]
curves = []
detmap = {}
for rule in rules:
    for w in WS:
        row = {"rule": rule, "w": w, "n": len(ids)}
        for m in meths:
            hits, info = evaluate(m, w, rule)
            d = np.array([i in hits for i in ids])
            detmap[(rule, w, m)] = d
            row[f"{m}_k"] = int(d.sum()); row[f"{m}_pct"] = round(100 * d.mean(), 2)
            row[f"{m}_actual_w"] = round(info["actual_w"], 3)
            row[f"{m}_sel_known_hr23"] = info["sel_known_hr23"]; row[f"{m}_sel_injected"] = info["sel_injected"]; row[f"{m}_sel_other"] = info["sel_other"]
        diff, ci_i, ci_f = paired_ci(detmap[(rule, w, "gb")], detmap[(rule, w, "hdb")], fields)
        row["diff_gb_minus_hdb_pp"] = diff
        row["inj_ci_lo"], row["inj_ci_hi"] = ci_i
        row["real_ci_lo"], row["real_ci_hi"] = realization_ci(detmap[(rule, w, "gb")], detmap[(rule, w, "hdb")], rkeys)
        row["field_ci_lo"], row["field_ci_hi"] = ci_f
        a = detmap[(rule, w, "gb")]; b = detmap[(rule, w, "hdb")]
        row["gb_only"] = int((a & ~b).sum()); row["hdb_only"] = int((~a & b).sum()); row["both"] = int((a & b).sum()); row["neither"] = int((~a & ~b).sum())
        curves.append(row)
cdf = pd.DataFrame(curves)
cdf.to_csv(OUT / "step3_curves_by_rule_post.csv", index=False)

# per-injection detection flags for the primary rule (per_run) and global
for rule in ["global", "per_run", "per_field"]:
    for w in KEYW:
        tag = str(w).replace(".", "p")
        for m in meths:
            inj[f"{m}_{rule}_w{tag}"] = detmap[(rule, w, m)].astype(int)
# any-candidate recovery (no workload limit: all merged candidates above the frozen generation threshold)
for m, col in [("gb", "gb_matched"), ("gb5", "gb5_matched"), ("hdb", "hdb_matched")]:
    if col in inj.columns:
        inj[f"{m}_anylist"] = inj[col].astype(int)
inj.to_csv(OUT / "step3_per_injection_with_rules_post.csv", index=False)

# breakdowns
brows = []
for col in ["n_obs", "r50", "contrast", "regime", "boundary_type", "slice_name", "field_id"]:
    for val, g in inj.groupby(col):
        ix = g.index.to_numpy()
        for rule in ["global", "per_run"]:
            for w in KEYW:
                e = {"breakdown": col, "group": str(val), "n": len(g), "rule": rule, "w": w}
                for m in meths:
                    k = int(detmap[(rule, w, m)][ix].sum()); e[f"{m}_k"] = k; e[f"{m}_pct"] = round(100 * k / len(g), 2)
                for m, cl in [("gb", "gb_matched"), ("hdb", "hdb_matched")]:
                    if cl in g.columns: e[f"{m}_anylist_k"] = int(g[cl].astype(int).sum())
                e["diff_pp"] = round(100 * (e["gb_k"] - e["hdb_k"]) / len(g), 2)
                brows.append(e)
pd.DataFrame(brows).to_csv(OUT / "step3_breakdowns_post.csv", index=False)

# per-field table (primary per_run and global)
frows = []
for f, g in inj.groupby("field_id"):
    ix = g.index.to_numpy()
    e = {"field_id": f, "regime": g.regime.iloc[0], "n": len(g)}
    for rule in ["global", "per_run"]:
        for w in KEYW:
            tag = str(w).replace(".", "p")
            gk = int(detmap[(rule, "gb") and (rule, w, "gb")][ix].sum()); hk = int(detmap[(rule, w, "hdb")][ix].sum())
            e[f"gb_{rule}_w{tag}"] = gk; e[f"hdb_{rule}_w{tag}"] = hk
    e["gb_anylist"] = int(g.gb_matched.astype(int).sum()); e["hdb_anylist"] = int(g.hdb_matched.astype(int).sum())
    frows.append(e)
pd.DataFrame(frows).to_csv(OUT / "step3_per_field_post.csv", index=False)

# candidate composition in injected runs at frozen generation settings
comp = []
for m in present:
    c = inj_c[inj_c.method == m]
    nr = c.groupby(["field_id", "realization"]).ngroups
    comp.append({"method": m, "runs": nr, "cands_total": len(c), "cands_per_deg2": round(len(c) / (nr * AREA), 3),
                 "matched_injected": int((c.matched_inj != "").sum()), "matched_known_hr23": int((c.matched_hr23 != "").sum()),
                 "other": int(((c.matched_inj == "") & (c.matched_hr23 == "")).sum())})
pd.DataFrame(comp).to_csv(OUT / "step3_candidate_composition_post.csv", index=False)

# discordant recoveries for inspection
disc = []
for rule in ["per_run", "global"]:
    for w in [2.0, 5.0]:
        a = detmap[(rule, w, "gb")]; b = detmap[(rule, w, "hdb")]
        for lab, mask in [("gb_only", a & ~b), ("hdb_only", ~a & b)]:
            sub = inj[mask].copy(); sub["rule"] = rule; sub["w"] = w; sub["class"] = lab
            disc.append(sub)
if disc:
    pd.concat(disc).to_csv(OUT / "step3_discordant_recoveries_post.csv", index=False)

print(cdf[cdf.w.isin(KEYW)].to_string())
print(pd.DataFrame(comp).to_string())
print(pd.DataFrame(frows).to_string())

