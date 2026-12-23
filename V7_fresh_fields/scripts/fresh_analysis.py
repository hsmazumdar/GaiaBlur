r"""Fresh-field analysis (V7 fresh-field confirmation). Follows PREDECLARATION.md.
Reads the fresh-field evaluation outputs and the saved step 3 tables (read only). Writes only new files in V7_fresh_fields."""
import sys
sys.dont_write_bytecode = True
import json, math, time
from pathlib import Path
import numpy as np, pandas as pd
from scipy import stats

OUT = Path(r"F:\PaperSubmissions2026\GaiaBlur\V7_fresh_fields")
S3 = Path(r"F:\PaperSubmissions2026\GaiaBlur\V6_step3_blind")
AREA = 4.0
WS = [0.5, 1.0, 2.0, 3.0, 5.0]
RULES = ["excl_known", "count_known"]
METHODS = {"gb": "gaiablur_tuned", "hdb": "hdbscan_tuned"}
NBOOT = 10000
SEED = 20261223
SLICES = [("far", 0.10, 0.33, 8.0), ("mid", 0.33, 1.00, 12.0), ("near", 1.00, 1e9, 24.0)]
NB = 32
SLICE_IDX = {"far": 0, "mid": 1, "near": 2}
def bw(si): return 2.0 * SLICES[si][3] / NB

def load_set(name):
    if name == "fresh":
        cand = pd.read_csv(OUT / "fresh_per_candidate_results.csv")
        inj = pd.read_csv(OUT / "fresh_injection_manifest.csv")
        man = pd.read_csv(OUT / "fresh_field_manifest.csv")
        fields = man["id"].tolist()
    else:
        cand = pd.read_csv(S3 / "per_candidate_results.csv")
        inj = pd.read_csv(S3 / "injection_manifest.csv")
        man = pd.read_csv(S3 / "field_manifest.csv")
        fields = man[man.split == "held_out"]["id"].tolist()
    for col in ["matched_inj", "matched_hr23"]:
        cand[col] = cand[col].fillna("").astype(str)
    cand = cand[cand.field_id.isin(fields)].copy()
    inj = inj[inj.field_id.isin(fields)].copy()
    return cand, inj, man[man.id.isin(fields)].copy(), fields

def ranked_runs(cand, method, run_type="injected"):
    c = cand[(cand.method == METHODS[method]) & (cand.run_type == run_type)]
    return {k: g.sort_values(["score", "rank"], ascending=[False, True], kind="mergesort") for k, g in c.groupby(["field_id", "realization"])}

def select(g, w, rule):
    gg = g[g.matched_hr23 == ""] if rule == "excl_known" else g
    if w is None:
        return gg, len(gg), len(gg)
    k = int(round(w * AREA))
    return gg.iloc[:k], k, len(gg)

def detections(cand, inj, method, w, rule):
    runs = ranked_runs(cand, method)
    hits = set(); info = []
    for key, g in runs.items():
        sel, k, navail = select(g, w, rule)
        hits |= set(sel.matched_inj[sel.matched_inj != ""])
        info.append({"field_id": key[0], "realization": key[1], "method": method, "rule": rule,
                     "w": "full" if w is None else w, "k_budget": k, "n_available_after_rule": navail,
                     "n_inspected": len(sel), "short_of_budget": bool(len(sel) < k),
                     "n_known_in_inspected": int((sel.matched_hr23 != "").sum()),
                     "n_injected_in_inspected": int((sel.matched_inj != "").sum()),
                     "n_candidates_full_list": len(g), "n_known_full_list": int((g.matched_hr23 != "").sum())})
    det = inj.inj_id.isin(hits).to_numpy()
    return det, pd.DataFrame(info)

def field_boot(fd, n=NBOOT, seed=SEED):
    rng = np.random.default_rng(seed)
    fd = np.asarray(fd, float)
    idx = rng.integers(0, len(fd), size=(n, len(fd)))
    b = fd[idx].mean(1)
    return [float(np.percentile(b, 2.5)), float(np.percentile(b, 97.5))]

def t_int(fd):
    fd = np.asarray(fd, float); n = len(fd)
    m = fd.mean(); se = fd.std(ddof=1) / math.sqrt(n)
    tc = stats.t.ppf(0.975, n - 1)
    return [float(m - tc * se), float(m + tc * se)]

def block_boot(d, keys, n=NBOOT, seed=SEED + 1):
    rng = np.random.default_rng(seed)
    keys = np.asarray(keys); uk = sorted(set(keys.tolist()))
    kd = {k: d[keys == k] for k in uk}
    out = np.empty(n)
    for i in range(n):
        pick = rng.integers(0, len(uk), len(uk))
        out[i] = np.concatenate([kd[uk[p]] for p in pick]).mean() * 100
    return [float(np.percentile(out, 2.5)), float(np.percentile(out, 97.5))]

def r2(x): return round(float(x), 2)

def analyse(name):
    cand, inj, man, fields = load_set(name)
    inj = inj.sort_values(["field_id", "realization", "inj_id"]).reset_index(drop=True)
    regime = dict(zip(man.id, man.regime))
    points = WS + [None]
    curves, perfield, insp, perinj_flags = [], [], [], {}
    for rule in RULES:
        for w in points:
            wlab = "full" if w is None else w
            dets = {}
            for m in METHODS:
                d, info = detections(cand, inj, m, w, rule)
                dets[m] = d
                info.insert(0, "field_set", name)
                insp.append(info)
                perinj_flags[(rule, wlab, m)] = d
            a, b = dets["gb"], dets["hdb"]
            diff = a.astype(int) - b.astype(int)
            fd = []
            for f in fields:
                ix = (inj.field_id == f).to_numpy()
                gk, hk, n = int(a[ix].sum()), int(b[ix].sum()), int(ix.sum())
                dpp = 100.0 * (gk - hk) / n
                fd.append(dpp)
                perfield.append({"field_set": name, "rule": rule, "w": wlab, "field_id": f, "regime": regime[f], "n_inj": n,
                                 "gb_k": gk, "hdb_k": hk, "gb_pct": r2(100 * gk / n), "hdb_pct": r2(100 * hk / n), "diff_pp": r2(dpp)})
            fb = field_boot(fd); ti = t_int(fd)
            rkeys = (inj.field_id + "_R" + inj.realization.astype(str)).tolist()
            bb = block_boot(diff, rkeys)
            n = len(inj)
            curves.append({"field_set": name, "rule": rule, "w": wlab, "n_inj": n,
                           "gb_k": int(a.sum()), "gb_pct": r2(100 * a.mean()), "hdb_k": int(b.sum()), "hdb_pct": r2(100 * b.mean()),
                           "pooled_diff_pp": r2(100 * diff.mean()),
                           "mean_field_diff_pp": r2(np.mean(fd)),
                           "field_boot_lo": r2(fb[0]), "field_boot_hi": r2(fb[1]),
                           "field_t_lo": r2(ti[0]), "field_t_hi": r2(ti[1]),
                           "realblock_lo": r2(bb[0]), "realblock_hi": r2(bb[1]),
                           "fields_gb_ahead": int(sum(x > 0 for x in fd)), "fields_tied": int(sum(x == 0 for x in fd)),
                           "fields_gb_behind": int(sum(x < 0 for x in fd)),
                           "gb_only": int((a & ~b).sum()), "hdb_only": int((~a & b).sum()), "both": int((a & b).sum()), "neither": int((~a & ~b).sum())})
    # per-injection flags
    pf = inj.copy()
    for (rule, wlab, m), d in perinj_flags.items():
        pf[f"{m}_{rule}_w{str(wlab).replace('.', 'p')}"] = d.astype(int)
    return cand, inj, man, fields, pd.DataFrame(curves), pd.DataFrame(perfield), pd.concat(insp, ignore_index=True), pf

def prematch(name, cand, inj, fields):
    rows = []; inj_rows = []
    orig = cand[cand.run_type == "original"]
    injc = cand[cand.run_type == "injected"]
    for f in fields:
        groups_by_r = {r: g.to_dict("records") for r, g in inj[inj.field_id == f].groupby("realization")}
        for m, mname in METHODS.items():
            oc = orig[(orig.field_id == f) & (orig.method == mname)].to_dict("records")
            for c in oc:
                c["si"] = SLICE_IDX[c["slice"]]
            n_pairs = 0; n_pre = 0
            cand_pre_any = set()
            for r, groups in groups_by_r.items():
                n_grp_hit = 0
                grp_hit = [False] * len(groups)
                for ci, c in enumerate(oc):
                    hit = False
                    for gi, g in enumerate(groups):
                        pos_tol = min(max(2.0 * g["r50"], 0.25), 0.50)
                        pm_tol = max(1.5 * bw(int(g["slice_idx"])), 1.0)
                        plx_tol = 0.25 * max(g["parallax"], 0.20)
                        if math.hypot(c["x"] - g["x"], c["y"] - g["y"]) > pos_tol: continue
                        if abs(c["pmra"] - g["pmra"]) > pm_tol or abs(c["pmdec"] - g["pmdec"]) > pm_tol: continue
                        if not ((c["si"] == int(g["slice_idx"])) or (abs(c["parallax"] - g["parallax"]) <= plx_tol)): continue
                        hit = True; grp_hit[gi] = True
                    n_pairs += 1
                    if hit:
                        n_pre += 1; cand_pre_any.add(ci)
                for gi, g in enumerate(groups):
                    inj_rows.append({"field_set": name, "field_id": f, "method": m, "realization": r, "inj_id": g["inj_id"],
                                     "prematched_by_original_candidate": grp_hit[gi]})
            # persistence: injected-run candidates close to an original candidate of the same method
            ic = injc[(injc.field_id == f) & (injc.method == mname)]
            n_ic = len(ic); n_pers = 0; n_pers_inj = 0; n_ic_inj = 0
            for c in ic.to_dict("records"):
                si = SLICE_IDX[c["slice"]]
                tol = max(1.5 * bw(si), 1.0)
                pers = any(math.hypot(c["x"] - o["x"], c["y"] - o["y"]) <= 0.10 and abs(c["pmra"] - o["pmra"]) <= tol and abs(c["pmdec"] - o["pmdec"]) <= tol for o in oc)
                n_pers += pers
                if c["matched_inj"] != "":
                    n_ic_inj += 1; n_pers_inj += pers
            rows.append({"field_set": name, "field_id": f, "method": m, "n_original_candidates": len(oc),
                         "n_original_candidates_known": int(sum(o["matched_hr23"] != "" for o in oc)),
                         "candidate_realization_pairs": n_pairs, "pairs_prematching": n_pre,
                         "prematch_rate_candidates_pct": r2(100 * n_pre / n_pairs) if n_pairs else np.nan,
                         "original_candidates_prematching_any_realization": len(cand_pre_any),
                         "injected_run_candidates": n_ic, "injected_run_candidates_persisting_from_original": n_pers,
                         "persist_pct": r2(100 * n_pers / n_ic) if n_ic else np.nan,
                         "injected_run_candidates_assigned_to_injection": n_ic_inj,
                         "assigned_candidates_persisting_from_original": n_pers_inj})
    idf = pd.DataFrame(inj_rows)
    return pd.DataFrame(rows), idf

def main():
    t0 = time.time()
    allc, allf, alli, allp, allpre, allprei = [], [], [], [], [], []
    summary = {}
    for name in ["fresh", "step3"]:
        cand, inj, man, fields, curves, perfield, insp, pf = analyse(name)
        allc.append(curves); allf.append(perfield); alli.append(insp)
        pf.insert(0, "field_set", name); allp.append(pf)
        pre, prei = prematch(name, cand, inj, fields)
        allpre.append(pre); allprei.append(prei)
        print(f"[{name}] fields: {fields}", flush=True)
    curves = pd.concat(allc, ignore_index=True); perfield = pd.concat(allf, ignore_index=True)
    insp = pd.concat(alli, ignore_index=True)
    curves.to_csv(OUT / "summary_recall_by_workload.csv", index=False)
    perfield.to_csv(OUT / "summary_per_field.csv", index=False)
    insp.to_csv(OUT / "inspected_per_realization.csv", index=False)
    pd.concat(allp, ignore_index=True).to_csv(OUT / "per_injection_detection_flags.csv", index=False)
    pre = pd.concat(allpre, ignore_index=True); prei = pd.concat(allprei, ignore_index=True)
    pre.to_csv(OUT / "prematch_by_field.csv", index=False)
    # injection-level prematch summary
    s = prei.groupby(["field_set", "field_id", "method"]).agg(n_inj=("inj_id", "size"), n_prematched=("prematched_by_original_candidate", "sum")).reset_index()
    s["pct_injections_prematched"] = (100 * s.n_prematched / s.n_inj).round(2)
    s.to_csv(OUT / "prematch_injections_by_field.csv", index=False)
    prei.to_csv(OUT / "prematch_per_injection.csv", index=False)
    # inspected summary per method/rule/w
    g = insp.groupby(["field_set", "rule", "w", "method"], sort=False).agg(
        n_realizations=("realization", "size"), budget_k=("k_budget", "max"),
        inspected_total=("n_inspected", "sum"), inspected_mean=("n_inspected", "mean"),
        inspected_min=("n_inspected", "min"), inspected_max=("n_inspected", "max"),
        realizations_short=("short_of_budget", "sum"),
        known_in_inspected=("n_known_in_inspected", "sum"), injected_in_inspected=("n_injected_in_inspected", "sum")).reset_index()
    g["actual_w_per_deg2"] = (g.inspected_total / (g.n_realizations * AREA)).round(3)
    g["inspected_mean"] = g.inspected_mean.round(2)
    g.to_csv(OUT / "summary_inspected_and_shortfalls.csv", index=False)
    print(curves.to_string(), flush=True)
    print(perfield[perfield.w == 1.0].to_string(), flush=True)
    print(g.to_string(), flush=True)
    print(pre.to_string(), flush=True)
    print(s.to_string(), flush=True)
    print(f"analysis done in {time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()

