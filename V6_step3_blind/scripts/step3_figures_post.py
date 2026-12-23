
import json
from pathlib import Path
import numpy as np, pandas as pd
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
OUT = Path(r"F:\PaperSubmissions2026\GaiaBlur\V6_step3_blind")
c = pd.read_csv(OUT / "step3_curves_by_rule_post.csv")
g = pd.read_csv(OUT / "heldout_recall_workload_curve.csv")
fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
for ax, rule, title in [(axes[0], "per_run", "Primary: top-N per field realization (exact per-field budget)"),
                        (axes[1], "global", "Sensitivity: one global score threshold (eval script)")]:
    d = c[c.rule == rule]
    ax.plot(d.gb_actual_w, d.gb_k / d.n * 100, "o-", color="tab:blue", label="GaiaBlur (frozen gb_exc4_bg3)")
    ax.plot(d.hdb_actual_w, d.hdb_k / d.n * 100, "s-", color="tab:red", label="HDBSCAN baseline (frozen hdb_m8_rob_cst)")
    if rule == "global":
        ax.plot(g.gb5_actual_w, g.gb5_recall_pct, "^--", color="tab:cyan", label="GaiaBlur v5 settings (gb_exc6_bg5)")
    for w in [1, 2, 5]:
        ax.axvline(w, color="grey", lw=0.6, ls=":")
    ax.set_xlabel("Candidate workload after merging (candidates per deg$^2$, 4 deg$^2$ core)")
    ax.set_title(title, fontsize=10); ax.grid(alpha=0.3); ax.set_xlim(0, 18)
axes[0].set_ylabel("Injection recall (% of 144 held-out injections)")
axes[0].legend(fontsize=8, loc="lower right")
if True: axes[1].legend(fontsize=8, loc="lower right")
fig.suptitle("GaiaBlur V6 Step 3: blind injection recall vs candidate workload, 6 held-out fields")
fig.tight_layout(); fig.savefig(OUT / "fig_step3_recall_vs_workload.png", dpi=150); plt.close(fig)

b = pd.read_csv(OUT / "step3_breakdowns_post.csv")
b = b[(b.rule == "per_run")]
groups = [("regime", "Field type"), ("n_obs", "Observable members"), ("r50", "Half-member radius (deg)"), ("contrast", "PM contrast"), ("boundary_type", "Bin placement")]
fig, axes = plt.subplots(2, 3, figsize=(15, 8.5)); axes = axes.ravel()
for ax, (col, title) in zip(axes, groups):
    d = b[b.breakdown == col]
    vals = list(dict.fromkeys(d.group))
    xpos = np.arange(len(vals)); width = 0.2
    for i, (w, hatch) in enumerate([(1.0, ""), (5.0, "//")]):
        dd = d[d.w == w].set_index("group").loc[vals]
        ax.bar(xpos + (2*i-1.5)*width, dd.gb_k / dd.n * 100, width, color="tab:blue", hatch=hatch, label=f"GaiaBlur W={w:g}")
        ax.bar(xpos + (2*i-0.5)*width, dd.hdb_k / dd.n * 100, width, color="tab:red", hatch=hatch, label=f"HDBSCAN W={w:g}")
    ax.set_xticks(xpos); ax.set_xticklabels([f"{v}\n(n={int(d[d.group==v].n.iloc[0])})" for v in vals], fontsize=8)
    ax.set_title(title); ax.set_ylim(0, 100); ax.grid(axis="y", alpha=0.3)
ax = axes[5]
d = b[(b.breakdown == "field_id")]
vals = list(dict.fromkeys(d.group)); xpos = np.arange(len(vals))
for i, w in enumerate([1.0, 5.0]):
    dd = d[d.w == w].set_index("group").loc[vals]
    ax.bar(xpos + (2*i-1.5)*0.2, dd.gb_k / dd.n * 100, 0.2, color="tab:blue", hatch="" if i == 0 else "//", label=f"GaiaBlur W={w:g}")
    ax.bar(xpos + (2*i-0.5)*0.2, dd.hdb_k / dd.n * 100, 0.2, color="tab:red", hatch="" if i == 0 else "//", label=f"HDBSCAN W={w:g}")
ax.set_xticks(xpos); ax.set_xticklabels([v.replace("TEST_", "") for v in vals], rotation=30, fontsize=8); ax.set_title("Individual held-out field (n=24 each)"); ax.set_ylim(0, 100); ax.grid(axis="y", alpha=0.3)
axes[0].set_ylabel("Recall (%)"); axes[3].set_ylabel("Recall (%)")
axes[2].legend(fontsize=7, loc="upper left")
fig.suptitle("Step 3 breakdowns at matched workload, primary per-realization top-N rule (solid W=1, hatched W=5 per deg$^2$)")
fig.tight_layout(); fig.savefig(OUT / "fig_step3_breakdowns.png", dpi=150); plt.close(fig)
print("ok")

