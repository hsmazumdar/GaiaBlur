"""Figures for the V7 fresh-field confirmation. Reads summary CSVs in V7_fresh_fields only."""
import numpy as np, pandas as pd
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from pathlib import Path
OUT = Path(r"F:\PaperSubmissions2026\GaiaBlur\V7_fresh_fields")
cv = pd.read_csv(OUT / "summary_recall_by_workload.csv"); cv["w"] = cv.w.astype(str)
pf = pd.read_csv(OUT / "summary_per_field.csv"); pf["w"] = pf.w.astype(str)
order = ["0.5", "1.0", "2.0", "3.0", "5.0", "full"]
xpos = [0.5, 1.0, 2.0, 3.0, 5.0, 7.0]

fig, axes = plt.subplots(1, 2, figsize=(12, 5), sharey=True)
for ax, fs, title in [(axes[0], "fresh", "Fresh fields (6 new held-out fields, 144 injections)"),
                      (axes[1], "step3", "Step 3 fields (6 original held-out fields, 144 injections)")]:
    for rule, ls, mk in [("excl_known", "-", "o"), ("count_known", "--", "s")]:
        s = cv[(cv.field_set == fs) & (cv.rule == rule)].set_index("w").loc[order]
        lab = "known clusters excluded (primary)" if rule == "excl_known" else "known clusters counted (secondary)"
        ax.plot(xpos, s.gb_pct, ls=ls, marker=mk, color="tab:blue", label=f"GaiaBlur, {lab}")
        ax.plot(xpos, s.hdb_pct, ls=ls, marker=mk, color="tab:orange", label=f"HDBSCAN baseline, {lab}")
    ax.axvline(1.0, color="grey", lw=0.8, ls=":")
    ax.set_xticks(xpos); ax.set_xticklabels(["0.5", "1\n(primary)", "2", "3", "5", "full\nlists"])
    ax.set_xlabel("Inspection budget (candidates per deg$^2$)")
    ax.set_title(title, fontsize=10); ax.grid(alpha=0.3)
axes[0].set_ylabel("Injected groups recovered (%)")
axes[0].legend(fontsize=8, loc="lower right")
fig.suptitle("Blind injection recall versus candidate workload")
fig.tight_layout(); fig.savefig(OUT / "fig_fresh_recall_vs_workload.png", dpi=150); plt.close(fig)

fig, ax = plt.subplots(figsize=(11, 5.2))
labels, vals_f, vals_s = [], [], []
fresh = pf[(pf.field_set == "fresh") & (pf.rule == "excl_known") & (pf.w == "1.0")]
old = pf[(pf.field_set == "step3") & (pf.rule == "excl_known") & (pf.w == "1.0")]
names = fresh.field_id.tolist() + old.field_id.tolist()
vals = fresh.diff_pp.tolist() + old.diff_pp.tolist()
gk = fresh.gb_k.tolist() + old.gb_k.tolist(); hk = fresh.hdb_k.tolist() + old.hdb_k.tolist()
cols = ["tab:blue"] * len(fresh) + ["tab:gray"] * len(old)
x = np.arange(len(names))
ax.bar(x, vals, color=cols)
for xi, v, a, b in zip(x, vals, gk, hk):
    ax.text(xi, v + (0.8 if v >= 0 else -2.2), f"{a} vs {b}", ha="center", fontsize=8)
ax.axhline(0, color="black", lw=0.8)
ax.axvline(len(fresh) - 0.5, color="black", lw=0.6, ls="--")
cvf = cv[(cv.field_set == "fresh") & (cv.rule == "excl_known") & (cv.w == "1.0")].iloc[0]
cvo = cv[(cv.field_set == "step3") & (cv.rule == "excl_known") & (cv.w == "1.0")].iloc[0]
ax.set_xticks(x); ax.set_xticklabels(names, rotation=30, ha="right", fontsize=8)
ax.set_ylabel("GaiaBlur minus HDBSCAN recall (pp)")
ax.set_title(f"Paired difference per field at 1 candidate/deg$^2$, known clusters excluded\n"
             f"Fresh (blue): mean {cvf.mean_field_diff_pp:+.2f} pp, field bootstrap [{cvf.field_boot_lo:+.2f}, {cvf.field_boot_hi:+.2f}]   "
             f"Step 3 (grey): mean {cvo.mean_field_diff_pp:+.2f} pp, field bootstrap [{cvo.field_boot_lo:+.2f}, {cvo.field_boot_hi:+.2f}]", fontsize=9)
ax.grid(axis="y", alpha=0.3)
fig.tight_layout(); fig.savefig(OUT / "fig_fresh_per_field_diff_w1.png", dpi=150); plt.close(fig)
print("figures written")

