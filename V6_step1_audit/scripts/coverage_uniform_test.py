"""V6 step 1: valid zero counts vs missing coverage in PMBlur (v5).
Uses the saved counts grid and saved z maps (read-only); imports the unchanged v5 pm_blur_run.py
for Smoother/zmap/normz so the arithmetic is exactly the v5 code. Writes only new files here."""
import sys, json, math, importlib.util
import numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter1d
D = r"F:\PaperSubmissions2026\GaiaBlur\V6_step1_audit"
spec = importlib.util.spec_from_file_location("pmb", r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\pm_blur_run.py")
pmb = importlib.util.module_from_spec(spec); spec.loader.exec_module(pmb)
NROW, NCOL, STEP = pmb.NROW, pmb.NCOL, pmb.STEP
cnt = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out\counts_full.npy")
gid = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5\groups.npy")
pmb.NOISE["mode"] = "empirical"; pmb.NOISE["gid"] = gid; pmb.NOISE["ng"] = 180 * 12
dec_rows = -90 + (np.arange(NROW) + 0.5) * STEP
res = {"grid": {"patches": int(cnt.size), "with_stars": int((cnt > 0).sum()), "zero_count": int((cnt == 0).sum()),
                "negative_missing_marker": int((cnt < 0).sum()),
                "zero_count_rows_dec": sorted(set(np.round(dec_rows[np.nonzero((cnt == 0).any(1))[0]], 2).tolist()))}}
scales = [1/6, 1/3, 2/3]

def z_counts_maps(counts, valid):
    out = {}
    for s in scales:
        z, exc = pmb.zmap(np.where(valid, counts, 0).astype(np.float32), pmb.Smoother(valid, s), pmb.Smoother(valid, 5.0 * s), valid)
        out[s] = z
    return out

# (a) reproduce saved counts-only z maps from the saved counts, as a check that the imported code matches v5
valid_v5 = cnt > 0
zz = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5\z_counts.npz")
rep = {}
for s in scales:
    z, _ = pmb.zmap(np.where(valid_v5, cnt, 0).astype(np.float32), pmb.Smoother(valid_v5, s), pmb.Smoother(valid_v5, 5.0 * s), valid_v5)
    saved = zz[f"s{s:.3f}"]
    both = np.isfinite(z) & np.isfinite(saved)
    rep[f"{s*60:.0f}arcmin"] = {"nan_pattern_identical": bool((np.isnan(z) == np.isnan(saved)).all()),
        "max_abs_diff": float(np.nanmax(np.abs(z[both] - saved[both]))) if both.any() else None,
        "n_finite": int(both.sum())}
res["reproduce_saved_counts_z"] = rep
print("reproduce", json.dumps(rep))

# (b) uniform-density test on the real coverage mask: expected count per patch proportional to patch solid angle (cos dec)
#     deterministic expectation (no Poisson noise) -> any nonzero z is a systematic effect of the mask/geometry
area = np.cos(np.radians(dec_rows))[:, None] * np.ones((1, NCOL))
dens = cnt[valid_v5].sum() / area[valid_v5].sum()
uni = (dens * area).astype(np.float32)
valid_alt = cnt >= 0          # treat zero-count patches as valid zeros (none are missing: no cnt<0)
bands = [(-90, -85), (-85, -80), (-80, -60), (-60, -30), (-30, 30), (30, 60), (60, 80), (80, 85), (85, 90)]
def band_stats(z, extra_mask=None):
    rows = []
    for lo, hi in bands:
        m = (dec_rows >= lo) & (dec_rows < hi if hi < 90 else dec_rows <= hi)
        zz_ = z[m]; v = np.isfinite(zz_)
        rows.append({"dec_band": f"{lo}..{hi}", "patches": int(zz_.size), "finite_z": int(v.sum()),
                     "median_z": float(np.median(zz_[v])) if v.any() else None,
                     "mean_z": float(np.mean(zz_[v])) if v.any() else None,
                     "min_z": float(np.min(zz_[v])) if v.any() else None, "max_z": float(np.max(zz_[v])) if v.any() else None,
                     "p99_abs_z": float(np.percentile(np.abs(zz_[v]), 99)) if v.any() else None})
    return rows
uni_rows = []
for label, valid in [("v5_mask_valid=cnt>0", valid_v5), ("alt_mask_valid=cnt>=0", valid_alt)]:
    for noise in ("poisson", "empirical"):
        pmb.NOISE["mode"] = noise
        for s in scales:
            z, exc = pmb.zmap(np.where(valid, uni, 0).astype(np.float32), pmb.Smoother(valid, s), pmb.Smoother(valid, 5.0 * s), valid)
            for b in band_stats(z):
                b.update({"mask": label, "noise": noise, "scale_arcmin": round(s * 60)}); uni_rows.append(b)
pmb.NOISE["mode"] = "empirical"
U = pd.DataFrame(uni_rows); U.to_csv(D + r"\uniform_density_test.csv", index=False)
print(U[(U.noise == "poisson")].round(3).to_string())
print(U[(U.noise == "empirical") & (U.mask.str.startswith("v5"))].round(3).to_string())
