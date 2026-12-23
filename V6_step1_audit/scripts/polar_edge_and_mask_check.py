"""Polar check: split the polar excess anomaly into (i) boundary handling of the dec-direction smoothing
(mode='nearest', which repeats the edge row = pole row) and (ii) treating valid zero-count patches as missing.
Uses unchanged v5 Smoother arithmetic; the 'edge-padded' variant computes the dec smoothing on a grid
extended past the pole by reflecting rows and reversing RA by 180 deg (exact for a sphere)."""
import importlib.util, math, json, numpy as np, pandas as pd
from scipy.ndimage import gaussian_filter1d
spec = importlib.util.spec_from_file_location("pmb", r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\pm_blur_run.py")
pmb = importlib.util.module_from_spec(spec); spec.loader.exec_module(pmb)
D = r"F:\PaperSubmissions2026\GaiaBlur\V6_step1_audit"
cnt = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out\counts_full.npy").astype(np.float64)
gid = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5\groups.npy")
pmb.NOISE["gid"] = gid; pmb.NOISE["ng"] = 2160
NROW, NCOL = cnt.shape
dec_rows = -90 + (np.arange(NROW) + 0.5) / 6
cosd = np.cos(np.radians(dec_rows))

class SmootherPad(pmb.Smoother):
    PAD = 90
    def _smooth(self, v):
        P = self.PAD
        vr = np.empty_like(v)
        for r in range(NROW):
            vr[r] = v[r].mean() if self.flat[r] else gaussian_filter1d(v[r], self.sr[r], mode="wrap", truncate=3.0)
        top = vr[::-1][:P][:, ::-1]  # placeholder, replaced below
        # extension beyond the north edge (row NROW-1): row NROW+k corresponds to dec 90 + (k+0.5)/6 -> row NROW-1-k, RA+180
        north = np.stack([np.roll(vr[NROW - 1 - k], NCOL // 2) for k in range(P)])
        south = np.stack([np.roll(vr[k], NCOL // 2) for k in range(P)])[::-1]
        ext = np.concatenate([south, vr, north], axis=0)
        sm = gaussian_filter1d(ext, self.s_pix, axis=0, mode="nearest", truncate=3.0)
        return sm[P:P + NROW]

def excess_and_z(S, valid, s, cls, noise):
    pmb.NOISE["mode"] = noise
    a_ = cls(valid, s); b_ = cls(valid, 5 * s)
    v = np.where(valid, S, 0).astype(np.float32)
    a = a_.mean(v); b = b_.mean(v); n = a_.neff
    exc = (a - b) * n
    z = (a - b) / np.sqrt(np.maximum(b, 0.5 / n) / n)
    if noise == "empirical":
        z = pmb.normz(z, valid)
    z[(exc < pmb.MIN_EXCESS) | ~valid] = np.nan
    return exc, z

masks = {"v5_valid=cnt>0": cnt > 0, "zeros_valid=cnt>=0": cnt >= 0, "full_coverage(all valid)": np.ones(cnt.shape, bool)}
bgs = {"uniform_density": (cnt[cnt > 0].sum() / np.broadcast_to(cosd[:, None], cnt.shape)[cnt > 0].sum()) * cosd[:, None] * np.ones((1, NCOL)),
       "real_counts": cnt}
rows = []
for bn, S in bgs.items():
    for mn, valid in masks.items():
        for cn, cls in [("v5_nearest_edge", pmb.Smoother), ("edge_padded", SmootherPad)]:
            for s in (1/6, 1/3, 2/3):
                exc, z = excess_and_z(S, valid, s, cls, "empirical")
                for lo, hi in [(-90,-89),(-89,-88),(-88,-87),(-87,-86),(-86,-85),(-85,-80),(80,85),(85,86),(86,87),(87,88),(88,89),(89,90)]:
                    m = (dec_rows >= lo) & (dec_rows < hi)
                    e = exc[m]; zz = z[m]; vm = valid[m]
                    rows.append({"background": bn, "mask": mn, "dec_smoothing": cn, "scale_arcmin": round(s*60),
                                 "dec_band": f"{lo}..{hi}", "valid_patches": int(vm.sum()),
                                 "median_excess": float(np.median(e[vm])) if vm.any() else None,
                                 "median_z": float(np.nanmedian(zz)) if np.isfinite(zz).any() else None,
                                 "finite_z": int(np.isfinite(zz).sum())})
R = pd.DataFrame(rows); R.to_csv(D + r"\polar_edge_and_mask_check.csv", index=False)
pd.set_option("display.width", 250)
for bn in bgs:
    p = R[(R.background == bn)].pivot_table(index=["scale_arcmin", "dec_band"], columns=["mask", "dec_smoothing"], values="median_excess", sort=False)
    print("===", bn, "median excess"); print(p.round(2).to_string())
    p = R[(R.background == bn)].pivot_table(index=["scale_arcmin", "dec_band"], columns=["mask", "dec_smoothing"], values="finite_z", sort=False)
    print("===", bn, "finite z count"); print(p.to_string())

