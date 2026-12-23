import importlib.util, numpy as np, pandas as pd, json
spec = importlib.util.spec_from_file_location("pmb", r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\pm_blur_run.py")
pmb = importlib.util.module_from_spec(spec); spec.loader.exec_module(pmb)
NROW, NCOL, STEP = pmb.NROW, pmb.NCOL, pmb.STEP
cnt = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out\counts_full.npy")
dec_rows = -90 + (np.arange(NROW) + 0.5) * STEP
valid = cnt > 0
area = np.cos(np.radians(dec_rows))[:, None] * np.ones((1, NCOL))
dens = cnt[valid].sum() / area[valid].sum()
uni = (dens * area).astype(np.float32)
print("mean density stars per equatorial patch", dens)
pmb.NOISE["mode"] = "poisson"
for s in [1/6, 1/3, 2/3]:
    S = np.where(valid, uni, 0).astype(np.float32)
    a = pmb.Smoother(valid, s).mean(S); b = pmb.Smoother(valid, 5*s).mean(S)
    sm = pmb.Smoother(valid, s); n = sm.neff
    exc = (a - b) * n
    r = NROW//2
    print(f"scale {s*60:.0f}' equator: small {a[r,0]:.3f} bg {b[r,0]:.3f} neff {n[r,0]:.2f} excess {exc[r,0]:.3f}")
# flat counts (constant per patch, not uniform density)
flat = np.full(cnt.shape, float(cnt[valid].mean()), np.float32)
for s in [1/6, 1/3, 2/3]:
    z, exc = pmb.zmap(flat, pmb.Smoother(valid, s), pmb.Smoother(valid, 5*s), valid)
    v = np.isfinite(z)
    print(f"flat counts scale {s*60:.0f}' finite {v.sum()} median z {np.median(z[v]) if v.any() else None} median excess {np.nanmedian(exc):.3f}")
