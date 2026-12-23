import importlib.util, numpy as np
spec = importlib.util.spec_from_file_location("pmb", r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\pm_blur_run.py")
pmb = importlib.util.module_from_spec(spec); spec.loader.exec_module(pmb)
cnt = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out\counts_full.npy").astype(np.float64)
gid = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5\groups.npy")
pmb.NOISE["gid"] = gid; pmb.NOISE["ng"] = 2160; pmb.NOISE["mode"] = "empirical"
NROW, NCOL = cnt.shape
dec_rows = -90 + (np.arange(NROW) + 0.5) / 6
valid = cnt > 0
uni = (cnt[valid].sum() / (np.broadcast_to(np.cos(np.radians(dec_rows))[:, None], cnt.shape)[valid].sum())) * np.cos(np.radians(dec_rows))[:, None] * np.ones((1, NCOL))
for s in (1/6, 1/3, 2/3):
    z, exc = pmb.zmap(np.where(valid, uni, 0).astype(np.float32), pmb.Smoother(valid, s), pmb.Smoother(valid, 5*s), valid)
    print(f"scale {s*60:.0f}'")
    for r in list(range(0, 40)) + list(range(1040, 1080)):
        e = exc[r]; zz = z[r]
        print(f"  row {r:4d} dec {dec_rows[r]:+7.3f} zeros {int((cnt[r]==0).sum()):4d} exc median {np.median(e):10.2f} min {e.min():10.2f} max {e.max():10.2f} finite z {int(np.isfinite(zz).sum()):4d}")
    break

