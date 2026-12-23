"""V6 step 1: inject identical synthetic sources at several declinations (incl. near both poles).
Backgrounds: (A) uniform density x real v5 coverage mask, (B) the real v5 counts map. Counts-only detection
(the pm cube is not re-binned), using the unchanged v5 pm_blur_run.py zmap/Smoother (empirical noise).
Sites >= 60 deg apart in RA are injected together in one map (kernels reach < 4 deg), after checking
against single-site injection. Inputs read-only; writes only new files here."""
import importlib.util, json, time, numpy as np, pandas as pd
spec = importlib.util.spec_from_file_location("pmb", r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\pm_blur_run.py")
pmb = importlib.util.module_from_spec(spec); spec.loader.exec_module(pmb)
NROW, NCOL, STEP = pmb.NROW, pmb.NCOL, pmb.STEP
D = r"F:\PaperSubmissions2026\GaiaBlur\V6_step1_audit"
cnt = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out\counts_full.npy").astype(np.float64)
gid = np.load(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5\groups.npy")
pmb.NOISE["gid"] = gid; pmb.NOISE["ng"] = 2160; pmb.NOISE["mode"] = "empirical"
dec_rows = -90 + (np.arange(NROW) + 0.5) * STEP
ra_cols = (np.arange(NCOL) + 0.5) * STEP
area = np.cos(np.radians(dec_rows))[:, None] * np.ones((1, NCOL))
valid = cnt > 0
uni = (cnt[valid].sum() / area[valid].sum()) * area
scales = [1/6, 1/3, 2/3]
decls = [-89.0, -87.0, -85.0, -80.0, -60.0, -30.0, 0.0, 30.0, 60.0, 80.0, 85.0, 87.0, 89.0]
ras = list(np.arange(15.0, 360.0, 60.0))

def rc(ra, de):
    return int(np.floor((de + 90) * 6)), int(np.floor(ra * 6)) % NCOL

def window(r0, c0, half=40):
    rr = np.arange(max(0, r0 - half), min(NROW, r0 + half + 1))
    cc = np.arange(c0 - half, c0 + half + 1) % NCOL
    R, C = np.meshgrid(rr, cc, indexing="ij")
    dra = (ra_cols[C] - ra_cols[c0] + 180) % 360 - 180
    sep = np.hypot(dra * np.cos(np.radians(dec_rows[R])), dec_rows[R] - dec_rows[r0])
    return R, C, sep

def zmaps(img):
    out = {}
    for s in scales:
        out[s] = pmb.zmap(np.where(valid, img, 0).astype(np.float32), pmb.Smoother(valid, s), pmb.Smoother(valid, 5 * s), valid)
    return out

def measure(z_by_s, base, ra, de, Ns, sg):
    r0, c0 = rc(ra, de)
    R, C, sep = window(r0, c0)
    rec = {"site_count": float(cnt[r0, c0]), "site_valid": bool(valid[r0, c0]),
           "zero_patches_within_1deg": int((cnt[R, C][sep <= 1.0] == 0).sum()),
           "zero_patches_within_2deg": int((cnt[R, C][sep <= 2.0] == 0).sum())}
    for s in scales:
        k = f"{s*60:.0f}"; z, exc = z_by_s[s]
        near = sep <= 0.3
        zin = z[R, C][near]; ein = exc[R, C][near]; zb = base[s][0][R, C][near]
        rec[f"peak_z_{k}"] = float(np.nanmax(zin)) if np.isfinite(zin).any() else np.nan
        rec[f"peak_excess_{k}"] = float(np.nanmax(ein)) if np.isfinite(ein).any() else np.nan
        rec[f"base_peak_z_{k}"] = float(np.nanmax(zb)) if np.isfinite(zb).any() else np.nan
        j = np.unravel_index(np.argmin(sep), sep.shape); rec[f"centre_z_{k}"] = float(z[R[j], C[j]])
    return rec

def inject(img, sites, Ns, sg):
    out = img.copy()
    for ra, de in sites:
        r0, c0 = rc(ra, de)
        R, C, sep = window(r0, c0)
        w = np.exp(-0.5 * (sep / sg) ** 2); w /= w.sum()
        out[R, C] += Ns * w
    return out

rows = []
for label, bg in [("uniform_density_v5mask", uni), ("real_counts_v5mask", cnt)]:
    base = zmaps(bg)
    for Ns, sg in [(60, 0.1), (200, 0.1), (200, 0.25)]:
        for de in decls:
            inj = inject(bg, [(ra, de) for ra in ras], Ns, sg)
            zz = zmaps(inj)
            for ra in ras:
                rec = {"background": label, "Ns": Ns, "src_sigma_deg": sg, "ra": ra, "dec": de}
                rec.update(measure(zz, base, ra, de, Ns, sg)); rows.append(rec)
    print(label, "done", round(time.time(), 0), flush=True)
I = pd.DataFrame(rows)

# check batching: single-site injection at a few sites, compare peak z
chk = []
for label, bg in [("uniform_density_v5mask", uni), ("real_counts_v5mask", cnt)]:
    base = zmaps(bg)
    for ra, de in [(15.0, 0.0), (135.0, 60.0), (255.0, -80.0), (75.0, 89.0), (195.0, -89.0), (315.0, 87.0)]:
        zz = zmaps(inject(bg, [(ra, de)], 200, 0.1))
        m = measure(zz, base, ra, de, 200, 0.1)
        b = I[(I.background == label) & (I.Ns == 200) & (I.src_sigma_deg == 0.1) & (I.ra == ra) & (I.dec == de)].iloc[0]
        chk.append({"background": label, "ra": ra, "dec": de, **{f"diff_peak_z_{k}": float(m[f"peak_z_{k}"] - b[f"peak_z_{k}"]) for k in ("10", "20", "40")}})
C = pd.DataFrame(chk); C.to_csv(D + r"\injection_batching_check.csv", index=False)
print(C.round(4).to_string(index=False))
I.to_csv(D + r"\injection_declination_sites.csv", index=False)
agg = I.groupby(["background", "Ns", "src_sigma_deg", "dec"]).agg(
    n=("ra", "size"), zero_within_1deg_mean=("zero_patches_within_1deg", "mean"),
    **{f"pz{k}_med": (f"peak_z_{k}", "median") for k in ("10", "20", "40")},
    **{f"pz{k}_min": (f"peak_z_{k}", "min") for k in ("10", "20", "40")},
    **{f"pz{k}_max": (f"peak_z_{k}", "max") for k in ("10", "20", "40")},
    **{f"exc{k}_med": (f"peak_excess_{k}", "median") for k in ("10", "20", "40")},
    n_pz20_nan=("peak_z_20", lambda x: int(x.isna().sum()))).reset_index()
agg.to_csv(D + r"\injection_declination_summary.csv", index=False)
pd.set_option("display.width", 250)
for bg in agg.background.unique():
    for (Ns, sg), g in agg[agg.background == bg].groupby(["Ns", "src_sigma_deg"]):
        print(f"=== {bg} Ns={Ns} sigma={sg}")
        print(g.drop(columns=["background", "Ns", "src_sigma_deg"]).round(2).to_string(index=False))
