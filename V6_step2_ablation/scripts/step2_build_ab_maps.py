import json, math, os, sys, time
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np

sys.path.insert(0, r"D:\Gaia_Hsm\G3_Code\PMBlur-Now")
import pm_blur_run as pm

OUT = Path(r"F:\PaperSubmissions2026\GaiaBlur\V6_step2_ablation")
SRC = Path(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out")
OUT_V5 = Path(r"D:\Gaia_Hsm\G3_Code\PMBlur-Now\out_v5")

def sum_cols(xs):
    cube_dir = SRC / "cube"
    res = {}
    for X in xs:
        a = np.load(cube_dir / f"X{X:03d}.npy")
        # shape (3, 1024, 1080, 6) -> sum over PM bins -> (3, 1080, 6) int32
        res[X] = a.sum(axis=1, dtype=np.int32)
    return res

def main():
    t0 = time.time()
    counts_b_path = OUT / "counts_B_slices.npy"
    counts_a_path = OUT / "counts_A_matched.npy"

    if counts_b_path.exists() and counts_a_path.exists():
        print("Loaded cached counts_B_slices.npy and counts_A_matched.npy", flush=True)
        cnt_B = np.load(counts_b_path)
        cnt_A = np.load(counts_a_path)
    else:
        print("Summing 360 cube files across 4 workers...", flush=True)
        chunks = [list(range(i, 360, 4)) for i in range(4)]
        cnt_B = np.zeros((3, pm.NROW, pm.NCOL), dtype=np.int32)
        with ProcessPoolExecutor(4) as ex:
            for d in ex.map(sum_cols, chunks):
                for X, arr in d.items():
                    cnt_B[:, :, X*6:(X+1)*6] = arr
        cnt_A = cnt_B.sum(axis=0, dtype=np.int32)
        np.save(counts_b_path, cnt_B)
        np.save(counts_a_path, cnt_A)
        print(f"Done summing cube in {time.time()-t0:.1f}s", flush=True)

    print("Parent-sample star totals (G<19, finite astrom, plx>=0.10, in-range PM):", flush=True)
    for si, sl in enumerate(pm.SLICES):
        print(f"  Slice {sl[0]}: {int(cnt_B[si].sum()):,}", flush=True)
    print(f"  Total A (matched parent): {int(cnt_A.sum()):,}", flush=True)

    # Setup identical empirical noise using out_v5\groups.npy (read-only)
    pm.NOISE["mode"] = "empirical"
    pm.NOISE["gid"] = np.load(OUT_V5 / "groups.npy")
    pm.NOISE["ng"] = 180 * 12

    cnt_full = np.load(SRC / "counts_full.npy")
    valid_v5 = cnt_full > 0
    valid_all = cnt_full >= 0

    # 1. Compute z-maps for A (matched parent) and B (parallax slices) with exact v5 Smoother/zmap
    t1 = time.time()
    all_scales = sorted({s for sl in pm.SLICES for s in sl[4]})
    smoothers_v5 = {s: (pm.Smoother(valid_v5, s), pm.Smoother(valid_v5, pm.BG_FACTOR * s)) for s in all_scales}

    zA = {}
    for s in all_scales:
        sm_s, sm_b = smoothers_v5[s]
        z, exc = pm.zmap(cnt_A.astype(np.float32), sm_s, sm_b, valid_v5)
        zA[f"s{s:.3f}"] = z
        print(f"  Variant A (matched, v5 mask) s={s*60:.0f}': z>5 patches = {int(np.nansum(z > 5)):,}", flush=True)
    np.savez(OUT / "z_A_matched.npz", **zA)

    zB = {}
    for si, sl in enumerate(pm.SLICES):
        for k_, s in enumerate(sl[4]):
            sm_s, sm_b = smoothers_v5[s]
            z, exc = pm.zmap(cnt_B[si].astype(np.float32), sm_s, sm_b, valid_v5)
            zB[f"z_{sl[0]}_{k_}"] = z
            print(f"  Variant B ({sl[0]}, s={s*60:.0f}'): z>5 patches = {int(np.nansum(z > 5)):,}", flush=True)
    np.savez(OUT / "z_B_slices.npz", **zB)

    # 2. Sensitivity check: surface density (S / cos(dec)) + valid_all (cnt >= 0) on A and B
    dec = -90.0 + (np.arange(pm.NROW) + 0.5) * pm.STEP
    cosd = np.maximum(np.cos(np.radians(dec)), 0.02).astype(np.float32)[:, None]
    smoothers_all = {s: (pm.Smoother(valid_all, s), pm.Smoother(valid_all, pm.BG_FACTOR * s)) for s in all_scales}

    def zmap_density(S, sm_s, sm_b, valid):
        # Surface density per unit solid angle (counts / cos(dec)), preserving Poisson variance scaling
        # In counts space, mean density a_d = sm_s.mean(S/cosd), b_d = sm_b.mean(S/cosd).
        # Convert back to local patch count units by multiplying by cosd for the Poisson denominator & MIN_EXCESS!
        v_d = np.where(valid, S / cosd, 0.0).astype(np.float32)
        a = sm_s.mean(v_d) * cosd
        b = sm_b.mean(v_d) * cosd
        n = sm_s.neff
        lam = np.maximum(b, 0.5 / n)
        exc = (a - b) * n
        z = (a - b) / np.sqrt(lam / n)
        z = pm.normz(z, valid)
        z = np.where(exc >= pm.MIN_EXCESS, z, np.nan)
        return z.astype(np.float32), exc.astype(np.float32)

    zA_dens = {}
    for s in all_scales:
        sm_s, sm_b = smoothers_all[s]
        z, _ = zmap_density(cnt_A.astype(np.float32), sm_s, sm_b, valid_all)
        zA_dens[f"s{s:.3f}"] = z
    np.savez(OUT / "z_A_matched_density.npz", **zA_dens)

    zB_dens = {}
    for si, sl in enumerate(pm.SLICES):
        for k_, s in enumerate(sl[4]):
            sm_s, sm_b = smoothers_all[s]
            z, _ = zmap_density(cnt_B[si].astype(np.float32), sm_s, sm_b, valid_all)
            zB_dens[f"z_{sl[0]}_{k_}"] = z
    np.savez(OUT / "z_B_slices_density.npz", **zB_dens)

    meta = {
        "stars_A_matched": int(cnt_A.sum()),
        "stars_B_slices": {sl[0]: int(cnt_B[si].sum()) for si, sl in enumerate(pm.SLICES)},
        "stars_v5_counts_full": int(cnt_full[cnt_full > 0].sum()),
        "elapsed_s": round(time.time() - t0, 2),
        "zmap_elapsed_s": round(time.time() - t1, 2),
    }
    json.dump(meta, open(OUT / "ab_maps_meta.json", "w"), indent=2)
    print(f"All A & B maps written in {time.time()-t0:.1f}s total.", flush=True)

if __name__ == "__main__":
    main()
