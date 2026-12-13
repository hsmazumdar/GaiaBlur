"""READ-ONLY scan of G3_36 for duplicate stars (same source_id twice in a patch, or in two patches).
Writes <out>\\dup_patches.csv (patches with repeated source_id: X,Y,sx,sy,rows,unique) and
<out>\\dup_summary.json. Usage: python scan_duplicates.py out_v3\\dup_scan  [workers]"""
import json, os, sys, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

G3 = Path(r"D:\Gaia_Hsm\G3_36")


def col(X):
    import pandas as pd
    out, rows, uniq, nfiles = [], 0, 0, 0
    for Y in range(180):
        d0 = G3 / f"X{X:03d}" / f"Y{Y:03d}"
        if not d0.exists():
            continue
        for sx in range(6):
            for sy in range(6):
                p = d0 / f"{sx}_{sy}.csv"
                try:
                    s = pd.read_csv(p, usecols=["source_id"], dtype="int64", engine="c")["source_id"]
                except FileNotFoundError:
                    continue
                except Exception:
                    continue
                nfiles += 1
                n, u = len(s), s.nunique()
                rows += n; uniq += u
                if u < n:
                    out.append((X, Y, sx, sy, n, u))
    return X, rows, uniq, nfiles, out


if __name__ == "__main__":
    OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("out_v3/dup_scan")
    W = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    OUT.mkdir(parents=True, exist_ok=True)
    f = open(OUT / "dup_patches.csv", "w")
    f.write("X,Y,sx,sy,rows,unique\n")
    tot = {"rows": 0, "unique_within_patch": 0, "files": 0, "patches_with_dups": 0}
    bycol = {}
    t0 = time.time(); k = 0
    with ProcessPoolExecutor(W) as ex:
        futs = [ex.submit(col, X) for X in range(360)]
        for fu in as_completed(futs):
            X, r, u, nf, out = fu.result(); k += 1
            tot["rows"] += r; tot["unique_within_patch"] += u; tot["files"] += nf; tot["patches_with_dups"] += len(out)
            bycol[X] = r - u
            for o in out:
                f.write(",".join(map(str, o)) + "\n")
            f.flush()
            if k % 10 == 0:
                el = time.time() - t0
                print(f"{k}/360 cols, dup rows so far {tot['rows'] - tot['unique_within_patch']:,}, "
                      f"{el / 60:.0f} min, ETA {el / k * (360 - k) / 60:.0f} min", flush=True)
    f.close()
    tot["duplicate_rows"] = tot["rows"] - tot["unique_within_patch"]
    tot["dup_rows_by_X"] = {str(k): v for k, v in sorted(bycol.items()) if v}
    json.dump(tot, open(OUT / "dup_summary.json", "w"), indent=1)
    print("summary:", {k: v for k, v in tot.items() if k != "dup_rows_by_X"})
