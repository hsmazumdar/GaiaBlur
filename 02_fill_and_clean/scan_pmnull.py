"""READ-ONLY scan of G3_36: per 1-degree cell, how many stars lack proper motion (old 5-column gap-fill rows).
Writes <out>\\pmnull_cells.csv (X,Y,rows,pm_null,ruwe_null) for every cell with stars, and
<out>\\fill_cells_pm.csv (X,Y,frac_filled,stars_now) listing cells where more than 5% of stars lack proper
motion - the input format of G3_FillSouth-Now\\fill_south.py --cells. Usage: python scan_pmnull.py out_v3\\pmnull [workers]"""
import json, sys, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

G3 = Path(r"D:\Gaia_Hsm\G3_36")


def col(X):
    import pandas as pd
    res = []
    for Y in range(180):
        d0 = G3 / f"X{X:03d}" / f"Y{Y:03d}"
        if not d0.exists():
            continue
        rows = pmn = rn = 0
        for sx in range(6):
            for sy in range(6):
                try:
                    d = pd.read_csv(d0 / f"{sx}_{sy}.csv", usecols=["pmra", "ruwe"], dtype="float32", engine="c")
                except Exception:
                    continue
                rows += len(d); pmn += int(d["pmra"].isna().sum()); rn += int(d["ruwe"].isna().sum())
        if rows:
            res.append((X, Y, rows, pmn, rn))
    return X, res


if __name__ == "__main__":
    OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("out_v3/pmnull")
    W = int(sys.argv[2]) if len(sys.argv) > 2 else 4
    OUT.mkdir(parents=True, exist_ok=True)
    allc = []
    t0 = time.time(); k = 0
    with ProcessPoolExecutor(W) as ex:
        for fu in as_completed([ex.submit(col, X) for X in range(360)]):
            X, res = fu.result(); allc += res; k += 1
            if k % 10 == 0:
                el = time.time() - t0
                print(f"{k}/360 cols, {el / 60:.0f} min, ETA {el / k * (360 - k) / 60:.0f} min", flush=True)
    allc.sort()
    with open(OUT / "pmnull_cells.csv", "w") as f:
        f.write("X,Y,rows,pm_null,ruwe_null\n")
        for r in allc:
            f.write(",".join(map(str, r)) + "\n")
    bad = [r for r in allc if r[3] > 0.05 * r[2]]
    with open(OUT / "fill_cells_pm.csv", "w") as f:
        f.write("X,Y,frac_filled,stars_now\n")
        for X, Y, rows, pmn, rn in bad:
            f.write(f"{X},{Y},{1 - pmn / rows:.3f},{rows}\n")
    s = {"cells_with_stars": len(allc), "stars": sum(r[2] for r in allc), "stars_without_pm": sum(r[3] for r in allc),
         "cells_over_5pct_without_pm": len(bad), "stars_in_those_cells": sum(r[2] for r in bad),
         "cells_100pct_without_pm": sum(1 for r in allc if r[3] == r[2])}
    json.dump(s, open(OUT / "pmnull_summary.json", "w"), indent=1)
    print("summary:", s)
