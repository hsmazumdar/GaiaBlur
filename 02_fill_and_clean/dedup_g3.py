"""Find (and with --fix, remove) repeated rows in G3_36 patch files.

A repeated row is a second line with the same source_id inside one patch file. With --fix, each affected
patch file is first copied to the backup folder (same X/Y/name layout), then rewritten keeping the first
line of each source_id; all other lines are kept exactly as they were. Patches without repeats are not touched.

Only cells that were NOT re-downloaded in rounds 1 or 2 are scanned (those were written fresh, one line per
star). After --fix, a 'fill folder' is written for pm_blur_run.py --reopen, listing the changed cells.

Usage: python dedup_g3.py <out_folder> [--fix] [--workers 6] [--backup G:\\Gaia_Hsm\\G3_36_dups_backup]
Writes <out_folder>\\dup_patches.csv, dup_summary.json, dedup.log and (with --fix) <out_folder>\\fill\\...
"""
import argparse, csv, json, os, shutil, sys, time
from pathlib import Path
from concurrent.futures import ProcessPoolExecutor, as_completed

G3 = Path(r"D:\Gaia_Hsm\G3_36")
ROUND_FILES = [Path(r"D:\Gaia_Hsm\G3_Code\G3_FillSouth-Now\fill_cells.csv"),
               Path(r"D:\Gaia_Hsm\G3_Code\G3_FillPM-Now\fill_cells.csv")]


def redownloaded():
    s = set()
    for f in ROUND_FILES:
        with open(f) as fh:
            for r in csv.DictReader(fh):
                s.add((int(r["X"]), int(r["Y"])))
    return s


def fix_patch(p, backup_root):
    rel = p.relative_to(G3)
    b = Path(backup_root) / rel
    b.parent.mkdir(parents=True, exist_ok=True)
    if not b.exists():
        shutil.copy2(p, b)
    with open(p, "r", newline="") as fh:
        lines = fh.readlines()
    seen, keep = set(), [lines[0]]
    for ln in lines[1:]:
        sid = ln.split(",", 1)[0].strip()
        if sid in seen:
            continue
        seen.add(sid); keep.append(ln)
    tmp = p.with_suffix(".csv.tmp")
    with open(tmp, "w", newline="") as fh:
        fh.writelines(keep)
    os.replace(tmp, p)
    return len(lines) - len(keep)


def column(X, skip, fix, backup_root):
    import pandas as pd
    out = []; rows = 0; files = 0; removed = 0
    for Y in range(180):
        if (X, Y) in skip:
            continue
        d0 = G3 / f"X{X:03d}" / f"Y{Y:03d}"
        if not d0.is_dir():
            continue
        for sx in range(6):
            for sy in range(6):
                p = d0 / f"{sx}_{sy}.csv"
                if not p.exists():
                    continue
                try:
                    s = pd.read_csv(p, usecols=["source_id"], dtype="int64", engine="c")["source_id"]
                except Exception:
                    continue
                files += 1; n = len(s); rows += n
                u = s.nunique()
                if u < n:
                    rm = fix_patch(p, backup_root) if fix else 0
                    removed += rm
                    out.append((X, Y, sx, sy, n, u, rm))
    return X, rows, files, removed, out


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("out"); ap.add_argument("--fix", action="store_true")
    ap.add_argument("--workers", type=int, default=6)
    ap.add_argument("--backup", default=r"G:\Gaia_Hsm\G3_36_dups_backup")
    a = ap.parse_args()
    OUT = Path(a.out); OUT.mkdir(parents=True, exist_ok=True)
    LOG = open(OUT / "dedup.log", "a", buffering=1)

    def log(s):
        print(s, flush=True); LOG.write(time.strftime("%Y-%m-%d %H:%M:%S ") + s + "\n")

    skip = redownloaded()
    log(f"start fix={a.fix}; skipping {len(skip)} re-downloaded cells; backup={a.backup}")
    f = open(OUT / "dup_patches.csv", "w", buffering=1)
    f.write("X,Y,sx,sy,rows,unique,removed\n")
    tot = {"rows": 0, "files": 0, "patches_with_repeats": 0, "repeated_rows": 0, "removed": 0}
    cells = set(); t0 = time.time(); k = 0
    with ProcessPoolExecutor(a.workers) as ex:
        futs = [ex.submit(column, X, skip, a.fix, a.backup) for X in range(360)]
        for fu in as_completed(futs):
            X, r, nf, rm, out = fu.result(); k += 1
            tot["rows"] += r; tot["files"] += nf; tot["removed"] += rm; tot["patches_with_repeats"] += len(out)
            for o in out:
                tot["repeated_rows"] += o[4] - o[5]; cells.add((o[0], o[1]))
                f.write(",".join(map(str, o)) + "\n")
            if k % 10 == 0 or k == 360:
                el = time.time() - t0
                log(f"{k}/360 columns, {tot['files']:,} files, repeated rows {tot['repeated_rows']:,} in "
                    f"{tot['patches_with_repeats']:,} patches / {len(cells)} cells, {el / 60:.0f} min, "
                    f"ETA {el / k * (360 - k) / 60:.0f} min")
    f.close()
    tot["cells_with_repeats"] = len(cells)
    json.dump(tot, open(OUT / "dup_summary.json", "w"), indent=1)
    log("summary: " + json.dumps(tot))
    if a.fix:
        fd = OUT / "fill"; (fd / "state").mkdir(parents=True, exist_ok=True)
        with open(fd / "fill_cells.csv", "w", newline="") as fh:
            w = csv.writer(fh); w.writerow(["X", "Y", "frac_filled", "stars_now"])
            for x, y in sorted(cells):
                w.writerow([x, y, 1.0, 0])
        with open(fd / "state" / "done_cells.txt", "w") as fh:
            for x, y in sorted(cells):
                fh.write(f"{x},{y}\n")
        with open(fd / "fill_south.log", "w") as fh:
            fh.write(f"dedup of repeated rows, {len(cells)} cells\n=== finished: 0 cells left\n")
        log(f"fill folder for pm_blur_run --reopen: {fd} ({len(cells)} cells)")
    log("DONE")
