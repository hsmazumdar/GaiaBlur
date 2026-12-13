"""
G3_FillSouth-Now / fill_south.py
================================
Re-download Gaia DR3 for the incomplete 1-degree cells of G3_36 and rewrite their
10'x10' patches with the SAME selection as the existing grid
(verified 7 Dec 2026 on complete patches: parallax IS NOT NULL AND ruwe < 1.4, 11 columns).

- Cells to fill: fill_cells.csv (X, Y) — 23,220 cells flagged incomplete by BlurDiag.
- Adaptive blocks: start 6x6 deg; COUNT(*) first; download a block in one async ESA TAP job
  if count <= LIMIT, else split (6 -> 3 -> 1 deg -> single 10' patches).
- For every patch of a filled cell: old file moved to D:\\Gaia_Hsm\\G3_36_replaced\\... (same
  drive, instant, reversible), new file written (header + rows sorted by ra, dec); a patch with no
  stars gets a header-only file, so "missing" becomes a true zero.
- Resumable: state\\done_cells.txt. Safe to stop any time (Ctrl+C or close window) and rerun.
- Stops by itself if free space on D: falls below --min-free-gb.

Run:  python fill_south.py            (or double-click run_fill.bat)
"""
import argparse
import csv
import datetime as dt
import io
import math
import os
import shutil
import sys
import time
import urllib.parse
import urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
TAP = "https://gea.esac.esa.int/tap-server/tap"
COLS = ("source_id, ra, dec, pmra, pmdec, parallax, phot_g_mean_mag, phot_bp_mean_mag, "
        "phot_rp_mean_mag, ruwe, astrometric_excess_noise")
HEADER = [c.strip() for c in COLS.split(",")]
FILTER = "parallax IS NOT NULL AND ruwe < 1.4"
LIMIT = 2_500_000          # rows per async job (anonymous ESA cap is 3,000,000)
CAP = LIMIT                # lowered automatically if the archive truncates a job (seen: 50,000)
LOGF = None
# 7 Dec 2026 fix: a job that returns fewer rows than COUNT(*) is never written; the box is split
# and re-downloaded. Cells listed in state\redo_cells.txt are removed from done_cells.txt at start.


def log(*a):
    s = dt.datetime.now().strftime("%m-%d %H:%M:%S ") + " ".join(str(x) for x in a)
    print(s, flush=True)
    LOGF.write(s + "\n"); LOGF.flush()


# ---------------------------------------------------------------- TAP helpers
def _post(url, fields, timeout=300):
    data = urllib.parse.urlencode(fields).encode()
    req = urllib.request.Request(url, data=data, headers={"User-Agent": "G3_FillSouth/1.0"})
    return urllib.request.urlopen(req, timeout=timeout)


def retry(fn, what, tries=70):
    delay = 10
    for k in range(tries):
        try:
            return fn()
        except Exception as e:
            log(f"  {what}: attempt {k+1} failed: {repr(e)[:180]}; retry in {delay}s")
            time.sleep(delay)
            delay = min(delay * 2, 600)
    raise RuntimeError(f"{what}: gave up after {tries} attempts")


def box_where(ra0, ra1, de0, de1):
    return f"ra >= {ra0:.6f} AND ra < {ra1:.6f} AND dec >= {de0:.6f} AND dec < {de1:.6f} AND {FILTER}"


def tap_count(ra0, ra1, de0, de1):
    q = f"SELECT COUNT(*) AS n FROM gaiadr3.gaia_source WHERE {box_where(ra0, ra1, de0, de1)}"

    def go():
        with _post(TAP + "/sync", {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}, 300) as r:
            return int(r.read().decode().strip().splitlines()[-1].strip().strip('"'))
    return retry(go, f"count {ra0:.2f},{de0:.2f}")


def tap_download(ra0, ra1, de0, de1, dest):
    """Async job -> CSV file at dest. Returns number of data rows."""
    q = f"SELECT {COLS} FROM gaiadr3.gaia_source WHERE {box_where(ra0, ra1, de0, de1)}"

    def go():
        with _post(TAP + "/async", {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv",
                                    "PHASE": "RUN", "MAXREC": str(LIMIT + 1000), "QUERY": q}, 300) as r:
            job = r.geturl()
        if "/async/" not in job:
            raise RuntimeError(f"no job url: {job}")
        t0 = time.time()
        while True:
            with urllib.request.urlopen(job + "/phase", timeout=120) as r:
                ph = r.read().decode().strip()
            if ph == "COMPLETED":
                break
            if ph in ("ERROR", "ABORTED"):
                with urllib.request.urlopen(job + "/error", timeout=120) as r:
                    raise RuntimeError(f"job {ph}: {r.read()[:300]!r}")
            if time.time() - t0 > 7200:
                raise RuntimeError("job timeout 2h")
            time.sleep(3)
        tmp = dest.with_suffix(".part")
        with urllib.request.urlopen(job + "/results/result", timeout=1800) as r, open(tmp, "wb") as f:
            shutil.copyfileobj(r, f, 1 << 20)
        try:
            _post(job, {"ACTION": "DELETE"}, 60).close()
        except Exception:
            pass
        os.replace(tmp, dest)
        with open(dest, "rb") as f:
            n = sum(1 for _ in f) - 1
        return n
    return retry(go, f"download {ra0:.2f},{de0:.2f}")


def fetch_box(ra0, ra1, de0, de1, n, fo, tmpdir, depth=0):
    """Download all rows of a box (expected count n) and append them, without header, to fo.
    Splits the box when n exceeds CAP or when the archive returns a truncated result."""
    global CAP
    if n == 0:
        return 0
    if n > CAP:
        return split_box(ra0, ra1, de0, de1, fo, tmpdir, depth)
    dest = tmpdir / f"q{ra0:.4f}_{de0:.4f}_{depth}.csv"
    m = tap_download(ra0, ra1, de0, de1, dest)
    if m < n - max(5, int(0.001 * n)):
        dest.unlink()
        newcap = max(1000, int(m * 0.9))
        if newcap < CAP:
            CAP = newcap
        log(f"  truncated: box RA {ra0:.3f}-{ra1:.3f} Dec {de0:.3f}-{de1:.3f} count {n} got {m}; "
            f"job cap now {CAP:,}; splitting")
        return split_box(ra0, ra1, de0, de1, fo, tmpdir, depth)
    with open(dest, encoding="utf-8") as fi:
        next(fi)
        shutil.copyfileobj(fi, fo)
    dest.unlink()
    return m


def split_box(ra0, ra1, de0, de1, fo, tmpdir, depth):
    if depth > 14:
        raise RuntimeError(f"cannot split box RA {ra0}-{ra1} Dec {de0}-{de1} further")
    cosd = max(math.cos(math.radians((de0 + de1) / 2)), 0.05)
    if (ra1 - ra0) * cosd >= (de1 - de0):
        mid = (ra0 + ra1) / 2
        halves = [(ra0, mid, de0, de1), (mid, ra1, de0, de1)]
    else:
        mid = (de0 + de1) / 2
        halves = [(ra0, ra1, de0, mid), (ra0, ra1, mid, de1)]
    got = 0
    for h in halves:
        nh = tap_count(*h)
        got += fetch_box(*h, nh, fo, tmpdir, depth + 1)
    return got


# ---------------------------------------------------------------- patch writing
def write_cells(csv_path, cells_to_write, g3, backup):
    """Route rows to patches; rewrite all 36 patches of every cell in cells_to_write."""
    buckets = {}                        # (X, Y, sx, sy) -> list of (ra, dec, line)
    with open(csv_path, newline="", encoding="utf-8") as f:
        rd = csv.reader(f)
        hdr = next(rd)
        idx = [hdr.index(h) for h in HEADER]
        ira, ide = hdr.index("ra"), hdr.index("dec")
        for row in rd:
            if not row:
                continue
            ra = float(row[ira]); de = float(row[ide])
            X = int(math.floor(ra)) % 360
            Y = min(max(int(math.floor(de + 90.0)), 0), 179)
            if (X, Y) not in cells_to_write:
                continue
            sx = min(max(int(math.floor((ra - math.floor(ra)) * 6)), 0), 5)
            sy = min(max(int(math.floor((de + 90.0 - Y) * 6)), 0), 5)
            buckets.setdefault((X, Y, sx, sy), []).append((ra, de, ",".join(row[i] for i in idx)))
    written = 0
    for (X, Y) in cells_to_write:
        d = g3 / f"X{X:03d}" / f"Y{Y:03d}"
        d.mkdir(parents=True, exist_ok=True)
        for sx in range(6):
            for sy in range(6):
                p = d / f"{sx}_{sy}.csv"
                rows = sorted(buckets.get((X, Y, sx, sy), []), key=lambda t: (t[0], t[1]))
                tmp = p.with_suffix(".tmp")
                with open(tmp, "w", newline="", encoding="utf-8") as f:
                    f.write(",".join(HEADER) + "\n")
                    for _, _, line in rows:
                        f.write(line + "\n")
                if p.exists():
                    b = backup / f"X{X:03d}" / f"Y{Y:03d}"
                    b.mkdir(parents=True, exist_ok=True)
                    bp = b / p.name
                    if not bp.exists():             # keep the ORIGINAL file only
                        shutil.move(str(p), str(bp))    # works across drives (backup may be on G:)
                os.replace(tmp, p)
                written += len(rows)
    return written


# ---------------------------------------------------------------- main loop
def main():
    global LOGF
    ap = argparse.ArgumentParser()
    ap.add_argument("--g3", default=r"D:\Gaia_Hsm\G3_36")
    ap.add_argument("--backup", default=r"D:\Gaia_Hsm\G3_36_replaced")
    ap.add_argument("--cells", default=str(HERE / "fill_cells.csv"))
    ap.add_argument("--min-free-gb", type=float, default=25.0)
    ap.add_argument("--block", type=int, default=12)
    a = ap.parse_args()
    g3, backup = Path(a.g3), Path(a.backup)
    state = HERE / "state"; state.mkdir(exist_ok=True)
    tmpdir = HERE / "tmp"; tmpdir.mkdir(exist_ok=True)
    LOGF = open(HERE / "fill_south.log", "a", encoding="utf-8")
    done_f = state / "done_cells.txt"
    done = set()
    if done_f.exists():
        for ln in open(done_f):
            if ln.strip():
                x, y = ln.split(","); done.add((int(x), int(y)))
    redo_f = state / "redo_cells.txt"
    if redo_f.exists():
        redo = set()
        for ln in open(redo_f):
            if ln.strip() and not ln.startswith("#"):
                x, y = ln.split(","); redo.add((int(x), int(y)))
        hit = done & redo
        done -= redo
        with open(done_f, "w") as f:
            for c in sorted(done):
                f.write(f"{c[0]},{c[1]}\n")
        os.replace(redo_f, state / "redo_cells.applied.txt")
        log(f"redo: {len(hit)} cells returned to the to-do list (truncated downloads)")
    todo = set()
    with open(a.cells) as f:
        for r in csv.DictReader(f):
            todo.add((int(r["X"]), int(r["Y"])))
    todo -= done
    log(f"=== start: {len(todo)} cells to fill, {len(done)} already done; free on D: "
        f"{shutil.disk_usage(g3.anchor).free/1e9:.1f} GB")
    stats = {"rows": 0, "cells": 0, "t0": time.time()}

    def finish(cells):
        with open(done_f, "a") as f:
            for c in sorted(cells):
                f.write(f"{c[0]},{c[1]}\n")
        done.update(cells)

    def process(X0, Y0, w, h):
        cells = {(x % 360, y) for x in range(X0, X0 + w) for y in range(Y0, Y0 + h)} & todo
        cells -= done
        if not cells:
            return
        free = shutil.disk_usage(g3.anchor).free / 1e9
        if free < a.min_free_gb:
            log(f"STOP: only {free:.1f} GB free on {g3.anchor}"); sys.exit(2)
        ra0, ra1, de0, de1 = X0, X0 + w, Y0 - 90, Y0 + h - 90
        frac_needed = len(cells) / (w * h)
        if w > 1 and frac_needed < 0.5:
            split(X0, Y0, w, h); return
        n = tap_count(ra0, ra1, de0, de1)
        if n > CAP and w > 1:
            split(X0, Y0, w, h); return
        merged = tmpdir / f"b{X0:03d}_{Y0:03d}_{w}x{h}.csv"
        with open(merged, "w", encoding="utf-8") as fo:
            fo.write(",".join(HEADER) + "\n")
            m = fetch_box(ra0, ra1, de0, de1, n, fo, tmpdir)
        if m < n - max(5, int(0.001 * n)):
            raise RuntimeError(f"block {X0},{Y0}: count {n} but only {m} rows assembled")
        got = write_cells(merged, cells, g3, backup); merged.unlink()
        finish(cells)
        stats["rows"] += got; stats["cells"] += len(cells)
        el = time.time() - stats["t0"]
        left = len(todo - done)
        log(f"block RA {ra0}-{ra1} Dec {de0}-{de1}: {len(cells)} cells, {got:,} stars written | "
            f"total {stats['cells']:,} cells / {stats['rows']:,} stars in {el/3600:.2f} h | {left:,} cells left")

    def split(X0, Y0, w, h):
        if w > 6 or h > 6:              # big block -> 6x6-degree tiles first
            for x in range(X0, X0 + w, 6):
                for y in range(Y0, Y0 + h, 6):
                    process(x, y, min(6, X0 + w - x), min(6, Y0 + h - y))
            return
        s = 3 if w >= 6 else 1
        for x in range(X0, X0 + w, s):
            for y in range(Y0, Y0 + h, s):
                process(x, y, min(s, X0 + w - x), min(s, Y0 + h - y))

    B = a.block
    widths = [12, 18, 24, 30, 36, 60, 72, 90, 120, 180, 360]
    for Y0 in range(0, 180, B):
        h = min(B, 180 - Y0)
        cosc = max(math.cos(math.radians(Y0 + h / 2 - 90)), 1e-3)
        W = max(w for w in widths if w <= max(12, B / cosc))  # ~equal sky area per job
        for X0 in range(0, 360, W):
            process(X0, Y0, W, h)
    log(f"=== finished: {len(todo - done)} cells left")


if __name__ == "__main__":
    main()
