#!/usr/bin/env python3
"""
Discover blank G3_36 10' bins on disk, save a CSV list, download Gaia DR3 via TAP,
and optionally merge into the grid using gaia_black_zone_merge_to_36.py.

Blank definition (default): ``X###/Y###/{sx}_{sy}.csv`` is missing or has zero data rows.
Prefer ``.csv`` over ``.txt`` when both exist (same rule as g3_36_to_bmps.py).

Optional ``--density-npy``: keep only bins whose GaiaMasterBuilder anchor pixel is also 0.

Downloads use gaia_dr3_box_downloader.download_paginated (resume via *.full_progress.json).
Chunk names are stable per bin: ``chunk_X013_Y013_2_3.csv`` so reruns / checkpointing work.

**Separation from grid:** New TAP CSVs and checkpoints default under ``E:\\HSM_5T\\G3_DnLd``
(`--staging-dir`). Merging into the live grid uses ``--merge``; default target grid is
``E:\\HSM_5T\\G3_36`` (override with ``--merge-g3-root``).

Examples:
  # Full sky — write blank list next to downloads (recommended):
  python blank_bins_gaia_download.py discover \\
    --g3-root "E:\\\\HSM_5T\\\\G3_36" \\
    --blank-list "E:\\\\HSM_5T\\\\G3_DnLd\\\\blank_bins_list.csv"

  # Regional scan (one degree tile):
  python blank_bins_gaia_download.py discover \\
    --g3-root "E:\\\\HSM_5T\\\\G3_36" \\
    --blank-list "E:\\\\HSM_5T\\\\G3_DnLd\\\\blank_bins_list.csv" \\
    --xi-min 13 --xi-max 13 --yi-min 13 --yi-max 13

  # Downloads only (default staging ``E:\\HSM_5T\\G3_DnLd``):
  python blank_bins_gaia_download.py download \\
    --blank-list "E:\\\\HSM_5T\\\\G3_DnLd\\\\blank_bins_list.csv" \\
    --robust-quality-filters

  # Same, then merge chunks into ``E:\\HSM_5T\\G3_36`` when downloads finish:
  python blank_bins_gaia_download.py download \\
    --blank-list "E:\\\\HSM_5T\\\\G3_DnLd\\\\blank_bins_list.csv" \\
    --robust-quality-filters --merge

  # Merge into a different grid root:
  python blank_bins_gaia_download.py download \\
    --blank-list "E:\\\\HSM_5T\\\\G3_DnLd\\\\blank_bins_list.csv" --merge \\
    --merge-g3-root "D:\\\\Other\\\\G3_36"

  # Optimal one-shot: discover (full sky) -> download -> merge (defaults below):
  python blank_bins_gaia_download.py pipeline --g3-root "E:\\\\HSM_5T\\\\G3_36"
"""

from __future__ import annotations

import argparse
import csv
import json
import subprocess
import sys
import threading
import time
from pathlib import Path

import numpy as np

SUBDIV = 6
STEP_DEG = 1.0 / SUBDIV

CHECKPOINT_NAME = "blank_bins_download_checkpoint.json"

# Terminal summary interval (matches other pipelines)
PROGRESS_INTERVAL_SEC = 30.0

# Dedicated download area — never the same folder as the live G3_36 grid
DEFAULT_DOWNLOAD_ROOT = Path(r"E:\HSM_5T\G3_DnLd")
DEFAULT_MERGE_G3_ROOT = Path(r"E:\HSM_5T\G3_36")


def pixel_xy_from_folder_and_sub(xi: int, yi: int, sx: int, sy: int) -> tuple[int, int]:
    px0 = xi * 12 + sx * 2
    py0 = yi * 12 + sy * 2
    return px0, py0


def radec_bounds_10arcmin(xi: int, yi: int, sx: int, sy: int) -> tuple[float, float, float, float]:
    ra0 = float(xi)
    dec0 = -90.0 + float(yi)
    ra_min = ra0 + sx * STEP_DEG
    ra_max = ra0 + (sx + 1) * STEP_DEG
    dec_min = dec0 + sy * STEP_DEG
    dec_max = dec0 + (sy + 1) * STEP_DEG
    return ra_min, ra_max, dec_min, dec_max


def bin_key(xi: int, yi: int, sx: int, sy: int) -> str:
    return f"X{xi:03d}_Y{yi:03d}_{sx}_{sy}"


def count_csv_data_rows(path: Path) -> int:
    try:
        with open(path, encoding="utf-8", newline="", errors="replace") as f:
            reader = csv.reader(f)
            header = next(reader, None)
            if header is None:
                return 0
            return sum(1 for _ in reader)
    except OSError:
        return -1


def pick_cell_file(cell_dir: Path, sx: int, sy: int) -> tuple[Path | None, str]:
    """Return chosen path and suffix (.csv/.txt) or (None, missing)."""
    csv_p = cell_dir / f"{sx}_{sy}.csv"
    txt_p = cell_dir / f"{sx}_{sy}.txt"
    if csv_p.is_file():
        return csv_p, ".csv"
    if txt_p.is_file():
        return txt_p, ".txt"
    return None, "missing"


def discover_blanks(
    g3_root: Path,
    density: np.ndarray | None,
    xi_min: int = 0,
    xi_max: int = 359,
    yi_min: int = 0,
    yi_max: int = 179,
    progress_interval_sec: float | None = None,
) -> list[tuple[int, int, int, int, str]]:
    """Yield (xi,yi,sx,sy,reason). Optionally restrict RA/Dec degree indices for regional scans."""
    out: list[tuple[int, int, int, int, str]] = []
    total_degree_cells = max((xi_max - xi_min + 1) * (yi_max - yi_min + 1), 1)
    t0_disc = time.monotonic()
    next_progress_at = t0_disc + (progress_interval_sec or 1e9)
    processed_degree_cells = 0
    for xi in range(xi_min, xi_max + 1):
        xdir = g3_root / f"X{xi:03d}"
        for yi in range(yi_min, yi_max + 1):
            ydir = xdir / f"Y{yi:03d}"
            if not ydir.is_dir():
                for sx in range(SUBDIV):
                    for sy in range(SUBDIV):
                        if density is not None:
                            px0, py0 = pixel_xy_from_folder_and_sub(xi, yi, sx, sy)
                            if float(density[py0, px0]) != 0.0:
                                continue
                        out.append((xi, yi, sx, sy, "missing_xy_folder"))
            else:
                for sx in range(SUBDIV):
                    for sy in range(SUBDIV):
                        path, _kind = pick_cell_file(ydir, sx, sy)
                        reason: str | None = None
                        if path is None:
                            reason = "missing_cell_file"
                        else:
                            n = count_csv_data_rows(path)
                            if n <= 0:
                                reason = "zero_rows"
                        if reason is None:
                            continue
                        if density is not None:
                            px0, py0 = pixel_xy_from_folder_and_sub(xi, yi, sx, sy)
                            if float(density[py0, px0]) != 0.0:
                                continue
                        out.append((xi, yi, sx, sy, reason))
            processed_degree_cells += 1
            if progress_interval_sec is not None:
                now = time.monotonic()
                if now >= next_progress_at:
                    elapsed = now - t0_disc
                    pct = 100.0 * processed_degree_cells / total_degree_cells
                    print(
                        f"[discover {elapsed:8.1f}s] degree_cells "
                        f"{processed_degree_cells:,}/{total_degree_cells:,} ({pct:.1f}%) "
                        f"xi={xi} yi={yi} blanks_so_far={len(out):,}",
                        flush=True,
                    )
                    next_progress_at = now + progress_interval_sec
    return out


def write_blank_list(rows: list[tuple[int, int, int, int, str]], dest: Path) -> None:
    dest.parent.mkdir(parents=True, exist_ok=True)
    with open(dest, "w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["xi", "yi", "sx", "sy", "bin_key", "reason", "ra_min", "ra_max", "dec_min", "dec_max"])
        for xi, yi, sx, sy, reason in rows:
            ra_min, ra_max, dec_min, dec_max = radec_bounds_10arcmin(xi, yi, sx, sy)
            w.writerow([xi, yi, sx, sy, bin_key(xi, yi, sx, sy), reason, ra_min, ra_max, dec_min, dec_max])
    print(f"Wrote {len(rows):,} blank bins -> {dest}", flush=True)


def load_blank_list(path: Path) -> list[tuple[int, int, int, int]]:
    rows: list[tuple[int, int, int, int]] = []
    with open(path, encoding="utf-8", newline="", errors="replace") as f:
        r = csv.DictReader(f)
        for row in r:
            xi = int(row["xi"])
            yi = int(row["yi"])
            sx = int(row["sx"])
            sy = int(row["sy"])
            rows.append((xi, yi, sx, sy))
    return rows


def load_checkpoint(staging: Path) -> dict:
    p = staging / CHECKPOINT_NAME
    if not p.is_file():
        return {
            "version": 1,
            "completed": [],
            "tap_failed": [],
            "partial_left_progress": [],
        }
    try:
        return json.loads(p.read_text(encoding="utf-8"))
    except (OSError, json.JSONDecodeError):
        return {
            "version": 1,
            "completed": [],
            "tap_failed": [],
            "partial_left_progress": [],
        }


def save_checkpoint(staging: Path, data: dict) -> None:
    staging.mkdir(parents=True, exist_ok=True)
    tmp = staging / (CHECKPOINT_NAME + ".tmp")
    tmp.write_text(json.dumps(data, indent=2), encoding="utf-8")
    tmp.replace(staging / CHECKPOINT_NAME)


def cmd_discover(args: argparse.Namespace) -> int:
    density_arr: np.ndarray | None = None
    if args.density_npy:
        p = Path(args.density_npy)
        if not p.is_file():
            print(f"Missing density npy: {p}", file=sys.stderr)
            return 1
        density_arr = np.load(p)
        if density_arr.shape != (2160, 4320):
            print(f"Expected density shape (2160,4320), got {density_arr.shape}", file=sys.stderr)
            return 1
        print("Intersecting with density anchor == 0.", flush=True)

    g3_root = Path(args.g3_root)
    if not g3_root.is_dir():
        print(f"g3-root not a directory: {g3_root}", file=sys.stderr)
        return 1

    xi_min, xi_max = int(args.xi_min), int(args.xi_max)
    yi_min, yi_max = int(args.yi_min), int(args.yi_max)
    if not (0 <= xi_min <= xi_max <= 359 and 0 <= yi_min <= yi_max <= 179):
        print("Invalid xi/yi bounds (expect 0<=xi<=359, 0<=yi<=179).", file=sys.stderr)
        return 1

    t0 = time.monotonic()
    print(
        f"Scanning G3_36 (progress every {PROGRESS_INTERVAL_SEC:.0f}s) ...",
        flush=True,
    )
    blanks = discover_blanks(
        g3_root,
        density_arr,
        xi_min,
        xi_max,
        yi_min,
        yi_max,
        progress_interval_sec=PROGRESS_INTERVAL_SEC,
    )
    dt = time.monotonic() - t0
    print(f"Scan done in {dt:.1f}s; blanks={len(blanks):,}", flush=True)

    dest = Path(args.blank_list)
    write_blank_list(blanks, dest)
    return 0


def cmd_pipeline(args: argparse.Namespace) -> int:
    """Run discover, then download with --merge and --robust-quality-filters (recommended order)."""
    script = Path(__file__).resolve()
    py = sys.executable

    discover_cmd = [
        py,
        str(script),
        "discover",
        "--g3-root",
        str(args.g3_root),
        "--blank-list",
        str(args.blank_list),
        "--xi-min",
        str(args.xi_min),
        "--xi-max",
        str(args.xi_max),
        "--yi-min",
        str(args.yi_min),
        "--yi-max",
        str(args.yi_max),
    ]
    if args.density_npy is not None:
        discover_cmd.extend(["--density-npy", str(args.density_npy)])

    download_cmd = [
        py,
        str(script),
        "download",
        "--blank-list",
        str(args.blank_list),
        "--staging-dir",
        str(args.staging_dir),
        "--merge-g3-root",
        str(args.merge_g3_root),
        "--merge",
        "--robust-quality-filters",
        "--merge-workers",
        str(int(args.merge_workers)),
        "--page-size",
        str(int(args.page_size)),
        "--max-pages-per-bin",
        str(int(args.max_pages_per_bin)),
        "--retries",
        str(int(args.retries)),
        "--request-delay-sec",
        str(float(args.request_delay_sec)),
    ]
    if int(args.max_bins) > 0:
        download_cmd.extend(["--max-bins", str(int(args.max_bins))])
    if args.retry_empty_bins:
        download_cmd.append("--retry-empty-bins")
    if args.verbose:
        download_cmd.append("--verbose")

    print("=" * 60, flush=True)
    print("Step 1/2: discover (blank_bins_list.csv)", flush=True)
    print("=" * 60, flush=True)
    r1 = subprocess.run(discover_cmd)
    if r1.returncode != 0:
        print(f"discover exited {r1.returncode}; aborting pipeline.", file=sys.stderr)
        return r1.returncode

    print("=" * 60, flush=True)
    print(f"Step 2/2: download -> {args.staging_dir} then merge into {args.merge_g3_root}", flush=True)
    print("=" * 60, flush=True)
    r2 = subprocess.run(download_cmd)
    if r2.returncode != 0:
        print(f"download exited {r2.returncode}", file=sys.stderr)
    return r2.returncode


def cmd_download(args: argparse.Namespace) -> int:
    root = Path(__file__).resolve().parent
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))

    from gaia_dr3_box_downloader import ROBUST_QUALITY_EXTRA_WHERE, download_paginated

    blank_path = Path(args.blank_list)
    if not blank_path.is_file():
        print(f"Missing blank list: {blank_path}", file=sys.stderr)
        return 1

    if args.merge:
        mg = Path(args.merge_g3_root)
        if not mg.is_dir():
            print(f"--merge-g3-root is not a directory: {mg}", file=sys.stderr)
            return 1

    staging = Path(args.staging_dir)
    staging.mkdir(parents=True, exist_ok=True)

    merge_script = root / "gaia_black_zone_merge_to_36.py"
    if args.merge and not merge_script.is_file():
        print(f"Missing merge script: {merge_script}", file=sys.stderr)
        return 1

    bins = load_blank_list(blank_path)
    if not bins:
        print("Blank list has no rows; nothing to download.", flush=True)
        return 0

    ck = load_checkpoint(staging)
    done = set(str(x) for x in ck.get("completed", []))
    skip_empty = set(str(x) for x in ck.get("zero_or_tiny", []))
    extra_where = ROBUST_QUALITY_EXTRA_WHERE if args.robust_quality_filters else ""

    max_bins = int(args.max_bins)
    ok = 0
    skipped_done = 0
    tap_fail = 0
    partial = 0
    zeroish = 0

    t0 = time.monotonic()
    last_key = ""

    stop_rep = threading.Event()
    rep_lock = threading.Lock()
    rep_state: dict = {
        "phase": "download",
        "t0": t0,
        "list_idx": 0,
        "total_bins": len(bins),
        "last_key": "",
        "ok": 0,
        "skipped_done": 0,
        "tap_fail": 0,
        "zeroish": 0,
        "partial": 0,
        "merge_chunks": 0,
        "merge_dest": "",
        "merge_t0": t0,
    }

    def rep_sync(i_idx: int, key_val: str) -> None:
        with rep_lock:
            rep_state["list_idx"] = i_idx
            rep_state["last_key"] = key_val
            rep_state["ok"] = ok
            rep_state["skipped_done"] = skipped_done
            rep_state["tap_fail"] = tap_fail
            rep_state["zeroish"] = zeroish
            rep_state["partial"] = partial

    def progress_reporter() -> None:
        while not stop_rep.wait(PROGRESS_INTERVAL_SEC):
            with rep_lock:
                ph = rep_state["phase"]
                elapsed = time.monotonic() - rep_state["t0"]
                if ph == "download":
                    tot = max(int(rep_state["total_bins"]), 1)
                    li = int(rep_state["list_idx"])
                    msg = (
                        f"[download {elapsed:8.1f}s] list#{li + 1}/{tot} "
                        f"last={rep_state['last_key']} written={rep_state['ok']} "
                        f"skipped={rep_state['skipped_done']} tap_fail={rep_state['tap_fail']} "
                        f"zero_or_tiny={rep_state['zeroish']} partial={rep_state['partial']}"
                    )
                else:
                    mel = time.monotonic() - float(rep_state["merge_t0"])
                    msg = (
                        f"[merge {mel:8.1f}s] merge subprocess running | "
                        f"chunks={rep_state['merge_chunks']} -> {rep_state['merge_dest']}"
                    )
            print(msg, flush=True)

    rep_thread = threading.Thread(
        target=progress_reporter,
        name="blank-bins-progress",
        daemon=True,
    )
    rep_thread.start()

    print(
        f"Gaia downloads -> {staging.resolve()} (keep separate from G3_36 unless --merge). "
        f"Progress every {PROGRESS_INTERVAL_SEC:.0f}s.",
        flush=True,
    )
    print(
        f"Blank list rows={len(bins):,} | checkpoint completed={len(done):,} "
        f"zero_skip_pool={len(skip_empty)}",
        flush=True,
    )

    for i, (xi, yi, sx, sy) in enumerate(bins):
        key = bin_key(xi, yi, sx, sy)
        last_key = key
        rep_sync(i, key)

        if key in done:
            skipped_done += 1
            rep_sync(i, key)
            continue
        if key in skip_empty and not args.retry_empty_bins:
            skipped_done += 1
            rep_sync(i, key)
            continue
        if max_bins > 0 and ok >= max_bins:
            print(f"Reached --max-bins={max_bins}; stopping.", flush=True)
            break

        ra_min, ra_max, dec_min, dec_max = radec_bounds_10arcmin(xi, yi, sx, sy)
        chunk_path = staging / f"chunk_{key}.csv"
        prog_path = staging / f"chunk_{key}.full_progress.json"

        if args.verbose:
            elapsed = time.monotonic() - t0
            print(
                f"TAP [{key}] ra[{ra_min:.4f},{ra_max:.4f}] dec[{dec_min:.4f},{dec_max:.4f}] "
                f"t={elapsed:.0f}s written={ok} skipped={skipped_done} fail={tap_fail}",
                flush=True,
            )

        rc = download_paginated(
            ra_min,
            ra_max,
            dec_min,
            dec_max,
            False,
            int(args.page_size),
            int(args.max_pages_per_bin),
            chunk_path,
            prog_path,
            int(args.retries),
            float(args.request_delay_sec),
            float(args.base_backoff_sec),
            float(args.max_backoff_sec),
            extra_where,
        )
        rep_sync(i, key)

        if rc == 2:
            tap_fail += 1
            lst = ck.setdefault("tap_failed", [])
            if key not in lst:
                lst.append(key)
            save_checkpoint(staging, ck)
            rep_sync(i, key)
            continue

        if not chunk_path.is_file() or chunk_path.stat().st_size <= 40:
            zeroish += 1
            lst = ck.setdefault("zero_or_tiny", [])
            if key not in lst:
                lst.append(key)
            save_checkpoint(staging, ck)
            rep_sync(i, key)
            continue

        if prog_path.exists():
            partial += 1
            lst = ck.setdefault("partial_left_progress", [])
            if key not in lst:
                lst.append(key)

        comp = ck.setdefault("completed", [])
        if key not in comp:
            comp.append(key)
        done.add(key)
        save_checkpoint(staging, ck)
        ok += 1
        rep_sync(i, key)
        if max_bins > 0 and ok >= max_bins:
            print(f"Reached --max-bins={max_bins}; stopping.", flush=True)
            break

    def stop_reporter() -> None:
        stop_rep.set()
        rep_thread.join(timeout=PROGRESS_INTERVAL_SEC + 5.0)

    elapsed = time.monotonic() - t0
    print(
        f"Download pass finished in {elapsed:.1f}s: "
        f"written_chunks={ok}, skipped_already_done={skipped_done}, "
        f"tap_fail={tap_fail}, zero_or_tiny={zeroish}, partial_progress_flagged={partial} "
        f"(last_bin={last_key})",
        flush=True,
    )

    if not args.merge:
        stop_reporter()
        print(f"Downloads only (no merge): {staging.resolve()}", flush=True)
        print(f"Checkpoint: {staging / CHECKPOINT_NAME}", flush=True)
        return 0 if tap_fail == 0 else 1

    g3_merge_root = Path(args.merge_g3_root)
    n_chunks = len(list(staging.glob("chunk_*.csv")))
    if n_chunks == 0:
        stop_reporter()
        print("No chunk_*.csv to merge.", flush=True)
        return 0

    print(f"Merging {n_chunks} chunk file(s) into {g3_merge_root} ...", flush=True)
    with rep_lock:
        rep_state["phase"] = "merge"
        rep_state["merge_chunks"] = n_chunks
        rep_state["merge_dest"] = str(g3_merge_root)
        rep_state["merge_t0"] = time.monotonic()
    try:
        r = subprocess.run(
            [
                sys.executable,
                str(merge_script),
                "--chunks-dir",
                str(staging),
                "--g3-36-root",
                str(g3_merge_root),
                "--workers",
                str(int(args.merge_workers)),
            ],
            cwd=str(root),
        )
    finally:
        stop_reporter()
    return r.returncode


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    sub = ap.add_subparsers(dest="cmd", required=True)

    d = sub.add_parser("discover", help="Scan G3_36 tree and write blank_bins_list.csv")
    d.add_argument("--g3-root", type=Path, required=True)
    d.add_argument(
        "--blank-list",
        type=Path,
        required=True,
        help="Output CSV path (e.g. E:\\HSM_5T\\G3_36\\blank_bins_list.csv)",
    )
    d.add_argument(
        "--density-npy",
        type=Path,
        default=None,
        help="Optional gaia_master_density_raw.npy; intersect blanks with anchor density==0.",
    )
    d.add_argument("--xi-min", type=int, default=0)
    d.add_argument("--xi-max", type=int, default=359)
    d.add_argument("--yi-min", type=int, default=0)
    d.add_argument("--yi-max", type=int, default=179)
    d.set_defaults(func=cmd_discover)

    dl = sub.add_parser("download", help="Download Gaia for bins listed in blank CSV")
    dl.add_argument("--blank-list", type=Path, required=True)
    dl.add_argument(
        "--staging-dir",
        type=Path,
        default=DEFAULT_DOWNLOAD_ROOT,
        help=r"Download + checkpoint root only (default: E:\HSM_5T\G3_DnLd — not G3_36).",
    )
    dl.add_argument(
        "--merge-g3-root",
        type=Path,
        default=DEFAULT_MERGE_G3_ROOT,
        help=r"Grid to merge chunk CSVs into when using --merge (default: E:\HSM_5T\G3_36).",
    )
    dl.add_argument(
        "--merge",
        action=argparse.BooleanOptionalAction,
        default=False,
        help="After downloads, run gaia_black_zone_merge_to_36.py on staging (default off).",
    )
    dl.add_argument("--merge-workers", type=int, default=1)
    dl.add_argument(
        "--max-bins",
        type=int,
        default=0,
        help="Stop after N successful chunk writes (0=all remaining). Does not keep TAP-scanning empties past this quota.",
    )
    dl.add_argument("--page-size", type=int, default=50_000)
    dl.add_argument("--max-pages-per-bin", type=int, default=50)
    dl.add_argument("--retries", type=int, default=8)
    dl.add_argument("--request-delay-sec", type=float, default=0.6)
    dl.add_argument("--base-backoff-sec", type=float, default=3.0)
    dl.add_argument("--max-backoff-sec", type=float, default=120.0)
    dl.add_argument(
        "--robust-quality-filters",
        action="store_true",
        help="TAP quality cuts (parallax SNR, ruwe); see gaia_dr3_box_downloader.",
    )
    dl.add_argument(
        "--retry-empty-bins",
        action="store_true",
        help="Re-run TAP for bins previously marked zero_or_tiny in checkpoint (default: skip them).",
    )
    dl.add_argument(
        "--verbose",
        action="store_true",
        help="Print one line before each TAP query (default: progress every 30s only).",
    )
    dl.set_defaults(func=cmd_download)

    pipe = sub.add_parser(
        "pipeline",
        help="discover then download with robust TAP filters and --merge (recommended batch order).",
    )
    pipe.add_argument("--g3-root", type=Path, default=DEFAULT_MERGE_G3_ROOT)
    pipe.add_argument("--blank-list", type=Path, default=DEFAULT_DOWNLOAD_ROOT / "blank_bins_list.csv")
    pipe.add_argument("--staging-dir", type=Path, default=DEFAULT_DOWNLOAD_ROOT)
    pipe.add_argument("--merge-g3-root", type=Path, default=DEFAULT_MERGE_G3_ROOT)
    pipe.add_argument("--density-npy", type=Path, default=None)
    pipe.add_argument("--xi-min", type=int, default=0)
    pipe.add_argument("--xi-max", type=int, default=359)
    pipe.add_argument("--yi-min", type=int, default=0)
    pipe.add_argument("--yi-max", type=int, default=179)
    pipe.add_argument("--merge-workers", type=int, default=1)
    pipe.add_argument("--max-bins", type=int, default=0)
    pipe.add_argument("--page-size", type=int, default=50_000)
    pipe.add_argument("--max-pages-per-bin", type=int, default=50)
    pipe.add_argument("--retries", type=int, default=8)
    pipe.add_argument("--request-delay-sec", type=float, default=0.6)
    pipe.add_argument("--retry-empty-bins", action="store_true")
    pipe.add_argument("--verbose", action="store_true")
    pipe.set_defaults(func=cmd_pipeline)

    return ap


def main() -> int:
    ap = build_parser()
    args = ap.parse_args()
    return int(args.func(args))


if __name__ == "__main__":
    raise SystemExit(main())
