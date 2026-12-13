#!/usr/bin/env python3
"""
Fill empty G3_36 10' x 10' bins using Gaia DR3 TAP downloads + existing merge.

Empty bins are taken from gaia_master_density_raw.npy at the same 2x2 anchor
pixel as GaiaMasterBuilder / g3_36_write_empty_patch_npy (one check per bin).

For each trial:
  - Map (X, Y, sx, sy) -> RA/Dec bounds (same 6x6 subdivision as split_merged_to_36).
  - Paginated download with the same columns as gaia_dr3_box_downloader.py.
  - Write chunk_NNNNN.csv under --staging-dir (pattern chunk_*.csv for merge).

After all downloads, optionally run gaia_black_zone_merge_to_36.py on the staging
folder to merge rows into --g3-36-root.

Default --trials is 10000 (can take days and stress the archive); use --trials 5
for smoke tests.

Example (smoke):
  python fill_empty_g3_36_bins.py --trials 3 --staging-dir "E:\\\\G3_36_Masters\\\\fill_staging_smoke" \\
    --g3-root "E:\\\\G3_36" --density-npy "E:\\\\G3_36_Masters\\\\gaia_master_density_raw.npy" \\
    --max-pages-per-bin 5 --page-size 20000 --no-merge
"""

from __future__ import annotations

import argparse
import random
import shutil
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

# Same 10' bin geometry as g3_36_write_empty_patch_npy / GaiaMasterBuilder
SUBDIV = 6
STEP_DEG = 1.0 / SUBDIV


def pixel_xy_from_folder_and_sub(xi: int, yi: int, sx: int, sy: int) -> tuple[int, int]:
    px0 = xi * 12 + sx * 2
    py0 = yi * 12 + sy * 2
    return px0, py0


def empty_bins_from_density(d: np.ndarray) -> np.ndarray:
    """Return Nx4 int32 array of (xi, yi, sx, sy) where density anchor is 0."""
    if d.shape != (2160, 4320):
        raise ValueError(f"Expected density shape (2160, 4320), got {d.shape}")
    xi = np.arange(360, dtype=np.int32)[:, None, None, None]
    yi = np.arange(180, dtype=np.int32)[None, :, None, None]
    sx = np.arange(6, dtype=np.int32)[None, None, :, None]
    sy = np.arange(6, dtype=np.int32)[None, None, None, :]
    px0 = xi * 12 + sx * 2
    py0 = yi * 12 + sy * 2
    mask = d[py0, px0] == 0
    sh = mask.shape
    return np.column_stack(
        [
            np.broadcast_to(xi, sh)[mask],
            np.broadcast_to(yi, sh)[mask],
            np.broadcast_to(sx, sh)[mask],
            np.broadcast_to(sy, sh)[mask],
        ]
    ).astype(np.int32, copy=False)


def radec_bounds_10arcmin(xi: int, yi: int, sx: int, sy: int) -> tuple[float, float, float, float]:
    """(ra_min, ra_max, dec_min, dec_max) in degrees for one 10' bin (half-open feel, inclusive TAP)."""
    ra0 = float(xi)
    dec0 = -90.0 + float(yi)
    ra_min = ra0 + sx * STEP_DEG
    ra_max = ra0 + (sx + 1) * STEP_DEG
    dec_min = dec0 + sy * STEP_DEG
    dec_max = dec0 + (sy + 1) * STEP_DEG
    return ra_min, ra_max, dec_min, dec_max


def main() -> int:
    root = Path(__file__).resolve().parent
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))

    from gaia_dr3_box_downloader import ROBUST_QUALITY_EXTRA_WHERE, download_paginated

    ap = argparse.ArgumentParser(
        description=__doc__,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--g3-root", type=Path, default=Path(r"E:\G3_36"))
    ap.add_argument(
        "--density-npy",
        type=Path,
        default=Path(r"E:\G3_36_Masters\gaia_master_density_raw.npy"),
    )
    ap.add_argument(
        "--staging-dir",
        type=Path,
        required=True,
        help="Directory for chunk_*.csv downloads (should be empty or fresh; merge tracks state here).",
    )
    ap.add_argument("--trials", type=int, default=10_000, help="Max bins to attempt (subset of empty).")
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument(
        "--min-dec-max",
        type=float,
        default=-88.0,
        help=(
            "Keep only empty bins whose northern Dec edge (dec_max) exceeds this. "
            "Default -88 avoids the worst South Polar caps. Use -90 to include all bins."
        ),
    )
    ap.add_argument(
        "--max-abs-dec-center",
        type=float,
        default=70.0,
        help=(
            "Keep bins whose Dec band midpoint is within [-v, v] degrees (default 70). "
            "Polar 10' boxes often return 0 TAP rows; set 90 to disable this filter."
        ),
    )
    ap.add_argument("--page-size", type=int, default=50_000)
    ap.add_argument(
        "--max-pages-per-bin",
        type=int,
        default=50,
        help="TAP page cap per 10' bin (safety).",
    )
    ap.add_argument("--retries", type=int, default=4)
    ap.add_argument("--request-delay-sec", type=float, default=0.35)
    ap.add_argument("--base-backoff-sec", type=float, default=3.0)
    ap.add_argument("--max-backoff-sec", type=float, default=60.0)
    ap.add_argument(
        "--merge",
        action=argparse.BooleanOptionalAction,
        default=True,
        help="Run gaia_black_zone_merge_to_36.py after downloads (default: merge).",
    )
    ap.add_argument(
        "--dry-run",
        action="store_true",
        help="Only count empty bins and print how many trials would run; no TAP.",
    )
    ap.add_argument(
        "--clear-staging",
        action="store_true",
        help="Delete staging-dir before run (recommended for a clean chunk batch).",
    )
    ap.add_argument(
        "--robust-quality-filters",
        action="store_true",
        help=(
            "TAP cuts: parallax SNR>=5, ruwe<1.4, parallax>0.05 mas "
            "(gaia_dr3_box_downloader.ROBUST_QUALITY_EXTRA_WHERE)."
        ),
    )
    args = p.parse_args()

    extra_where = ROBUST_QUALITY_EXTRA_WHERE if args.robust_quality_filters else ""

    if not args.density_npy.is_file():
        print(f"Missing density npy: {args.density_npy}", file=sys.stderr)
        return 1

    d = np.load(args.density_npy)
    empty = empty_bins_from_density(d)
    yi = empty[:, 1].astype(np.float64)
    sy = empty[:, 3].astype(np.float64)
    dec_min_all = -90.0 + yi + sy * STEP_DEG
    dec_max_all = -90.0 + yi + (sy + 1.0) * STEP_DEG
    dec_c = 0.5 * (dec_min_all + dec_max_all)
    m = dec_max_all > float(args.min_dec_max)
    vmax = float(args.max_abs_dec_center)
    if vmax < 90.0:
        m &= np.abs(dec_c) <= vmax
    empty = empty[m]
    n_empty = len(empty)
    print(
        f"Empty 10' bins after filters (dec_max>{args.min_dec_max}, "
        f"|dec_center|<={vmax}): {n_empty:,}",
        flush=True,
    )
    if n_empty == 0:
        print("Nothing to fill.", flush=True)
        return 0

    rng = random.Random(args.seed)
    rng.shuffle(empty)
    n_try = min(int(args.trials), n_empty)
    picked = empty[:n_try]
    print(f"Trials this run: {n_try:,} (seed={args.seed})", flush=True)

    if args.dry_run:
        print("Dry run: no downloads.", flush=True)
        return 0

    staging = args.staging_dir
    if args.clear_staging and staging.exists():
        shutil.rmtree(staging)
    staging.mkdir(parents=True, exist_ok=True)

    merge_script = root / "gaia_black_zone_merge_to_36.py"
    if args.merge and not merge_script.is_file():
        print(f"Missing merge script: {merge_script}", file=sys.stderr)
        return 1

    ok = 0
    tap_fail = 0
    zero_rows = 0
    partial = 0
    t0 = time.monotonic()

    for i in range(n_try):
        xi, yi, sx, sy = (int(picked[i, j]) for j in range(4))
        ra_min, ra_max, dec_min, dec_max = radec_bounds_10arcmin(xi, yi, sx, sy)
        chunk_path = staging / f"chunk_{i + 1:05d}.csv"
        prog_path = staging / f"chunk_{i + 1:05d}.full_progress.json"

        if (i + 1) % 50 == 0 or i == 0:
            elapsed = time.monotonic() - t0
            print(
                f"[{i+1}/{n_try}] X{xi:03d}/Y{yi:03d}/{sx}_{sy}.csv "
                f"ra[{ra_min:.4f},{ra_max:.4f}] dec[{dec_min:.4f},{dec_max:.4f}] "
                f"t={elapsed:.0f}s ok={ok} zero={zero_rows} fail={tap_fail}",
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
        if rc == 2:
            tap_fail += 1
            continue
        if not chunk_path.is_file() or chunk_path.stat().st_size <= 40:
            zero_rows += 1
            continue
        # Heuristic: partial cap (progress file left) — downloader prints Partial: to stderr
        if prog_path.exists():
            partial += 1
        ok += 1

    elapsed = time.monotonic() - t0
    print(
        f"Downloads finished in {elapsed:.1f}s: "
        f"chunks_with_data={ok}, tap_fail={tap_fail}, zero_or_tiny={zero_rows}, "
        f"partial_progress_left={partial}",
        flush=True,
    )

    if not args.merge:
        print(f"Skipping merge (--no-merge). Staging: {staging}", flush=True)
        return 0 if tap_fail == 0 else 1

    n_chunks = len(list(staging.glob("chunk_*.csv")))
    if n_chunks == 0:
        print("No chunk_*.csv produced; skipping merge.", flush=True)
        return 0

    print(f"Running merge on {n_chunks} chunk file(s)...", flush=True)
    r = subprocess.run(
        [
            sys.executable,
            str(merge_script),
            "--chunks-dir",
            str(staging),
            "--g3-36-root",
            str(args.g3_root),
            "--workers",
            "1",
        ],
        cwd=str(root),
    )
    if r.returncode != 0:
        print(f"Merge exited {r.returncode}", file=sys.stderr)
        return r.returncode
    print("Merge completed.", flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
