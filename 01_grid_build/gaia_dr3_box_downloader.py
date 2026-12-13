#!/usr/bin/env python3
"""Gaia DR3 box downloader (same columns as gaia_black_zone_probe.py)."""

from __future__ import annotations

import argparse
import csv
import json
import os
import sys
import time
from pathlib import Path

# Defer astroquery import until a query runs so `python ... --help` and argparse
# errors do not trigger Gaia archive banner / network before usage text.

_gaia_module = None


def _get_gaia():
    global _gaia_module
    if _gaia_module is None:
        try:
            from astroquery.gaia import Gaia as _Gaia
        except Exception as exc:  # pragma: no cover
            raise SystemExit(
                "Missing dependency: astroquery. Install with `pip install astroquery`."
            ) from exc
        _gaia_module = _Gaia
    return _gaia_module


# --- Keep aligned with gaia_black_zone_probe.py SELECT list (same table, same columns) ---
DR3_GAIA_SOURCE_SELECT = (
    "g.source_id, g.ra, g.dec, g.parallax, g.phot_g_mean_mag"
)
CSV_COLUMNS = ["source_id", "ra", "dec", "parallax", "phot_g_mean_mag"]

# Optional TAP filters (same output columns; stricter WHERE on gaia_source).
ROBUST_QUALITY_EXTRA_WHERE = (
    "AND g.parallax IS NOT NULL "
    "AND g.parallax_error IS NOT NULL "
    "AND g.ruwe IS NOT NULL "
    "AND g.parallax > 0.05 "
    "AND g.parallax_error > 0 "
    "AND (g.parallax / g.parallax_error) >= 5 "
    "AND g.ruwe < 1.4"
)


def ra_clause(ra_min: float, ra_max: float, all_ra: bool) -> str:
    if all_ra:
        return "1=1"
    if ra_min <= ra_max:
        return f"(g.ra BETWEEN {ra_min:.8f} AND {ra_max:.8f})"
    return f"(g.ra >= {ra_min:.8f} OR g.ra <= {ra_max:.8f})"


def build_query_top(
    ra_min: float,
    ra_max: float,
    dec_min: float,
    dec_max: float,
    all_ra: bool,
    top_n: int,
    extra_where: str = "",
) -> str:
    ew = f"\n  {extra_where.strip()}" if extra_where.strip() else ""
    return f"""
SELECT TOP {int(top_n)}
    {DR3_GAIA_SOURCE_SELECT}
FROM gaiadr3.gaia_source AS g
WHERE {ra_clause(ra_min, ra_max, all_ra)}
  AND g.dec BETWEEN {dec_min:.8f} AND {dec_max:.8f}
  {ew}
""".strip()


def build_query_paginated(
    ra_min: float,
    ra_max: float,
    dec_min: float,
    dec_max: float,
    all_ra: bool,
    page_size: int,
    last_source_id: int | None,
    extra_where: str = "",
) -> str:
    sid = ""
    if last_source_id is not None:
        sid = f" AND g.source_id > {int(last_source_id)}"
    ew = f"\n  {extra_where.strip()}" if extra_where.strip() else ""
    return f"""
SELECT TOP {int(page_size)}
    {DR3_GAIA_SOURCE_SELECT}
FROM gaiadr3.gaia_source AS g
WHERE {ra_clause(ra_min, ra_max, all_ra)}
  AND g.dec BETWEEN {dec_min:.8f} AND {dec_max:.8f}
  {ew}
  {sid}
ORDER BY g.source_id ASC
""".strip()


def _atomic_write_text(path: Path, text: str) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.parent / (path.name + ".tmp")
    with open(tmp, "w", encoding="utf-8") as f:
        f.write(text)
        f.flush()
        os.fsync(f.fileno())
    os.replace(tmp, path)


def _count_csv_data_rows(out_csv: Path) -> int:
    n = 0
    try:
        with open(out_csv, encoding="utf-8", newline="") as f:
            first = True
            for _ in f:
                if first:
                    first = False
                    continue
                n += 1
    except OSError:
        return 0
    return n


def _tail_last_source_id_from_csv(out_csv: Path) -> int | None:
    if not out_csv.exists() or out_csv.stat().st_size == 0:
        return None
    try:
        with open(out_csv, "rb") as f:
            f.seek(0, 2)
            size = f.tell()
            if size <= 0:
                return None
            block = min(size, 262144)
            f.seek(size - block)
            tail = f.read().decode("utf-8", errors="replace")
        lines = [ln.strip() for ln in tail.splitlines() if ln.strip()]
        for line in reversed(lines):
            try:
                row = next(csv.reader([line]))
            except StopIteration:
                continue
            if not row:
                continue
            sid_s = str(row[0]).strip()
            if not sid_s or sid_s.lower() == "source_id":
                continue
            return int(sid_s)
    except (OSError, ValueError):
        return None
    return None


def _table_row_to_csv_values(table, row_index: int, colnames: list[str]) -> list:
    out: list = []
    for col in colnames:
        v = table[col][row_index]
        if hasattr(v, "item"):
            try:
                v = v.item()
            except Exception:
                pass
        if v is None:
            out.append("")
        else:
            out.append(v)
    return out


def _append_table_rows_csv(table, out_csv: Path, write_header: bool) -> None:
    colnames = list(table.colnames)
    mode = "w" if write_header else "a"
    with open(out_csv, mode, newline="", encoding="utf-8") as f:
        w = csv.writer(f)
        if write_header:
            w.writerow(colnames)
        n = len(table)
        for i in range(n):
            w.writerow(_table_row_to_csv_values(table, i, colnames))


def _run_query_with_retries(
    q: str,
    retries: int,
    request_delay_sec: float,
    base_backoff_sec: float,
    max_backoff_sec: float,
):
    last_err = ""
    Gaia = _get_gaia()
    for attempt in range(1, retries + 1):
        try:
            job = Gaia.launch_job_async(q, dump_to_file=False, output_format="votable")
            table = job.get_results()
            return table, attempt, ""
        except Exception as exc:  # pragma: no cover
            last_err = f"attempt={attempt} {type(exc).__name__}: {exc}"
            sleep_s = min(max_backoff_sec, base_backoff_sec * (2 ** (attempt - 1)))
            time.sleep(sleep_s)
        finally:
            if request_delay_sec > 0:
                time.sleep(request_delay_sec)
    return None, retries, last_err


def download_top(
    ra_min: float,
    ra_max: float,
    dec_min: float,
    dec_max: float,
    all_ra: bool,
    top_n: int,
    out_csv: Path,
    retries: int,
    request_delay_sec: float,
    base_backoff_sec: float,
    max_backoff_sec: float,
    extra_where: str = "",
) -> int:
    q = build_query_top(ra_min, ra_max, dec_min, dec_max, all_ra, top_n, extra_where)
    table, _, err = _run_query_with_retries(
        q, retries, request_delay_sec, base_backoff_sec, max_backoff_sec
    )
    if table is None:
        print(err, file=sys.stderr)
        return 1
    out_csv.parent.mkdir(parents=True, exist_ok=True)
    table.write(str(out_csv), format="csv", overwrite=True)
    print(f"Wrote {out_csv} rows={len(table)}", flush=True)
    return 0


def download_paginated(
    ra_min: float,
    ra_max: float,
    dec_min: float,
    dec_max: float,
    all_ra: bool,
    page_size: int,
    max_pages: int,
    out_csv: Path,
    progress_path: Path,
    retries: int,
    request_delay_sec: float,
    base_backoff_sec: float,
    max_backoff_sec: float,
    extra_where: str = "",
) -> int:
    last_source_id: int | None = None
    rows_total = 0
    attempts_total = 0
    write_header = True

    csv_nonempty = out_csv.exists() and out_csv.stat().st_size > 0

    if progress_path.exists():
        try:
            prog = json.loads(progress_path.read_text(encoding="utf-8"))
            raw_sid = prog.get("last_source_id")
            last_source_id = int(raw_sid) if raw_sid is not None else None
            rows_total = int(prog.get("rows_written", 0))
            if csv_nonempty and rows_total > 0:
                write_header = False
            else:
                progress_path.unlink(missing_ok=True)
                last_source_id = None
                rows_total = 0
                write_header = True
        except (OSError, json.JSONDecodeError, TypeError, ValueError):
            last_source_id = None
            rows_total = 0
            write_header = True

    if write_header and csv_nonempty:
        tail_sid = _tail_last_source_id_from_csv(out_csv)
        if tail_sid is not None:
            write_header = False
            last_source_id = tail_sid
            rows_total = _count_csv_data_rows(out_csv)

    if not write_header:
        tail_sid = _tail_last_source_id_from_csv(out_csv)
        if tail_sid is not None:
            if last_source_id is None:
                last_source_id = tail_sid
            else:
                last_source_id = max(int(last_source_id), int(tail_sid))
            if rows_total <= 0:
                rows_total = _count_csv_data_rows(out_csv)

    if write_header and out_csv.exists() and out_csv.stat().st_size > 0:
        print(
            "Existing CSV could not be resumed; delete CSV and progress or fix tail.",
            file=sys.stderr,
        )
        return 1

    if write_header and out_csv.exists():
        out_csv.unlink(missing_ok=True)

    page_idx = 0
    while page_idx < max_pages:
        q = build_query_paginated(
            ra_min, ra_max, dec_min, dec_max, all_ra, page_size, last_source_id, extra_where
        )
        table, att, err = _run_query_with_retries(
            q, retries, request_delay_sec, base_backoff_sec, max_backoff_sec
        )
        attempts_total += att
        if table is None:
            print(f"TAP failed after {attempts_total} attempts: {err}", file=sys.stderr)
            return 2

        n = int(len(table))
        if n == 0:
            progress_path.unlink(missing_ok=True)
            print(f"Done. rows_total={rows_total} attempts={attempts_total}", flush=True)
            return 0

        _append_table_rows_csv(table, out_csv, write_header)
        write_header = False

        last_row_id = int(table["source_id"][-1])
        last_source_id = last_row_id
        rows_total += n
        _atomic_write_text(
            progress_path,
            json.dumps(
                {"last_source_id": last_source_id, "rows_written": rows_total},
                indent=2,
            ),
        )

        if n < page_size:
            progress_path.unlink(missing_ok=True)
            print(
                f"Done. rows_total={rows_total} pages={page_idx + 1} attempts={attempts_total}",
                flush=True,
            )
            return 0
        page_idx += 1

    # Partial run: last page was full but --max-pages cap reached. Exit 0 so
    # pipelines keep going; keep progress JSON so a higher --max-pages resumes.
    print(
        f"Partial: reached --max-pages={max_pages} (page_size={page_size}); "
        f"rows_total={rows_total}. Re-run with a larger --max-pages to continue "
        f"(resume uses {progress_path}).",
        file=sys.stderr,
        flush=True,
    )
    return 0


def main() -> int:
    desc = (
        "Download Gaia DR3 gaia_source rows inside an RA/Dec box to CSV. "
        "Columns match gaia_black_zone_probe.py: "
        "source_id, ra, dec, parallax, phot_g_mean_mag."
    )
    epilog = (
        "Required: --dec-min, --dec-max, --out-csv. "
        "RA defaults: --ra-min 0 --ra-max 360 (use --all-ra to drop the RA filter).\n\n"
        "Examples:\n"
        "  python gaia_dr3_box_downloader.py --ra-min 10 --ra-max 12 --dec-min -2 --dec-max 0 \\\n"
        "      --out-csv E:\\\\out\\\\box.csv\n"
        "  python gaia_dr3_box_downloader.py --all-ra --dec-min -90 --dec-max -89 \\\n"
        "      --out-csv E:\\\\out\\\\strip.csv --page-size 50000 --max-pages 10\n"
    )
    ap = argparse.ArgumentParser(
        description=desc,
        epilog=epilog,
        formatter_class=argparse.RawDescriptionHelpFormatter,
    )
    ap.add_argument("--ra-min", type=float, default=0.0)
    ap.add_argument("--ra-max", type=float, default=360.0)
    ap.add_argument("--dec-min", type=float, required=True)
    ap.add_argument("--dec-max", type=float, required=True)
    ap.add_argument(
        "--all-ra",
        action="store_true",
        help="No RA filter (only Dec band). Matches probe ra_clause all_ra.",
    )
    ap.add_argument("--out-csv", type=Path, required=True)
    ap.add_argument(
        "--progress-json",
        type=Path,
        default=None,
        help="Resume cursor file (default: <out-csv>.full_progress.json)",
    )
    ap.add_argument("--page-size", type=int, default=50_000)
    ap.add_argument(
        "--max-pages",
        type=int,
        default=500_000,
        help=(
            "Safety cap on TAP pages per run. If reached with full pages, exit 0 "
            "(partial download); progress JSON is kept so you can resume with a larger cap."
        ),
    )
    ap.add_argument(
        "--top-n",
        type=int,
        default=0,
        help="If >0, single TOP-N query only (no pagination file).",
    )
    ap.add_argument("--retries", type=int, default=6)
    ap.add_argument("--request-delay-sec", type=float, default=0.5)
    ap.add_argument("--base-backoff-sec", type=float, default=3.0)
    ap.add_argument("--max-backoff-sec", type=float, default=60.0)
    ap.add_argument(
        "--robust-quality-filters",
        action="store_true",
        help=(
            "Append TAP cuts: finite parallax/ruwe, parallax>0.05 mas, "
            "parallax/parallax_error>=5, ruwe<1.4 (recommended for cleaner catalogs)."
        ),
    )
    args = ap.parse_args()

    extra_where = ROBUST_QUALITY_EXTRA_WHERE if args.robust_quality_filters else ""

    progress_path = (
        Path(args.progress_json)
        if args.progress_json
        else args.out_csv.with_name(args.out_csv.stem + ".full_progress.json")
    )

    if args.dec_min < -90.0 or args.dec_max > 90.0:
        print("dec must stay within [-90, 90].", file=sys.stderr)
        return 1
    if args.dec_min > args.dec_max:
        print(
            "dec-min must be <= dec-max (swap your values or fix the Dec range).",
            file=sys.stderr,
        )
        return 1

    if args.top_n > 0:
        return download_top(
            args.ra_min,
            args.ra_max,
            args.dec_min,
            args.dec_max,
            args.all_ra,
            args.top_n,
            args.out_csv,
            args.retries,
            args.request_delay_sec,
            args.base_backoff_sec,
            args.max_backoff_sec,
            extra_where,
        )

    return download_paginated(
        args.ra_min,
        args.ra_max,
        args.dec_min,
        args.dec_max,
        args.all_ra,
        args.page_size,
        args.max_pages,
        args.out_csv,
        progress_path,
        args.retries,
        args.request_delay_sec,
        args.base_backoff_sec,
        args.max_backoff_sec,
        extra_where,
    )


if __name__ == "__main__":
    raise SystemExit(main())
