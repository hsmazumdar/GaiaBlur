#!/usr/bin/env python3
"""
Split each 1°x1° Gaia merged.csv into 36 (10' x 10') CSV files.

Input layout (expected):
  I:\\G3_Marged\\X###\\Y###\\merged.csv

Output layout (created):
  I:\\G3_36\\X###\\Y###\\0_0.csv ... 5_5.csv

Each output file is sorted by (ra, dec) ascending and all 36 files are created
even if a sub-bin has no stars (header-only CSV).

The script is resumable: it writes an append-only log and skips cells already
logged as "done" on re-run.
"""

from __future__ import annotations

import argparse
import csv
import os
import sys
import threading
import time
from dataclasses import dataclass
from pathlib import Path
from typing import Iterable


MERGED_NAME = "merged.csv"
SUBDIV = 6  # 60' / 10' = 6
STEP_DEG = 1.0 / SUBDIV  # 10 arcmin in degrees


@dataclass(frozen=True)
class Cell:
    x: int  # 0..359 (RA degrees)
    y: int  # 0..179 (Dec degrees, with y=0 => -90..-89)
    merged_path: Path


def _discover_cells(merged_root: Path) -> list[Cell]:
    cells: list[Cell] = []
    for dirpath, _dirnames, filenames in os.walk(merged_root):
        if MERGED_NAME not in filenames:
            continue
        p = Path(dirpath) / MERGED_NAME
        try:
            # ...\X000\Y000\merged.csv
            y_dir = p.parent.name
            x_dir = p.parent.parent.name
            if not (x_dir.startswith("X") and y_dir.startswith("Y")):
                continue
            x = int(x_dir[1:])
            y = int(y_dir[1:])
        except Exception:
            continue
        cells.append(Cell(x=x, y=y, merged_path=p))
    return cells


def _get_ra_dec_fieldnames(fieldnames: Iterable[str]) -> tuple[str, str]:
    lower = {f.lower(): f for f in fieldnames}
    ra = lower.get("ra")
    dec = lower.get("dec")
    if not ra or not dec:
        raise ValueError(
            "Could not find ra/dec columns. Expected headers containing 'ra' and 'dec'."
        )
    return ra, dec


def _ensure_36_files(out_dir: Path, header: list[str]) -> None:
    out_dir.mkdir(parents=True, exist_ok=True)
    for ix in range(SUBDIV):
        for iy in range(SUBDIV):
            p = out_dir / f"{ix}_{iy}.csv"
            if p.exists():
                continue
            with p.open("w", newline="", encoding="utf-8") as f:
                w = csv.writer(f, lineterminator="\n")
                if header:
                    w.writerow(header)


def _cell_bounds_deg(cell: Cell) -> tuple[float, float]:
    ra0 = float(cell.x)
    dec0 = -90.0 + float(cell.y)
    return ra0, dec0


def _subbin_index(value: float, base: float) -> int:
    rel = (value - base) / STEP_DEG
    idx = int(rel)
    if idx < 0:
        return -1
    if idx >= SUBDIV:
        return SUBDIV - 1 if rel <= SUBDIV else -1
    return idx


def _read_rows_sorted_into_subbins(
    merged_path: Path, cell: Cell
) -> tuple[list[str], list[list[list[str]]], list[tuple[str, int, list[str]]]]:
    """
    Returns: (header, bins, rejects) where:
      - bins[ix][iy] is a list of csv rows (list[str]), sorted by (ra, dec)
      - rejects is [(reason, line_no, row), ...] for dropped rows
    """
    ra0, dec0 = _cell_bounds_deg(cell)

    with merged_path.open("r", newline="", encoding="utf-8", errors="replace") as f:
        r = csv.reader(f)
        header = next(r, [])
        if not header:
            return [], [[[] for _ in range(SUBDIV)] for _ in range(SUBDIV)], []

        ra_field, dec_field = _get_ra_dec_fieldnames(header)
        ra_i = header.index(ra_field)
        dec_i = header.index(dec_field)
        source_id_i = -1
        for i, h in enumerate(header):
            hs = h.strip().strip('"').lower()
            if hs in {"source_id", "sourceid", "id"}:
                source_id_i = i
                break

        bins: list[list[list[tuple[float, float, list[str]]]]] = [
            [[] for _ in range(SUBDIV)] for _ in range(SUBDIV)
        ]
        rejects: list[tuple[str, int, list[str]]] = []

        for line_no, row in enumerate(r, start=2):
            if not row or all(not (c or "").strip() for c in row):
                rejects.append(("blank_row", line_no, row))
                continue
            if len(row) < len(header):
                row = row + [""] * (len(header) - len(row))

            # Repeated header lines occasionally appear in source data.
            if (
                ra_i < len(row)
                and dec_i < len(row)
                and row[ra_i].strip().lower() == "ra"
                and row[dec_i].strip().lower() == "dec"
            ):
                rejects.append(("embedded_header_row", line_no, row))
                continue

            try:
                ra = float(row[ra_i])
                dec = float(row[dec_i])
            except Exception:
                rejects.append(("parse_error_ra_or_dec", line_no, row))
                continue

            # Normalize RA into [0, 360).
            ra = ra % 360.0

            ix = _subbin_index(ra, ra0)
            iy = _subbin_index(dec, dec0)
            if ix < 0 or iy < 0:
                rejects.append(("out_of_cell_ra_dec", line_no, row))
                continue
            bins[ix][iy].append((ra, dec, row))

    # Sort each bin by (ra, dec) and strip sort keys.
    out_bins: list[list[list[list[str]]]] = [[[] for _ in range(SUBDIV)] for _ in range(SUBDIV)]
    for ix in range(SUBDIV):
        for iy in range(SUBDIV):
            b = bins[ix][iy]
            b.sort(key=lambda t: (t[0], t[1]))
            out_bins[ix][iy] = [t[2] for t in b]
    return header, out_bins, rejects


def _append_rejects(
    reject_log_path: Path,
    cell: Cell,
    merged_path: Path,
    header: list[str],
    rejects: list[tuple[str, int, list[str]]],
) -> int:
    if not rejects:
        return 0

    # Keep a compact, stable schema for later Gaia recovery.
    fieldnames = [
        "ts",
        "x",
        "y",
        "reason",
        "line_no",
        "source_path",
        "source_id",
        "ra_raw",
        "dec_raw",
        "row_raw",
    ]
    low = {h.strip().strip('"').lower(): i for i, h in enumerate(header)}
    i_ra = low.get("ra", -1)
    i_dec = low.get("dec", -1)
    i_sid = low.get("source_id", low.get("sourceid", low.get("id", -1)))
    ts = time.strftime("%Y-%m-%d %H:%M:%S")

    reject_log_path.parent.mkdir(parents=True, exist_ok=True)
    write_header = not reject_log_path.exists()
    with reject_log_path.open("a", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=fieldnames, lineterminator="\n")
        if write_header:
            w.writeheader()
        for reason, line_no, row in rejects:
            ra_raw = row[i_ra] if 0 <= i_ra < len(row) else ""
            dec_raw = row[i_dec] if 0 <= i_dec < len(row) else ""
            source_id = row[i_sid] if 0 <= i_sid < len(row) else ""
            w.writerow(
                {
                    "ts": ts,
                    "x": cell.x,
                    "y": cell.y,
                    "reason": reason,
                    "line_no": line_no,
                    "source_path": str(merged_path),
                    "source_id": source_id,
                    "ra_raw": ra_raw,
                    "dec_raw": dec_raw,
                    "row_raw": ",".join(row),
                }
            )
    return len(rejects)


def _write_bins(out_dir: Path, header: list[str], bins: list[list[list[list[str]]]]) -> int:
    """
    Writes 36 files and returns total written data rows (excluding header rows).
    """
    _ensure_36_files(out_dir, header)
    written = 0
    for ix in range(SUBDIV):
        for iy in range(SUBDIV):
            p = out_dir / f"{ix}_{iy}.csv"
            with p.open("w", newline="", encoding="utf-8") as f:
                w = csv.writer(f, lineterminator="\n")
                if header:
                    w.writerow(header)
                for row in bins[ix][iy]:
                    w.writerow(row)
                    written += 1
    return written


def _count_data_rows_quick(path: Path) -> int:
    if not path.is_file():
        return 0
    # Count '\n' quickly, assume one row per line, subtract header.
    n = 0
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            n += chunk.count(b"\n")
    return max(0, n - 1)


class ResumeLog:
    def __init__(self, log_path: Path) -> None:
        self._log_path = log_path
        self._lock = threading.Lock()
        self._done: set[str] = set()
        self._load()

    def _load(self) -> None:
        if not self._log_path.is_file():
            return
        with self._log_path.open("r", encoding="utf-8", errors="replace") as f:
            for line in f:
                line = line.strip()
                if not line:
                    continue
                # Format: ts,x,y,status,in_rows,out_rows,merged_path,out_dir
                parts = line.split(",", 7)
                if len(parts) < 4:
                    continue
                _ts, x, y, status = parts[:4]
                if status == "done":
                    self._done.add(f"{x}:{y}")

    def is_done(self, cell: Cell) -> bool:
        return f"{cell.x}:{cell.y}" in self._done

    def append_done(
        self,
        cell: Cell,
        in_rows: int,
        out_rows: int,
        merged_path: Path,
        out_dir: Path,
    ) -> None:
        ts = time.strftime("%Y-%m-%d %H:%M:%S")
        line = f"{ts},{cell.x},{cell.y},done,{in_rows},{out_rows},{merged_path},{out_dir}\n"
        with self._lock:
            self._log_path.parent.mkdir(parents=True, exist_ok=True)
            with self._log_path.open("a", encoding="utf-8", newline="") as f:
                f.write(line)
            self._done.add(f"{cell.x}:{cell.y}")


def _process_one_cell(cell: Cell, merged_root: Path, out_root: Path, log: ResumeLog) -> tuple[Cell, int, int]:
    rel = cell.merged_path.parent.relative_to(merged_root)  # X###\Y###
    out_dir = out_root / rel

    if log.is_done(cell):
        return cell, -1, -1

    header, bins, rejects = _read_rows_sorted_into_subbins(cell.merged_path, cell)
    out_rows = _write_bins(out_dir, header, bins)
    in_rows = _count_data_rows_quick(cell.merged_path)
    _append_rejects(out_root / "split_36_rejects.csv", cell, cell.merged_path, header, rejects)

    log.append_done(
        cell=cell,
        in_rows=in_rows,
        out_rows=out_rows,
        merged_path=cell.merged_path,
        out_dir=out_dir,
    )
    return cell, in_rows, out_rows


def main() -> None:
    ap = argparse.ArgumentParser(description="Split merged.csv into 36 sub-cell CSVs.")
    ap.add_argument("--merged-root", type=str, default=r"G:\G3_Marged", help="Input root.")
    ap.add_argument("--out-root", type=str, default=r"G:\G3_36", help="Output root.")
    ap.add_argument(
        "--only-x",
        type=int,
        default=None,
        help="Process only this X### cell (0-359).",
    )
    ap.add_argument(
        "--only-y",
        type=int,
        default=None,
        help="Process only this Y### cell (0-179).",
    )
    ap.add_argument(
        "--max-cells",
        type=int,
        default=0,
        help="If >0, process only the first N discovered cells (for testing).",
    )
    ap.add_argument(
        "--workers",
        type=int,
        default=0,
        help="Thread workers (default: 2x CPU, clamped).",
    )
    ap.add_argument(
        "--log",
        type=str,
        default="split_36_log.csv",
        help="Log filename under out-root (CSV lines).",
    )
    args = ap.parse_args()

    merged_root = Path(args.merged_root)
    out_root = Path(args.out_root)
    log = ResumeLog(out_root / args.log)

    cells = _discover_cells(merged_root)
    if not cells:
        raise SystemExit(f"No {MERGED_NAME} found under: {merged_root}")

    if args.only_x is not None:
        cells = [c for c in cells if c.x == args.only_x]
    if args.only_y is not None:
        cells = [c for c in cells if c.y == args.only_y]
    cells.sort(key=lambda c: (c.x, c.y))
    if args.max_cells and args.max_cells > 0:
        cells = cells[: args.max_cells]

    total = len(cells)
    if total == 0:
        raise SystemExit("No cells matched the requested filter(s).")
    workers = args.workers
    if workers <= 0:
        workers = min(64, max(8, (os.cpu_count() or 4) * 2))

    start = time.time()
    done = 0
    skipped = 0
    bad = 0

    last_report = 0.0

    # Import here to keep top-of-file imports simple.
    from concurrent.futures import ThreadPoolExecutor, as_completed

    print(f"Input:  {merged_root}", file=sys.stderr, flush=True)
    print(f"Output: {out_root}", file=sys.stderr, flush=True)
    print(f"Cells:  {total:,}", file=sys.stderr, flush=True)
    print(f"Workers:{workers}", file=sys.stderr, flush=True)
    print("Running...", file=sys.stderr, flush=True)

    with ThreadPoolExecutor(max_workers=workers) as ex:
        futs = [ex.submit(_process_one_cell, c, merged_root, out_root, log) for c in cells]
        for fut in as_completed(futs):
            try:
                _cell, in_rows, out_rows = fut.result()
                if in_rows == -1 and out_rows == -1:
                    skipped += 1
                else:
                    if in_rows != out_rows:
                        bad += 1
                done += 1
            except Exception:
                done += 1
                bad += 1

            now = time.time()
            if (now - last_report) >= 10.0 or done == total:
                last_report = now
                elapsed = now - start
                rate = done / elapsed if elapsed > 0 else 0.0
                eta_s = (total - done) / rate if rate > 0 else 0.0
                print(
                    f"Progress: {done:,}/{total:,} ({100.0*done/total:.1f}%) | "
                    f"skipped={skipped:,} bad={bad:,} | "
                    f"elapsed={elapsed:.0f}s eta={eta_s:.0f}s",
                    file=sys.stderr,
                    flush=True,
                )

    print("Done.", file=sys.stderr, flush=True)
    if bad:
        print(
            f"Warning: {bad} cell(s) had row mismatches or errors. See log: {out_root / args.log}",
            file=sys.stderr,
            flush=True,
        )


if __name__ == "__main__":
    main()

