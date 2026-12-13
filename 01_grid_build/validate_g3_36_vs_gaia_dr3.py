#!/usr/bin/env python3
"""
Validate a random sample of stars from G3_36 patch CSVs against Gaia DR3 (archive).

For each sampled row, queries gaiadr3.gaia_source by source_id and compares
ra, dec, parallax, phot_g_mean_mag to the archive values.

Requirements:
  - Internet access to https://gea.esac.esa.int/tap-server/tap/sync
  - No extra Python packages (uses urllib + csv only).

Usage:
  python validate_g3_36_vs_gaia_dr3.py --g3-root "G:\\G3_36" --sample 200
  python validate_g3_36_vs_gaia_dr3.py --g3-root "G:\\G3_36" --sample 50 --seed 42

Exit code: 0 if all sampled stars match within tolerances; 1 otherwise.
"""

from __future__ import annotations

import argparse
import csv
import io
import json
import math
import random
from decimal import Decimal, InvalidOperation
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from pathlib import Path
from typing import Any

TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"

# Match expectations: export float noise; allow generous sky tolerance in mas.
DEFAULT_TOL_RA_DEC_MAS = 50.0  # milliarcsec (positional consistency)
DEFAULT_TOL_MAG = 0.02
DEFAULT_TOL_PLX_MAS = 0.02  # parallax in mas


def _tap_get_csv(adql: str, timeout: float) -> str:
    params = {
        "REQUEST": "doQuery",
        "LANG": "ADQL",
        "FORMAT": "csv",
        "QUERY": adql,
    }
    url = TAP_SYNC + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "G3_36-validator/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        return resp.read().decode("utf-8", errors="replace")


def _parse_tap_csv(text: str) -> list[dict[str, str]]:
    """Skip comment lines (#) that ESA often prepends."""
    buf = io.StringIO(text)
    lines = []
    for line in buf:
        if line.lstrip().startswith("#"):
            continue
        lines.append(line)
    if not lines:
        return []
    r = csv.DictReader(io.StringIO("".join(lines)))
    return [dict(row) for row in r]


def _random_nonempty_patch(g3: Path, rng: random.Random, attempts: int = 80) -> Path | None:
    for _ in range(attempts):
        xi = rng.randint(0, 359)
        yi = rng.randint(0, 179)
        sx = rng.randint(0, 5)
        sy = rng.randint(0, 5)
        p = g3 / f"X{xi:03d}" / f"Y{yi:03d}" / f"{sx}_{sy}.csv"
        try:
            if p.is_file() and p.stat().st_size > 200:
                return p
        except OSError:
            continue
    return None


def _reservoir_sample_rows(
    path: Path, k: int, rng: random.Random
) -> list[dict[str, str]]:
    reservoir: list[dict[str, str]] = []
    with open(path, encoding="utf-8", newline="", errors="replace") as f:
        reader = csv.DictReader(f)
        for i, row in enumerate(reader):
            if i < k:
                reservoir.append(row)
            else:
                j = rng.randint(0, i)
                if j < k:
                    reservoir[j] = row
    return reservoir


def _find_col(row: dict[str, str], *names: str) -> str | None:
    lower = {k.strip().lower(): k for k in row.keys()}
    for n in names:
        if n.lower() in lower:
            return lower[n.lower()]
    return None


def _f(row: dict[str, str], key: str | None) -> float | None:
    if not key:
        return None
    s = (row.get(key) or "").strip()
    if s == "":
        return None
    try:
        return float(s)
    except ValueError:
        return None


def _parse_gaia_source_id(s: str) -> int | None:
    """Gaia source_id needs full int64 precision; float() can corrupt large values."""
    s = (s or "").strip().strip('"')
    if not s:
        return None
    if s.isdigit():
        return int(s)
    try:
        return int(Decimal(s))
    except (InvalidOperation, ValueError, OverflowError):
        return None


def _i64(row: dict[str, str], key: str | None) -> int | None:
    if not key:
        return None
    return _parse_gaia_source_id(row.get(key, "") or "")


def _deg_diff_mas(a_deg: float, b_deg: float, dec_deg: float) -> float:
    """Approx separation in mas for small deltas (dec for RA scale)."""
    dra = (a_deg - b_deg) * 3600.0 * 1000.0 * math.cos(math.radians(dec_deg))
    return abs(dra)


def sample_stars(
    g3: Path, n: int, rng: random.Random
) -> list[tuple[Path, dict[str, str]]]:
    out: list[tuple[Path, dict[str, str]]] = []
    tries = 0
    while len(out) < n and tries < n * 30:
        tries += 1
        patch = _random_nonempty_patch(g3, rng)
        if patch is None:
            continue
        rows = _reservoir_sample_rows(patch, 1, rng)
        if rows:
            out.append((patch, rows[0]))
    return out


def fetch_dr3_by_source_ids(
    ids: list[int], timeout: float, pause_s: float
) -> dict[int, dict[str, str]]:
    if not ids:
        return {}
    # ADQL bigint IN list
    id_str = ",".join(str(i) for i in ids)
    adql = f"""
SELECT source_id, ra, dec, parallax, phot_g_mean_mag
FROM gaiadr3.gaia_source
WHERE source_id IN ({id_str})
""".strip()
    if pause_s > 0:
        time.sleep(pause_s)
    text = _tap_get_csv(adql, timeout=timeout)
    rows = _parse_tap_csv(text)
    out: dict[int, dict[str, str]] = {}
    for row in rows:
        sid = _i64(row, "source_id")
        if sid is not None:
            out[sid] = row
    return out


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument("--g3-root", type=Path, default=Path(r"G:\G3_36"))
    ap.add_argument("--sample", type=int, default=150, help="Number of stars to validate.")
    ap.add_argument("--seed", type=int, default=None)
    ap.add_argument("--batch", type=int, default=120, help="source_ids per TAP query.")
    ap.add_argument("--timeout", type=float, default=120.0)
    ap.add_argument("--tap-pause", type=float, default=0.25, help="Seconds between TAP calls.")
    ap.add_argument("--tol-mas", type=float, default=DEFAULT_TOL_RA_DEC_MAS)
    ap.add_argument("--tol-mag", type=float, default=DEFAULT_TOL_MAG)
    ap.add_argument("--tol-plx", type=float, default=DEFAULT_TOL_PLX_MAS)
    ap.add_argument(
        "--json-out",
        type=Path,
        default=None,
        help="Write detailed results JSON here.",
    )
    args = ap.parse_args()

    g3 = args.g3_root
    if not g3.is_dir():
        print(f"G3 root not found: {g3}", file=sys.stderr)
        return 1

    rng = random.Random(args.seed)

    print(f"Sampling {args.sample} stars from {g3} ...", flush=True)
    picked = sample_stars(g3, args.sample, rng)
    if len(picked) < args.sample:
        print(
            f"Warning: only found {len(picked)} non-empty samples "
            f"(increase attempts or check grid).",
            file=sys.stderr,
        )

    local_by_id: dict[int, dict[str, Any]] = {}
    for patch, row in picked:
        sid_k = _find_col(row, "source_id", "sourceid", "id")
        sid = _i64(row, sid_k)
        if sid is None:
            continue
        ra_k = _find_col(row, "ra")
        dec_k = _find_col(row, "dec")
        plx_k = _find_col(row, "parallax")
        g_k = _find_col(row, "phot_g_mean_mag", "g_mag", "gmag")
        local_by_id[sid] = {
            "patch": str(patch),
            "ra": _f(row, ra_k),
            "dec": _f(row, dec_k),
            "parallax": _f(row, plx_k),
            "phot_g_mean_mag": _f(row, g_k),
        }

    ids = sorted(local_by_id.keys())
    if not ids:
        print("No valid source_id in sample.", file=sys.stderr)
        return 1

    print(f"Querying Gaia DR3 for {len(ids)} source_ids (TAP) ...", flush=True)
    dr3: dict[int, dict[str, str]] = {}
    try:
        for i in range(0, len(ids), args.batch):
            batch = ids[i : i + args.batch]
            dr3.update(fetch_dr3_by_source_ids(batch, args.timeout, args.tap_pause))
    except urllib.error.URLError as e:
        print(
            "TAP request failed (network/DNS/firewall?). "
            "On this machine, ensure HTTPS access to gea.esac.esa.int.\n"
            f"Error: {e}",
            file=sys.stderr,
        )
        return 2

    missing = [i for i in ids if i not in dr3]
    matched = [i for i in ids if i in dr3]

    max_dra_mas = 0.0
    max_ddec_mas = 0.0
    max_dplx = 0.0
    max_dg = 0.0
    failures: list[dict[str, Any]] = []

    for sid in matched:
        loc = local_by_id[sid]
        ar = dr3[sid]
        ra_l, dec_l = loc["ra"], loc["dec"]
        ra_a = _f(ar, "ra")
        dec_a = _f(ar, "dec")
        plx_l = loc["parallax"]
        plx_a = _f(ar, "parallax")
        g_l = loc["phot_g_mean_mag"]
        g_a = _f(ar, "phot_g_mean_mag")

        bad: list[str] = []
        if ra_l is not None and ra_a is not None and dec_l is not None and dec_a is not None:
            # RA wrap at 360°; difference in degrees then mas (scaled by cos(dec))
            d_ra_deg = abs(ra_l - ra_a) % 360.0
            d_ra_deg = min(d_ra_deg, 360.0 - d_ra_deg)
            dra_mas = d_ra_deg * 3600.0 * 1000.0 * math.cos(math.radians(dec_a))
            ddec_mas = abs(dec_l - dec_a) * 3600.0 * 1000.0
            max_dra_mas = max(max_dra_mas, dra_mas)
            max_ddec_mas = max(max_ddec_mas, ddec_mas)
            if dra_mas > args.tol_mas:
                bad.append(f"d_ra_mas={dra_mas:.3f}>{args.tol_mas}")
            if ddec_mas > args.tol_mas:
                bad.append(f"d_dec_mas={ddec_mas:.3f}>{args.tol_mas}")
        if plx_l is not None and plx_a is not None:
            d = abs(plx_l - plx_a)
            max_dplx = max(max_dplx, d)
            if d > args.tol_plx:
                bad.append(f"d_plx_mas={d:.5f}>{args.tol_plx}")
        if g_l is not None and g_a is not None:
            d = abs(g_l - g_a)
            max_dg = max(max_dg, d)
            if d > args.tol_mag:
                bad.append(f"d_Gmag={d:.5f}>{args.tol_mag}")

        if bad:
            failures.append({"source_id": sid, "patch": loc["patch"], "issues": bad})

    report = {
        "g3_root": str(g3),
        "sample_requested": args.sample,
        "local_rows_with_source_id": len(local_by_id),
        "tap_matched": len(matched),
        "tap_missing_source_ids": len(missing),
        "max_abs_d_ra_mas": max_dra_mas,
        "max_abs_d_dec_mas": max_ddec_mas,
        "max_abs_d_parallax_mas": max_dplx,
        "max_abs_d_phot_g_mean_mag": max_dg,
        "tolerances": {
            "ra_dec_mas": args.tol_mas,
            "parallax_mas": args.tol_plx,
            "phot_g_mean_mag": args.tol_mag,
        },
        "failures": failures[:50],
        "missing_source_id_sample": missing[:20],
    }

    print(json.dumps({k: v for k, v in report.items() if k != "failures"}, indent=2))
    if missing:
        print(
            f"\nMissing in DR3 (should be 0 for real Gaia ids): {len(missing)} "
            f"(showing up to 20): {missing[:20]}",
            file=sys.stderr,
        )
    if failures:
        print(f"\nTolerance failures: {len(failures)} (showing up to 10)", file=sys.stderr)
        for frow in failures[:10]:
            print(f"  {frow}", file=sys.stderr)
    else:
        print("\nAll matched source_ids agree within tolerances.", flush=True)

    if args.json_out:
        args.json_out.parent.mkdir(parents=True, exist_ok=True)
        with open(args.json_out, "w", encoding="utf-8") as jf:
            json.dump(report, jf, indent=2)

    ok = not missing and not failures
    return 0 if ok else 1


if __name__ == "__main__":
    raise SystemExit(main())
