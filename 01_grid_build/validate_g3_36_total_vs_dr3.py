#!/usr/bin/env python3
"""
Compare total star row count embedded in gaia_master_density_raw.npy to Gaia DR3.

- G3_36 total: sum(density_raw)/4 (each 10' patch count is replicated 2x2 in the master grid).
- Gaia DR3: optional live query COUNT(*) on gaiadr3.gaia_source via ESA TAP (needs internet).

Published reference (no query): Gaia DR3 `gaia_source` contains about 1.8 billion rows.

Usage:
  python validate_g3_36_total_vs_dr3.py --density-npy "G:\\G3_36_Masters\\gaia_master_density_raw.npy"
  python validate_g3_36_total_vs_dr3.py --tap   # also query archive (slow, may timeout)
"""

from __future__ import annotations

import argparse
import csv
import io
import sys
import urllib.parse
import urllib.request

TAP_SYNC = "https://gea.esac.esa.int/tap-server/tap/sync"


def total_from_npy(path: str) -> int:
    import numpy as np

    d = np.load(path)
    if d.ndim != 2:
        raise ValueError(f"Expected 2D density array, got {d.shape}")
    return int(round(float(d.sum()) / 4.0))


def tap_dr3_total_sources(timeout: float) -> int:
    q = "SELECT COUNT(*) AS n FROM gaiadr3.gaia_source"
    params = {"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}
    url = TAP_SYNC + "?" + urllib.parse.urlencode(params)
    req = urllib.request.Request(url, headers={"User-Agent": "g3-36-validator/1.0"})
    with urllib.request.urlopen(req, timeout=timeout) as resp:
        text = resp.read().decode("utf-8", errors="replace")
    lines = [ln for ln in text.splitlines() if ln.strip() and not ln.lstrip().startswith("#")]
    if len(lines) < 2:
        raise RuntimeError(f"Unexpected TAP response:\n{text[:2000]}")
    r = csv.reader(io.StringIO("\n".join(lines)))
    header = next(r)
    row = next(r)
    # find column (n or first)
    try:
        i = [h.lower() for h in header].index("n")
    except ValueError:
        i = 0
    return int(float(row[i]))


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__)
    ap.add_argument(
        "--density-npy",
        type=str,
        default=r"G:\G3_36_Masters\gaia_master_density_raw.npy",
    )
    ap.add_argument(
        "--tap",
        action="store_true",
        help="Query ESA for COUNT(*) on gaiadr3.gaia_source (requires HTTPS to gea.esac.esa.int).",
    )
    ap.add_argument("--timeout", type=float, default=600.0)
    args = ap.parse_args()

    g3_total = total_from_npy(args.density_npy)
    print(f"G3_36 estimated total star rows (from density .npy): {g3_total:,}")
    print(
        "  (Each Gaia source appears in one 10' patch; sum of patch row counts.)\n",
        flush=True,
    )

    # ESA/CU9: Gaia DR3 archive lists ~1.8e9 sources in gaiadr3.gaia_source (exact figure drifts with releases).
    dr3_ref = 1_800_000_000
    print(f"Gaia DR3 reference (round published scale): ~{dr3_ref:,} sources in gaia_source")
    print(f"  G3_36 / DR3 (very rough): {100.0 * g3_total / dr3_ref:.2f}%")
    print(
        "\nG3_36 is your tiled subset (existing grid + black-zone merge); it is not expected to "
        "hold every DR3 source unless you have ingested the full catalogue.\n",
        flush=True,
    )

    if args.tap:
        try:
            n = tap_dr3_total_sources(args.timeout)
            print(f"TAP COUNT(*) gaiadr3.gaia_source: {n:,}")
            print(f"  G3_36 / TAP: {100.0 * g3_total / n:.2f}%")
        except Exception as e:
            print(f"TAP query failed: {e}", file=sys.stderr)
            return 2
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
