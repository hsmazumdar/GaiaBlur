"""G3_FillSouth-Now / probe_filter.py
Find which Gaia DR3 selection the existing G3_36 patches used, by comparing local
row counts in complete patches with archive COUNT(*) under candidate filters.
Writes probe_filter.log next to this script."""
import csv, sys, time, urllib.parse, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
G3 = Path(r"D:\Gaia_Hsm\G3_36")
PATCHES = [  # X, Y, sx, sy, ra0, dec0  (10' patch = [ra0, ra0+1/6) x [dec0, dec0+1/6))
    (245, 141, 1, 3, 245.166667, 51.500000), (77, 14, 1, 1, 77.166667, -75.833333),
    (15, 21, 5, 1, 15.833333, -68.833333), (92, 109, 5, 0, 92.833333, 19.000000),
    (346, 84, 3, 2, 346.500000, -5.666667), (88, 96, 3, 2, 88.500000, 6.333333),
    (76, 85, 3, 3, 76.500000, -4.500000), (310, 166, 5, 2, 310.833333, 76.333333),
    (337, 125, 1, 2, 337.166667, 35.333333), (118, 141, 0, 1, 118.000000, 51.166667),
    (183, 104, 1, 3, 183.166667, 14.500000), (225, 121, 5, 0, 225.833333, 31.000000)]
FILTERS = {
    "all": "",
    "plx_notnull": " AND parallax IS NOT NULL",
    "plx_notnull_ruwe_lt1.4": " AND parallax IS NOT NULL AND ruwe < 1.4",
    "plx_gt0.05_ruwe_finite": " AND parallax > 0.05 AND ruwe IS NOT NULL",
    "G_lt_21_plx": " AND parallax IS NOT NULL AND phot_g_mean_mag < 21",
}
TAPS = ["https://gea.esac.esa.int/tap-server/tap/sync", "https://gaia.ari.uni-heidelberg.de/tap/sync"]
LOG = open(HERE / "probe_filter.log", "w", encoding="utf-8")


def log(*a):
    s = " ".join(str(x) for x in a); print(s, flush=True); LOG.write(s + "\n"); LOG.flush()


def count(where):
    q = f"SELECT COUNT(*) AS n FROM gaiadr3.gaia_source WHERE {where}"
    for tap in TAPS:
        try:
            data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode()
            with urllib.request.urlopen(tap, data=data, timeout=120) as r:
                txt = r.read().decode()
            return int(txt.strip().splitlines()[-1].strip().strip('"')), tap.split("/")[2]
        except Exception as e:
            log("  tap error", tap, repr(e)[:200])
    return None, None


log("patch, local, " + ", ".join(FILTERS))
tot = {k: 0 for k in FILTERS}; tot_local = 0
for X, Y, sx, sy, ra0, dec0 in PATCHES:
    p = G3 / f"X{X:03d}" / f"Y{Y:03d}" / f"{sx}_{sy}.csv"
    local = sum(1 for _ in open(p, encoding="utf-8", errors="replace")) - 1 if p.exists() else -1
    box = f"ra >= {ra0:.6f} AND ra < {ra0 + 1/6:.6f} AND dec >= {dec0:.6f} AND dec < {dec0 + 1/6:.6f}"
    res = {}
    for k, f in FILTERS.items():
        n, host = count(box + f); res[k] = n; time.sleep(0.3)
        if n is not None: tot[k] += n
    tot_local += max(local, 0)
    log(f"X{X:03d}/Y{Y:03d}/{sx}_{sy}", local, ", ".join(f"{k}={v}" for k, v in res.items()), "via", host)
log("TOTAL local", tot_local, " | ", ", ".join(f"{k}={v}" for k, v in tot.items()))
log("done")
