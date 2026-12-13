"""Completeness audit of the ORIGINAL G3_36 cells (those not re-downloaded by G3_FillSouth-Now).
For a random sample of 1-degree cells: stars on disk (sum of the 36 patches, from PMBlur-Now\\out\\counts_full.npy)
vs. the Gaia archive COUNT(*) with the same selection (parallax IS NOT NULL AND ruwe < 1.4).
Writes <out>\\completeness_audit.csv and prints a summary. Usage: python audit_completeness.py out_v3 [n_cells]"""
import csv, io, json, sys, time, urllib.parse, urllib.request
from pathlib import Path
import numpy as np

OUT = Path(sys.argv[1]) if len(sys.argv) > 1 else Path("out_v3")
N = int(sys.argv[2]) if len(sys.argv) > 2 else 300
OUT.mkdir(exist_ok=True)
TAP = "https://gea.esac.esa.int/tap-server/tap/sync"
cnt = np.load(Path(__file__).resolve().parent / "out" / "counts_full.npy")
fill = set()
for r in csv.DictReader(open(r"D:\Gaia_Hsm\G3_Code\G3_FillSouth-Now\fill_cells.csv")):
    fill.add((int(r["X"]), int(r["Y"])))
rng = np.random.default_rng(42)
cand = [(x, y) for x in range(360) for y in range(1, 179) if (x, y) not in fill]
w = np.array([np.cos(np.radians(y - 89.5)) for _, y in cand]); w /= w.sum()     # area-weighted sample
pick = [cand[i] for i in rng.choice(len(cand), N, replace=False, p=w)]

dst = OUT / "completeness_audit.csv"
done = {}
if dst.exists():
    for r in csv.DictReader(open(dst)):
        done[(int(r["X"]), int(r["Y"]))] = r


def archive_count(x, y):
    q = (f"SELECT COUNT(*) AS n FROM gaiadr3.gaia_source WHERE ra >= {x} AND ra < {x + 1} "
         f"AND dec >= {y - 90} AND dec < {y - 89} AND parallax IS NOT NULL AND ruwe < 1.4")
    url = TAP + "?" + urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q})
    for k in range(12):
        try:
            with urllib.request.urlopen(url, timeout=300) as r:
                return int(list(csv.DictReader(io.StringIO(r.read().decode())))[0]["n"])
        except Exception as e:
            time.sleep(min(600, 10 * 2 ** k))
    return -1


rows = []
for i, (x, y) in enumerate(pick):
    if (x, y) in done and int(done[(x, y)]["archive"]) >= 0:
        rows.append(done[(x, y)]); continue
    disk_patches = cnt[y * 6:(y + 1) * 6, x * 6:(x + 1) * 6]
    disk = int(disk_patches[disk_patches > 0].sum())
    arc = archive_count(x, y)
    rows.append({"X": x, "Y": y, "ra": x + 0.5, "dec": y - 89.5, "disk": disk, "archive": arc,
                 "frac": (disk / arc) if arc > 0 else ""})
    print(i + 1, N, x, y, disk, arc, flush=True)
    if (i + 1) % 10 == 0:
        with open(dst, "w", newline="") as f:
            wr = csv.DictWriter(f, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
with open(dst, "w", newline="") as f:
    wr = csv.DictWriter(f, fieldnames=list(rows[0].keys())); wr.writeheader(); wr.writerows(rows)
fr = np.array([float(r["frac"]) for r in rows if r["frac"] not in ("", None)])
s = {"n": int(len(fr)), "median": float(np.median(fr)), "q10": float(np.quantile(fr, 0.1)),
     "frac_below_0.95": float((fr < 0.95).mean()), "frac_below_0.8": float((fr < 0.8).mean()),
     "frac_above_1.05": float((fr > 1.05).mean())}
json.dump(s, open(OUT / "completeness_summary.json", "w"), indent=1)
print("summary", s)
