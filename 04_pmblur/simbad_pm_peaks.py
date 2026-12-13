"""Identify unmatched proper-motion peaks with SIMBAD (TAP), as BlurDiag-Now\\identify_peaks.py does.
Usage: python simbad_pm_peaks.py <folder>   (reads <folder>\\pm_unmatched_peaks.csv,
writes <folder>\\pm_unmatched_simbad.csv). For each peak: up to 5 cluster / galaxy / nebula / association
objects within 0.3 deg, nearest first. Resumable (skips peaks already written)."""
import csv, io, sys, time, urllib.parse, urllib.request
from pathlib import Path

D = Path(sys.argv[1]) if len(sys.argv) > 1 else Path(__file__).resolve().parent / "out_v2"
src = D / "pm_unmatched_clean.csv" if (D / "pm_unmatched_clean.csv").exists() else D / "pm_unmatched_peaks.csv"
dst = D / "pm_unmatched_simbad.csv"
HOSTS = ["https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.harvard.edu/simbad/sim-tap/sync",
         "https://simbad.u-strasbg.fr/simbad/sim-tap/sync"]
TYPES = ("OpC", "Cl*", "GlC", "As*", "MGr", "C?*", "Gl?", "G", "GiG", "GiC", "GiP", "BiC", "IG", "PaG", "SBG",
         "LSB", "bCG", "ClG", "GrG", "CGG", "PN", "HII", "SNR", "Neb", "RNe", "DNe", "MoC", "cor", "SFR", "YSO")
tl = ",".join(f"'{t}'" for t in TYPES)


def query(ra, dec, rad=0.3):
    adql = (f"SELECT TOP 40 main_id, otype, ra, dec, galdim_majaxis, "
            f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec})) AS sep "
            f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {rad})) = 1 "
            f"AND otype IN ({tl}) ORDER BY sep")
    q = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql})
    last = None
    for attempt in range(3):
        for h in HOSTS:
            try:
                with urllib.request.urlopen(h + "?" + q, timeout=120) as r:
                    return list(csv.DictReader(io.StringIO(r.read().decode("utf-8", "replace"))))
            except Exception as e:
                last = e
        time.sleep(30)
    raise last


if not src.exists():
    print("no", src); sys.exit(0)
rows = list(csv.DictReader(open(src)))
done = {}
if dst.exists():
    for r in csv.DictReader(open(dst)):
        done[(r["ra"], r["dec"], r["slice"])] = r
out = []
for i, p in enumerate(rows):
    k = (p["ra"], p["dec"], p["slice"])
    if k in done and not done[k]["simbad_top5"].startswith("ERROR"):
        out.append(done[k]); continue
    try:
        hits = query(float(p["ra"]), float(p["dec"]))[:5]
        txt = " | ".join(f"{h['main_id']} [{h['otype']}] sep={float(h['sep']):.3f}" for h in hits) or "none"
    except Exception as e:
        txt = f"ERROR {e!r}"
    p["simbad_top5"] = txt
    out.append(p)
    print(i + 1, len(rows), p["ra"], p["dec"], txt[:150], flush=True)
    time.sleep(0.5)
    if (i + 1) % 20 == 0 or i + 1 == len(rows):
        with open(dst, "w", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
with open(dst, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys())); w.writeheader(); w.writerows(out)
print("written", dst)
