"""Identify unmatched star-count peaks with SIMBAD (TAP).
Reads out\\unmatched_peaks_complete_sky.csv, writes out\\unmatched_peaks_simbad.csv
For each peak: nearest galaxy / cluster / nebula-type SIMBAD objects within 0.3 deg."""
import csv, io, sys, time, urllib.parse, urllib.request
from pathlib import Path

OUT = Path(__file__).resolve().parent / "out"
src = OUT / "unmatched_peaks_complete_sky.csv"
dst = OUT / "unmatched_peaks_simbad.csv"
HOSTS = ["https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.harvard.edu/simbad/sim-tap/sync",
         "https://simbad.u-strasbg.fr/simbad/sim-tap/sync"]
TYPES = ("G", "GiG", "GiC", "GiP", "BiC", "IG", "PaG", "SBG", "SyG", "Sy1", "Sy2", "AGN", "LIN", "EmG", "H2G",
         "LSB", "bCG", "GlC", "OpC", "Cl*", "As*", "MGr", "ClG", "GrG", "CGG", "PN", "HII", "SNR", "Neb", "RNe",
         "DNe", "MoC", "QSO", "Sy*")
tl = ",".join(f"'{t}'" for t in TYPES)


def query(ra, dec, rad=0.3):
    adql = (f"SELECT TOP 40 main_id, otype, ra, dec, galdim_majaxis, "
            f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec})) AS sep "
            f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {rad})) = 1 "
            f"AND otype IN ({tl}) ORDER BY sep")
    q = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql})
    last = None
    for h in HOSTS:
        try:
            with urllib.request.urlopen(h + "?" + q, timeout=120) as r:
                return list(csv.DictReader(io.StringIO(r.read().decode("utf-8", "replace"))))
        except Exception as e:
            last = e
    raise last


rows = list(csv.DictReader(open(src)))
out = []
for i, p in enumerate(rows):
    try:
        hits = query(float(p["ra"]), float(p["dec"]))
        def size(h):
            try:
                return float(h["galdim_majaxis"])
            except (TypeError, ValueError):
                return -1.0
        hits = sorted(hits, key=size, reverse=True)[:5]
        txt = " | ".join(f"{h['main_id']} [{h['otype']}] sep={float(h['sep']):.3f} maj={h['galdim_majaxis']}" for h in hits)
    except Exception as e:
        txt = f"ERROR {e!r}"
    p["simbad_top5_by_size"] = txt
    out.append(p)
    print(i + 1, len(rows), p["ra"], p["dec"], txt[:160], flush=True)
    time.sleep(0.5)
with open(dst, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(out[0].keys()))
    w.writeheader(); w.writerows(out)
print("written", dst)
