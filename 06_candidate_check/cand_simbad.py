"""SIMBAD check around the open candidates (GET, three mirrors, as simbad_pm_peaks.py).
Writes cand_simbad.csv next to this script: all object types within 0.5 deg, and clusters /
galaxies / associations within 2 deg."""
import csv, io, time, urllib.parse, urllib.request
from pathlib import Path

HERE = Path(__file__).resolve().parent
HOSTS = ["https://simbad.cds.unistra.fr/simbad/sim-tap/sync", "https://simbad.harvard.edu/simbad/sim-tap/sync",
         "https://simbad.u-strasbg.fr/simbad/sim-tap/sync"]
TYPES = ("OpC", "Cl*", "GlC", "As*", "MGr", "C?*", "Gl?", "G", "GiG", "GiC", "GiP", "BiC", "IG", "PaG", "SBG",
         "LSB", "bCG", "ClG", "GrG", "CGG", "SFR")
tl = ",".join(f"'{t}'" for t in TYPES)
TARGETS = [("C1_41.08+43.25", 41.08, 43.25), ("C2_131.92+11.58", 131.92, 11.58), ("C3_210.75+28.58", 210.75, 28.58),
           ("P198_202.08+33.58", 202.083333, 33.583333), ("P163_286.92+24.92", 286.916667, 24.916667)]


def query(ra, dec, rad, typed):
    extra = f" AND otype IN ({tl})" if typed else ""
    adql = (f"SELECT TOP 60 main_id, otype, ra, dec, galdim_majaxis, "
            f"DISTANCE(POINT('ICRS', ra, dec), POINT('ICRS', {ra}, {dec})) AS sep "
            f"FROM basic WHERE CONTAINS(POINT('ICRS', ra, dec), CIRCLE('ICRS', {ra}, {dec}, {rad})) = 1{extra} ORDER BY sep")
    q = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": adql})
    last = None
    for attempt in range(3):
        for h in HOSTS:
            try:
                with urllib.request.urlopen(h + "?" + q, timeout=120) as r:
                    return list(csv.DictReader(io.StringIO(r.read().decode("utf-8", "replace"))))
            except Exception as e:
                last = e; print(h, repr(e), flush=True)
        time.sleep(20)
    raise last


rows = []
for name, ra, dec in TARGETS:
    for rad, typed in ((0.5, False), (2.0, True)):
        try:
            hits = query(ra, dec, rad, typed)
        except Exception as e:
            hits = []; print(name, rad, "ERROR", repr(e), flush=True)
        for h in hits:
            rows.append({"target": name, "radius_deg": rad, **h})
        print(name, rad, len(hits), flush=True)
with open(HERE / "cand_simbad.csv", "w", newline="", encoding="utf-8") as f:
    keys = ["target", "radius_deg", "main_id", "otype", "ra", "dec", "galdim_majaxis", "sep"]
    w = csv.DictWriter(f, fieldnames=keys, extrasaction="ignore"); w.writeheader(); w.writerows(rows)
print("DONE", len(rows))
