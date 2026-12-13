"""Extract Gaia DR3 stars around the open blind-peak candidates from the G3_36 patch grid,
and query SIMBAD around each, for the edge/candidate check of the GaiaBlur paper (11 Dec 2026).

Writes, next to this script:
  cand_stars.csv   stars within RMAX deg of each target (G < 20), with the target name
  cand_simbad.csv  SIMBAD objects near each target (0.5 deg all types; 2 deg for clusters/galaxies)
  cand_extract.log progress
"""
import csv, math, os, sys, time, urllib.parse, urllib.request
from pathlib import Path

G3 = Path(r"D:\Gaia_Hsm\G3_36")
HERE = Path(__file__).resolve().parent
RMAX = 1.5
TARGETS = [  # name, ra, dec
    ("C1_41.08+43.25", 41.08, 43.25),
    ("C2_131.92+11.58", 131.92, 11.58),
    ("C3_210.75+28.58", 210.75, 28.58),
    ("P198_202.08+33.58", 202.083333, 33.583333),
    ("P163_286.92+24.92", 286.916667, 24.916667),
]
LOG = open(HERE / "cand_extract.log", "w", buffering=1)


def log(s):
    print(s, flush=True); LOG.write(time.strftime("%H:%M:%S ") + s + "\n")


def sep(ra1, de1, ra2, de2):
    r1, d1, r2, d2 = map(math.radians, (ra1, de1, ra2, de2))
    s = math.sin((d2 - d1) / 2) ** 2 + math.cos(d1) * math.cos(d2) * math.sin((r2 - r1) / 2) ** 2
    return math.degrees(2 * math.asin(min(1.0, math.sqrt(s))))


def extract():
    out = open(HERE / "cand_stars.csv", "w", newline="")
    w = csv.writer(out)
    header_written = False
    for name, ra0, de0 in TARGETS:
        n_keep = 0; n_files = 0
        dra = RMAX / max(math.cos(math.radians(abs(de0) + RMAX)), 0.05)
        Ys = range(max(int(math.floor(de0 - RMAX + 90)), 0), min(int(math.floor(de0 + RMAX + 90)), 179) + 1)
        Xs = sorted({int(math.floor(ra0 + d)) % 360 for d in [k * 0.5 for k in range(int(-2 * dra) - 2, int(2 * dra) + 3)]})
        for X in Xs:
            for Y in Ys:
                cell = G3 / f"X{X:03d}" / f"Y{Y:03d}"
                if not cell.is_dir():
                    continue
                for f in cell.glob("*.csv"):
                    n_files += 1
                    with open(f, newline="") as fh:
                        rd = csv.reader(fh)
                        hdr = next(rd, None)
                        if hdr is None:
                            continue
                        if not header_written:
                            w.writerow(["target"] + hdr); header_written = True
                        ira, ide, ig = hdr.index("ra"), hdr.index("dec"), hdr.index("phot_g_mean_mag")
                        for row in rd:
                            try:
                                g = float(row[ig])
                            except ValueError:
                                continue
                            if g >= 20.0:
                                continue
                            if sep(ra0, de0, float(row[ira]), float(row[ide])) < RMAX:
                                w.writerow([name] + row); n_keep += 1
        log(f"{name}: {n_files} patch files read, {n_keep} stars kept (G<20, r<{RMAX} deg)")
    out.close()


def simbad():
    url = "https://simbad.cds.unistra.fr/simbad/sim-tap/sync"
    rows = []
    for name, ra0, de0 in TARGETS:
        for rad, extra in ((0.5, ""), (2.0, " AND (otype IN ('GlC','Cl*','OpC','MGr','As*','St*','dS*','G','GiG','GiC','ClG','GrG','LSB','dSph','IG') "
                                                  "OR otype LIKE 'G%' OR otype LIKE 'Cl%')")):
            q = (f"SELECT TOP 60 main_id, otype, ra, dec, DISTANCE(POINT('ICRS',ra,dec), POINT('ICRS',{ra0},{de0})) AS d_deg "
                 f"FROM basic WHERE CONTAINS(POINT('ICRS',ra,dec), CIRCLE('ICRS',{ra0},{de0},{rad}))=1{extra} ORDER BY d_deg")
            data = urllib.parse.urlencode({"REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "csv", "QUERY": q}).encode()
            for attempt in range(5):
                try:
                    txt = urllib.request.urlopen(urllib.request.Request(url, data=data), timeout=120).read().decode("utf-8", "replace")
                    break
                except Exception as ex:
                    log(f"SIMBAD {name} r={rad}: {ex!r}; retry"); time.sleep(10)
            else:
                continue
            for r in list(csv.reader(txt.splitlines()))[1:]:
                rows.append([name, rad] + r)
            log(f"SIMBAD {name} r={rad}: {len(txt.splitlines()) - 1} objects")
    with open(HERE / "cand_simbad.csv", "w", newline="", encoding="utf-8") as fh:
        w = csv.writer(fh); w.writerow(["target", "radius_deg", "main_id", "otype", "ra", "dec", "d_deg"]); w.writerows(rows)


if __name__ == "__main__":
    log("start")
    try:
        simbad()
    except Exception as ex:
        log(f"SIMBAD step failed: {ex!r}")
    extract()
    log("DONE")
