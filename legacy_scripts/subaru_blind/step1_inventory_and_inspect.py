import os
import csv
import ssl
import urllib.request
import urllib.parse
from collections import defaultdict
from astropy.io import fits
from astropy.time import Time

OUT_DIR = "/Users/maia/.gemini/antigravity/scratch/jupiter-moons-2003/subaru_blind"
os.makedirs(OUT_DIR, exist_ok=True)
ctx = ssl.create_default_context()

def tap_tsv(adql):
    url = "https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/argus/sync?" + urllib.parse.urlencode({
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "tsv", "QUERY": adql
    })
    with urllib.request.urlopen(url, timeout=60, context=ctx) as resp:
        return resp.read().decode("utf-8", errors="replace").strip().splitlines()

# 1. Fetch exact Jan 2002 and Feb-Mar 2003 SUBARUCADC calib_level=2 frames near Jupiter
queries = [
    ("2002_Jan", """
        SELECT obs_id, target_name, t_min, t_max, t_exptime, s_ra, s_dec, em_min, em_max, access_url
        FROM ivoa.ObsCore
        WHERE obs_collection='SUBARUCADC' AND calib_level=2
          AND t_min BETWEEN 52283 AND 52287
          AND s_ra BETWEEN 95 AND 106 AND s_dec BETWEEN 20 AND 26
        ORDER BY t_min
    """),
    ("2003_Feb", """
        SELECT obs_id, target_name, t_min, t_max, t_exptime, s_ra, s_dec, em_min, em_max, access_url
        FROM ivoa.ObsCore
        WHERE obs_collection='SUBARUCADC' AND calib_level=2
          AND t_min BETWEEN 52674 AND 52678
          AND s_ra BETWEEN 130 AND 143 AND s_dec BETWEEN 14 AND 22
        ORDER BY t_min
    """),
    ("2003_Mar", """
        SELECT obs_id, target_name, t_min, t_max, t_exptime, s_ra, s_dec, em_min, em_max, access_url
        FROM ivoa.ObsCore
        WHERE obs_collection='SUBARUCADC' AND calib_level=2
          AND t_min BETWEEN 52703 AND 52707
          AND s_ra BETWEEN 128 AND 140 AND s_dec BETWEEN 16 AND 22
        ORDER BY t_min
    """),
]

all_rows = []
header = None
for epoch, adql in queries:
    lines = tap_tsv(adql)
    if header is None:
        header = ["epoch"] + lines[0].split("\t")
    for ln in lines[1:]:
        cols = ln.split("\t")
        # Exclude obvious non-Jupiter fields if any (like MACS)
        if cols[1].upper().startswith("MACS"):
            continue
        all_rows.append([epoch] + cols)

tsv_path = os.path.join(OUT_DIR, "subaru_frames.tsv")
with open(tsv_path, "w", newline="") as f:
    w = csv.writer(f, delimiter="\t")
    w.writerow(header)
    w.writerows(all_rows)

print(f"Saved {len(all_rows)} frames to {tsv_path}")

# Summarize visits per night & target
by_nt = defaultdict(list)
for r in all_rows:
    epoch, obs_id, target, t_min, t_max, expt, ra, dec = r[0], r[1], r[2], float(r[3]), float(r[4]), float(r[5]), float(r[6]), float(r[7])
    day = Time(int(t_min), format="mjd").iso[:10]
    by_nt[(epoch, day, target)].append((obs_id, t_min, expt, ra, dec))

print("\n=== Field Visit Summary ===")
for (epoch, day, target), items in sorted(by_nt.items()):
    items.sort(key=lambda x: x[1])
    dt_min = (items[-1][1] - items[0][1]) * 1440.0 if len(items) > 1 else 0.0
    ra0, dec0 = items[0][3], items[0][4]
    print(f"  {epoch:8s} {day}  {target:12s}  n={len(items):2d}  span={dt_min:6.1f} min  exp={items[0][2]:5.1f}s  ({ra0:.3f}, {dec0:+.3f})")

# 2. Download 2 sample frames (1 from Jan 2002, 1 from Feb 2003) and inspect HDU / header / WCS
samples = [
    [r for r in all_rows if r[0] == "2002_Jan"][0],
    [r for r in all_rows if r[0] == "2003_Feb"][0],
]
for s in samples:
    obs_id = s[1]
    fname = f"{obs_id}p.fits.fz"
    url = f"https://cadc-west-01.canfar.net/raven/files/cadc:SUBARUCADC/{fname}"
    local = os.path.join(OUT_DIR, f"sample_{fname}")
    print(f"\nDownloading sample {url} ...")
    req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=120, context=ctx) as resp, open(local, "wb") as out:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
    sz = os.path.getsize(local) / (1024 * 1024)
    print(f"  Downloaded {local} ({sz:.1f} MB)")
    with fits.open(local) as hdul:
        hdul.info()
        for i, h in enumerate(hdul):
            hdr = h.header
            interesting = ["EXTNAME", "OBJECT", "FILTER01", "FILTER", "EXPTIME", "DATE-OBS", "MJD", "MJD-OBS", "MJD-STR", "MJD-END", "UTC", "UT-STR", "UT-END", "EXP-ID", "DET-ID", "CHIP", "GAIN", "SATURATE", "SEEING", "CTYPE1", "CTYPE2", "CRVAL1", "CRVAL2", "CD1_1", "CD1_2", "CD2_1", "CD2_2", "PV1_0", "PV1_1", "PV1_2", "ZP", "MAGZERO", "PHOTZP"]
            found = {k: hdr[k] for k in interesting if k in hdr}
            if i <= 2:
                print(f"  HDU[{i}] shape={getattr(h.data, 'shape', None)} dtype={getattr(h.data, 'dtype', None)} keys={found}")
