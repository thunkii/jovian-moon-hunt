"""JPL Horizons ephemeris & known-moon element fetchers, plus MPC observatory lookup."""
import json
import re
import ssl
import time
import urllib.parse
import urllib.request
from concurrent.futures import ThreadPoolExecutor, as_completed
import certifi
import numpy as np

SSL_CTX = ssl.create_default_context(cafile=certifi.where())
HORIZONS_URL = "https://ssd.jpl.nasa.gov/api/horizons.api"
MPC_OBSCODES_URL = "https://minorplanetcenter.net/iau/lists/ObsCodes.html"

REGULAR_MOONS = {
    "501": "Io",
    "502": "Europa",
    "503": "Ganymede",
    "504": "Callisto",
    "505": "Amalthea",
    "514": "Thebe",
    "515": "Adrastea",
    "516": "Metis",
}


def horizons_query(params, retries=4):
    """Execute a JPL Horizons REST API text query with exponential backoff."""
    url = f"{HORIZONS_URL}?{urllib.parse.urlencode(params)}"
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={"User-Agent": "Mozilla/5.0"})
            with urllib.request.urlopen(req, timeout=45, context=SSL_CTX) as resp:
                return resp.read().decode("utf-8", errors="replace")
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(1.5 * (attempt + 1))


def fetch_ssb_vectors(body_id, step_str, start="2001-11-01", stop="2026-03-01"):
    """Fetch ICRF equatorial Solar System Barycenter state vectors (AU, AU/day)."""
    params = {
        "format": "text",
        "COMMAND": f"'{body_id}'",
        "OBJ_DATA": "NO",
        "MAKE_EPHEM": "YES",
        "EPHEM_TYPE": "VECTORS",
        "CENTER": "'500@0'",
        "START_TIME": f"'{start}'",
        "STOP_TIME": f"'{stop}'",
        "STEP_SIZE": f"'{step_str}'",
        "REF_PLANE": "FRAME",
        "REF_SYSTEM": "ICRF",
        "OUT_UNITS": "AU-D",
        "VEC_TABLE": "2",
        "CSV_FORMAT": "YES",
    }
    txt = horizons_query(params)
    t, r, v = [], [], []
    in_soe = False
    for line in txt.splitlines():
        if "$$SOE" in line:
            in_soe = True
            continue
        if "$$EOE" in line:
            break
        if not in_soe:
            continue
        p = line.split(",")
        if len(p) < 8:
            continue
        t.append(float(p[0]))
        r.append([float(p[2]), float(p[3]), float(p[4])])
        v.append([float(p[5]), float(p[6]), float(p[7])])
    if len(t) < 10:
        raise RuntimeError(f"Failed Horizons vector fetch for body {body_id}")
    return np.array(t), np.array(r), np.array(v)


def fetch_planetary_npz(out_path, start="2001-11-01", stop="2026-03-01"):
    """Fetch planetary SSB vectors, including both the Jupiter center and system barycenter."""
    bodies = [
        ("sun", "10", "5 d"),
        ("earth", "399", "2 d"),
        ("jup", "599", "5 d"),
        ("bary", "5", "5 d"),
        ("venus", "2", "5 d"),
        ("mars", "4", "5 d"),
        ("mercury", "1", "5 d"),
        ("sat", "699", "10 d"),
        ("ura", "799", "20 d"),
        ("nep", "899", "20 d"),
    ]
    arrays = {}
    with ThreadPoolExecutor(max_workers=6) as ex:
        futs = {ex.submit(fetch_ssb_vectors, bid, step, start, stop): key for key, bid, step in bodies}
        for fut in as_completed(futs):
            key = futs[fut]
            t, r, v = fut.result()
            arrays[f"t_{key}"] = t
            arrays[f"r_{key}"] = r
            arrays[f"v_{key}"] = v
    # Only positions on the shared five-day grid are needed for these bodies.
    for key in ("bary", "venus", "mars", "mercury"):
        if not np.array_equal(arrays.pop(f"t_{key}"), arrays["t_jup"]):
            raise ValueError(f"Incomplete Horizons grid for {key}")
        del arrays[f"v_{key}"]
    np.savez_compressed(out_path, **arrays)
    return out_path


def fetch_mpc_obscodes(codes):
    """Fetch geocentric parallax constants (lon_deg, rho*cos(phi'), rho*sin(phi')) from MPC."""
    req = urllib.request.Request(MPC_OBSCODES_URL, headers={"User-Agent": "Mozilla/5.0"})
    with urllib.request.urlopen(req, timeout=30, context=SSL_CTX) as resp:
        txt = resp.read().decode("utf-8", errors="replace")
    found = {}
    target_set = set(codes)
    for line in txt.splitlines():
        if len(line) < 30:
            continue
        code = line[:3].strip()
        if code in target_set:
            try:
                found[code] = {
                    "lon_deg": float(line[4:13].strip()),
                    "rcos": float(line[13:21].strip()),
                    "rsin": float(line[21:30].strip()),
                    "name": line[30:].strip(),
                }
            except Exception:
                pass
    return found


def pretty_moon_name(nm):
    m = re.match(r"^S(\d{4})_J_?(\d+)$", nm.strip())
    if m:
        return f"S/{m.group(1)} J {int(m.group(2))}"
    return nm.strip()


def fetch_moon_elements(cid, name_hint="", epoch="2025-01-01", stop="2025-01-02"):
    """Fetch J2000 ecliptic Jovicentric osculating elements for one Horizons satellite ID."""
    params = {
        "format": "text",
        "COMMAND": f"'{cid}'",
        "OBJ_DATA": "YES",
        "MAKE_EPHEM": "YES",
        "EPHEM_TYPE": "ELEMENTS",
        "CENTER": "'500@599'",
        "START_TIME": f"'{epoch}'",
        "STOP_TIME": f"'{stop}'",
        "STEP_SIZE": "'1 d'",
        "REF_PLANE": "ECLIPTIC",
        "REF_SYSTEM": "ICRF",
        "OUT_UNITS": "KM-S",
        "CSV_FORMAT": "YES",
    }
    txt = horizons_query(params)
    target_name = name_hint
    m = re.search(r"Target body name:\s*([^\{\n]+)", txt)
    if m:
        nm = re.sub(r"\s*\(\d+\)\s*$", "", m.group(1).strip()).strip()
        if nm:
            target_name = nm

    radius_km = None
    mr = re.search(r"(?:Mean radius|Radius)\s*(?:\(km\))?\s*=\s*([0-9.]+)", txt, re.I)
    if mr:
        try:
            radius_km = float(mr.group(1))
        except Exception:
            pass

    in_soe = False
    header = row = None
    for line in txt.splitlines():
        if line.strip().startswith("JDTDB,"):
            header = [h.strip() for h in line.split(",")]
            continue
        if "$$SOE" in line:
            in_soe = True
            continue
        if "$$EOE" in line:
            break
        if in_soe and line.strip():
            row = [x.strip() for x in line.split(",")]
            break
    if not header or not row:
        return None
    d = dict(zip(header, row))
    try:
        a_km = float(d["A"])
        ec = float(d["EC"])
        if not (0 < a_km < 4.5e7 and 0 <= ec < 0.9):
            return None
        return {
            "cid": str(cid),
            "name": pretty_moon_name(target_name),
            "epoch_jdtdb": float(d["JDTDB"]),
            "a_mkm": a_km / 1e6,
            "e": ec,
            "i_deg": float(d["IN"]),
            "om_deg": float(d["OM"]) % 360.0,
            "w_deg": float(d["W"]) % 360.0,
            "M_deg": float(d["MA"]) % 360.0,
            "q_mkm": float(d["QR"]) / 1e6,
            "Q_mkm": float(d["AD"]) / 1e6,
            "P_days": float(d["PR"]) / 86400.0,
            "radius_km": radius_km,
            "is_jmrd": False,
        }
    except Exception:
        return None
