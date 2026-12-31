#!/usr/bin/env python3
"""Build Saturn, Uranus and Neptune polar atlases and the outer irregular catalog."""
import csv
import gzip
import json
import math
import re
from html import unescape
from pathlib import Path

import numpy as np

REPO = Path(__file__).resolve().parent.parent
SRC = REPO / "work/saturn_uranus_atlas/sources"
OUTER_EXTRAS = REPO / "data/orbits/outer_extra_moons.json"
VIZ = REPO / "viz"
VEC_NPZ = REPO / "data/ephemeris/vec0126_ssb.npz"

OBL_RAD = math.radians(23.4392911)
COS_E, SIN_E = math.cos(OBL_RAD), math.sin(OBL_RAD)
R_EQ2EC = np.array([[1.0, 0.0, 0.0], [0.0, COS_E, SIN_E], [0.0, -SIN_E, COS_E]])
R_EC2EQ = R_EQ2EC.T
AU_KM = 149597870.7


def norm_key(s):
    return re.sub(r"[^a-z0-9]", "", s.lower())


def to_roman(n):
    vals = [
        (100, "C"), (90, "XC"), (50, "L"), (40, "XL"),
        (10, "X"), (9, "IX"), (5, "V"), (4, "IV"), (1, "I"),
    ]
    out = []
    for v, s in vals:
        while n >= v:
            out.append(s)
            n -= v
    return "".join(out)


def format_provisional(s):
    m = re.match(r"^S/(\d{4})\s*([JSUN])\s*(\d+)$", s.strip())
    if m:
        return f"S/{m.group(1)} {m.group(2)} {int(m.group(3))}"
    return s.strip()


def merge_designations(name, items):
    seen = {norm_key(name)}
    out = []
    for raw in items:
        if not raw:
            continue
        t = format_provisional(str(raw))
        k = norm_key(t)
        if k and k not in seen:
            seen.add(k)
            out.append(t)
    return ", ".join(out) or None


def load_satobs_provisionals(planet_char):
    prov = {}
    pat = re.compile(rf"^{planet_char}(\d{{3}})S([IJK])(\d{{2}}){planet_char}(\d{{2}})0$")
    with gzip.open(REPO / "work/other_tracklets/SatObs.txt.gz", "rt", errors="replace") as f:
        for line in f:
            if len(line) < 12:
                continue
            m = pat.match(line[:12])
            if m:
                num, cent, yy, idx = m.groups()
                yr = {"I": 18, "J": 19, "K": 20}[cent] * 100 + int(yy)
                prov.setdefault(int(num), set()).add(f"S/{yr} {planet_char} {int(idx)}")
    return prov


def jd_to_iso_date(jd):
    z = math.floor(jd + 0.5)
    if z < 2299161:
        a = z
    else:
        alpha = math.floor((z - 1867216.25) / 36524.25)
        a = z + 1 + alpha - alpha // 4
    b = a + 1524
    c = math.floor((b - 122.1) / 365.25)
    d = math.floor(365.25 * c)
    e = math.floor((b - d) / 30.6001)
    day = b - d - math.floor(30.6001 * e)
    month = e - 1 if e < 14 else e - 13
    year = c - 4716 if month > 2 else c - 4715
    return f"{year:04d}-{month:02d}-{day:02d}"


def clean_epoch_date(epoch_str):
    m = re.match(r"^(\d{4}-\d{2}-\d{2})", str(epoch_str).strip())
    return m.group(1) if m else str(epoch_str).strip()


def load_satobs_coverage():
    """Parse SatObs.txt.gz once for Saturn (S), Uranus (U), and Neptune (N) observation coverage."""
    from collections import defaultdict

    obs_by_key = defaultdict(set)
    pat_num = re.compile(r"^([SUN])(\d{3})S")
    pat_prov = re.compile(r"S([IJK])(\d{2})([SUN])(\d{2}|[A-Za-z]\d)0$")
    with gzip.open(REPO / "work/other_tracklets/SatObs.txt.gz", "rt", errors="replace") as f:
        for idx, line in enumerate(f):
            if len(line) < 32:
                continue
            hdr = line[:12]
            if not any(ch in hdr for ch in ("S", "U", "N")):
                continue
            keys = set()
            m1 = pat_num.match(hdr)
            if m1:
                keys.add((m1.group(1), int(m1.group(2))))
            m2 = pat_prov.search(hdr.rstrip())
            if m2:
                cent, yy, p, raw_idx = m2.groups()
                yr = {"I": 18, "J": 19, "K": 20}[cent] * 100 + int(yy)
                if raw_idx.isdigit():
                    num_idx = int(raw_idx)
                else:
                    c0 = raw_idx[0]
                    base = (ord(c0) - ord("A") + 10) if "A" <= c0 <= "Z" else (ord(c0) - ord("a") + 36)
                    num_idx = base * 10 + int(raw_idx[1])
                keys.add((p, f"S/{yr} {p} {num_idx}"))
            if not keys:
                continue
            try:
                y = int(line[15:19])
                mo = int(line[20:22])
                d = float(line[23:32])
            except ValueError:
                continue
            jd = cal_to_jd(y, mo, d)
            dt = f"{y:04d}-{mo:02d}-{int(d):02d}"
            item = (idx, jd, dt)
            for k in keys:
                obs_by_key[k].add(item)
    return obs_by_key


def summarize_coverage(obs_by_key, planet_char, base_code, code_str, name):
    code_n = int(code_str) if str(code_str).isdigit() else 0
    pts_set = set()
    if base_code + 1 <= code_n <= base_code + 99:
        pts_set |= obs_by_key.get((planet_char, code_n - base_code), set())
    pts_set |= obs_by_key.get((planet_char, name), set())
    if not pts_set:
        return None
    pts = sorted(pts_set, key=lambda x: x[1])
    jds = [p[1] for p in pts]
    n_opp = 1 + sum(1 for a, b in zip(jds, jds[1:]) if b - a > 120.0)
    return dict(
        nobs=len(pts),
        opp=n_opp,
        arc=round(jds[-1] - jds[0], 1),
        span=f"{pts[0][2]} to {pts[-1][2]}",
    )


def format_jpl_name(raw):
    # S2023_S_59 -> S/2023 S 59 ; S2023_U1 -> S/2023 U 1 ; S2002_N5 -> S/2002 N 5
    m = re.match(r"^S(\d{4})_([SUN])_?(\d+)$", raw)
    if m:
        return f"S/{m.group(1)} {m.group(2)} {m.group(3)}"
    return raw.replace("_", " ")


def hg_phase_mag(alpha_rad, G=0.15):
    t = math.tan(alpha_rad / 2.0)
    phi1 = math.exp(-3.33 * (t ** 0.63))
    phi2 = math.exp(-1.87 * (t ** 1.22))
    return -2.5 * math.log10((1.0 - G) * phi1 + G * phi2)


def diam_from_hv(hv, albedo=0.04):
    return round(1329.0 / math.sqrt(albedo) * (10.0 ** (-hv / 5.0)), 2)


def hv_from_diam(d_km, albedo=0.04):
    return round(-5.0 * math.log10(d_km * math.sqrt(albedo) / 1329.0), 2)


def cal_to_jd(y, m, d):
    if m <= 2:
        y -= 1
        m += 12
    a = y // 100
    b = 2 - a + a // 4
    return math.floor(365.25 * (y + 4716)) + math.floor(30.6001 * (m + 1)) + d + b - 1524.5


def ra_dec_to_vec(ra_deg, dec_deg):
    ra, dec = math.radians(ra_deg), math.radians(dec_deg)
    return np.array([math.cos(dec) * math.cos(ra), math.cos(dec) * math.sin(ra), math.sin(dec)])


def orb_pole_ecl(i_deg, om_deg):
    i, om = math.radians(i_deg), math.radians(om_deg)
    return np.array([math.sin(om) * math.sin(i), -math.cos(om) * math.sin(i), math.cos(i)])


def vec_angle_deg(u, v):
    u = u / np.linalg.norm(u)
    v = v / np.linalg.norm(v)
    return math.degrees(math.acos(float(np.clip(np.dot(u, v), -1.0, 1.0))))


def parse_jpl_elem():
    html = (SRC / "jpl_sats_elem.html").read_text(encoding="utf-8")
    t = re.findall(r"<table[^>]*>(.*?)</table>", html, re.S)[0]
    sat, ura, nep = [], [], []
    seen_ura = set()
    for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", t, re.S)[1:]:
        c = [unescape(re.sub(r"<[^>]+>", "", x)).strip() for x in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", tr, re.S)]
        if len(c) < 14:
            continue
        planet = c[1]
        if planet not in ("Saturn", "Uranus", "Neptune"):
            continue
        code = c[3]
        if planet == "Uranus":
            if code in seen_ura:
                continue
            seen_ura.add(code)
        ra = float(c[16]) if len(c) > 16 and c[16] else None
        dec = float(c[17]) if len(c) > 17 and c[17] else None
        tilt = float(c[18]) if len(c) > 18 and c[18] else None
        row = dict(
            raw_name=c[2],
            name=format_jpl_name(c[2]),
            code=code,
            eph=c[4],
            frame=c[5],
            epoch_str=c[6],
            a_mkm=float(c[7]) / 1e6,
            e=float(c[8]),
            w_deg=float(c[9]),
            M_deg=float(c[10]),
            i_deg=float(c[11]),
            om_deg=float(c[12]),
            P_days=float(c[13]),
            ra_deg=ra,
            dec_deg=dec,
            tilt_deg=tilt,
        )
        if planet == "Saturn":
            sat.append(row)
        elif planet == "Uranus":
            ura.append(row)
        else:
            nep.append(row)
    return sat, ura, nep


def parse_jpl_phys():
    html = (SRC / "jpl_sats_phys.html").read_text(encoding="utf-8")
    t = re.findall(r"<table[^>]*>(.*?)</table>", html, re.S)[0]
    radii = {}
    for tr in re.findall(r"<tr[^>]*>(.*?)</tr>", t, re.S)[1:]:
        c = [unescape(re.sub(r"<[^>]+>", "", x)).strip() for x in re.findall(r"<t[hd][^>]*>(.*?)</t[hd]>", tr, re.S)]
        if len(c) >= 5 and c[0] in ("Saturn", "Uranus", "Neptune"):
            val = re.match(r"([0-9.]+)", c[4])
            if val:
                radii[(c[0], norm_key(c[1]))] = float(val.group(1))
    return radii


def parse_sheppard(filename):
    """Parse Sheppard's preformatted colored satellite tables into dict keyed by norm_key."""
    h = unescape((SRC / filename).read_text(encoding="utf-8"))
    out = {}
    entries = re.findall(r'<font color="(#?[0-9a-fA-F]{6})">([^<]+)</font>', h)
    for col, txt in entries:
        c = col.lower().lstrip("#")
        s = " ".join(txt.split())
        if not s or "Ring" in s or "Division" in s or s.startswith("_"):
            continue
        toks = s.split()
        if len(toks) < 9:
            continue
        # Last token is discovery year (4 digits); before that: size(km), mag/H, period
        # Handle occasional missing/extra tokens safely
        year = None
        if re.match(r"^(16|17|18|19|20)\d{2}$", toks[-1]):
            year = int(toks[-1])
        # Determine names & provisional designation
        names = []
        idx = 0
        if re.match(r"^[IVXLCDM?]+$", toks[idx]):
            idx += 1
        if idx < len(toks) and not re.match(r"^S/\d{4}$", toks[idx]) and not re.match(r"^\d", toks[idx]):
            names.append(toks[idx])
            idx += 1
        if idx < len(toks) and re.match(r"^S/\d{4}$", toks[idx]) and idx + 1 < len(toks):
            prov = f"{toks[idx]} {toks[idx + 1]}"
            names.append(prov)
            idx += 2
        if not names:
            continue
        # Tail numeric values: ... Period mag Size Year
        try:
            # Find mag and size just before year
            if year is not None and len(toks) >= idx + 4:
                size_str = toks[-2]
                mag_str = toks[-3]
                # Some recent S/2023 moons have format: a i e Peri Node M Period H Size Year
                # Check if mag_str looks like magnitude (e.g., 16.5-28) and size_str like diameter (0.3-5200)
                mag_val = float(mag_str)
                size_val = float(size_str)
                if mag_val < 18.0 and size_val <= 6.0 and year >= 2019 and len(toks) >= 10:
                    # Recent Sheppard S/2023 S* rows have: H (col -3), size_km (col -2), year (col -1)
                    # Wait: S/2023 S47 ends with "4.45  17.0  2  2023" => period=4.45yr, H=17.0, size=2km, year=2023
                    hv = mag_val
                    d_km = size_val
                else:
                    hv = None
                    d_km = size_val
                    # For older moons, mag column is opposition R/V mag (sometimes H for small ones >20? No, 23-27 is opp mag)
            else:
                hv, d_km = None, None
        except ValueError:
            hv, d_km = None, None

        rec = dict(color=c, names=names, mag=mag_val if d_km is not None else None, hv=hv, d_km=d_km, year=year, raw=s)
        for nm in names:
            out[norm_key(nm)] = rec
    return out


def compute_hv_from_obs(obs_list, vec, tk, rk):
    """Compute mean H_V from list of (jd, mag, band) tuples using planet ephemeris in vec0126."""
    t_arr, r_arr = vec[tk], vec[rk]
    t_s, r_s = vec["t_sun"], vec["r_sun"]
    t_e, r_e = vec["t_earth"], vec["r_earth"]
    hvs = []
    for jd, mag, band in obs_list:
        if not (t_arr[0] <= jd <= t_arr[-1]):
            continue
        rp = np.array([np.interp(jd, t_arr, r_arr[:, k]) for k in range(3)])
        rs = np.array([np.interp(jd, t_s, r_s[:, k]) for k in range(3)])
        re_ = np.array([np.interp(jd, t_e, r_e[:, k]) for k in range(3)])
        r_hel = rp - rs
        r_geo = rp - re_
        r_au = float(np.linalg.norm(r_hel))
        d_au = float(np.linalg.norm(r_geo))
        cos_a = float(np.clip(np.dot(r_hel, r_geo) / (r_au * d_au), -1.0, 1.0))
        alpha = math.acos(cos_a)
        # Approximate color offset V - band
        offset = {"w": 0.20, "r": 0.25, "R": 0.38, "V": 0.0}.get(band, 0.20)
        hv = (mag + offset) - 5.0 * math.log10(r_au * d_au) - hg_phase_mag(alpha)
        hvs.append(hv)
    return float(np.mean(hvs)) if hvs else None


def load_satobs_mags(targets):
    out = {k: [] for k in targets}
    with gzip.open(REPO / "work/other_tracklets/SatObs.txt.gz", "rt", errors="replace") as f:
        for line in f:
            if len(line) < 72:
                continue
            des = line[:12].strip()
            if des not in out:
                continue
            ms = line[65:70].strip()
            if not ms:
                continue
            try:
                mag = float(ms)
                y = int(line[15:19])
                m = int(line[20:22])
                d = float(line[23:32])
                band = line[70:71].strip() or "w"
                out[des].append((cal_to_jd(y, m, d), mag, band))
            except ValueError:
                continue
    return out


def load_mpc_file_mags(path, targets):
    out = {k: [] for k in targets}
    for line in Path(path).read_text(encoding="utf-8").splitlines():
        if len(line) < 72:
            continue
        des = line[:12].strip().rstrip("*")
        if des not in out:
            continue
        ms = line[65:70].strip()
        if not ms:
            continue
        try:
            mag = float(ms)
            y = int(line[15:19])
            m = int(line[20:22])
            d = float(line[23:32])
            band = line[70:71].strip() or "r"
            out[des].append((cal_to_jd(y, m, d), mag, band))
        except ValueError:
            continue
    return out


def regular_inclinations(row, planet_orb_pole_ecl, default_spin_ra, default_spin_dec):
    """Return (i_laplace, i_porb, i_ecl) for a regular satellite."""
    i_lap = row["i_deg"]
    # Laplace pole in ICRF
    ra = row["ra_deg"] if row["ra_deg"] is not None else default_spin_ra
    dec = row["dec_deg"] if row["dec_deg"] is not None else default_spin_dec
    pole_icrf = ra_dec_to_vec(ra, dec)
    pole_ecl = R_EQ2EC @ pole_icrf
    # True inclination of the Laplace plane to the planet's orbital plane and ecliptic
    tilt_ecl = vec_angle_deg(pole_ecl, np.array([0.0, 0.0, 1.0]))
    tilt_porb = vec_angle_deg(pole_ecl, planet_orb_pole_ecl)
    # Approximate mean inclination around the Laplace plane: cos(i_mean) = cos(tilt) * cos(i_lap)
    i_ecl = math.degrees(math.acos(np.clip(math.cos(math.radians(tilt_ecl)) * math.cos(math.radians(i_lap)), -1.0, 1.0)))
    i_porb = math.degrees(math.acos(np.clip(math.cos(math.radians(tilt_porb)) * math.cos(math.radians(i_lap)), -1.0, 1.0)))
    return round(i_lap, 2), round(i_porb, 2), round(i_ecl, 2)


def irregular_porb_from_ecl(i_ecl_deg, planet_i_ecl_deg):
    """Analytical average inclination to planet's orbital plane under uniform precession."""
    ce = math.cos(math.radians(i_ecl_deg))
    cp = math.cos(math.radians(planet_i_ecl_deg))
    return round(math.degrees(math.acos(np.clip(ce / cp, -1.0, 1.0))), 2)


def check_callout_overlaps(name, moons, config):
    """Verify zoom=1 callout label bounding boxes have no overlaps (desktop & mobile)."""
    W = 1080
    limit = config["limit"]
    half_hill = config["halfHill"]
    by_name = {m["n"]: m for m in moons}
    for small in (False, True):
        H = 708 if small else 628
        cy = 558 if small else 525
        R = 460 if small else 484
        fs = 28 if small else 16
        unit = R / limit
        boxes = []
        # ½ Hill radius label box
        hy = cy - half_hill * unit - (18 if small else 13)
        hw = fs * len("½ Hill radius") * 0.30
        boxes.append(("½ Hill radius", [W / 2 - hw, hy - fs, W / 2 + hw, hy + 4]))
        for a in config["anchors"]:
            if small and not a.get("mobile"):
                continue
            m = by_name.get(a["name"])
            if not m:
                continue
            x = W / 2 + m["a"] * unit * math.cos(math.radians(m["i"]))
            y = cy - m["a"] * unit * math.sin(math.radians(m["i"]))
            ox, oy = a["ox"], a["oy"]
            side = 1 if ox >= 0 else -1
            tx, ty = x + ox + side * 5, y + oy + fs * 0.33
            label = a.get("label", a["name"])
            tw = (fs + 1) * len(label) * 0.56
            if side > 0:
                box = [tx, ty - fs, tx + tw, ty + 4]
            else:
                box = [tx - tw, ty - fs, tx, ty + 4]
            boxes.append((label, box))
        overlaps = []
        for idx in range(len(boxes)):
            n1, b1 = boxes[idx]
            if b1[0] < 4 or b1[2] > W - 4 or b1[1] < 4 or b1[3] > H - 4:
                print(f"  [WARN] {name} small={small} out-of-bounds: {n1} {b1}")
            for jdx in range(idx + 1, len(boxes)):
                n2, b2 = boxes[jdx]
                if b1[0] < b2[2] and b1[2] > b2[0] and b1[1] < b2[3] and b1[3] > b2[1]:
                    overlaps.append((n1, n2))
        if overlaps:
            print(f"  [OVERLAP] {name} small={small}: {overlaps}")
        else:
            print(f"  [OK] {name} small={small}: {len(boxes)} labels, 0 overlaps")


def norse_subgroup(i_ecl_deg):
    """Ashton et al. (2025, PSJ, 10.3847/PSJ/ae1d62) Norse cuts, with low-i split at 148°."""
    if i_ecl_deg > 172.0:
        return "Phoebe"
    if i_ecl_deg >= 157.0:
        return "Mundilfari"
    if i_ecl_deg > 151.7:
        return "Kari"
    if i_ecl_deg >= 148.0:
        return "Skathi"
    return "Narvi"


# Authoritative published V(1,0) absolute magnitudes from JPL Horizons (OBJ_DATA='YES').
HORIZONS_HV = {
    # Saturn (Major, Phoebe, Inner)
    ("Saturn", "Mimas"): 3.3,
    ("Saturn", "Enceladus"): 2.1,
    ("Saturn", "Tethys"): 0.6,
    ("Saturn", "Dione"): 0.8,
    ("Saturn", "Rhea"): 0.1,
    ("Saturn", "Titan"): -1.28,
    ("Saturn", "Hyperion"): 4.63,
    ("Saturn", "Iapetus"): 1.5,
    ("Saturn", "Phoebe"): 6.89,
    ("Saturn", "Janus"): 4.4,
    ("Saturn", "Epimetheus"): 5.4,
    ("Saturn", "Helene"): 8.4,
    ("Saturn", "Telesto"): 8.9,
    ("Saturn", "Calypso"): 9.1,
    ("Saturn", "Atlas"): 8.4,
    ("Saturn", "Prometheus"): 6.4,
    ("Saturn", "Pandora"): 6.4,
    # Uranus (Major, Inner)
    ("Uranus", "Ariel"): 1.45,
    ("Uranus", "Umbriel"): 2.10,
    ("Uranus", "Titania"): 1.02,
    ("Uranus", "Oberon"): 1.23,
    ("Uranus", "Miranda"): 3.6,
    ("Uranus", "Puck"): 7.5,
    ("Uranus", "Cressida"): 9.5,
    ("Uranus", "Desdemona"): 9.8,
    ("Uranus", "Juliet"): 8.8,
    ("Uranus", "Portia"): 8.3,
    ("Uranus", "Rosalind"): 9.8,
    ("Uranus", "Belinda"): 9.4,
    # Neptune (Major, Nereid, Inner)
    ("Neptune", "Triton"): -1.24,
    ("Neptune", "Nereid"): 4.0,
    ("Neptune", "Despina"): 7.9,
    ("Neptune", "Galatea"): 7.6,
    ("Neptune", "Larissa"): 7.3,
    ("Neptune", "Proteus"): 5.6,
}

# Geometric albedos for small inner moons whose JPL Horizons V(1,0) field is blank
# (JPL Horizons Geometric Albedo for Pan=0.5, Cordelia/Ophelia/Bianca=0.07, Naiad/Thalassa=0.06;
# Cassini/HST/JWST albedos for Saturnian icy ring/Alkyonide moons, Hedman+2010 Aegaeon=0.15,
# Showalter+2006/2019 & El Moutamid+2025 dark inner ice-giant moons).
INNER_ALBEDO = {
    ("Saturn", "Pan"): 0.50,
    ("Saturn", "Daphnis"): 0.50,
    ("Saturn", "Methone"): 0.70,
    ("Saturn", "Pallene"): 0.50,
    ("Saturn", "Polydeuces"): 0.60,
    ("Saturn", "Anthe"): 0.50,
    ("Saturn", "Aegaeon"): 0.15,
    ("Saturn", "S/2009 S 1"): 0.50,
    ("Saturn", "S/2009 S 2"): 0.50,
    ("Uranus", "Cordelia"): 0.07,
    ("Uranus", "Ophelia"): 0.07,
    ("Uranus", "Bianca"): 0.07,
    ("Uranus", "Perdita"): 0.07,
    ("Uranus", "Mab"): 0.08,
    ("Uranus", "Cupid"): 0.07,
    ("Uranus", "S/2025 U 1"): 0.07,
    ("Neptune", "Naiad"): 0.06,
    ("Neptune", "Thalassa"): 0.06,
    ("Neptune", "Hippocamp"): 0.09,
}


def build_saturn(jpl_sat, phys, shep_sat, outer_extras, vec, obs_cov):
    SAT_ORB_POLE = orb_pole_ecl(2.489, 113.665)
    SAT_SPIN_RA, SAT_SPIN_DEC = 40.589, 83.537  # IAU Saturn north pole
    MAJOR = {"Mimas", "Enceladus", "Tethys", "Dione", "Rhea", "Titan", "Hyperion", "Iapetus"}

    satobs_targets = ["SK20S490", "SK23S560", "SK23S580", "SK23S590", "SK23S600", "SK23S610", "SK23S620", "SK23S630", "SK04S070"]
    satobs_mags = load_satobs_mags(satobs_targets)
    sat_provs = load_satobs_provisionals("S")
    refits = {c["name"]: c for c in outer_extras.get("saturn_refits", [])}

    known = []
    for r in jpl_sat:
        nm = r["name"]
        k = norm_key(nm)
        sh = shep_sat.get(k)
        alias_items = []
        code_n = int(r["code"]) if str(r["code"]).isdigit() else 0
        if 601 <= code_n <= 699:
            alias_items.append(f"Saturn {to_roman(code_n - 600)}")
        if sh and sh["names"]:
            alias_items.extend(sh["names"])
        if 601 <= code_n <= 699:
            alias_items.extend(sorted(sat_provs.get(code_n - 600, set())))
        alias = merge_designations(nm, alias_items)

        # Group & subgroup classification
        if nm in MAJOR:
            grp, sg = "Major", None
        elif r["frame"] != "ecliptic" and r["i_deg"] < 90:
            grp, sg = "Inner", None
        elif r["i_deg"] >= 90:
            grp = "Norse"
            sg = norse_subgroup(r["i_deg"])
        else:
            if r["a_mkm"] > 21.0:
                grp, sg = "Other Prograde", None
            elif r["i_deg"] < 41.0:
                grp, sg = "Gallic", None
            else:
                grp = "Inuit"
                if r["a_mkm"] < 13.5:
                    sg = "Kiviuq"
                elif r["a_mkm"] < 16.2:
                    sg = "Paaliaq"
                else:
                    sg = "Siarnaq"

        # Inclinations for all 3 modes
        if r["frame"] != "ecliptic" and nm != "Phoebe":
            i_std, i_porb, i_ecl = regular_inclinations(r, SAT_ORB_POLE, SAT_SPIN_RA, SAT_SPIN_DEC)
        elif nm == "Phoebe":
            # Phoebe in JPL SSD is Laplace frame, tilted ~175.2° to Saturn's orbit/ecliptic
            i_std = round(r["i_deg"], 2)
            i_ecl = round(r["i_deg"], 2)
            i_porb = round(r["i_deg"], 2)
        else:
            i_std = round(r["i_deg"], 2)
            i_ecl = round(r["i_deg"], 2)
            i_porb = irregular_porb_from_ecl(r["i_deg"], 2.489)

        # Physical diameter & H_V
        rad_km = phys.get(("Saturn", k))
        hv = None
        measured = False
        if rad_km is not None:
            diam = round(2.0 * rad_km, 1)
            measured = True
            if sh and sh["hv"] is not None:
                hv = round(sh["hv"], 2)
        elif sh and sh["d_km"] is not None:
            diam = round(sh["d_km"], 2)
            if sh["hv"] is not None:
                hv = round(sh["hv"], 2)
            elif diam > 0:
                hv = hv_from_diam(diam)
        else:
            # SAT459 / S/2004 S 7 fallback via SatObs.txt.gz
            m_des = re.match(r"S/(\d{4}) S (\d+)", nm)
            des_key = f"SK{m_des.group(1)[2:]}S{int(m_des.group(2)):02d}0" if m_des else ""
            if des_key in satobs_mags and satobs_mags[des_key]:
                hv = round(compute_hv_from_obs(satobs_mags[des_key], vec, "t_sat", "r_sat"), 2)
                diam = diam_from_hv(hv)
            elif nm == "S/2004 S 7":
                hv = 15.6
                diam = 5.0
            elif nm == "S/2009 S 2":
                diam = 0.3
            else:
                hv = 16.7
                diam = diam_from_hv(hv)

        if ("Saturn", nm) in HORIZONS_HV:
            hv = HORIZONS_HV[("Saturn", nm)]
        elif ("Saturn", nm) in INNER_ALBEDO and diam > 0:
            hv = hv_from_diam(diam, INNER_ALBEDO[("Saturn", nm)])

        row = dict(
            n=nm, g=grp, x=0,
            a=round(r["a_mkm"], 5), e=round(r["e"], 4),
            i=i_std, porb=i_porb, ecl=i_ecl, P=round(r["P_days"], 4),
            diameter=diam, measured=measured,
            eph=r["eph"], frame=r["frame"], ep=clean_epoch_date(r["epoch_str"]),
        )
        if grp not in ("Major", "Inner"):
            cov = summarize_coverage(obs_cov, "S", 600, r["code"], nm)
            if cov:
                row.update(cov)
                row["rms"] = None
        if sg:
            row["sg"] = sg
        if hv is not None:
            row["H"] = hv
        if alias:
            row["alias"] = alias
        if sh and sh["year"]:
            row["year"] = sh["year"]
        elif nm == "S/2009 S 2":
            row["year"] = 2009
        rf = refits.get(nm)
        if rf:
            em = rf["mean"]
            row.update(
                a=round(em["a_mean_mkm"], 4),
                e=round(em["e_mean"], 4),
                i=round(em["i_ecl_mean_deg"], 2),
                porb=round(em["i_porb_mean_deg"], 2),
                ecl=round(em["i_ecl_mean_deg"], 2),
                P=round(em["P_mean_days"], 2),
                fit=1,
                nobs=rf["n_obs"],
                opp=rf["n_opp"],
                arc=rf["arc_days"],
                span=f"{rf['date_start']} to {rf['date_end']}",
                rms=rf["rms_2d_arcsec"],
                ep=jd_to_iso_date(rf["epoch_jdtdb"]),
                eph="1,000-yr N-body refit",
                note=rf["note"],
            )
            row["alias"] = merge_designations(nm, alias_items + rf.get("itf_tracklets", []))
            if rf.get("links"):
                row["links"] = rf["links"]
            if grp == "Norse":
                sg_refit = norse_subgroup(em["i_ecl_mean_deg"])
                if sg_refit:
                    row["sg"] = sg_refit
                else:
                    row.pop("sg", None)
            elif grp == "Inuit":
                if em["a_mean_mkm"] < 13.5:
                    row["sg"] = "Kiviuq"
                elif em["a_mean_mkm"] < 16.2:
                    row["sg"] = "Paaliaq"
                else:
                    row["sg"] = "Siarnaq"
        known.append(row)

    # S/2009 S 1 (Cassini equinox B-ring moonlet, 2009-07-26) is in Sheppard's table but absent from JPL SSD.
    if not any(m["n"] == "S/2009 S 1" for m in known):
        sh_s1 = shep_sat.get(norm_key("S/2009 S 1"))
        diam_s1 = round(sh_s1["d_km"], 2) if (sh_s1 and sh_s1["d_km"] is not None) else 0.3
        i_std_s1, i_porb_s1, i_ecl_s1 = regular_inclinations(
            dict(frame="equatorial", i_deg=0.0, ra_deg=None, dec_deg=None),
            SAT_ORB_POLE, SAT_SPIN_RA, SAT_SPIN_DEC,
        )
        known.append(dict(
            n="S/2009 S 1", g="Inner", x=0,
            a=0.117, e=0.0,
            i=i_std_s1, porb=i_porb_s1, ecl=i_ecl_s1, P=0.4726,
            diameter=diam_s1, measured=False,
            H=hv_from_diam(diam_s1, INNER_ALBEDO[("Saturn", "S/2009 S 1")]),
            eph="Sheppard", frame="equatorial", ep="2009-07-26",
            year=2009,
        ))

    # Extra public candidates (3) from tracked data/orbits/outer_extra_moons.json
    extra = []
    for c in outer_extras["saturn"]:
        em = c["mean"]
        row = dict(
            n=c["name"], g=c["group"], x=1,
            a=round(em["a_mean_mkm"], 4), e=round(em["e_mean"], 4),
            i=round(em["i_ecl_mean_deg"], 2), porb=round(em["i_porb_mean_deg"], 2),
            ecl=round(em["i_ecl_mean_deg"], 2), P=round(em["P_mean_days"], 2),
            diameter=c["diameter_km"], measured=False, H=c["H_V"],
            arc=c["arc_days"], nobs=c["n_obs"], opp=c["n_opp"],
            rms=c["rms_2d_arcsec"], span=f"{c['date_start']} to {c['date_end']}",
            ep=jd_to_iso_date(c["epoch_jdtdb"]),
            note=c["note"], links=c["links"],
        )
        if c.get("aliases"):
            row["alias"] = ", ".join(c["aliases"])
        if c["group"] == "Norse":
            sg = norse_subgroup(em["i_ecl_mean_deg"])
            if sg is not None:
                row["sg"] = sg
        extra.append(row)

    known.sort(key=lambda m: (m["a"], m["n"]))
    extra.sort(key=lambda m: (m["a"], m["n"]))

    config = dict(
        slug="saturn",
        limit=40,
        halfHill=30.9,
        tickStep=5,
        irregularCap=14,
        regularGroups=["Major", "Inner"],
        spanKeyFamily="Inuit",
        familyColors={
            "Inuit": ["#0e7490", "#22d3ee"],
            "Gallic": ["#4d7c0f", "#a3e635"],
            "Other Prograde": ["#a21caf", "#e879f9"],
            "Norse": ["#b45309", "#f59e0b"],
            "Major": ["#737373", "#a3a3a3"],
            "Inner": ["#929292", "#858585"],
        },
        spanOpacity={"Norse": 0.085, "Inuit": 0.24, "Gallic": 0.28, "Other Prograde": 0.55, "Major": 0.25, "Inner": 0.25},
        subgroups={"Inuit": ["Kiviuq", "Paaliaq", "Siarnaq"], "Norse": ["Narvi", "Skathi", "Kari", "Mundilfari", "Phoebe"]},
        anchors=[
            dict(name="Phoebe", ox=12, oy=-28, mobile=True),
            dict(name="Siarnaq", ox=40, oy=-74, mobile=True),
            dict(name="Albiorix", ox=56, oy=-10, mobile=True),
            dict(name="S/2004 S 24", ox=44, oy=-16, mobile=False),
        ],
    )
    return dict(extra=extra, known=known), config


def ice_giant_candidates(outer_extras, planet):
    """Use only completed integrations; never relabel a short run as a long one."""
    if not outer_extras[planet]:
        return []
    info = outer_extras["integration"][planet]
    if info["span_years"] != 100_000 or outer_extras["epoch_jdtdb"] != 2460676.5:
        raise ValueError(f"Expected a 100,000-year integration from 2025 for {planet}")
    count = info["span_years"] * 365.25 / info["sample_days"]
    extra = []
    for c in outer_extras[planet]:
        em = c["mean"]
        if not em["bound"] or em.get("n_samples") != count:
            raise ValueError(f"Missing or incomplete integration for {c['name']}")
        row = dict(
            n=c["name"], g=c["group"], x=1,
            a=round(em["a_mean_mkm"], 4), e=round(em["e_mean"], 4),
            i=round(em["i_ecl_mean_deg"], 2), porb=round(em["i_porb_mean_deg"], 2),
            ecl=round(em["i_ecl_mean_deg"], 2), P=round(em["P_mean_days"], 2),
            diameter=c["diameter_km"], measured=False, H=c["H_V"],
            arc=c["arc_days"], nobs=c["n_obs"], opp=c["n_opp"],
            rms=c["rms_2d_arcsec"],
            span=f"{c['date_start']} to {c['date_end']}",
            ep=jd_to_iso_date(c["epoch_jdtdb"]),
            note=c["note"],
            links=c["links"],
        )
        if c.get("aliases"):
            row["alias"] = ", ".join(c["aliases"])
        extra.append(row)

    extra.sort(key=lambda m: (m["a"], m["n"]))
    return extra


def candidate_badge(payload):
    count = len(payload["extra"])
    suffix = f" &middot; +{count} public candidate{'s' if count != 1 else ''}" if count else ""
    return "JPL SSD mean elements" + suffix


def candidate_subtitle(payload, outer_extras, planet, credit=""):
    known = f"{len(payload['known'])} published moons (JPL SSD + Sheppard)"
    n = len(payload["extra"])
    if not n:
        return known + ". No unpublished candidates included."
    years = outer_extras["integration"][planet]["span_years"]
    return (f"{known} &middot; {n} extra public candidate{'s' if n != 1 else ''}{credit} "
            f"({years:,}-yr N-body mean elements from 2025).")


def build_uranus(jpl_ura, phys, shep_ura, outer_extras, vec, obs_cov):
    URA_ORB_POLE = orb_pole_ecl(0.773, 74.006)
    URA_SPIN_RA, URA_SPIN_DEC = 77.311, 15.175  # Right-hand spin/orbit pole (matches URA184 Laplace pole; 97.77 deg obliquity)
    MAJOR = {"Miranda", "Ariel", "Umbriel", "Titania", "Oberon"}
    CALIBAN = {"Caliban", "Stephano", "S/2023 U 1", "u24108b", "u24112b"}
    refits = {r["name"]: r for r in outer_extras.get("uranus_refits", [])}

    known = []
    for r in jpl_ura:
        nm = r["name"]
        k = norm_key(nm)
        sh = shep_ura.get(k)
        alias_items = []
        code_n = int(r["code"]) if str(r["code"]).isdigit() else 0
        if 701 <= code_n <= 799:
            alias_items.append(f"Uranus {to_roman(code_n - 700)}")
        elif nm == "S/2025 U 1":
            alias_items.append("Uranus XXVIII")
        if sh and sh["names"]:
            alias_items.extend(sh["names"])
        alias = merge_designations(nm, alias_items)

        if nm in MAJOR:
            grp = "Major"
        elif r["frame"] != "ecliptic":
            grp = "Inner"
        elif nm == "Margaret":
            grp = "Margaret"
        elif nm in CALIBAN:
            grp = "Caliban"
        else:
            grp = "Other Retrograde"

        if r["frame"] != "ecliptic":
            i_std, i_porb, i_ecl = regular_inclinations(r, URA_ORB_POLE, URA_SPIN_RA, URA_SPIN_DEC)
        else:
            i_std = round(r["i_deg"], 2)
            i_ecl = round(r["i_deg"], 2)
            i_porb = irregular_porb_from_ecl(r["i_deg"], 0.773)

        rad_km = phys.get(("Uranus", k))
        measured = False
        if rad_km is not None:
            diam = round(2.0 * rad_km, 1)
            measured = True
        elif sh and sh["d_km"] is not None:
            diam = round(sh["d_km"], 1)
        else:
            diam = 10.0

        if ("Uranus", nm) in HORIZONS_HV:
            hv = HORIZONS_HV[("Uranus", nm)]
        elif ("Uranus", nm) in INNER_ALBEDO and diam > 0:
            hv = hv_from_diam(diam, INNER_ALBEDO[("Uranus", nm)])
        else:
            hv = hv_from_diam(diam) if diam > 0 else None

        row = dict(
            n=nm, g=grp, x=0,
            a=round(r["a_mkm"], 5), e=round(r["e"], 4),
            i=i_std, porb=i_porb, ecl=i_ecl, P=round(r["P_days"], 4),
            diameter=diam, measured=measured,
            eph=r["eph"], frame=r["frame"], ep=clean_epoch_date(r["epoch_str"]),
        )
        if grp not in ("Major", "Inner"):
            cov = summarize_coverage(obs_cov, "U", 700, r["code"], nm)
            if cov:
                row.update(cov)
                row["rms"] = None
        if hv is not None:
            row["H"] = hv
        if alias:
            row["alias"] = alias
        if sh and sh["year"]:
            row["year"] = sh["year"]
        rf = refits.get(nm)
        if rf:
            em = rf["mean"]
            if not em["bound"] or em.get("n_samples") != 300_000:
                raise ValueError(f"Missing or incomplete 100,000-yr integration for {nm}")
            row.update(
                a=round(em["a_mean_mkm"], 4),
                e=round(em["e_mean"], 4),
                i=round(em["i_ecl_mean_deg"], 2),
                porb=round(em["i_porb_mean_deg"], 2),
                ecl=round(em["i_ecl_mean_deg"], 2),
                P=round(em["P_mean_days"], 2),
                fit=1,
                nobs=rf["n_obs"],
                opp=rf["n_opp"],
                arc=rf["arc_days"],
                span=f"{rf['date_start']} to {rf['date_end']}",
                rms=rf["rms_2d_arcsec"],
                ep=jd_to_iso_date(rf["epoch_jdtdb"]),
                eph="100,000-yr N-body refit",
                note=rf["note"],
            )
            row["alias"] = merge_designations(nm, alias_items + rf.get("itf_tracklets", []))
            if rf.get("links"):
                row["links"] = rf["links"]
        known.append(row)

    known.sort(key=lambda m: (m["a"], m["n"]))
    extra = ice_giant_candidates(outer_extras, "uranus")

    config = dict(
        slug="uranus",
        limit=35,
        halfHill=33.4,
        tickStep=5,
        irregularCap=32,
        regularGroups=["Major", "Inner"],
        spanKeyFamily="Margaret",
        familyColors={
            "Caliban": ["#be185d", "#f472b6"],
            "Other Retrograde": ["#4338ca", "#818cf8"],
            "Margaret": ["#0369a1", "#38bdf8"],
            "Major": ["#737373", "#a3a3a3"],
            "Inner": ["#929292", "#858585"],
        },
        spanOpacity={"Caliban": 0.36, "Other Retrograde": 0.34, "Margaret": 0.55, "Major": 0.25, "Inner": 0.25},
        subgroups={},
        anchors=[
            dict(name="Caliban", ox=34, oy=-46, mobile=True),
            dict(name="Sycorax", ox=-48, oy=-68, mobile=True),
            dict(name="Margaret", ox=42, oy=-44, mobile=True),
        ],
    )
    return dict(extra=extra, known=known), config


def build_neptune(jpl_nep, phys, shep_nep, obs_cov, outer_extras):
    NEP_ORB_POLE = orb_pole_ecl(1.770, 131.784)
    NEP_SPIN_RA, NEP_SPIN_DEC = 299.36, 43.46  # IAU Neptune north pole (28.32 deg obliquity)
    SAO_GROUP = {"Sao", "S/2002 N 5", "Laomedeia"}
    NESO_GROUP = {"Psamathe", "Neso", "S/2021 N 1"}

    known = []
    for r in jpl_nep:
        nm = r["name"]
        k = norm_key(nm)
        sh = shep_nep.get(k)
        alias_items = []
        code_n = int(r["code"]) if str(r["code"]).isdigit() else 0
        if 801 <= code_n <= 899:
            alias_items.append(f"Neptune {to_roman(code_n - 800)}")
        if sh and sh["names"]:
            alias_items.extend(sh["names"])
        alias = merge_designations(nm, alias_items)

        if nm == "Triton":
            grp = "Major"
        elif r["frame"] != "ecliptic":
            grp = "Inner"
        elif nm == "Nereid":
            grp = "Nereid"
        elif nm == "Halimede":
            grp = "Halimede"
        elif nm in SAO_GROUP:
            grp = "Sao"
        elif nm in NESO_GROUP:
            grp = "Neso"
        else:
            raise ValueError(f"Unclassified Neptune moon: {nm}")

        if r["frame"] != "ecliptic":
            i_std, i_porb, i_ecl = regular_inclinations(r, NEP_ORB_POLE, NEP_SPIN_RA, NEP_SPIN_DEC)
        else:
            i_std = round(r["i_deg"], 2)
            i_ecl = round(r["i_deg"], 2)
            i_porb = irregular_porb_from_ecl(r["i_deg"], 1.770)

        rad_km = phys.get(("Neptune", k))
        measured = False
        if rad_km is not None:
            diam = round(2.0 * rad_km, 1)
            measured = True
        elif sh and sh["d_km"] is not None:
            diam = round(sh["d_km"], 1)
        else:
            raise ValueError(f"Missing diameter for Neptune moon: {nm}")

        if ("Neptune", nm) in HORIZONS_HV:
            hv = HORIZONS_HV[("Neptune", nm)]
        elif ("Neptune", nm) in INNER_ALBEDO and diam > 0:
            hv = hv_from_diam(diam, INNER_ALBEDO[("Neptune", nm)])
        else:
            hv = hv_from_diam(diam) if diam > 0 else None

        row = dict(
            n=nm, g=grp, x=0,
            a=round(r["a_mkm"], 5), e=round(r["e"], 4),
            i=i_std, porb=i_porb, ecl=i_ecl, P=round(r["P_days"], 4),
            diameter=diam, measured=measured,
            eph=r["eph"], frame=r["frame"], ep=clean_epoch_date(r["epoch_str"]),
        )
        if grp not in ("Major", "Inner"):
            cov = summarize_coverage(obs_cov, "N", 800, r["code"], nm)
            if cov:
                row.update(cov)
                row["rms"] = None
        if hv is not None:
            row["H"] = hv
        if alias:
            row["alias"] = alias
        if sh and sh["year"]:
            row["year"] = sh["year"]
        known.append(row)

    known.sort(key=lambda m: (m["a"], m["n"]))
    config = dict(
        slug="neptune",
        limit=80,
        halfHill=57.5,
        tickStep=10,
        irregularCap=32,
        regularGroups=["Major", "Inner"],
        spanKeyFamily="Sao",
        familyColors={
            "Neso": ["#dc2626", "#f87171"],
            "Halimede": ["#9a3412", "#fdba74"],
            "Sao": ["#0f766e", "#2dd4bf"],
            "Nereid": ["#a16207", "#facc15"],
            "Major": ["#737373", "#a3a3a3"],
            "Inner": ["#929292", "#858585"],
        },
        spanOpacity={"Neso": 0.42, "Halimede": 0.48, "Sao": 0.45, "Nereid": 0.55, "Major": 0.25, "Inner": 0.25},
        subgroups={},
        anchors=[
            dict(name="Nereid", ox=24, oy=-32, mobile=True),
            dict(name="Halimede", ox=-24, oy=-34, mobile=True),
            dict(name="Sao", ox=26, oy=-40, mobile=True),
            dict(name="Neso", ox=-48, oy=-26, mobile=True),
        ],
    )
    return dict(extra=ice_giant_candidates(outer_extras, "neptune"), known=known), config


def render_html(title, header_title, badge, subtitle_html, nav_links, mode_options, footer_note, payload, config):
    tpl = (VIZ / "template_polar.html").read_text(encoding="utf-8")
    engine = (VIZ / "polar_atlas_engine.js").read_text(encoding="utf-8")
    n_total = len(payload["known"]) + len(payload["extra"])
    html = (
        tpl.replace("__TITLE__", title)
        .replace("__HEADER_TITLE__", header_title)
        .replace("__BADGE_TEXT__", badge)
        .replace("__SUBTITLE_HTML__", subtitle_html)
        .replace("__NAV_LINKS__", nav_links)
        .replace("__MODE_OPTIONS__", mode_options)
        .replace("__FOOTER_NOTE__", footer_note)
        .replace("__N_TOTAL__", str(n_total))
        .replace("__ATLAS_CONFIG__", json.dumps(config, ensure_ascii=False, separators=(",", ":")))
        .replace("__MOONS_DATA__", json.dumps(payload, ensure_ascii=False, separators=(",", ":")))
        .replace("__POLAR_ENGINE_JS__", engine)
    )
    assert "__" not in html.replace("__proto__", ""), f"Unreplaced placeholder in {title}"
    return html


def export_outer_irregular_catalog(sat_payload, ura_payload, nep_payload, outer_extras):
    """Export Saturn, Uranus, and Neptune irregular moons to catalog/."""
    from collections import Counter

    cat_dir = REPO / "catalog"
    cat_dir.mkdir(parents=True, exist_ok=True)
    extra_lookup = {}
    refit_lookup = {
        (pk.title(), c["name"]): c
        for pk in ("saturn", "uranus", "neptune")
        for c in outer_extras.get(f"{pk}_refits", [])
    }
    spans = {}
    for pk in ("saturn", "uranus", "neptune"):
        if outer_extras[pk]:
            spans[pk.title()] = outer_extras["integration"][pk]["span_years"]
        for c in outer_extras[pk]:
            extra_lookup[(pk.title(), c["name"])] = c

    rows = []
    counts_by_planet = {}
    for planet, payload in (("Saturn", sat_payload), ("Uranus", ura_payload), ("Neptune", nep_payload)):
        irrs = [m for m in payload["known"] + payload["extra"] if m["g"] not in ("Major", "Inner")]
        irrs.sort(key=lambda m: (m["a"], m["n"]))
        n_pub = sum(1 for m in irrs if not m.get("x"))
        n_ext = sum(1 for m in irrs if m.get("x"))
        counts_by_planet[planet] = {
            "published": n_pub,
            "extra_public": n_ext,
            "total": len(irrs),
            "groups": dict(Counter(m["g"] for m in irrs)),
        }
        sub_c = Counter(m["sg"] for m in irrs if m.get("sg"))
        if sub_c:
            counts_by_planet[planet]["subgroups"] = dict(sub_c)

        for m in irrs:
            is_extra = bool(m.get("x"))
            is_refit = bool(m.get("fit"))
            a = float(m["a"])
            e = float(m["e"])
            q = round(a * (1.0 - e), 5)
            Q = round(a * (1.0 + e), 5)
            links = m.get("links") or []
            rec = {
                "planet": planet,
                "name": m["n"],
                "source": "extra_public" if is_extra else "published",
                "group": m["g"],
                "subgroup": m.get("sg", ""),
                "element_type": f"nbody_{spans[planet]}yr_mean" if (is_extra or is_refit) else "jpl_ssd_mean",
                "epoch": m.get("ep", ""),
                "ephemeris": "" if is_extra else m.get("eph", ""),
                "a_mkm": a,
                "e": e,
                "q_mkm": q,
                "Q_mkm": Q,
                "i_ecl_deg": float(m["ecl"]),
                "i_porb_deg": float(m["porb"]),
                "P_days": float(m["P"]),
                "H_V": m.get("H"),
                "diameter_km": float(m["diameter"]),
                "diameter_src": "measured" if m.get("measured") else "estimated_4pct",
                "year": m.get("year"),
                "n_opp": m.get("opp"),
                "n_obs": m.get("nobs"),
                "arc_days": m.get("arc"),
                "date_start": m["span"].split(" to ")[0] if m.get("span") else "",
                "date_end": m["span"].split(" to ")[1] if m.get("span") else "",
                "rms_2d_arcsec": m.get("rms"),
                "aliases": m.get("alias", ""),
                "source_urls": "; ".join(ln["url"] for ln in links),
            }
            if is_extra or is_refit:
                ex = extra_lookup[(planet, m["n"])] if is_extra else refit_lookup[(planet, m["n"])]
                em = ex["mean"]
                if links:
                    rec["links"] = links
                rec["note"] = ex.get("note", "")
                rec["epoch_2025"] = ex["epoch_2025"]
                rec["mean_extrema"] = {
                    "a_min_mkm": em["a_min_mkm"],
                    "a_max_mkm": em["a_max_mkm"],
                    "e_min": em["e_min"],
                    "e_max": em["e_max"],
                    "i_ecl_min_deg": em["i_ecl_min_deg"],
                    "i_ecl_max_deg": em["i_ecl_max_deg"],
                    "i_porb_min_deg": em["i_porb_min_deg"],
                    "i_porb_max_deg": em["i_porb_max_deg"],
                }
            rows.append(rec)

    csv_cols = [
        "planet", "name", "source", "group", "subgroup", "element_type", "epoch", "ephemeris",
        "a_mkm", "e", "q_mkm", "Q_mkm", "i_ecl_deg", "i_porb_deg", "P_days",
        "H_V", "diameter_km", "diameter_src", "year", "n_opp", "n_obs", "arc_days",
        "date_start", "date_end", "rms_2d_arcsec", "aliases", "source_urls",
    ]
    csv_path = cat_dir / "outer_irregular_moons.csv"
    with csv_path.open("w", newline="", encoding="utf-8") as f:
        w = csv.DictWriter(f, fieldnames=csv_cols, extrasaction="ignore")
        w.writeheader()
        for r in rows:
            w.writerow({k: ("" if r.get(k) is None else r.get(k)) for k in csv_cols})

    total_pub = sum(v["published"] for v in counts_by_planet.values())
    total_ext = sum(v["extra_public"] for v in counts_by_planet.values())
    json_payload = {
        "description": f"Irregular moon catalog for Saturn, Uranus, and Neptune (published JPL SSD + Sheppard moons and {total_ext} externally published multi-opposition candidates).",
        "extra_mean_epoch_jdtdb": outer_extras["epoch_jdtdb"],
        "extra_mean_span_years_by_planet": spans,
        "counts": {
            "published": total_pub,
            "extra_public": total_ext,
            "total": len(rows),
            "by_planet": counts_by_planet,
        },
        "moons": rows,
    }
    json_path = cat_dir / "outer_irregular_moons.json"
    json_path.write_text(json.dumps(json_payload, indent=2, ensure_ascii=False) + "\n", encoding="utf-8")

    def rng(vals, fmt):
        vals = [v for v in vals if v is not None]
        if not vals:
            return "—"
        return f"{fmt.format(min(vals))}–{fmt.format(max(vals))}"

    intervals = "; ".join(f"{planet}: `{years:,}` years" for planet, years in spans.items())
    lines = [
        f"# Outer-Planet Irregular Moon Catalog — Saturn, Uranus & Neptune (`{len(rows)}` Moons)",
        "",
        f"- **Totals:** `{counts_by_planet['Saturn']['total']}` Saturn (`{counts_by_planet['Saturn']['published']}` published + `{counts_by_planet['Saturn']['extra_public']}` extra public) · "
        f"`{counts_by_planet['Uranus']['total']}` Uranus (`{counts_by_planet['Uranus']['published']}` published + `{counts_by_planet['Uranus']['extra_public']}` extra public) · "
        f"`{counts_by_planet['Neptune']['total']}` Neptune (`{counts_by_planet['Neptune']['published']}` published + `{counts_by_planet['Neptune']['extra_public']}` extra public). Regular moons (`Major` / `Inner`) are excluded.",
        f"- **Published moons (`{total_pub}`):** Mean elements from [JPL SSD](https://ssd.jpl.nasa.gov/sats/elem/) (`ecliptic` frame; `Phoebe` Laplace) and diameters/discovery years from JPL SSD [physical parameters](https://ssd.jpl.nasa.gov/sats/phys_par/) and Scott Sheppard's satellite tables (`SatObs.txt.gz` fallback for `SAT459` moons). `i_porb` is the secular average inclination relative to the host planet's orbital plane. Saturn Norse subgroups (`Kari`, `Mundilfari`, `Phoebe`) follow Ashton et al. (2025, PSJ, [`10.3847/PSJ/ae1d62`](https://doi.org/10.3847/PSJ/ae1d62)), with the low-`i` ≤ 151.7° tail split at 148° into `Narvi` and `Skathi`.",
        f"- **Extra public candidates (`{total_ext}`):** N-body means from 2025-01-01 TDB (`JD 2460676.5`; {intervals}) integrated in the Sun+Inner, Jupiter, Saturn, Uranus, Neptune system (source orbits in [`data/orbits/outer_extra_moons.json`](../data/orbits/outer_extra_moons.json); credits in [`SOURCES.md`](../SOURCES.md)).",
        "- **Machine-readable files:** [`outer_irregular_moons.csv`](outer_irregular_moons.csv) · [`outer_irregular_moons.json`](outer_irregular_moons.json)",
        "- **Extended published Saturn moons (`11`):** Five long-arc ITF precoveries — `S/2023 S 48` (`1 → 4` opp, `18` obs, `2004-12–2023-10`, `0.465″` RMS), `S/2019 S 32` (`2 → 4` opp, `28` obs, `2004-12–2023-10`, `0.589″` RMS, excluding the 6 zig-zagging `2007-01-16` lines of `T09655`), Paul Friend's Skydex precoveries for `S/2023 S 7` (`1 → 5` opp, `22` obs, `2004-12–2023-10`, `0.238″` RMS) and `S/2023 S 22` (`1 → 3` opp, `17` obs, `2004-12–2023-10`, `0.141″` RMS), and Anton Sibilev's tentative Skydex extension for `S/2023 S 23` (`1 → 3` opp, `17` obs, `2006-02–2023-10`, `0.180″` RMS; pending a 4th season) — plus six archival CFHT/MegaPrime shift-and-stack precoveries from this repo: `S/2023 S 16` (`1 → 4` opp, `17` obs, `2019-07–2023-10`, `0.226″` RMS), `S/2023 S 18` (`1 → 4` opp, `20` obs, `2019-07–2023-10`, `0.248″` RMS), `S/2023 S 32` (`1 → 3` opp, `16` obs, `2019-07–2023-10`, `0.291″` RMS), `S/2023 S 34` (`1 → 3` opp, `16` obs, `2019-07–2023-10`, `0.198″` RMS), `S/2023 S 45` (`1 → 3` opp, `16` obs, `2020-07–2023-10`, `0.265″` RMS), and `S/2023 S 46` (`1 → 2` opp, `16` obs, `2020-06–2023-10`, `0.246″` RMS). Astrometry in [`data/astrometry/saturn_published_extensions.txt`](../data/astrometry/saturn_published_extensions.txt); 1,000-yr N-body mean elements stored under `saturn_refits` in [`data/orbits/outer_extra_moons.json`](../data/orbits/outer_extra_moons.json).",
        "- **Extended published Uranus moons (`1`):** James Mifflin's September 2008 Subaru Suprime-Cam precovery for `S/2023 U 1` (`3 → 5` oppositions, `20` obs, `2008-09–2025-10`, `0.336″` RMS; includes 4 December 2024 MPC Subaru observations). Astrometry in [`data/astrometry/uranus_published_extensions.txt`](../data/astrometry/uranus_published_extensions.txt); 100,000-yr N-body mean elements stored under `uranus_refits` in [`data/orbits/outer_extra_moons.json`](../data/orbits/outer_extra_moons.json).",
        "",
        "## Planet & Family Summary",
        "",
        "| Planet | Family | Count | `a` range (Gm) | `e` range | `i_ecl` range (°) | `H_V` range | `D` range (km) |",
        "|---|---|---:|---|---|---|---|---|",
    ]
    for planet in ("Saturn", "Uranus", "Neptune"):
        prows = [r for r in rows if r["planet"] == planet]
        for grp in counts_by_planet[planet]["groups"]:
            grows = [r for r in prows if r["group"] == grp]
            lines.append(
                f"| {planet} | {grp} | {len(grows)} | {rng([r['a_mkm'] for r in grows], '{:.3f}')} | "
                f"{rng([r['e'] for r in grows], '{:.3f}')} | {rng([r['i_ecl_deg'] for r in grows], '{:.2f}')} | "
                f"{rng([r['H_V'] for r in grows], '{:.2f}')} | {rng([r['diameter_km'] for r in grows], '{:.1f}')} |"
            )
            for sg in sorted({r["subgroup"] for r in grows if r["subgroup"]}):
                srows = [r for r in grows if r["subgroup"] == sg]
                lines.append(
                    f"| {planet} | ↳ {sg} | {len(srows)} | {rng([r['a_mkm'] for r in srows], '{:.3f}')} | "
                    f"{rng([r['e'] for r in srows], '{:.3f}')} | {rng([r['i_ecl_deg'] for r in srows], '{:.2f}')} | "
                    f"{rng([r['H_V'] for r in srows], '{:.2f}')} | {rng([r['diameter_km'] for r in srows], '{:.1f}')} |"
                )

    lines += [
        "",
        f"## External Public Candidates (`{total_ext}`)",
        "",
        "| Planet | Name | Group | `a` (Gm) | `e` | `i_ecl` (°) | `i_porb` (°) | `P` (d) | `H_V` | `D` (km) | Opp | Obs | Arc (d) | RMS | Links |",
        "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---:|---|",
    ]
    for r in rows:
        if r["source"] != "extra_public":
            continue
        link_md = " · ".join(f"[{ln['label']}]({ln['url']})" for ln in r["links"])
        lines.append(
            f"| {r['planet']} | `{r['name']}` | {r['group']} | {r['a_mkm']:.3f} | {r['e']:.4f} | "
            f"{r['i_ecl_deg']:.2f} | {r['i_porb_deg']:.2f} | {r['P_days']:.1f} | {r['H_V']:.2f} | "
            f"{r['diameter_km']:.2f} | {r['n_opp']} | {r['n_obs']} | {r['arc_days']} | {r['rms_2d_arcsec']:.3f}″ | {link_md} |"
        )

    for planet in ("Saturn", "Uranus", "Neptune"):
        prows = [r for r in rows if r["planet"] == planet]
        lines += [
            "",
            f"## {planet} (`{len(prows)}`)",
            "",
            "| Name | Source | Group | `a` (Gm) | `e` | `i_ecl` (°) | `i_porb` (°) | `P` (d) | `H_V` | `D` (km) | Ephemeris / Epoch |",
            "|---|---|---|---:|---:|---:|---:|---:|---:|---:|---|",
        ]
        for r in prows:
            grp_txt = f"{r['group']} ({r['subgroup']})" if r["subgroup"] else r["group"]
            src_txt = "extra public" if r["source"] == "extra_public" else "published"
            eph_txt = f"{spans[planet]:,}-yr N-body" if r["source"] == "extra_public" else (r["ephemeris"] or r["epoch"])
            hv_txt = f"{r['H_V']:.2f}" if r["H_V"] is not None else "—"
            lines.append(
                f"| `{r['name']}` | {src_txt} | {grp_txt} | {r['a_mkm']:.3f} | {r['e']:.4f} | "
                f"{r['i_ecl_deg']:.2f} | {r['i_porb_deg']:.2f} | {r['P_days']:.1f} | {hv_txt} | "
                f"{r['diameter_km']:.2f} | {eph_txt} |"
            )

    md_path = cat_dir / "OUTER_IRREGULAR_MOONS.md"
    md_path.write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"\nExported outer irregular catalog: {csv_path.name}, {json_path.name}, {md_path.name} ({len(rows)} moons: {total_pub} published + {total_ext} extra public)")


def main():
    jpl_sat, jpl_ura, jpl_nep = parse_jpl_elem()
    phys = parse_jpl_phys()
    shep_sat = parse_sheppard("sheppard_saturn.html")
    shep_ura = parse_sheppard("sheppard_uranus.html")
    shep_nep = parse_sheppard("sheppard_neptune.html")
    outer_extras = json.loads(OUTER_EXTRAS.read_text(encoding="utf-8"))
    vec = np.load(VEC_NPZ)
    obs_cov = load_satobs_coverage()

    print(f"Parsed JPL SSD: {len(jpl_sat)} Saturn, {len(jpl_ura)} Uranus (dedup), {len(jpl_nep)} Neptune")
    print(f"Parsed Sheppard: {len(shep_sat)} Saturn keys, {len(shep_ura)} Uranus keys, {len(shep_nep)} Neptune keys")

    def nav_html(active):
        items = [
            ("Jupiter", "jupiter_jmrd_3d_orbits.html#atlas"),
            ("Saturn", "saturn_moons_polar.html"),
            ("Uranus", "uranus_moons_polar.html"),
            ("Neptune", "neptune_moons_polar.html"),
        ]
        parts = []
        for label, href in items:
            if label == active:
                parts.append(f'<span class="px-2.5 py-1 rounded-md tab-active">{label}</span>')
            else:
                parts.append(f'<a href="{href}" class="px-2.5 py-1 rounded-md tab-inactive hover:opacity-90">{label}</a>')
        return "".join(parts)

    # SATURN
    sat_payload, sat_cfg = build_saturn(jpl_sat, phys, shep_sat, outer_extras, vec, obs_cov)
    sat_nav = nav_html("Saturn")
    sat_modes = (
        '<option value="i">Mean · Laplace / Ecliptic</option>'
        '<option value="porb">Mean · Saturn plane</option>'
        '<option value="ecl">Mean · True ecliptic</option>'
    )
    sat_html = render_html(
        title="Saturn Moon System — 2D Polar Atlas",
        header_title="Saturn Moon System &mdash; 2D Polar Atlas",
        badge=candidate_badge(sat_payload),
        subtitle_html=f"{len(sat_payload['known'])} published moons (JPL SSD + Sheppard) &middot; {len(sat_payload['extra'])} extra public candidates (1,000-yr N-body mean elements, 2025&ndash;3025).",
        nav_links=sat_nav,
        mode_options=sat_modes,
        footer_note="Published irregular moons use JPL SSD mean elements; extra candidates use 1,000-year N-body means (2025–3025). Dashed arc: half Saturn’s Hill radius at perihelion (30.9 Gm).",
        payload=sat_payload,
        config=sat_cfg,
    )
    sat_out = VIZ / "saturn_moons_polar.html"
    sat_out.write_text(sat_html, encoding="utf-8")

    # URANUS
    ura_payload, ura_cfg = build_uranus(jpl_ura, phys, shep_ura, outer_extras, vec, obs_cov)
    ura_nav = nav_html("Uranus")
    ura_modes = (
        '<option value="i">Mean · Laplace / Ecliptic</option>'
        '<option value="porb">Mean · Uranus plane</option>'
        '<option value="ecl">Mean · True ecliptic</option>'
    )
    ura_html = render_html(
        title="Uranus Moon System — 2D Polar Atlas",
        header_title="Uranus Moon System &mdash; 2D Polar Atlas",
        badge=candidate_badge(ura_payload),
        subtitle_html=candidate_subtitle(ura_payload, outer_extras, "uranus", " from James Mifflin"),
        nav_links=ura_nav,
        mode_options=ura_modes,
        footer_note="Uranus rotates on its side (97.8° axial tilt), so regular moons plot near 0° in Laplace/Equatorial mode and near 97.8° in Uranus-plane and true-ecliptic modes. Dashed arc: half Uranus’s Hill radius at perihelion (33.4 Gm).",
        payload=ura_payload,
        config=ura_cfg,
    )
    ura_out = VIZ / "uranus_moons_polar.html"
    ura_out.write_text(ura_html, encoding="utf-8")

    # NEPTUNE
    nep_payload, nep_cfg = build_neptune(jpl_nep, phys, shep_nep, obs_cov, outer_extras)
    nep_nav = nav_html("Neptune")
    nep_modes = (
        '<option value="i">Mean · Equatorial / Ecliptic</option>'
        '<option value="porb">Mean · Neptune plane</option>'
        '<option value="ecl">Mean · True ecliptic</option>'
    )
    nep_html = render_html(
        title="Neptune Moon System — 2D Polar Atlas",
        header_title="Neptune Moon System &mdash; 2D Polar Atlas",
        badge=candidate_badge(nep_payload),
        subtitle_html=candidate_subtitle(nep_payload, outer_extras, "neptune"),
        nav_links=nep_nav,
        mode_options=nep_modes,
        footer_note="Published moons use JPL SSD mean elements. Triton orbits retrograde close to Neptune (0.355 Gm, i = 157.3°); Neptune’s 28.3° axial tilt moves Naiad–Proteus near 28°–30° in Neptune-plane and ecliptic modes. Dashed arc: half Neptune’s Hill radius at perihelion (57.5 Gm).",
        payload=nep_payload,
        config=nep_cfg,
    )
    nep_out = VIZ / "neptune_moons_polar.html"
    nep_out.write_text(nep_html, encoding="utf-8")

    from collections import Counter
    print(f"\nBuilt {sat_out} ({len(sat_html):,} bytes): {len(sat_payload['known'])} known + {len(sat_payload['extra'])} extra")
    print("  Saturn groups:", Counter(m["g"] for m in sat_payload["known"] + sat_payload["extra"]))
    print("  Saturn subgroups:", Counter(m.get("sg") for m in sat_payload["known"] + sat_payload["extra"] if m.get("sg")))
    print(f"  Saturn extra: {[(m['n'], m['g'], m['a'], m['e'], m['i'], m['H'], m['diameter']) for m in sat_payload['extra']]}")

    print(f"\nBuilt {ura_out} ({len(ura_html):,} bytes): {len(ura_payload['known'])} known + {len(ura_payload['extra'])} extra")
    print("  Uranus groups:", Counter(m["g"] for m in ura_payload["known"] + ura_payload["extra"]))
    print(f"  Uranus extra: {[(m['n'], m['g'], m['a'], m['e'], m['i'], m['H'], m['diameter']) for m in ura_payload['extra']]}")

    print(f"\nBuilt {nep_out} ({len(nep_html):,} bytes): {len(nep_payload['known'])} known + {len(nep_payload['extra'])} extra")
    print("  Neptune groups:", Counter(m["g"] for m in nep_payload["known"] + nep_payload["extra"]))

    export_outer_irregular_catalog(sat_payload, ura_payload, nep_payload, outer_extras)

    print("\nCallout overlap checks:")
    check_callout_overlaps("Saturn", sat_payload["known"] + sat_payload["extra"], sat_cfg)
    check_callout_overlaps("Uranus", ura_payload["known"] + ura_payload["extra"], ura_cfg)
    check_callout_overlaps("Neptune", nep_payload["known"] + nep_payload["extra"], nep_cfg)


if __name__ == "__main__":
    main()
